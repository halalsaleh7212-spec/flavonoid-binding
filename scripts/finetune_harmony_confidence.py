"""Fine-tune Harmony's confidence MLP on fixed poses, with protein-group cross-validation."""
import argparse
from collections import Counter, defaultdict
from copy import deepcopy
import json
from pathlib import Path
import pickle

import numpy as np
import torch
from torch_geometric.data import Batch

from docking_model.data.feature.helpers import to_atom_grid_torch
from docking_model.runtime.checkpoint import load_model_state
from docking_model.runtime.factory import build_score_model
from docking_model.runtime.inference import load_inference_config
from docking_model.runtime.seeding import seed_everything
from docking_model.sampling.schedules import set_time
from docking_model.workflows.infer import graph_name, inference_graph_source, is_successful_graph
from harmony_training_pairs import PROJECT, overrides, read_csv, write_csv


@torch.no_grad()
def pose_features(model, graph, poses, device):
    """Replay final ligand and sidechain coordinates through the frozen confidence trunk."""
    atom = graph["atom"]
    np.testing.assert_array_equal(atom.atom_mask, poses["atom_mask"])
    np.testing.assert_allclose(graph.original_center, poses["original_center"], atol=1e-4)
    if "bb_orientation" not in graph["receptor"]:
        grid, _, _ = to_atom_grid_torch(atom.pos, graph["receptor"].lens_receptors)
        graph["receptor"].bb_orientation = torch.cat([grid[:, 0] - grid[:, 1], grid[:, 2] - grid[:, 1]], dim=1)
    features = []
    predictor = model.confidence_heads.confidence_predictor
    with predictor.register_forward_pre_hook(lambda module, args: features.append(args[0].cpu())):
        for ligand_xyz, atom_xyz in zip(poses["ligand_pos"], poses["atom_pos"], strict=True):
            batch = Batch.from_data_list([graph]).to(device)
            batch["ligand"].pos = torch.as_tensor(ligand_xyz, device=device)
            batch["atom"].pos = torch.as_tensor(atom_xyz, device=device)
            batch["receptor"].pos = batch["atom"].pos[batch["atom"].ca_mask]
            set_time(batch, t=0, t_tr=0, t_rot=0, t_tor=0, t_sidechain_tor=0,
                     t_bb_tr=1, t_bb_rot=1, batch_size=1, all_atoms=True, device=device)
            model.confidence_heads(model.trunk(model.graph_builder(batch)), batch)
    return torch.cat(features)


def load_poses(cfg, settings, splits, model, device):
    run = PROJECT / settings["pose_run"]
    rows = defaultdict(list)
    for fold in range(1, 6):
        for row in read_csv(run / f"fold{fold}/base/rmsd.csv"):
            if splits[row["entry"]]["test_fold"] != str(fold):
                raise ValueError(f"Unexpected source fold for {row['entry']}")
            rows[row["entry"]].append(row)
    features, rmsds = {}, {}
    graphs, _, _ = inference_graph_source(cfg, None)
    for graph in graphs:
        entry = graph_name(graph)
        if not is_successful_graph(graph) or entry in features:
            raise ValueError(f"{entry}: failed or duplicate inference graph")
        fold = splits[entry]["test_fold"]
        with (run / f"fold{fold}/base" / entry / "docking_predictions.pkl").open("rb") as f:
            poses = pickle.load(f)
        scores = sorted(rows[entry], key=lambda row: int(row["rank"]))
        if [int(row["rank"]) for row in scores] != list(range(1, settings["samples"] + 1)):
            raise ValueError(f"{entry}: missing or duplicate baseline ranks")
        np.testing.assert_allclose(np.ravel(poses["confidence"]), [float(r["confidence"]) for r in scores])
        x = pose_features(model, graph, poses, device)
        if len(x) != len(scores) or not x.isfinite().all():
            raise ValueError(f"{entry}: invalid pose features")
        features[entry] = x
        rmsds[entry] = torch.tensor([float(r["rmsd"]) if r["status"] == "ok" else torch.inf for r in scores])
        if len(features) % 25 == 0:
            print(f"Extracted confidence features for {len(features)} targets", flush=True)
    if features.keys() != splits.keys():
        raise ValueError("Inference targets differ from split manifest")
    return features, rmsds


@torch.no_grad()
def evaluate(head, entries, features, rmsds):
    head.eval()
    scores = head(torch.stack([features[e] for e in entries])).squeeze(-1)
    if not scores.isfinite().all():
        raise ValueError("Non-finite confidence")
    order = scores.argsort(dim=1, descending=True, stable=True)
    hits = torch.stack([rmsds[e] < 2 for e in entries]).gather(1, order)
    reciprocal = (hits / torch.arange(1, hits.shape[1] + 1)).amax(dim=1)
    return (int(hits[:, 0].sum()), float(reciprocal.mean())), scores


def fit_fold(fold, settings, splits, features, rmsds, release_head, out):
    groups = defaultdict(set)
    roles = defaultdict(list)
    manifest = []
    for entry, row in splits.items():
        role = row[f"run_{fold}"]
        if role == "unused":
            role = "train"
        roles[role].append(entry)
        groups[role].add(row["protein_group"])
        manifest.append(dict(entry=entry, protein_group=row["protein_group"], role=role,
                             scored_poses=int(rmsds[entry].isfinite().sum())))
    distinct_groups = set().union(*groups.values())
    if set(roles) != {"train", "validation", "test"} or len(distinct_groups) != sum(map(len, groups.values())):
        raise ValueError(f"Invalid protein-group split in fold {fold}")
    out.mkdir()
    write_csv(out / "split.csv", manifest)
    train = [e for e in roles["train"] if rmsds[e].isfinite().sum() >= 2]
    x = torch.stack([features[e] for e in train])
    y = torch.stack([rmsds[e] for e in train])
    valid = y.isfinite()
    target = (-y / settings["rmsd_temperature_angstrom"]).softmax(dim=1)
    sizes = Counter(splits[e]["protein_group"] for e in train)
    weights = torch.tensor([1 / sizes[splits[e]["protein_group"]] for e in train])
    weights /= weights.mean()

    torch.manual_seed(settings["seed"] + fold)
    head = deepcopy(release_head).requires_grad_(True)
    optimizer = torch.optim.AdamW(head.parameters(), lr=settings["learning_rate"], weight_decay=0.0)
    best, _ = evaluate(head, roles["validation"], features, rmsds)
    best_epoch, best_state = 0, deepcopy(head.state_dict())
    history = [dict(epoch=0, loss="", validation_top1=best[0], validation_mrr=best[1])]
    for epoch in range(1, settings["epochs"] + 1):
        head.train()
        total = 0.0
        for idx in torch.randperm(len(train)).split(settings["targets_per_batch"]):
            scores = head(x[idx]).squeeze(-1).masked_fill(~valid[idx], -torch.inf)
            log_probs = scores.log_softmax(dim=1).masked_fill(~valid[idx], 0.0)
            per_target_loss = -(target[idx] * log_probs).sum(dim=1)
            loss = (per_target_loss * weights[idx]).mean()
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            total += loss.item() * len(idx)
        metric, _ = evaluate(head, roles["validation"], features, rmsds)
        history.append(dict(epoch=epoch, loss=total / len(train), validation_top1=metric[0], validation_mrr=metric[1]))
        if metric > best:
            best, best_epoch, best_state = metric, epoch, deepcopy(head.state_dict())
    write_csv(out / "training.csv", history)
    torch.save(dict(epoch=best_epoch, state_dict=best_state), out / "confidence_predictor.pt")
    head.load_state_dict(best_state)

    test = roles["test"]
    _, base = evaluate(release_head, test, features, rmsds)
    _, adapted = evaluate(head, test, features, rmsds)
    results = []
    for e, original, updated in zip(test, base, adapted, strict=True):
        for i, (a, b, rmsd) in enumerate(zip(original, updated, rmsds[e], strict=True)):
            results.append(dict(entry=e, fold=fold, saved_rank=i+1, rmsd=float(rmsd),
                                base_score=float(a), adapted_score=float(b)))
    print(f"Fold {fold}: {len(train)}/{len(roles['train'])} training targets, selected epoch {best_epoch}", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--config", type=Path, default=PROJECT / "configs/harmony_confidence.json")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    settings = json.loads(args.config.read_text())
    (out / "config.json").write_text(json.dumps(settings, indent=2) + "\n")
    splits = {r["entry"]: r for r in read_csv(PROJECT / settings["splits"])}
    release = PROJECT / settings["release"]
    cfg = load_inference_config(release / "model_parameters.yml", overrides(settings, PROJECT / settings["inputs"]))
    seed_everything(settings["seed"], workers=False)
    model = build_score_model(cfg)
    load_model_state(model, release / "best_inference_epoch_model_valinf_rmsds_lt2.pt", prefer_ema=True)
    model.eval().requires_grad_(False).cuda()
    features, rmsds = load_poses(cfg, settings, splits, model, "cuda")
    head = model.confidence_heads.confidence_predictor.cpu()
    del model
    rows = []
    for fold in range(1, 6):
        rows.extend(fit_fold(fold, settings, splits, features, rmsds, head, out / f"fold{fold}"))
    write_csv(out / "held_out_poses.csv", rows)
    poses = defaultdict(list)
    for row in rows:
        poses[row["entry"]].append(row)
    if poses.keys() != splits.keys() or any(len(p) != settings["samples"] for p in poses.values()):
        raise ValueError("Held-out targets or pose counts differ from the benchmark")
    same_first = sum(max(p, key=lambda r: r["base_score"])["saved_rank"] == 1 for p in poses.values())
    saved = {e for e, p in poses.items() if p[0]["rmsd"] < 2}
    base, adapted = [{e for e, p in poses.items() if max(p, key=lambda r: r[key])["rmsd"] < 2}
                     for key in ("base_score", "adapted_score")]
    oracle = sum(any(r["rmsd"] < 2 for r in p) for p in poses.values())
    n = len(poses)
    summary = (f"Saved Harmony top-1: {len(saved)}/{n}; released head replay chose the same pose for {same_first}/{n}\n"
               f"Paired top-1: released head {len(base)}/{n} ({len(base)/n:.1%}), "
               f"adapted head {len(adapted)}/{n} ({len(adapted)/n:.1%}), "
               f"gained {len(adapted-base)}, lost {len(base-adapted)}\n"
               f"Shared best-of-{settings['samples']}: {oracle}/{n} ({oracle/n:.1%})\n")
    print(summary, end="")
    (out / "summary.txt").write_text(summary)


if __name__ == "__main__":
    main()
