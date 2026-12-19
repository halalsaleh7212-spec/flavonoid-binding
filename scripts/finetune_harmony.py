"""Fit one preassigned fold and dock its validation and held-out targets."""
import argparse
import json
import random
import subprocess
from pathlib import Path

import torch
from torch import nn
from torch.nn.utils import parametrize
from torch_geometric.data import Batch

from docking_model.losses import DockingLoss
from docking_model.runtime.checkpoint import load_model_state
from docking_model.runtime.factory import build_sampler, build_score_model, build_t_to_sigma, build_transform
from docking_model.runtime.inference import load_inference_config
from docking_model.runtime.seeding import seed_everything
from docking_model.workflows.infer import run_inference
from harmony_training_pairs import CONFIG, PROJECT, overrides, read_csv, write_csv


class LowRankUpdate(nn.Module):
    def __init__(self, layer, rank, alpha):
        super().__init__()
        self.a = nn.Parameter(layer.weight.new_empty(rank, layer.in_features))
        nn.init.kaiming_uniform_(self.a, a=5**0.5)
        self.b = nn.Parameter(layer.weight.new_zeros(layer.out_features, rank))
        self.scale = alpha / rank

    def forward(self, weight):
        return weight + self.scale * (self.b @ self.a)


def add_adapters(model, rank, alpha):
    model.requires_grad_(False)
    for embedding in (model.trunk.lr_edge_embedding, model.trunk.la_edge_embedding):
        for i in (0, 3):
            layer = embedding[i]
            parametrize.register_parametrization(layer, "weight", LowRankUpdate(layer, rank, alpha))
    return {k: p for k, p in model.named_parameters() if p.requires_grad}


def split_fold(settings, fold, out):
    splits = read_csv(PROJECT / settings["splits"])
    inputs = {r["pdbid"]: r for r in read_csv(PROJECT / settings["inputs"])}
    if {r["entry"] for r in splits} != inputs.keys():
        raise ValueError("Split and inference targets differ")
    groups = set()
    for role in ("train", "validation", "test"):
        rows = [r for r in splits if r[f"run_{fold}"] == role]
        current = {r["protein_group"] for r in rows}
        if not rows or groups & current:
            raise ValueError(f"Invalid {role} protein groups in fold {fold}")
        groups.update(current)
        write_csv(out / f"{role}.csv", [inputs[r["entry"]] for r in rows])


def evaluate(settings, parameters, manifest, out, model, sampler, score_python):
    out.mkdir(parents=True, exist_ok=False)
    device = next(model.parameters()).device
    run_inference(str(parameters), model=model.eval(), sampler=sampler, show_progress=False,
                  overrides=overrides(settings, manifest) + [f"inference.output_dir={out}", f"training.device={device}"])
    scores = out / "rmsd.csv"
    subprocess.run([score_python, PROJECT / "scripts/score_docking.py", "harmony-lora",
                    out, scores, "--targets", manifest], check=True)
    rows = read_csv(scores)
    hits = [r for r in rows if r["status"] == "ok" and float(r["rmsd"]) < 2]
    best25 = len({r["entry"] for r in hits})
    print(f"{out.name}: top-1 {sum(r['rank']=='1' for r in hits)}, best-of-25 {best25}, "
          f"targets {len({r['entry'] for r in rows})}", flush=True)
    return best25


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fold", type=int, choices=range(1, 6))
    parser.add_argument("out", type=Path)
    parser.add_argument("--pairs", type=Path, default=PROJECT / "data/harmony_lora/pairs")
    parser.add_argument("--config", type=Path, default=CONFIG)
    parser.add_argument("--score-python", type=Path, default=Path.home() / "venvs/protein-eval/bin/python")
    args = parser.parse_args()
    if not (args.pairs / "complete").is_file():
        raise ValueError(f"Build the training pairs with harmony_training_pairs.py in {args.pairs} first")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    settings = json.loads(args.config.read_text())
    if settings["samples"] != 25:
        raise ValueError("The benchmark scorer requires 25 poses")
    (out / "config.json").write_text(json.dumps(settings, indent=2))
    split_fold(settings, args.fold, out)
    train = read_csv(out / "train.csv")
    pairs = [torch.load(args.pairs / (r["pdbid"] + ".pt"), map_location="cpu", weights_only=False) for r in train]
    if [p.name for p in pairs] != [r["pdbid"] for r in train]:
        raise ValueError("A cached pair has the wrong entry ID")
    release = PROJECT / settings["release"]
    parameters = release / "model_parameters.yml"
    cfg = load_inference_config(parameters, overrides(settings, out / "validation.csv"))
    seed_everything(settings["seed"], workers=False)
    model = build_score_model(cfg)
    checkpoint = release / "best_inference_epoch_model_valinf_rmsds_lt2.pt"
    load_model_state(model, checkpoint, prefer_ema=True)
    ranker = build_score_model(cfg)
    ranker.load_state_dict(model.state_dict())
    sampler = build_sampler(cfg)
    sampler.backend.confidence_model = ranker.requires_grad_(False).eval().cuda()
    model.cuda()
    adapters = add_adapters(model, settings["rank"], settings["alpha"])
    optimizer = torch.optim.AdamW(adapters.values(), lr=settings["learning_rate"], weight_decay=settings["weight_decay"])
    noise = build_transform(cfg, mode="train").transforms[-1]
    loss_fn = DockingLoss(cfg.loss, build_t_to_sigma(cfg))
    best_hits = -1
    best_path = out / "best_adapter.pt"
    batch_size = settings["effective_batch"]
    for step in range(settings["updates"] + 1):
        if step:
            seed_everything(settings["seed"] + step, workers=False, verbose=False)
            model.train()
            optimizer.zero_grad(set_to_none=True)
            losses = []
            for pair in random.sample(pairs, batch_size):
                batch = Batch.from_data_list([noise(pair.clone())]).to("cuda")
                batch.skip_confidence_head = True
                loss, _ = loss_fn(model(batch), batch)
                (loss / batch_size).backward()
                losses.append(loss.detach())
            torch.nn.utils.clip_grad_norm_(list(adapters.values()), 1.0, error_if_nonfinite=True)
            optimizer.step()
            if step % 25 == 0:
                print(f"Fold {args.fold}, update {step}, loss {torch.stack(losses).mean().item():.4f}", flush=True)
        if step % settings["validate_every"] == 0 or step == settings["updates"]:
            hits = evaluate(settings, parameters, out / "validation.csv", out / f"val_{step:04}",
                            model, sampler, args.score_python)
            if hits > best_hits:
                best_hits = hits
                torch.save({"step": step, "validation_hits": hits, "rank": settings["rank"],
                            "alpha": settings["alpha"], "base_checkpoint": str(checkpoint), "state": {
                    k: p.detach().cpu().clone() for k, p in adapters.items()}}, best_path)
    best = torch.load(best_path, weights_only=True)
    with torch.no_grad():
        for k, p in adapters.items():
            p.copy_(best["state"][k])
    print(f"Selected step {best['step']} for fold {args.fold}", flush=True)
    evaluate(settings, parameters, out / "test.csv", out / "base", ranker, sampler, args.score_python)
    evaluate(settings, parameters, out / "test.csv", out / "adapted", model, sampler, args.score_python)
    (out / "complete").touch()


if __name__ == "__main__":
    main()
