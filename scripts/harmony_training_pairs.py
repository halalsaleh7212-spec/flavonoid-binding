"""Build clean, pocket-centered diffusion training graphs from the benchmark crystal poses."""
import argparse
import csv
import json
from pathlib import Path

import networkx as nx
import numpy as np
import torch
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

from docking_model.data.feature.molecule import lig_atom_featurizer
from docking_model.runtime.inference import load_inference_config
from docking_model.workflows.infer import graph_name, inference_graph_source, is_successful_graph
from evaluate_rmsd import BACKBONE, apply_rt, kabsch, load_crystal
from paths import ROOT, STRUCTURES
from score_docking import ATOM_ORDER, protein_atoms

PROJECT = Path(ROOT)
CONFIG = PROJECT / "configs/harmony_lora.json"


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def overrides(settings, manifest):
    esm = PROJECT / settings["embeddings"]
    return [f"inference.input_csv={manifest}", f"inference.esm_embeddings_path={esm}",
            f"model.esm_embeddings_path={esm}", "nearby_atoms.selection_mode=direct",
            f"inference.samples_per_complex={settings['samples']}",
            f"inference.k_samples_per_complex={settings['samples']}", "inference.batch_size=1",
            "logger.wandb=false", "inference.export_trajectory_files=false", f"seed={settings['seed']}"]


def native_ligand(entry, atoms, mol, smiles):
    cif = MMCIF2Dict(str(Path(STRUCTURES) / f"{entry}.cif"))
    comp = atoms[0]["comp"]
    native = nx.Graph()
    coords = {}
    for a in atoms:
        coords[a["atom"]] = a["xyz"]
        native.add_node(a["atom"], element=a["elem"])
    fields = ("comp_id", "atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag")
    orders = {"SING": 1, "DOUB": 2, "TRIP": 3, "AROM": 1.5, "DELO": 1.5}
    for c, a, b, order, aromatic in zip(*(cif["_chem_comp_bond." + k] for k in fields)):
        if c == comp and a in coords and b in coords:
            native.add_edge(a, b, order=1.5 if aromatic.upper() == "Y" else orders[order.upper()])
    template = nx.Graph()
    for a in mol.GetAtoms():
        template.add_node(a.GetIdx(), element=a.GetSymbol().upper())
    template.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds())
    match = nx.algorithms.isomorphism.GraphMatcher(template, native, node_match=lambda a, b: a == b)
    declared = Chem.MolFromSmiles(smiles)
    if (Chem.MolToSmiles(declared, isomericSmiles=False) != Chem.MolToSmiles(mol, isomericSmiles=False)
            or list(a.GetAtomicNum() for a in declared.GetAtoms()) != [a.GetAtomicNum() for a in mol.GetAtoms()]):
        raise ValueError(f"{entry}: ligand template differs from benchmark chemistry")
    stereo = dict(Chem.FindMolChiralCenters(declared))
    best, best_cost = None, float("inf")
    for mapping in match.isomorphisms_iter():
        cost = sum(b.GetBondTypeAsDouble() != native[mapping[b.GetBeginAtomIdx()]][mapping[b.GetEndAtomIdx()]]["order"]
                   for b in mol.GetBonds())
        if cost >= best_cost:
            continue
        placed = Chem.Mol(mol)
        for i in range(placed.GetNumAtoms()):
            placed.GetConformer().SetAtomPosition(i, coords[mapping[i]])
        Chem.AssignStereochemistryFrom3D(placed, replaceExistingTags=True)
        centers = dict(Chem.FindMolChiralCenters(placed, force=True))
        if any(centers.get(i) != label for i, label in stereo.items()):
            continue
        best, best_cost = placed, cost
        if not cost:
            break
    if best is None or len(coords) != len(atoms):
        raise ValueError(f"{entry}: incomplete or incompatible crystal ligand")
    return best


def build_pair(graph, row):
    entry = row["entry"]
    crystal, error = load_crystal(entry, row)
    if error or crystal["lig_key"] != (row["best_comp"], row["best_chain"], row["best_seq_id"]):
        raise ValueError(f"{entry}: cannot locate selected ligand copy: {error}")
    apo = protein_atoms(Path(graph.apo_rec_path))
    apo.sort(key=lambda a: (a["seq_id"], 99 if a["atom"] == "OXT" else ATOM_ORDER[a["comp"]].index(a["atom"])))
    keys = [(a["seq_id"], a["atom"]) for a in apo]
    lookup = {key: a for key, a in zip(keys, apo)}
    anchors = sorted(k for k in crystal["pocket_keys"] if k in lookup)
    if len(anchors) < 12:
        raise ValueError(f"{entry}: insufficient matched pocket backbone")
    rot, shift = kabsch(np.array([crystal["prot"][k]["xyz"] for k in anchors]),
                        np.array([lookup[k]["xyz"] for k in anchors]))
    smiles = dict(zip(row["ligand_ccd"].split(";"), row["ligand_smiles"].split(";")))[row["best_comp"]]
    mol = native_ligand(entry, crystal["lig"], Chem.RemoveHs(graph.mol), smiles)
    ligand = mol.GetConformer().GetPositions()
    center = graph.original_center.reshape(3).numpy()
    target = torch.tensor(apply_rt(ligand, rot, shift) - center, dtype=torch.float32)
    assert target.shape == graph["ligand"].pos.shape
    graph["ligand"].pos = target
    graph["ligand"].orig_pos = target.clone()
    graph["ligand"].x = lig_atom_featurizer(mol)
    graph.mol = mol

    atom = graph["atom"]
    selected = [apo[i] for i in torch.where(atom.atom_mask.reshape(-1))[0].tolist()]
    np.testing.assert_allclose(np.array([a["xyz"] for a in selected]) - center, atom.pos.numpy(), atol=1e-4)
    grouped = {}
    for i, a in enumerate(selected):
        if atom.nearby_atoms[i]:
            grouped.setdefault(a["seq_id"], {})[a["atom"]] = i
    edges = graph["atom", "atom_bond", "atom"]
    valid = torch.ones(len(selected), dtype=torch.bool)
    for sid, indices in grouped.items():
        ref = {a: crystal["all"].get((sid, a)) for a in indices}
        if not all(ref.values()) or not {"N", "CA", "C"} <= indices.keys():
            valid[list(indices.values())] = False
            continue
        frame = ["N", "CA", "C"]
        local_r, local_t = kabsch(np.array([ref[a]["xyz"] for a in frame]),
                                  atom.pos[[indices[a] for a in frame]].numpy())
        for a, ix in indices.items():
            if a not in BACKBONE and a != "OXT":
                atom.pos[ix] = torch.as_tensor(apply_rt(np.array(ref[a]["xyz"]), local_r, local_t))
    edges.edge_mask &= valid[edges.edge_index[0]] & valid[edges.edge_index[1]]
    return graph


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--config", type=Path, default=CONFIG)
    args = parser.parse_args()
    settings = json.loads(args.config.read_text())
    folds = read_csv(PROJECT / settings["splits"])
    train_ids = {r["entry"] for r in folds if any(r[f"run_{i}"] == "train" for i in range(1, 6))}
    rows = [r for r in read_csv(PROJECT / settings["inputs"]) if r["pdbid"] in train_ids]
    if len(rows) != len(train_ids):
        raise ValueError("Missing or duplicate training inputs")
    benchmark = {r["entry"]: r for r in read_csv(PROJECT / "data/inputs/manifest.csv")}
    args.output.mkdir(parents=True, exist_ok=True)
    ready = args.output / "complete"
    ready.unlink(missing_ok=True)
    manifest = args.output / "train_inputs.csv"
    write_csv(manifest, rows)
    cfg = load_inference_config(PROJECT / settings["release"] / "model_parameters.yml",
                                overrides(settings, manifest))
    graphs, _, _ = inference_graph_source(cfg, None)
    built = set()
    for graph in graphs:
        entry = graph_name(graph)
        if not is_successful_graph(graph):
            raise ValueError(f"{entry}: failed to build inference graph")
        pair = build_pair(graph, benchmark[entry])
        tmp = args.output / f"{entry}.tmp"
        torch.save(pair, tmp)
        tmp.replace(args.output / f"{entry}.pt")
        built.add(entry)
    if built != train_ids:
        raise ValueError("Training graphs differ from the assigned training IDs")
    ready.touch()
    print(f"Built {len(rows)} training pairs in {args.output}")


if __name__ == "__main__":
    main()
