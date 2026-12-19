"""Score confidence-ranked docking poses with the co-folding benchmark metrics."""
import argparse
import csv
import pickle
from collections import Counter
from pathlib import Path
from runpy import run_path

import numpy as np
from rdkit import Chem

from evaluate_rmsd import load_crystal, score_atoms
from paths import ROOT

PROJECT = Path(ROOT)
ATOM_ORDER = run_path(str(PROJECT / "harmony/docking_model/data/constants.py"))["ATOM_ORDER_DICT"]


def protein_atoms(path):
    atoms = []
    for line in path.read_text().splitlines():
        if line.startswith("ATOM  "):
            atoms.append(dict(comp=line[17:20].strip(), atom=line[12:16].strip(),
                              seq_id=int(line[22:26]), elem=line[76:78].strip(),
                              auth_chain="A", alt=".", occ=1.,
                              xyz=[float(line[i:i+8]) for i in (30, 38, 46)]))
    return atoms


def ligand_atoms(path, coords):
    mol = Chem.MolFromMolFile(str(path), removeHs=True)
    if mol is None:
        raise ValueError(f"Unreadable ligand: {path}")
    if len(coords) != mol.GetNumAtoms():
        raise ValueError(f"Ligand atom count differs from {path}")
    return [dict(comp="LIG", auth_chain="L", auth_seq="1", alt=".",
                 elem=a.GetSymbol().upper(), xyz=p) for a, p in zip(mol.GetAtoms(), coords)]


def poses(out, entry):
    path = out / entry / "docking_predictions.pkl"
    if not path.exists():
        return
    with path.open("rb") as f:
        pred = pickle.load(f)
    protein = protein_atoms(Path(pred["apo_rec_path"]))
    protein.sort(key=lambda a: (a["seq_id"], float("inf") if a["atom"] == "OXT"
                                else ATOM_ORDER[a["comp"]].index(a["atom"])))
    sdf = Path(pred["ligand_input"])
    mask = np.asarray(pred["atom_mask"], dtype=bool).reshape(-1)
    if len(mask) != len(protein):
        raise ValueError(f"{entry}: Harmony protein atom count mismatch")
    center = np.asarray(pred["original_center"]).reshape(3)
    for rank, (xyz, lig, confidence) in enumerate(zip(
            pred["atom_pos"], pred["ligand_pos"], pred["confidence"], strict=True), 1):
        receptor = protein.copy()
        for i, pos in zip(np.flatnonzero(mask), xyz + center, strict=True):
            receptor[i] = dict(protein[i], xyz=pos)
        ligand = ligand_atoms(sdf, lig + center)
        yield rank, float(np.ravel(confidence)[0]), receptor + ligand


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["harmony-esmfold-known", "harmony-lora"])
    parser.add_argument("predictions", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--targets", type=Path, help="Score only the pdbid entries in this inference CSV")
    args = parser.parse_args()
    rows = []
    missing = 0
    targets = None
    if args.targets:
        with args.targets.open() as f:
            targets = {r["pdbid"] for r in csv.DictReader(f)}
    with (PROJECT / "data/inputs/manifest.csv").open() as f:
        for row in csv.DictReader(f):
            entry = row["entry"]
            if targets is not None and entry not in targets:
                continue
            crystal, err = load_crystal(entry, row)
            base = dict(model=args.model, entry=entry, ligand=row["best_comp"],
                        resolution=row["resolution"], ligand_rscc=row["ligand_rscc"],
                        held_out=row["cutoff_2021_09_30"], crystal_chain=row["best_chain"],
                        other_chain_contacts=crystal["n_other_chain_contacts"] if crystal else None)
            ranks = set()
            for rank, confidence, atoms in poses(args.predictions, entry):
                if rank in ranks or not 1 <= rank <= 25:
                    raise ValueError(f"{entry}: unexpected rank {rank}")
                ranks.add(rank)
                score = (score_atoms(atoms, crystal, crystal["pocket_keys"], crystal["lig"])
                         if crystal else dict(status=f"crystal_error: {err}"))
                rows.append(dict(base, sample=f"rank{rank:02d}", rank=rank, confidence=confidence, **score))
            for rank in sorted(set(range(1, 26)) - ranks):
                rows.append(dict(base, sample=f"rank{rank:02d}", rank=rank, status="missing_prediction"))
                missing += 1
    if targets is not None and {r["entry"] for r in rows} != targets:
        raise ValueError("Target list differs from scored entries")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(args.output, Counter(row["status"] for row in rows))
    if missing or not any(r["status"] == "ok" for r in rows):
        raise SystemExit("Incomplete docking evaluation; see the per-pose status column.")
    if args.model == "harmony-esmfold-known":
        total = len({r["entry"] for r in rows})
        hits = [r for r in rows if r["status"] == "ok" and r["rmsd"] < 2]
        for label, selected in [("Confidence top-1", [r for r in hits if r["rank"] == 1]),
                                ("Oracle best-of-25", hits)]:
            n = len({r["entry"] for r in selected})
            print(f"{label}, RMSD < 2 Å: {n}/{total} ({n / total:.1%})")


if __name__ == "__main__":
    main()
