"""Map crystal contacts to ESMFold receptors and prepare Harmony inputs."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

from evaluate_rmsd import BACKBONE, ligand_copies, parse_cif, protein_all_atoms
from paths import ROOT, STRUCTURES

PROJECT = Path(ROOT)
INPUTS = PROJECT / "data/docking"
MANIFEST = PROJECT / "data/inputs/manifest.csv"
ATOM_ORDER = run_path(str(PROJECT / "harmony/docking_model/data/constants.py"))["ATOM_ORDER_DICT"]


def prepare(row):
    entry = row["entry"]
    atoms = parse_cif(Path(STRUCTURES) / f"{entry}.cif")
    chain, comp = row["best_chain"], row["best_comp"]
    native = ligand_copies(atoms, comp)[comp, chain, row["best_seq_id"]]
    ligand_tree = cKDTree([a["xyz"] for a in native])
    residues = defaultdict(dict)
    for (sid, name), atom in protein_all_atoms(atoms, chain).items():
        residues[sid][name] = atom

    apo = PROJECT / "data/apo/esmfold" / (row["seq_hash"] + ".pdb")
    residues_ca = [line for line in apo.read_text().splitlines()
                   if line.startswith("ATOM  ") and line[12:16].strip() == "CA"]
    positions = {(line[17:20].strip(), int(line[22:26])): i
                 for i, line in enumerate(residues_ca, 1)}
    pocket = []
    for sid, heavy in sorted(residues.items()):
        if not BACKBONE.issubset(heavy):
            continue
        res = heavy["CA"]["comp"]
        if res == "MSE":
            res = "MET"
            if "SE" in heavy:
                heavy["SD"] = dict(heavy.pop("SE"), elem="S")
        if res not in ATOM_ORDER or (res != "GLY" and "CB" not in heavy):
            continue
        coords = [heavy[name]["xyz"] for name in [*ATOM_ORDER[res], "OXT"] if name in heavy]
        if ligand_tree.query(coords)[0].min() <= 3.5:
            if (res, sid) not in positions:
                raise ValueError(f"{entry}: missing ESMFold residue {res} {sid}")
            pocket.append(str(positions[res, sid]))
    if not pocket:
        raise ValueError(f"{entry}: no receptor heavy atom within 3.5 Å")

    smiles = dict(zip(row["ligand_ccd"].split(";"), row["ligand_smiles"].split(";")))[comp]
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) < 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) < 0:
            raise ValueError(f"{entry}: failed to embed {comp}")
    sdf = INPUTS / f"{entry}.sdf"
    Chem.MolToMolFile(Chem.RemoveHs(mol), str(sdf))
    return dict(pdbid=entry, apo_protein_file=apo, ligand_input=sdf,
                ligand_description="filename", pocket_residues=",".join(pocket))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    INPUTS.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open() as source:
        rows = [prepare(row) for row in csv.DictReader(source)]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Prepared {len(rows)} Harmony inputs in {args.output}")
