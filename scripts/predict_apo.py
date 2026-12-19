"""Fold each unique benchmark sequence with ESMFold and cache one ligand-free PDB."""
import argparse
import hashlib
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import torch
from Bio import SeqIO
from Bio.SeqUtils import seq1
from transformers import EsmForProteinFolding

from paths import ROOT

PROJECT = Path(ROOT)
MODEL = "facebook/esmfold_v1"
REVISION = "75a3841ee059df2bf4d56688166c8fb459ddd97a"


def validate_pdb(pdb, sequence):
    atoms = [line for line in pdb.splitlines() if line.startswith("ATOM  ")]
    ca = [line for line in atoms if line[12:16].strip() == "CA"]
    if (any(line[21] != "A" for line in atoms)
            or [int(line[22:26]) for line in ca] != list(range(1, len(sequence) + 1))
            or "".join(seq1(line[17:20]) for line in ca) != sequence):
        raise ValueError("Folded chain or residue numbering differs from input sequence")
    if not np.isfinite([[float(line[i:i+8]) for i in (30, 38, 46)] for line in atoms]).all():
        raise ValueError("Non-finite coordinates in folded receptor")


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=PROJECT / "data/sequences/benchmark.fasta")
    parser.add_argument("--out", type=Path, default=PROJECT / "data/apo/esmfold")
    parser.add_argument("--chunk-size", type=int, default=64)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    model = None
    for record in SeqIO.parse(args.fasta, "fasta"):
        seq = str(record.seq)
        if hashlib.sha1(seq.encode()).hexdigest()[:12] != record.id:
            raise ValueError(f"{record.id}: FASTA identifier differs from sequence hash")
        path = args.out / f"{record.id}.pdb"
        if path.exists():
            validate_pdb(path.read_text(), seq)
            continue
        if model is None:
            model = EsmForProteinFolding.from_pretrained(MODEL, revision=REVISION, local_files_only=True)
            model.esm.half()
            model.trunk.set_chunk_size(args.chunk_size)
            model.eval().cuda()
        print(f"Folding {record.id} ({len(seq)} residues)", flush=True)
        prediction = model.infer(seq)
        keys = ("aatype", "positions", "residx_atom37_to_atom14", "atom37_atom_exists",
                "residue_index", "plddt")
        pdb = model.output_to_pdb({k: prediction[k] for k in keys})[0]
        del prediction
        validate_pdb(pdb, seq)
        with NamedTemporaryFile(mode="w", dir=args.out, delete=False) as f:
            f.write(pdb)
        Path(f.name).replace(path)


if __name__ == "__main__":
    main()
