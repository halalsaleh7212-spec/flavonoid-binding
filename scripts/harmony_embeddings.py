"""ESM-2 layer 33 on the observed receptor sequence, one tensor per chain."""
import csv
import sys
from pathlib import Path

import esm
import torch
from Bio.SeqUtils import seq1


@torch.inference_mode()
def main(manifest, output):
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model.eval().cuda()
    tokenize = alphabet.get_batch_converter()
    output.mkdir(parents=True, exist_ok=True)
    with manifest.open() as f:
        for row in csv.DictReader(f):
            name = row["pdbid"]
            lines = Path(row["apo_protein_file"]).read_text().splitlines()
            seq = "".join(seq1(line[17:20]) for line in lines
                          if line.startswith("ATOM  ") and line[12:16].strip() == "CA")
            _, _, tokens = tokenize([(name, seq)])
            reps = model(tokens.cuda(), repr_layers=[33])["representations"][33]
            torch.save({0: reps[0, 1:len(seq)+1].cpu().clone()}, output / f"{name}.pt")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
