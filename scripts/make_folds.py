"""Create five protein-group folds when the original split is unavailable."""
import csv
from collections import defaultdict
from pathlib import Path
import random

from paths import DATA, SPLITS

output = Path(SPLITS) / "harmony_flavonoid_pilot.csv"
if output.exists():
    print(f"Using existing split in {output}")
    raise SystemExit

with (Path(DATA) / "inputs/manifest.csv").open() as handle:
    entries = list(csv.DictReader(handle))

groups = defaultdict(list)
for row in entries:
    groups[row["uniprot"] or row["seq_hash"]].append(row)

folds = [[] for _ in range(5)]
for group in sorted(groups.values(), key=len, reverse=True):
    fold = min(range(5), key=lambda i: len(folds[i]))
    for row in group:
        row["protein_group"] = row["uniprot"] or row["seq_hash"]
        row["test_fold"] = fold + 1
    folds[fold].extend(group)

for i, test in enumerate(folds):
    validation = folds[(i + 1) % 5]
    pool = [r for r in entries if r not in test and r not in validation]
    train = random.Random(42 + i).sample(pool, 24)
    for role, rows in [("unused", pool), ("train", train), ("validation", validation), ("test", test)]:
        for row in rows:
            row[f"run_{i+1}"] = role

fields = ["entry", "best_comp", "uniprot", "seq_hash", "protein_group", "test_fold"]
with output.open("x", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields + [f"run_{i}" for i in range(1, 6)], extrasaction="ignore")
    writer.writeheader()
    writer.writerows(entries)
print(f"Created new split in {output}")
