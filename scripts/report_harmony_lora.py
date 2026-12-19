"""Pool held-out predictions and compare with frozen Harmony at matched seeds."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path

import numpy as np

from paths import ROOT


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    splits = read(Path(ROOT) / "data/splits/harmony_flavonoid_pilot.csv")
    groups = {r["entry"]: r["protein_group"] for r in splits}
    seen = set()
    scores = {"base": [], "adapted": []}
    for fold in range(1, 6):
        expected = {r["entry"] for r in splits if r[f"run_{fold}"] == "test"}
        train_ligands = {r["best_comp"] for r in splits if r[f"run_{fold}"] == "train"}
        seen.update(r["entry"] for r in splits if r["entry"] in expected and r["best_comp"] in train_ligands)
        for variant in scores:
            rows = read(args.run / f"fold{fold}" / variant / "rmsd.csv")
            keys = {(r["entry"], int(r["rank"])) for r in rows}
            if len(keys) != len(rows) or keys != {(e, i) for e in expected for i in range(1, 26)}:
                raise ValueError(f"Fold {fold}: incomplete or unexpected {variant} test rows")
            scores[variant].extend(dict(r, fold=fold, variant=variant) for r in rows)
    pooled = scores["base"] + scores["adapted"]
    with (args.run / "out_of_fold.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in pooled for k in r)))
        writer.writeheader()
        writer.writerows(pooled)
    report = []
    for label, rank in (("Confidence top-1", 1), ("Oracle best-of-25", 25)):
        base, adapted = [{r["entry"] for r in rows if int(r["rank"]) <= rank and
                          r["status"] == "ok" and float(r["rmsd"]) < 2} for rows in scores.values()]
        counts = defaultdict(lambda: [0, 0])
        for entry, group in groups.items():
            counts[group][0] += int(entry in adapted) - int(entry in base)
            counts[group][1] += 1
        clusters = np.array(list(counts.values()))
        sample = np.random.default_rng(42).integers(len(clusters), size=(10000, len(clusters)))
        delta, total = clusters[sample].sum(axis=1).T
        lo, hi = np.percentile(100 * delta / total, [2.5, 97.5])
        report.append(f"{label}, RMSD < 2 Å: base {len(base)}/{len(groups)}, adapted {len(adapted)}/{len(groups)}, "
                      f"gained {len(adapted-base)}, lost {len(base-adapted)}, "
                      f"change {100*(len(adapted)-len(base))/len(groups):+.1f} pp "
                      f"(95% protein-group bootstrap interval {lo:+.1f} to {hi:+.1f} pp)")
        for name, subset in (("seen CCD", seen), ("unseen CCD", groups.keys() - seen)):
            report.append(f"  {name} in that fold's training set: base {len(base & subset)}/{len(subset)}, "
                          f"adapted {len(adapted & subset)}/{len(subset)}")
    summary = "\n".join(report) + "\n"
    print(summary, end="")
    (args.run / "summary.txt").write_text(summary)


if __name__ == "__main__":
    main()
