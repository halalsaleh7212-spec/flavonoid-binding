"""Readable summary of the evaluation CSV: aggregates, per-target, stratified."""
import argparse, collections, csv, sys

import numpy as np

METRICS = [("rmsd", "ligand RMSD", "lo"), ("lddt_pli", "lDDT-PLI", "hi"),
           ("fnat", "fnat", "hi"), ("centroid_dist", "centroid", "lo"),
           ("pocket_allatom_rmsd", "pocket all-atom", "lo"),
           ("pocket_rmsd", "pocket backbone", "lo"),
           ("global_ca_rmsd", "global CA", "lo")]


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load(path):
    rows = []
    for r in csv.DictReader(open(path)):
        for k in [m[0] for m in METRICS] + ["n_clashes", "resolution", "ligand_rscc"]:
            if k in r:
                r[k] = num(r[k])
        rows.append(r)
    return rows


def agg(vals):
    v = [x for x in vals if x is not None]
    return np.median(v) if v else None


def fmt(x, w=6, p=2):
    return f"{x:{w}.{p}f}" if x is not None and not np.isnan(x) else " " * (w - 1) + "-"


def per_entry_best(rows, key="rmsd"):
    """Group samples by (model, entry) -> top1 / best / median."""
    g = collections.defaultdict(list)
    for r in rows:
        g[(r["model"], r["entry"])].append(r)
    out = {}
    for k, samples in g.items():
        ok = [s for s in samples if s["status"] == "ok" and s[key] is not None]
        if not ok:
            out[k] = dict(top1=None, best=None, median=None, n=len(samples), n_ok=0)
            continue
        ordered = sorted(ok, key=lambda s: s["sample"])
        vals = [s[key] for s in ok]
        out[k] = dict(top1=ordered[0][key],
                      best=(min(vals) if key not in ("lddt_pli", "fnat") else max(vals)),
                      median=float(np.median(vals)), n=len(samples), n_ok=len(ok))
    return out


def section(title):
    print(f"\n{'=' * 78}\n{title}\n{'=' * 78}")


def report(rows, models, per_target, md_lines):
    section("OVERVIEW")
    entries = sorted({r["entry"] for r in rows})
    print(f"predictions : {len(rows)}")
    print(f"targets     : {len(entries)}")
    print(f"models      : {', '.join(models)}")
    held = collections.Counter(r["held_out"] for r in rows)
    print(f"split       : " + ", ".join(f"{k} {v}" for k, v in sorted(held.items())))

    section("PER-SAMPLE AGGREGATES  (all samples pooled)")
    hdr = f"{'model':10s} {'n':>5s} {'ok':>5s}  " + "  ".join(f"{m[1]:>15s}" for m in METRICS)
    print(hdr)
    print("-" * len(hdr))
    for m in models:
        mr = [r for r in rows if r["model"] == m]
        ok = [r for r in mr if r["status"] == "ok"]
        line = f"{m:10s} {len(mr):5d} {len(ok):5d}  " + "  ".join(
            f"{fmt(agg([r[k] for r in ok]), 15):>15s}" for k, _, _ in METRICS)
        print(line)
    print("\n(medians; lDDT-PLI and fnat higher is better, the rest lower)")

    section("SUCCESS RATES  (ligand RMSD thresholds)")
    best = per_entry_best(rows, "rmsd")
    hdr = (f"{'model':10s} {'targets':>8s} | {'top1<2A':>8s} {'top1<5A':>8s} | "
           f"{'best<2A':>8s} {'best<5A':>8s} | {'med RMSD':>9s} {'best RMSD':>10s}")
    print(hdr)
    print("-" * len(hdr))
    for m in models:
        sel = {k: v for k, v in best.items() if k[0] == m and v["n_ok"]}
        if not sel:
            continue
        t1 = np.array([v["top1"] for v in sel.values()])
        bs = np.array([v["best"] for v in sel.values()])
        md = np.array([v["median"] for v in sel.values()])
        print(f"{m:10s} {len(sel):8d} | {(t1 < 2).mean():7.0%} {(t1 < 5).mean():8.0%} | "
              f"{(bs < 2).mean():7.0%} {(bs < 5).mean():8.0%} | "
              f"{np.median(md):9.2f} {np.median(bs):10.2f}")
    print("\ntop1 = first sample (single-shot use)   best = oracle over N samples")

    section("HELD OUT vs IN TRAINING  (2021-09-30 cutoff)")
    hdr = (f"{'model':10s} {'split':13s} {'targets':>8s} {'med RMSD':>9s} "
           f"{'<2A':>6s} {'<5A':>6s} {'lDDT-PLI':>9s} {'fnat':>6s}")
    print(hdr)
    print("-" * len(hdr))
    for m in models:
        for split in ("in_training", "held_out"):
            sub = [r for r in rows if r["model"] == m and r["held_out"] == split
                   and r["status"] == "ok"]
            if not sub:
                continue
            b = per_entry_best(sub, "rmsd")
            vals = np.array([v["median"] for v in b.values() if v["median"] is not None])
            if not len(vals):
                continue
            print(f"{m:10s} {split:13s} {len(vals):8d} {np.median(vals):9.2f} "
                  f"{(vals < 2).mean():5.0%} {(vals < 5).mean():5.0%} "
                  f"{fmt(agg([r['lddt_pli'] for r in sub]), 9):>9s} "
                  f"{fmt(agg([r['fnat'] for r in sub]), 6):>6s}")

    section("FAILURE MODES")
    any_fail = False
    for m in models:
        bad = collections.Counter(r["status"] for r in rows
                                  if r["model"] == m and r["status"] != "ok")
        if not bad:
            continue
        any_fail = True
        print(f"{m}:")
        for k, v in bad.most_common():
            print(f"    {v:5d}  {k}")
    if not any_fail:
        print("none")

    if per_target:
        section("PER TARGET  (median over samples; best in brackets)")
        hdr = (f"{'entry':6s} {'ligand':8s} {'res':>5s} {'rscc':>5s} {'split':12s} "
               + "  ".join(f"{m[:9]:>16s}" for m in models))
        print(hdr)
        print("-" * len(hdr))
        meta = {r["entry"]: r for r in rows}
        for e in entries:
            mrow = meta[e]
            cells = []
            for m in models:
                v = best.get((m, e))
                if not v or not v["n_ok"]:
                    cells.append(f"{'-':>16s}")
                else:
                    cells.append(f"{v['median']:7.2f} [{v['best']:5.2f}]")
            print(f"{e:6s} {str(mrow['ligand'])[:8]:8s} {fmt(mrow['resolution'], 5, 2):>5s} "
                  f"{fmt(mrow['ligand_rscc'], 5, 2):>5s} {str(mrow['held_out'])[:12]:12s} "
                  + "  ".join(cells))

    section("HARDEST AND EASIEST TARGETS  (mean median-RMSD across models)")
    byentry = collections.defaultdict(list)
    for (m, e), v in best.items():
        if v["median"] is not None:
            byentry[e].append(v["median"])
    ranked = sorted(((np.mean(v), e) for e, v in byentry.items() if len(v)), reverse=True)
    meta = {r["entry"]: r for r in rows}
    print("hardest:")
    for s, e in ranked[:8]:
        print(f"    {e}  {s:6.2f}  {meta[e]['ligand']:10s} {meta[e]['held_out']}")
    print("easiest:")
    for s, e in ranked[-8:][::-1]:
        print(f"    {e}  {s:6.2f}  {meta[e]['ligand']:10s} {meta[e]['held_out']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?", default="results/rmsd.csv")
    ap.add_argument("--per-target", action="store_true")
    ap.add_argument("--models", default=None)
    args = ap.parse_args()

    rows = load(args.csv)
    if not rows:
        sys.exit(f"no rows in {args.csv}")
    models = (args.models.split(",") if args.models
              else sorted({r["model"] for r in rows}))
    report(rows, models, args.per_target, [])
    print()


if __name__ == "__main__":
    main()
