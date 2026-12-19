"""Step 3 - join the evidence tiers to the benchmark's per-complex pose-recovery results.

Input : data/inputs/per_complex_oracle.csv   (one row per complex x model; produced on the structure-prediction side)
        results/tier_table_37.csv            (from step 1)
Output: results/tier_vs_pose_recovery.csv, results/tier_fisher_tests.csv

Success = the best of the 25 poses has ligand RMSD < 2 A (score_status == "ok" rows only).
"Pre-cutoff" = first released on or before 2021-09-30 (split_2021_09_30 == "in_training").
These tier comparisons are DESCRIPTIVE: tier A is dominated by a few older, repeatedly solved proteins
(DAPK1 alone supplies 12 of its 31 complexes) and the ordering of the tiers changed whenever the tier definition changed.
"""
import pandas as pd
from scipy.stats import fisher_exact
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))   # work even when PYTHONSAFEPATH is set
from common import *


def load():
    t = pd.read_csv(OUT / "tier_table_37.csv")[["uniprot", "target", "tier_final"]]
    d = pd.read_csv(INP / "per_complex_oracle.csv").merge(t, on="uniprot", how="left")
    d["tier_final"] = d.tier_final.fillna("untiered")
    d["ok"] = d.score_status.eq("ok")
    d["succ"] = d.ok & (d.ligand_rmsd_A < SUCCESS_RMSD_A)
    d["pre"] = d.split_2021_09_30.eq("in_training")
    return d


def main():
    d = load()
    rows = []
    for tier in ["A", "B", "C", "untiered"]:
        s = d[d.tier_final == tier]
        sc = s.drop_duplicates(COMPLEX_KEY)
        r = {"tier": tier, "n_complexes": len(sc), "pre_cutoff": int(sc.pre.sum())}
        for m in MODELS:
            x = s[s.model == m]
            r[f"{m.split()[0]}_success"], r[f"{m.split()[0]}_scorable"] = int(x.succ.sum()), int(x.ok.sum())
        rows.append(r)
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "tier_vs_pose_recovery.csv", index=False)
    print(tab.to_string(index=False))

    print("\nTier A complexes per protein:")
    A = d[(d.tier_final == "A")].drop_duplicates(COMPLEX_KEY)
    print(A.groupby("target").agg(n=("pdb_id", "size"), pre_cutoff=("pre", "sum")).sort_values("n", ascending=False).to_string())

    # Fisher tests on Boltz-2 (best of 25); every number is successes/scorable
    b = d[(d.model == "Boltz-2") & d.ok & (d.tier_final != "untiered")]
    out = []

    def f(a, c, label):
        k1, n1, k2, n2 = int(a.succ.sum()), len(a), int(c.succ.sum()), len(c)
        p = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1]
        out.append({"comparison": label, "group1": f"{k1}/{n1}", "group2": f"{k2}/{n2}", "fisher_p": round(p, 3)})

    f(b[b.tier_final == "A"], b[b.tier_final != "A"], "Boltz-2 A vs B+C, all")
    f(b[(b.tier_final == "A") & (b.target != "DAPK1")], b[b.tier_final != "A"], "Boltz-2 A without DAPK1 vs B+C, all")
    f(b[(b.tier_final == "A") & b.pre], b[(b.tier_final != "A") & b.pre], "Boltz-2 A vs B+C, pre-cutoff only")
    f(b[(b.tier_final == "A") & ~b.pre], b[(b.tier_final != "A") & ~b.pre], "Boltz-2 A vs B+C, held-out only")
    f(b[b.tier_final == "B"], b[b.tier_final == "C"], "Boltz-2 B vs C, all")
    fisher = pd.DataFrame(out)
    fisher.to_csv(OUT / "tier_fisher_tests.csv", index=False)
    print("\n", fisher.to_string(index=False))

    # Harmony: does the tier A advantage survive removing DAPK1?
    h = d[(d.model == MODELS[3]) & d.ok & (d.tier_final != "untiered")]
    for label, s in [("tier A", h[h.tier_final == "A"]), ("tier A without DAPK1", h[(h.tier_final == "A") & (h.target != "DAPK1")]),
                     ("tier C", h[h.tier_final == "C"])]:
        print(f"Harmony {label}: {int(s.succ.sum())}/{len(s)}")


if __name__ == "__main__":
    main()
