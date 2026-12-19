"""Step 4 - EXPLORATORY: do proteins in a KEGG cancer pathway have higher pose-recovery success?

Not a result of the project. It is reported as a hypothesis only because
  * the KEGG-cancer group is 10 proteins, and DAPK1 alone supplies 12 of its 26 complexes;
  * 24 of those 26 complexes are pre-cutoff, so annotation depth is confounded with how often the protein
    was crystallised before the models' training cutoff;
  * four models and several analyses were run with no multiple-testing correction.

Two different summaries are printed on purpose; do not mix them:
  (a) POOLED complex-level success rate (each complex counts once; heavily studied proteins weigh more)
  (b) PROTEIN-LEVEL mean (each protein counts once: the mean of its own complexes' success)

Input : data/inputs/per_complex_oracle.csv, results/tier_table_37_with_kegg.csv
Output: results/protein_level_reanalysis.csv, results/exploratory_log.txt
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))   # work even when PYTHONSAFEPATH is set
from common import *

LOG = open(OUT / "exploratory_log.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.write(s + "\n")


def main():
    prot = pd.read_csv(OUT / "tier_table_37_with_kegg.csv")
    pc = pd.read_csv(INP / "per_complex_oracle.csv")
    d = pc.merge(prot, on="uniprot", how="inner")
    d = d[d.score_status == "ok"].copy()
    d["succ"] = (d.ligand_rmsd_A < SUCCESS_RMSD_A).astype(int)
    d["pre"] = d.split_2021_09_30.eq("in_training")
    d["target"] = d["target"]
    say("complexes (unique PDB ids) among the 37 proteins:", d.pdb_id.nunique(), "| scored model rows:", len(d))

    def rate(df):
        return f"{df.succ.sum()}/{len(df)}"

    def fisher(df):
        y, n = df[df.any_cancer_core], df[~df.any_cancer_core]
        p = stats.fisher_exact([[y.succ.sum(), len(y) - y.succ.sum()], [n.succ.sum(), len(n) - n.succ.sum()]])[1]
        return y, n, p

    say("\n== (a) pooled complex-level success, KEGG cancer pathway vs none ==")
    for m in MODELS:
        y, n, p = fisher(d[d.model == m])
        say(f"{m:34s} KEGG-cancer {rate(y):>6s} | none {rate(n):>6s} | Fisher p={p:.3f}")
    say("\n== same, pre-cutoff only / held-out only ==")
    for lab, sub in [("pre-cutoff", d[d.pre]), ("held-out", d[~d.pre])]:
        for m in MODELS:
            y, n, p = fisher(sub[sub.model == m])
            say(f"{lab:10s} {m:34s} KEGG-cancer {rate(y):>6s} | none {rate(n):>6s} | p={p:.3f}")
    s = d[(d.model == "Boltz-2")]
    for flag in (True, False):
        g = s[s.any_cancer_core == flag]
        say(f"\nKEGG-cancer={flag}: complexes {len(g)}, pre-cutoff {int(g.pre.sum())}, proteins {g.target.nunique()}, "
            f"largest contributors {g.target.value_counts().head(3).to_dict()}")

    say("\n== (a) with DAPK1 removed ==")
    dn = d[d.target != "DAPK1"]
    for m in MODELS:
        y, n, p = fisher(dn[dn.model == m])
        say(f"{m:34s} KEGG-cancer {rate(y):>6s} | none {rate(n):>6s} | p={p:.3f}")

    say("\n== (b) protein-level mean success (each protein once) ==")
    pl = (d.groupby(["model", "target"]).agg(succ=("succ", "mean"), n=("succ", "size"), pre_frac=("pre", "mean"))
            .reset_index().merge(prot, on="target"))
    for m in MODELS:
        s = pl[pl.model == m]
        y, n = s[s.any_cancer_core], s[~s.any_cancer_core]
        u = stats.mannwhitneyu(y.succ, n.succ, alternative="two-sided")[1]
        say(f"{m:34s} KEGG-cancer proteins n={len(y)} mean {y.succ.mean():.2f} | none n={len(n)} mean {n.succ.mean():.2f} | Mann-Whitney p={u:.3f}")

    say("\n== (a) cluster bootstrap: resample PROTEINS, difference of POOLED complex-level rates, 4000 reps, seed 0 ==")
    rng = np.random.default_rng(0)
    prots = d.target.unique()
    for m in MODELS:
        s = d[d.model == m]
        g = {t: s[s.target == t] for t in prots if (s.target == t).any()}
        keys, diffs = list(g), []
        for _ in range(4000):
            pick = rng.choice(keys, len(keys))
            b = pd.concat([g[k] for k in pick])
            y, n = b[b.any_cancer_core], b[~b.any_cancer_core]
            if len(y) and len(n):
                diffs.append(y.succ.mean() - n.succ.mean())
        obs = s[s.any_cancer_core].succ.mean() - s[~s.any_cancer_core].succ.mean()
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        say(f"{m:34s} pooled difference {obs:+.2f}  95% CI [{lo:+.2f}, {hi:+.2f}]")

    say("\n== Spearman correlations at protein level (n = proteins with at least one scored complex) ==")
    h = MODELS[3]
    pl3 = (pl[pl.model != h].groupby("target").agg(succ3=("succ", "mean"), n=("n", "mean"), pre_frac=("pre_frac", "mean"))
             .reset_index().merge(prot, on="target"))
    pl3 = pl3.merge(pl[pl.model == h][["target", "succ"]].rename(columns={"succ": "succH"}), on="target")
    pl3["ot_num_f"] = pl3.ot_num.fillna(0.0)
    for f in ["n_kegg", "n_cancer_core", "ot_num_f", "n", "pre_frac"]:
        r1, r2 = stats.spearmanr(pl3[f], pl3.succ3), stats.spearmanr(pl3[f], pl3.succH)
        say(f"{f:14s} vs mean(Boltz-2, Chai-1, Protenix) rho={r1[0]:+.2f} p={r1.pvalue:.3f} | vs Harmony rho={r2[0]:+.2f} p={r2.pvalue:.3f}   (n={len(pl3)})")
    say("\n== annotation-bias check ==")
    for f in ["n_kegg", "n_cancer_core"]:
        for g_ in ["n", "pre_frac"]:
            r = stats.spearmanr(pl3[f], pl3[g_])
            say(f"{f} vs {g_}: rho={r[0]:+.2f} p={r.pvalue:.3f}")
    pl3[["target", "tier_final", "n_kegg", "n_cancer_core", "ot_num", "n", "pre_frac", "succ3", "succH"]] \
        .sort_values("n", ascending=False).to_csv(OUT / "protein_level_reanalysis.csv", index=False)
    say("\nproteins among the 37 with no scored complex:", sorted(set(prot.target) - set(d.target)))
    LOG.close()


if __name__ == "__main__":
    main()
