"""Step 1 - assign evidence tiers A/B/C to the 37 human proteins.

Input  (frozen database outputs, data/retrieved/):
    opentargets_top50_associations.csv + opentargets_datatype_scores_top50.csv   first 11 proteins
    remaining_opentargets_top50.csv                                              other 26 proteins
    bindingdb_flavonoid_ligands_by_target.csv, remaining_bindingdb_flavonoid_ligands.csv
    chembl_check_hits.csv, bindingdb_retrieval_status.csv, target_ids_37.csv

Rule (our own cutoffs; see common.py):
    disease evidence  = the highest-scoring cancer-related Open Targets association whose overall score
                        AND non-text-mining evidence score are both >= 0.30
    activity evidence = a named natural flavonoid with a measured value <= 100 uM in BindingDB or ChEMBL
    tier A = both, tier B = exactly one, tier C = neither

Output: results/tier_table_37.csv
"""
import pandas as pd
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))   # work even when PYTHONSAFEPATH is set
from common import *


def load_open_targets():
    """One table with columns target, disease, score, cancer_related, nonlit for all 37 proteins."""
    # first 11 proteins: associations and per-data-type scores were saved in two files
    ot = pd.read_csv(RET / "opentargets_top50_associations.csv")
    dt = pd.read_csv(RET / "opentargets_datatype_scores_top50.csv")
    ot = ot.merge(dt, on=["target", "disease", "score"], how="left")
    ot["nonlit"] = ot[NONLIT].max(axis=1)
    first11 = ot[["target", "disease", "score", "cancer_related", "nonlit"]]
    # other 26 proteins: nonlit was stored directly
    rest = pd.read_csv(RET / "remaining_opentargets_top50.csv")
    rest = rest[["target", "disease", "score", "cancer_related", "nonlit"]]
    return pd.concat([first11, rest], ignore_index=True)


def best_cancer_association(ot):
    """Highest-scoring cancer-related association with non-text-mining evidence >= NONLIT_MIN.
    Its overall score may still be below OT_MIN: then the disease criterion is NOT met."""
    c = ot[ot.cancer_related.astype(bool) & (ot.nonlit >= NONLIT_MIN)].sort_values("score", ascending=False)
    best = c.groupby("target").first()
    return best.rename(columns={"disease": "ot_cancer_disease", "score": "ot_cancer_score", "nonlit": "ot_cancer_nonlit"})


def best_bindingdb():
    f = pd.concat([pd.read_csv(RET / "bindingdb_flavonoid_ligands_by_target.csv"),
                   pd.read_csv(RET / "remaining_bindingdb_flavonoid_ligands.csv")], ignore_index=True)
    f["named"] = f["named"].fillna("")      # "" = flavonoid-core compound that is not one of the 15 named natural flavonoids
    f["bound"] = f["bound"].fillna("")      # ">" = only a lower bound on the affinity, not a measurement
    ok = f[(f.named != "") & (f.bound != ">") & f.affinity_nM.notna() & (f.affinity_nM <= AFFINITY_MAX_NM)]
    best = ok.sort_values("affinity_nM").groupby("target").first()
    best["bindingdb_best_flavonoid"] = best.apply(lambda r: f"{r.named} {r.type} {r.affinity_nM/1000:g} uM", axis=1)
    return best[["bindingdb_best_flavonoid"]]


def best_chembl():
    h = pd.read_csv(RET / "chembl_check_hits.csv")
    h = h[h.value_nM <= AFFINITY_MAX_NM]
    best = h.sort_values("value_nM").groupby("target").first()
    best["chembl_best_flavonoid"] = best.apply(lambda r: f"{r.flavonoid} {r.value_nM/1000:.3g} uM ({r.assay})", axis=1)
    return best[["chembl_best_flavonoid"]]


def tier(disease_ok, activity_ok):
    return "A" if (disease_ok and activity_ok) else ("B" if (disease_ok or activity_ok) else "C")


def main():
    ids = pd.read_csv(RET / "target_ids_37.csv").set_index("target")
    t = ids.join(best_cancer_association(load_open_targets())).join(best_bindingdb()).join(best_chembl())
    t = t.join(pd.read_csv(RET / "bindingdb_retrieval_status.csv").set_index("target")[["bindingdb_capped"]])
    t["disease_ok"] = t.ot_cancer_score.ge(OT_MIN) & t.ot_cancer_nonlit.ge(NONLIT_MIN)
    t["bindingdb_ok"] = t.bindingdb_best_flavonoid.notna()
    t["chembl_ok"] = t.chembl_best_flavonoid.notna()
    t["tier_bindingdb_only"] = [tier(d, b) for d, b in zip(t.disease_ok, t.bindingdb_ok)]
    t["tier_final"] = [tier(d, b or c) for d, b, c in zip(t.disease_ok, t.bindingdb_ok, t.chembl_ok)]
    t = t.reset_index()
    t.to_csv(OUT / "tier_table_37.csv", index=False)

    print("proteins:", len(t), "| BindingDB list capped (absence not proof):", int(t.bindingdb_capped.sum()), "of", len(t))
    print("tiers, BindingDB only:", t.tier_bindingdb_only.value_counts().sort_index().to_dict())
    print("tiers, BindingDB + ChEMBL (final):", t.tier_final.value_counts().sort_index().to_dict())
    moved = t[t.tier_final != t.tier_bindingdb_only]
    print("moved by ChEMBL:\n", moved[["target", "tier_bindingdb_only", "tier_final", "chembl_best_flavonoid"]].to_string(index=False))
    # sensitivity: PPARG's only qualifying value is a functional (agonist-activity) assay labelled IC50
    alt = [tier(d, b or (c and tg != "PPARG")) for tg, d, b, c in zip(t.target, t.disease_ok, t.bindingdb_ok, t.chembl_ok)]
    print("tier A without the PPARG functional-assay value:", alt.count("A"))
    near = t[(t.ot_cancer_score.between(0.295, 0.32))][["target", "ot_cancer_score"]]
    print("proteins within 0.02 of the 0.30 cutoff:\n", near.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
