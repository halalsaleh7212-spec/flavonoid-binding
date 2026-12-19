"""Step 2 - KEGG pathway annotation (descriptive only; it never changes a tier).

Input : data/retrieved/kegg_gene_pathway_links.tsv   (KEGG REST  link/pathway/hsa:<geneid>..., queried for all 37 genes;
                                                      a gene missing from KEGG's answer has no pathway)
        data/retrieved/kegg_pathway_names_used.csv
        results/tier_table_37.csv                    (from step 1)
Output: results/kegg_pathways_37.csv, results/tier_table_37_with_kegg.csv
"""
import pandas as pd
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))   # work even when PYTHONSAFEPATH is set
from common import *


def main():
    t = pd.read_csv(OUT / "tier_table_37.csv")
    links = pd.read_csv(RET / "kegg_gene_pathway_links.tsv", sep="\t", dtype=str).fillna("")
    links = {int(r.geneid): r.kegg_pathway_ids.split() for r in links.itertuples()}
    names = pd.read_csv(RET / "kegg_pathway_names_used.csv", dtype=str).set_index("kegg_pathway_id").name.to_dict()

    rows = []
    for r in t.itertuples():
        ps = links[int(r.geneid)]
        core = [p for p in ps if p in CANCER_CORE]
        chem = [p for p in ps if p in CHEM_CARCINOGENESIS]
        rows.append(dict(target=r.target, n_kegg=len(ps), n_cancer_core=len(core), n_chemcarc=len(chem),
                         kegg_cancer_core=";".join(names.get(p, p) for p in core),
                         kegg_chemcarc=";".join(names.get(p, p) for p in chem)))
    kg = pd.DataFrame(rows)
    kg["any_cancer_core"] = kg.n_cancer_core > 0
    kg["any_cancer_incl_chem"] = (kg.n_cancer_core + kg.n_chemcarc) > 0
    kg.to_csv(OUT / "kegg_pathways_37.csv", index=False)

    # master table: tier + KEGG + Open Targets cancer score
    #   ot_num    = overall score of the best cancer-related association with non-text-mining evidence >= 0.30
    #               (it can be BELOW 0.30: such a protein does not meet the disease criterion)
    #   ot_ge30   = that score is >= 0.30, i.e. the disease criterion of the tier rule is met
    m = t[["target", "uniprot", "tier_final", "ot_cancer_score"]].merge(kg, on="target")
    m = m.rename(columns={"ot_cancer_score": "ot_num"})
    m["ot_ge30"] = m.ot_num.ge(OT_MIN)
    m = m[["target", "uniprot", "tier_final", "n_kegg", "n_cancer_core", "n_chemcarc", "kegg_cancer_core",
           "kegg_chemcarc", "any_cancer_core", "any_cancer_incl_chem", "ot_num", "ot_ge30"]]
    m.to_csv(OUT / "tier_table_37_with_kegg.csv", index=False)

    print("in a KEGG cancer pathway:", int(m.any_cancer_core.sum()), "of", len(m), "| in no KEGG pathway:", int((m.n_kegg == 0).sum()))
    print("no KEGG pathway:", m[m.n_kegg == 0].target.tolist())
    print("chemical-carcinogenesis maps only (not counted):", m[(~m.any_cancer_core) & (m.n_chemcarc > 0)].target.tolist())
    print("\nKEGG cancer flag by tier:\n", pd.crosstab(m.tier_final, m.any_cancer_core, margins=True).to_string())
    print("\nKEGG cancer flag vs Open Targets cancer association >= 0.30 (strict):\n",
          pd.crosstab(m.ot_ge30, m.any_cancer_core, margins=True).to_string())
    below = m[m.ot_num.notna() & ~m.ot_ge30][["target", "ot_num"]]
    print("\nproteins with non-text-mining cancer evidence >= 0.30 but overall score below 0.30 (criterion NOT met):\n",
          below.to_string(index=False))


if __name__ == "__main__":
    main()
