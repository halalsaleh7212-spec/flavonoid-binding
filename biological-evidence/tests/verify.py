"""Check that a fresh run of scripts 01-04 reproduces the tables used in the report.

    python scripts/01_assign_tiers.py && python scripts/02_kegg_flags.py && \
    python scripts/03_tiers_vs_pose_recovery.py && python scripts/04_exploratory_kegg_reanalysis.py
    python tests/verify.py

tests/expected/ holds the tables written during the original analysis (December 2026).
Exit status 0 = everything matched.
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT, EXP = ROOT / "results", ROOT / "tests" / "expected"
failures = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        failures.append(msg)


# 1. tiers
new = pd.read_csv(OUT / "tier_table_37.csv").set_index("target")
old = pd.read_csv(EXP / "tier_table_37_with_chembl.csv").set_index("target")
check(set(new.index) == set(old.index) and len(new) == 37, "same 37 proteins")
check((new.tier_final == old.tier_final.reindex(new.index)).all(), "tier_final identical for all 37 proteins")
check((new.tier_bindingdb_only == old.tier_bindingdb_only.reindex(new.index)).all(), "tier_bindingdb_only identical for all 37 proteins")
check(new.tier_final.value_counts().sort_index().to_dict() == {"A": 12, "B": 13, "C": 12}, "tier counts A=12, B=13, C=12")
check(int(new.bindingdb_capped.sum()) == 18, "BindingDB capped for 18 of 37")

# 2. KEGG
k_new = pd.read_csv(OUT / "kegg_pathways_37.csv").set_index("target")
k_old = pd.read_csv(EXP / "kegg_pathways_37.csv").set_index("target")
cols = ["n_kegg", "n_cancer_core", "n_chemcarc", "any_cancer_core", "any_cancer_incl_chem"]
check((k_new[cols] == k_old[cols].reindex(k_new.index)).all().all(), "KEGG pathway counts and cancer flags identical")
check(int(k_new.any_cancer_core.sum()) == 10 and int((k_new.n_kegg == 0).sum()) == 6, "KEGG: 10 of 37 in a cancer pathway, 6 in none")

# 3. Open Targets score column (the old table rounded to 2 decimals)
m_new = pd.read_csv(OUT / "tier_table_37_with_kegg.csv").set_index("target")
m_old = pd.read_csv(EXP / "tier_table_37_with_kegg.csv").set_index("target")
d = (m_new.ot_num - m_old.ot_num.reindex(m_new.index)).abs()
check(d.dropna().max() < 0.0051 and m_new.ot_num.isna().equals(m_old.ot_num.reindex(m_new.index).isna()), "Open Targets cancer scores match to 2 decimals")
print("note: ot_ge30 is deliberately NOT compared. The original table set it True for every non-blank score, including "
      "MAPK14 (0.21) and HIBCH (0.19); the corrected column is strict: %d proteins meet >= 0.30." % int(m_new.ot_ge30.sum()))

# 4. exploratory protein-level table
p_new = pd.read_csv(OUT / "protein_level_reanalysis.csv").set_index("target")
p_old = pd.read_csv(EXP / "protein_level_reanalysis.csv").set_index("target")
num = ["n_kegg", "n_cancer_core", "n", "pre_frac", "succ3", "succH"]
check(set(p_new.index) == set(p_old.index) and np.allclose(p_new[num], p_old[num].reindex(p_new.index), atol=1e-9),
      "protein-level success table identical (36 proteins)")

# 5. cross-check with Table 3 of the team report (CBIO7102_final_report.pdf, written independently)
t = pd.read_csv(OUT / "tier_vs_pose_recovery.csv").set_index("tier")
report_table3 = {   # tier: {model: (successes, scorable)}
    "A": {"Boltz-2": (26, 31), "Protenix": (21, 31), "Chai-1": (26, 31), "Harmony": (20, 31)},
    "B": {"Boltz-2": (19, 30), "Protenix": (15, 29), "Chai-1": (17, 29), "Harmony": (9, 30)},
    "C": {"Boltz-2": (8, 16), "Protenix": (6, 16), "Chai-1": (6, 16), "Harmony": (8, 16)},
    "untiered": {"Boltz-2": (62, 108), "Protenix": (61, 106), "Chai-1": (52, 108), "Harmony": (32, 110)},
}
ok = all((int(t.loc[tier, f"{m}_success"]), int(t.loc[tier, f"{m}_scorable"])) == v
         for tier, mm in report_table3.items() for m, v in mm.items())
check(ok, "tier-vs-pose-recovery table matches Table 3 of the team report")
check(list(t.n_complexes) == [31, 35, 16, 111], "complexes per tier 31 / 35 / 16 / 111 (untiered)")

print("\nALL CHECKS PASSED" if not failures else f"\n{len(failures)} CHECK(S) FAILED")
sys.exit(1 if failures else 0)
