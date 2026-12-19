# Offline validation for repository publication

On 19 December 2026, OpenAI Codex reran the supplied biological analysis in a
separate clean working copy. No live database queries, structural predictions or
new biological experiments were performed. The original scripts, inputs, frozen
results and expected-test tables were preserved in this repository integration.

## Tested environment

- Python 3.12.14
- pandas 2.2.3
- NumPy 2.3.5
- SciPy 1.18.1
- RDKit 2026.09.3

`requirements-audit.txt` pins these package versions. They describe this validation
environment, not proof of the environment used for the original research. The
original version claims remain separately documented in `KEY_RESOURCES.md`.

## Commands and outcomes

All commands were run from the analysis directory and exited successfully:

```bash
python scripts/01_assign_tiers.py
python scripts/02_kegg_flags.py
python scripts/03_tiers_vs_pose_recovery.py
python scripts/04_exploratory_kegg_reanalysis.py
python scripts/flavonoid_filter.py
python tests/verify.py
```

`tests/verify.py` printed `ALL CHECKS PASSED`. It checks the 37-protein membership,
individual final and BindingDB-only tiers, counts of 12/13/12, the 18 capped
BindingDB targets, KEGG counts and flags, rounded Open Targets scores, protein-level
success summaries and the model-specific tier success counts in the shared report.
The BindingDB structural filter reproduced all 228 saved flavonoid-core rows from
12,875 raw rows. The exploratory log was byte-identical to the supplied log.

The full tier-versus-pose comparison reproduced the supplied successes/scorable
counts:

| Tier | Complexes | Boltz-2 | Protenix | Chai-1 | Harmony |
|---|---:|---:|---:|---:|---:|
| A | 31 | 26/31 | 21/31 | 26/31 | 20/31 |
| B | 35 | 19/30 | 15/29 | 17/29 | 9/30 |
| C | 16 | 8/16 | 6/16 | 6/16 | 8/16 |
| Untiered | 111 | 62/108 | 61/106 | 52/108 | 32/110 |

## Exact scope and remaining limits

Two output files differed in presentation without changing a tier or aggregate:
`protein_level_reanalysis.csv` reordered tied rows, and `tier_table_37.csv` selected
quercetin rather than luteolin as the representative SIRT6 compound. Both compounds
have recorded IC50 1.9 micromolar. The selection code lacks an explicit tie-break,
and the supplied tests do not compare that representative label. The reference
outputs are retained unchanged, and these differences are documented rather than
silently replaced.

The tests deliberately do not compare the historical `ot_ge30` column, whose
MAPK14 and HIBCH values were corrected in the supplied analysis. They compare
Open Targets scores to two decimal places because the archived expected table
rounded them. Passing checks establish consistency with the saved inputs and
specified reference results; they do not validate database completeness, causal
interpretation, clinical relevance or all original retrieval procedures.

The archive lacks the original BindingDB raw rows for the remaining 26 targets,
complete ChEMBL query responses and search history, and the original per-datatype
Open Targets scores for the remaining 26 targets. The original Open Targets release
was not recorded. See the README for source-specific coverage limits.

The parent structural benchmark still requires separate historical metadata for
its original folds and legacy evidence-table layout. This directory reproduces the
biological analysis from the frozen benchmark outcomes; it does not rerun or fully
restore those GPU experiments.
