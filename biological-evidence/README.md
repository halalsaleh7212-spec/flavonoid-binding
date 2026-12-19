# Disease-evidence layer for the flavonoid–protein binding project

Code and data behind the *biological prioritisation* part of the CBIO 7102 final project
"Predicting flavonoid binding poses and prioritising cancer-associated proteins"
(Hala Alsaleh and Maksim Zhdanov, team "The Root Code").

* **This folder (Hala Alsaleh):** which of the benchmark's human proteins have cancer-related disease evidence and a measured
  natural-flavonoid activity (tiers A/B/C), KEGG/Reactome annotation, and how the tiers line up with pose-recovery success.
* **Structure-prediction benchmark (Maksim Zhdanov):** 193 PDB complexes, Boltz-2 / Chai-1 / Protenix / Harmony.
  Its code lives in the parent [team repository](../README.md). The per-complex results file
  from that benchmark is copied here as `data/inputs/per_complex_oracle.csv` so that this folder runs on its own.

## Reproduce the reported numbers

Run the commands below from `biological-evidence/`. The publication audit used Python
3.12.14, pandas 2.2.3, NumPy 2.3.5, SciPy 1.18.1 and RDKit 2026.09.3. The pinned
`requirements-audit.txt` captures those verified package versions. The original
`requirements.txt` retains broad minimum versions; the original environment recorded
in `docs/KEY_RESOURCES.md` has not been independently authenticated.

Create and activate an isolated Python environment before installing dependencies.

```bash
python -m pip install -r requirements-audit.txt
python scripts/01_assign_tiers.py                  # tiers A/B/C for the 37 human proteins
python scripts/02_kegg_flags.py                    # KEGG cancer-pathway flags (descriptive only)
python scripts/03_tiers_vs_pose_recovery.py        # tiers vs best-of-25 success, Fisher tests
python scripts/04_exploratory_kegg_reanalysis.py   # exploratory; about 40 s (bootstrap)
python scripts/flavonoid_filter.py                 # re-derives the BindingDB flavonoid table for the first 11 proteins from raw rows (needs RDKit)
python tests/verify.py                             # compares with the tables used in the report; must print ALL CHECKS PASSED
```

The bootstrap is seeded. Outputs are written to `results/` and overwrite the bundled
reference outputs when rerun. Numerical aggregates and tiers reproduce in the tested
environment; tied representative-ligand labels and rows with tied sorting keys can
vary across pandas versions. In particular, SIRT6 has tied luteolin/quercetin IC50
values of 1.9 micromolar. See [validation notes](docs/VALIDATION.md).

## What the scripts do and what they found

| Step | Output | Result |
|---|---|---|
| 01 | `results/tier_table_37.csv` | **A = 12, B = 13, C = 12** (BindingDB alone: 7 / 17 / 13). ChEMBL moves PPARG, PARP1, TNKS2, CDK2, EPHX2 from B to A and MAOB from C to B. Without PPARG's functional-assay value tier A has 11. |
| 02 | `results/kegg_pathways_37.csv`, `tier_table_37_with_kegg.csv` | 10 of 37 proteins are in a KEGG cancer pathway, 6 are in no KEGG pathway. KEGG changes no tier. |
| 03 | `results/tier_vs_pose_recovery.csv`, `tier_fisher_tests.csv` | Tier A has the highest success for every model, but 28 of its 31 complexes predate the cutoff and DAPK1 supplies 12 of them. Descriptive only. |
| 04 | `results/protein_level_reanalysis.csv`, `exploratory_log.txt` | **Exploratory, not a finding.** KEGG-cancer proteins score higher for three of four models; confounded by pre-cutoff exposure and DAPK1. |

**Tier rule** (our own cutoffs, not validated; defined once in `scripts/common.py`):
A = a cancer-related Open Targets association with overall score ≥ 0.30 **and** non-text-mining evidence ≥ 0.30,
**and** a named natural flavonoid with a measured value ≤ 100 µM in BindingDB or ChEMBL. B = exactly one of the two. C = neither.
Reactome and KEGG are never part of the tier.
Scope: 37 of the 96 UniProt-mapped benchmark proteins are confirmed human (82 of
193 complexes). The remaining 59 are nonhuman or unclassified and are not tiered.
The species table spans plants, fungi, bacteria, viruses, protozoa, insects and
several nonhuman mammals; two accessions are marked `deleted` without an organism.
The 111 untiered complexes comprise 105 mapped complexes outside the confirmed
human set and six complexes without a UniProt accession.

## Data in `data/retrieved/` and how it was obtained

All retrieval happened in December 2026. The tables are **frozen**: the reported results use them, because online databases change.

| File | Source and date | How obtained | Re-fetch script |
|---|---|---|---|
| `opentargets_*top50*.csv` | Open Targets Platform GraphQL API, 6–7 Dec 2026 (release not recorded at the time; a live re-fetch on 19 Dec 2026, release 26.09, reproduced the saved scores of DAPK1 and ESR2 exactly) | top-50 associated diseases per gene with per-data-type scores | `00_fetch_open_targets.py` (tested; scores can differ in a newer release) |
| `bindingdb_flavonoid_ligands_by_target.csv`, `remaining_bindingdb_flavonoid_ligands.csv`, `bindingdb_raw_rows_first11.csv.gz`, `bindingdb_retrieval_status.csv` | BindingDB, 6–7 Dec 2026 | all ligands per UniProt accession with measured affinity ≤ 100 µM, then the flavonoid-core filter in `flavonoid_filter.py`. When a list hit BindingDB's 1000-row cap it was re-queried per affinity type (IC50, Ki, Kd, EC50); 18 of 37 proteins were still capped | **none**: BindingDB was queried through an API wrapper in the analysis environment and was not reachable from the cloud workspace used to build this folder. Raw rows were kept only for the first 11 proteins |
| `chembl_check_hits.csv`, `chembl_check_no_hit.csv` | ChEMBL (v34), 7 Dec 2026 | queried through a ChEMBL connector (the REST API returned 403 from the workspace), then **transcribed**. 24 proteins were selected because their tiers could change; saved results cover 23 queried targets (six with hits, 17 without). PDXP had no ChEMBL target and was not queried. Only 5–6 of the 15 flavonoids were checked | none. Hit rows carry ChEMBL assay and document identifiers. The complete original query history and compound-by-target search matrix were not saved |
| `kegg_gene_pathway_links.tsv`, `kegg_pathway_names_used.csv` | KEGG REST `link/pathway`, 7 Dec 2026 | fetched in a web browser (the workspace could not reach rest.kegg.jp) | `00_fetch_kegg_links.py` (**not run in the workspace**; run it locally to confirm) |
| `reactome_pathways.csv` | Reactome release 98, 6 Dec 2026 | first 11 proteins only; descriptive, not used in any tier | none |
| `protein_species_check.csv`, `target_ids_37.csv` | UniProt, 7 Dec 2026 | organism per accession; NCBI gene id per human protein | none |

`data/inputs/per_complex_oracle.csv`: one row per complex × model from Maksim Zhdanov's benchmark.
Success = `score_status == "ok"` and `ligand_rmsd_A < 2` (best of 25 poses); pre-cutoff
= `split_2021_09_30 == "in_training"`. The stored label indicates first PDB release on
or before 30 September 2021, not independently established membership in every
model's training data. The script's historic `held-out` output label refers to the
later release-date group and should be interpreted with the same limitation.

## Limits to keep in mind

* **"None found" is not "does not exist."** BindingDB lists were capped for 18 of 37 proteins and ChEMBL was checked for only part of the set (above).
* **PPARG's tier-A value is a functional assay.** Quercetin 26 µM comes from an agonist-activity assay labelled IC50, not a binding measurement (`chembl_check_hits.csv`).
* **Threshold sensitivity.** EPHX2 (0.302), CDK2 (0.309) and DYRK1A (0.301455 in the frozen input, approximately 0.301, tier B) sit just above 0.30. No sensitivity analysis of the cutoffs was run.
* **TTR's cancer link** is classic familial adenomatous polyposis (0.49), an odd choice for a transthyretin amyloid protein; it qualifies by the rule.
* **STRING / network analysis was planned and not done.** It is not part of this analysis.
* **Tiers vs accuracy is descriptive.** Complexes of one protein are not independent, tier A is dominated by DAPK1 and IPMK (18 of 31), and the tier order changed each time the tier definition changed.
* **The KEGG reanalysis (step 04) is a hypothesis generator.** It is unadjusted for multiple tests. Two different summaries are printed and must not be mixed: pooled complex-level rates (e.g. Boltz-2 23/26 vs 30/51) and per-protein means (e.g. Boltz-2 0.84 vs 0.54).

## Corrections relative to tables sent earlier

* In the earlier `tier_table_37_with_kegg.csv` the column `ot_ge30` was True for every non-blank `ot_num`, and the README said "blank = below 0.30".
  That was wrong for two proteins, **MAPK14 (0.21) and HIBCH (0.19)**, whose non-text-mining evidence is ≥ 0.30 but whose overall score is not.
  Tiers were never affected (they are computed from the true scores). The corrected cross-tab of KEGG cancer flag against the Open Targets criterion is
  6 both, 4 KEGG only, 12 Open Targets only, 15 neither (earlier: 7 / 3 / 13 / 14).
* The Spearman correlation of the Open Targets score with mean success is +0.36 (p = 0.029) here; it was +0.37 (p = 0.027) when the score had been rounded to two decimals.

## Presentations and contributions

Hala Alsaleh prepared both the midterm and final presentations, including all six
final slides. This corrects the narrower slide attribution in the supplied archive.
The presentation files are not bundled with this code release. The shared numerical
benchmark results remain attributed to Maksim's structural work.

## Provenance corrections for publication

The frozen inputs, numeric outputs and analysis scripts are preserved from the
supplied archive. Documentation was corrected against those inputs:

* ChEMBL selected 24 targets, with saved query results for 23 and PDXP unavailable.
* The original Open Targets release is unrecorded. The archive describes a later
  release-26.09 check for DAPK1 and ESR2 only; it does not establish the original
  release for all targets.
* DYRK1A's frozen score is 0.3014550274819787, rather than the 0.302 in the writing prompt.
* The untiered species span more organisms than the original short summary and include
  two accessions with unknown organism.
* Saved `cancer_related` flags include therapeutic-area classifications such as
  `cancer or benign tumor`, not only malignant diagnoses. The supplied refetch script
  is compatible with these saved flags; the full original labelling history is not
  independently verified. These tiers do not establish clinical cancer-target validity.

No missing original raw responses have been fabricated or live-refetched for this
publication. End-to-end source retrieval remains incomplete: BindingDB raw rows exist
only for the first 11 proteins, the remaining 26 Open Targets targets retain a derived
non-text-mining score rather than every source datatype score, and ChEMBL results were
transcribed from connector outputs.

## AI assistance

The supplied archive records that Claude (Anthropic) assisted with database queries,
analysis cells, conversion of the recorded notebook into scripts, and presentation
preparation. This describes the original workflow as supplied by Hala.

OpenAI Codex subsequently inspected the frozen evidence, reran the analysis and
verification in a separate clean copy, corrected documentation, and prepared this
repository integration. These assistant-run checks do not imply that Hala personally
performed every verification. See [the validation record](docs/VALIDATION.md) for
what was actually rerun. The structural benchmark and individual reports were
prepared separately and have their own AI-use disclosures.
