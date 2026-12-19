# Key resources (for a STAR-Methods style table)

| Resource | Version / date used | Used for | Identifier or URL |
|---|---|---|---|
| Open Targets Platform | GraphQL API, queried 6–7 Dec 2026; original release unrecorded. Archive documents a later release-26.09 check for DAPK1 and ESR2 only | disease associations and per-data-type scores | https://platform.opentargets.org, https://api.platform.opentargets.org/api/v4/graphql |
| BindingDB | queried 6–7 Dec 2026 | measured affinities of ligands per UniProt target | https://www.bindingdb.org |
| ChEMBL | v34, queried 7 Dec 2026 through a connector | measured activities of natural flavonoids (24 targets selected; results for 23, with PDXP unavailable) | https://www.ebi.ac.uk/chembl |
| Reactome | release 98 (first 11 proteins only) | pathway annotation, descriptive | https://reactome.org |
| KEGG | REST `link/pathway`, 7 Dec 2026 | pathway annotation, descriptive | https://rest.kegg.jp |
| UniProt | 7 Dec 2026 | organism per accession; NCBI gene id | https://rest.uniprot.org |
| Per-complex pose-recovery results | `data/inputs/per_complex_oracle.csv` | tier-vs-accuracy comparison | team repository https://github.com/raspberry-may/flavonoid-binding |
| Original environment recorded in supplied archive: Python 3.13, pandas 3.0.5, NumPy 2.5.3, SciPy 1.18.1, RDKit 2026.9.3 | Not independently authenticated | original analysis | `requirements.txt` gives broad minimums |
| Publication audit: Python 3.12.14, pandas 2.2.3, NumPy 2.3.5, SciPy 1.18.1, RDKit 2026.09.3 | Verified 19 Dec 2026 | offline reproduction from supplied frozen tables | `requirements-audit.txt`; `docs/VALIDATION.md` |

# Code availability sentence (for the abstract or methods)

The disease-evidence analysis code and its frozen input tables are located in
[`biological-evidence/`](https://github.com/raspberry-may/flavonoid-binding/tree/main/biological-evidence),
with instructions to reproduce the tier table, KEGG annotation, tier-versus-accuracy
comparison and exploratory analysis. `python tests/verify.py` checks the principal
reported results. This is offline reanalysis; not all original database retrievals
can be repeated from the available materials.
