# Flavonoid binding poses

## Biological evidence analysis

The [`biological-evidence/`](biological-evidence/) directory contains Hala Alsaleh's
human-target evidence analysis, frozen database tables, the supplied per-complex
benchmark results, and validation checks. It reproduces the A/B/C evidence tiers,
KEGG annotations, tier-versus-pose-recovery results, and exploratory KEGG comparison
without rerunning the GPU benchmark or contacting biological databases.

From the repository root, using Python 3.12:

```bash
cd biological-evidence
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-audit.txt
python scripts/01_assign_tiers.py
python scripts/02_kegg_flags.py
python scripts/03_tiers_vs_pose_recovery.py
python scripts/04_exploratory_kegg_reanalysis.py
python scripts/flavonoid_filter.py
python tests/verify.py
```

The final command must print `ALL CHECKS PASSED`. See the
[analysis README](biological-evidence/README.md) for source coverage, interpretation
limits and data provenance, and the [validation record](biological-evidence/docs/VALIDATION.md)
for the tested environment. The database retrieval archive is incomplete; this is
reproduction from frozen inputs, not a complete replay of every original query.

## Structural benchmark setup

Run from the repository root on Linux with Slurm, NVIDIA GPUs, CUDA, Git, curl and uv. Use your cluster’s Slurm account and partition. The setup installs environments in `$HOME/venvs`, installs Harmony and downloads its checkpoint. The co-folding models fetch their weights on first use.

For the original folds and the legacy `Hala_contributions_tables` layout used by
`scripts/final_analysis.py`, extract the separate `CBIO7102_metadata.zip` here before
downloading. That historical metadata archive is not included in this repository.
Without it, the downloader rebuilds the 193-complex set from RCSB, training uses new
protein-group folds and the structural scoring script skips biological tiers. The
self-contained biological analysis above includes the frozen per-complex outcomes
and can reproduce the biological results independently of that legacy metadata
layout.

```bash
bash scripts/setup.sh
source "$HOME/venvs/protein-eval/bin/activate"
python scripts/download_data.py
python scripts/compute_msa.py
python scripts/fix_msa.py
"$HOME/venvs/chai/bin/python" scripts/a3m_to_pqt.py
python scripts/build_inputs.py
```

## Predict and score

Harmony docks into ESMFold receptors using binding-site residues from the reference structures.

```bash
sbatch slurm/boltz_array.sh
sbatch slurm/chai.sh
sbatch slurm/protenix.sh
apo=$(sbatch --parsable slurm/predict_apo.sh)
sbatch --dependency=afterok:${apo%%;*} slurm/dock.sh
```

Once all jobs finish, run the following in the scoring environment. Outputs are under `results/`. The latest successful Harmony job is linked as `results/harmony-esmfold-known/baseline`.

```bash
python scripts/evaluate_rmsd.py
python scripts/final_analysis.py --plot results/release_date.png
```

## Fine-tune Harmony

Run after known-pocket docking. The confidence head uses the baseline poses saved by the five LoRA jobs. The separate 50% scalar fine-tuning run is unavailable.

```bash
python scripts/make_folds.py
(cd harmony && PYTHONPATH="$PWD" "$HOME/venvs/harmony/bin/python" ../scripts/harmony_training_pairs.py ../data/harmony_lora/pairs)
lora=$(sbatch --parsable slurm/harmony_lora.sh)
sbatch --dependency=afterok:${lora%%;*} slurm/harmony_confidence.sh
```

## Contributions

Maksim Zhdanov built the structural benchmark, ran the structure-prediction experiments,
and analysed predictions. Hala Alsaleh defined the evidence tiers, curated species,
disease, activity and pathway evidence, and joined tiers to predictions. Hala prepared
both the midterm and final presentations, including all six final slides. Details of
AI assistance and the provenance of the biological analysis are documented in its
[README](biological-evidence/README.md).
