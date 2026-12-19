# Flavonoid binding poses

## Setup

Run from the repository root on Linux with Slurm, NVIDIA GPUs, CUDA, Git, curl and uv. Use your cluster’s Slurm account and partition. The setup installs environments in `$HOME/venvs`, installs Harmony and downloads its checkpoint. The co-folding models fetch their weights on first use.

For the original folds and cancer evidence tables, extract the separate `CBIO7102_metadata.zip` here before downloading. Without it, the downloader rebuilds the 193-complex set from RCSB, training uses new protein-group folds and scoring skips the biological tiers.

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
