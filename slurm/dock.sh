#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=2-00:00:00
#SBATCH --output=results/logs/%x-%j.out
#SBATCH --error=results/logs/%x-%j.err
set -euo pipefail

if (( $# )); then
    echo "Usage: sbatch slurm/dock.sh" >&2
    exit 2
fi
project=$SLURM_SUBMIT_DIR
out="$project/results/harmony-esmfold-known/$SLURM_JOB_ID"
py="$HOME/venvs/harmony/bin/python"
score="$HOME/venvs/protein-eval/bin/python"
manifest="$out/harmony.csv"
weights=checkpoints/checkpoint-release
export PATH="$HOME/venvs/harmony/bin:$PATH"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export PYTHONUNBUFFERED=1

mkdir -p "$out"
cd "$project/harmony"
if type module >/dev/null 2>&1; then module load cuda/12.1; fi
"$py" -c 'import torch; assert torch.cuda.is_available(), "CUDA is unavailable"'
"$score" "$project/scripts/prepare_docking.py" "$manifest"
"$py" "$project/scripts/harmony_embeddings.py" "$manifest" "$out/esm"
"$py" run_inference.py "$weights/model_parameters.yml" \
  "inference.checkpoint=$PWD/$weights/best_inference_epoch_model_valinf_rmsds_lt2.pt" \
  "inference.input_csv=$manifest" "inference.output_dir=$out" \
  "inference.esm_embeddings_path=$out/esm" "model.esm_embeddings_path=$out/esm" \
  nearby_atoms.selection_mode=direct inference.samples_per_complex=25 \
  inference.k_samples_per_complex=25 inference.batch_size=1 \
  training.device=cuda logger.wandb=false inference.export_trajectory_files=false
"$score" "$project/scripts/score_docking.py" harmony-esmfold-known "$out" "$out/rmsd.csv"
ln -sfnT "$SLURM_JOB_ID" "$project/results/harmony-esmfold-known/baseline"
