#!/bin/bash
#SBATCH --job-name=harmony-lora
#SBATCH --array=1-5%1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:1
#SBATCH --time=2-00:00:00
#SBATCH --output=results/logs/%x-%A_%a.out
#SBATCH --error=results/logs/%x-%A_%a.err
set -euo pipefail
project=$SLURM_SUBMIT_DIR
out="$project/results/harmony-lora/$SLURM_ARRAY_JOB_ID"
export PATH="$HOME/venvs/harmony/bin:$PATH"
export PYTHONPATH="$project/harmony${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
if type module >/dev/null 2>&1; then module load cuda/12.1; fi
cd "$project/harmony"
python "$project/scripts/finetune_harmony.py" "$SLURM_ARRAY_TASK_ID" "$out/fold$SLURM_ARRAY_TASK_ID"

for fold in 1 2 3 4 5; do
  [[ -f "$out/fold$fold/complete" ]] || exit 0
done
python "$project/scripts/report_harmony_lora.py" "$out"
ln -sfnT "$SLURM_ARRAY_JOB_ID" "$project/results/harmony-lora/pilot"
