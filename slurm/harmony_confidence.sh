#!/bin/bash
#SBATCH --job-name=harmony-confidence
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:1
#SBATCH --time=12:00:00
#SBATCH --output=results/logs/%x-%j.out
#SBATCH --error=results/logs/%x-%j.err
set -euo pipefail
project="$SLURM_SUBMIT_DIR"
export PATH="$HOME/venvs/harmony/bin:$PATH"
export PYTHONPATH="$project/harmony${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
if type module >/dev/null 2>&1; then module load cuda/12.1; fi
cd "$project/harmony"
python "$project/scripts/finetune_harmony_confidence.py" "$project/results/harmony-confidence/$SLURM_JOB_ID"
