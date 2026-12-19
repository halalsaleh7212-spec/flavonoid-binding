#!/bin/bash
#SBATCH --job-name=esmfold-apo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --gres=gpu:1
#SBATCH --time=2-00:00:00
#SBATCH --output=results/logs/%x-%j.out
#SBATCH --error=results/logs/%x-%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
"$HOME/venvs/esmfold/bin/python" scripts/predict_apo.py "$@"
