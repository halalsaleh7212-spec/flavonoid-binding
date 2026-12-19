#!/bin/bash
#SBATCH --job-name=chai
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:4
#SBATCH --output=results/logs/chai-%j.out
#SBATCH --error=results/logs/chai-%j.err
set -euo pipefail

PROJECT="$SLURM_SUBMIT_DIR"
mkdir -p "$PROJECT/results/chai" "$PROJECT/results/logs"

srun --kill-on-bad-exit=0 bash -c '
set -euo pipefail
PROJECT="$SLURM_SUBMIT_DIR"
RANK=${SLURM_PROCID}; WORLD=${SLURM_NTASKS}
if [ -z "${CUDA_VISIBLE_DEVICES:-}" ] || [ "$(echo ${CUDA_VISIBLE_DEVICES} | tr "," "\n" | wc -l)" -gt 1 ]; then
  export CUDA_VISIBLE_DEVICES=${SLURM_LOCALID}
fi
source $HOME/venvs/chai/bin/activate

echo "[rank $RANK/$WORLD] gpu=$CUDA_VISIBLE_DEVICES host=$(hostname)"

python3 $PROJECT/scripts/run_chai.py \
  --rank $RANK --world $WORLD \
  --out $PROJECT/results/chai \
  --diffn-samples 5 --trunk-samples 5 \
  --trunk-recycles 3 --diffn-timesteps 200 \
  --seed 42 --device cuda:0
'
echo "chai job complete"
