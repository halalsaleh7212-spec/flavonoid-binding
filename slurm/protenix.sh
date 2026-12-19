#!/bin/bash
#SBATCH --job-name=protenix
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:2
#SBATCH --output=results/logs/protenix-%j.out
#SBATCH --error=results/logs/protenix-%j.err
set -euo pipefail

PROJECT="$SLURM_SUBMIT_DIR"
mkdir -p "$PROJECT/results/protenix" "$PROJECT/results/logs" "$PROJECT/results/shards"

srun --kill-on-bad-exit=0 bash -c '
set -euo pipefail
PROJECT="$SLURM_SUBMIT_DIR"
RANK=${SLURM_PROCID}; WORLD=${SLURM_NTASKS}
if [ -z "${CUDA_VISIBLE_DEVICES:-}" ] || [ "$(echo ${CUDA_VISIBLE_DEVICES} | tr "," "\n" | wc -l)" -gt 1 ]; then
  export CUDA_VISIBLE_DEVICES=${SLURM_LOCALID}
fi
source $HOME/venvs/protenix/bin/activate

SHARD=$PROJECT/results/shards/protenix_${RANK}.json
python3 $PROJECT/scripts/shard.py protenix --rank $RANK --world $WORLD --out $SHARD

echo "[rank $RANK/$WORLD] gpu=$CUDA_VISIBLE_DEVICES host=$(hostname)"

protenix pred \
  --input "$SHARD" \
  --out_dir "$PROJECT/results/protenix" \
  --model_name protenix_base_default_v1.0.0 \
  --seeds 101 \
  --sample 25 \
  --step 200 \
  --use_msa true
'
echo "protenix job complete"
