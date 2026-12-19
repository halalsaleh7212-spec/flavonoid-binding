#!/bin/bash
#SBATCH --job-name=boltz
#SBATCH --time=08:00:00
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --output=results/logs/boltz-%A_%a.out
#SBATCH --error=results/logs/boltz-%A_%a.err
set -euo pipefail

PROJECT="$SLURM_SUBMIT_DIR"
RANK=${SLURM_ARRAY_TASK_ID}
WORLD=$(( ${SLURM_ARRAY_TASK_MAX:-3} + 1 ))

mkdir -p "$PROJECT/results/boltz" "$PROJECT/results/logs" "$PROJECT/results/shards"
source $HOME/venvs/boltz/bin/activate

sleep $(( RANK * 20 ))

SHARD=$PROJECT/results/shards/boltz_${RANK}
python3 "$PROJECT/scripts/shard.py" boltz --rank "$RANK" --world "$WORLD" --out "$SHARD"

echo "[shard $RANK/$WORLD] host=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-unset} n=$(ls "$SHARD" | wc -l)"

boltz predict "$SHARD" \
  --out_dir "$PROJECT/results/boltz/shard_${RANK}" \
  --diffusion_samples 25 \
  --recycling_steps 3 \
  --sampling_steps 200 \
  --output_format mmcif \
  --preprocessing-threads 2 \
  --accelerator gpu \
  --devices 1 \
  --num_workers 4

echo "[shard $RANK] done: $(find "$PROJECT/results/boltz/shard_${RANK}" -name '*.cif' | wc -l) cif"
