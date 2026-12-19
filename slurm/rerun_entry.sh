#!/bin/bash
#SBATCH --job-name=rerun
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --output=results/logs/rerun-%j.out
#SBATCH --error=results/logs/rerun-%j.err
set -euo pipefail

PROJECT="$SLURM_SUBMIT_DIR"
ENTRY=${ENTRY:?set ENTRY, e.g. --export=ALL,ENTRY=9R3J}
[[ "$ENTRY" =~ ^[[:alnum:]]{4}$ ]] || exit 2
echo "rerun $ENTRY on $(hostname) gpu=${CUDA_VISIBLE_DEVICES:-unset}"

STAGE=$PROJECT/results/shards/boltz_rerun_$ENTRY
rm -rf "$STAGE" && mkdir -p "$STAGE"
ln -s "$PROJECT/data/inputs/boltz/$ENTRY.yaml" "$STAGE/$ENTRY.yaml"
OUT=$PROJECT/results/boltz/shard_rerun_$ENTRY
rm -rf "$OUT"

(
  source $HOME/venvs/boltz/bin/activate
  boltz predict "$STAGE" \
    --out_dir "$OUT" \
    --diffusion_samples 25 \
    --recycling_steps 3 \
    --sampling_steps 200 \
    --output_format mmcif \
    --preprocessing-threads 2 \
    --accelerator gpu \
    --devices 1 \
    --num_workers 4
)
echo "boltz: $(find "$OUT" -name '*.cif' | wc -l) cif"

(
  source $HOME/venvs/chai/bin/activate
  python3 "$PROJECT/scripts/run_chai.py" \
    --only "$ENTRY" \
    --out "$PROJECT/results/chai" \
    --diffn-samples 5 --trunk-samples 5 \
    --trunk-recycles 3 --diffn-timesteps 200 \
    --seed 42 --device cuda:0
)
echo "chai: $(find "$PROJECT/results/chai/$ENTRY" -name '*.cif' | wc -l) cif"

rm -f "$PROJECT/results/protenix/ERR/$ENTRY.txt"
rm -rf "$PROJECT/results/protenix/$ENTRY"

(
  source $HOME/venvs/protenix/bin/activate
  protenix pred \
    --input "$PROJECT/data/inputs/protenix/$ENTRY.json" \
    --out_dir "$PROJECT/results/protenix" \
    --model_name protenix_base_default_v1.0.0 \
    --seeds 101 \
    --sample 25 \
    --step 200 \
    --use_msa true
)
echo "protenix: $(find "$PROJECT/results/protenix/$ENTRY" -name '*.cif' 2>/dev/null | wc -l) cif"

[[ "$ENTRY" =~ ^[[:alnum:]]{4}$ ]] || exit 2
echo "rerun $ENTRY complete"
