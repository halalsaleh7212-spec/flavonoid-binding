#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p "$HOME/venvs" results/logs results/shards

for name in protein-eval boltz chai protenix; do
    uv venv --allow-existing --python 3.11 "$HOME/venvs/$name"
done
uv pip install --python "$HOME/venvs/protein-eval/bin/python" \
    numpy==2.4.6 scipy==1.17.1 biopython==1.88 rdkit==2026.3.6 spyrmsd==0.9.0 pyyaml matplotlib
uv pip install --python "$HOME/venvs/boltz/bin/python" boltz==2.2.1
uv pip install --python "$HOME/venvs/chai/bin/python" chai_lab==0.6.1
uv pip install --python "$HOME/venvs/protenix/bin/python" protenix==2.0.0

revision=b46538d4bacbd84cb2a93c79108848726f56e251
if [[ ! -d harmony/.git ]]; then
    git clone https://github.com/dunnolab/harmony.git harmony
    git -C harmony checkout --detach "$revision"
fi
if [[ $(git -C harmony rev-parse HEAD) != "$revision" ]]; then
    echo "Expected Harmony at $revision" >&2
    exit 1
fi
if ! git -C harmony apply --reverse --check "$PWD/patches/harmony.patch" 2>/dev/null; then
    git -C harmony apply "$PWD/patches/harmony.patch"
fi

weights=harmony/checkpoints/checkpoint-release
mkdir -p "$weights"
for file in model_parameters.yml best_inference_epoch_model_valinf_rmsds_lt2.pt; do
    if [[ ! -s "$weights/$file" ]]; then
        curl -fL --retry 3 "https://github.com/dunnolab/harmony/releases/download/checkpoint-release/$file" -o "$weights/$file.part"
        mv "$weights/$file.part" "$weights/$file"
    fi
done

bash scripts/setup_docking.sh
