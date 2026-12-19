#!/bin/bash
set -euo pipefail
venvs=${VENV_DIR:-"$HOME/venvs"}
hm="$venvs/harmony"

uv venv --allow-existing --python 3.11 "$hm"
uv pip install --python "$hm/bin/python" \
  'https://download.pytorch.org/whl/cu121/torch-2.5.0%2Bcu121-cp311-cp311-linux_x86_64.whl' \
  --find-links 'https://data.pyg.org/whl/torch-2.5.0+cu121.html' \
  torch-geometric==2.7.0 torch-scatter==2.1.2+pt25cu121 torch-cluster==1.6.3+pt25cu121 \
  torch-sparse==0.6.18+pt25cu121 e3nn==0.5.5 openequivariance==0.5.3 fair-esm==2.0.0 \
  lightning==2.4.0 pytorch-lightning==2.4.0 torchmetrics==1.5.2 geomstats==2.8.0 \
  parmed==4.3.0 spyrmsd==0.9.0 rdkit==2024.3.6 biopython==1.81 \
  numpy==1.26.4 scipy==1.15.1 pandas==2.2.2 networkx==3.2.1 omegaconf==2.3.0 \
  pyyaml tqdm 'setuptools<81'

"$hm/bin/python" -c 'import esm; esm.pretrained.esm2_t33_650M_UR50D()'

fold="$venvs/esmfold"
uv venv --allow-existing --python 3.11 "$fold"
uv pip install --python "$fold/bin/python" torch==2.6.0 --index-url https://download.pytorch.org/whl/cu118
uv pip install --python "$fold/bin/python" transformers==4.56.2 biopython 'numpy<2'
"$fold/bin/hf" download facebook/esmfold_v1 --revision 75a3841ee059df2bf4d56688166c8fb459ddd97a \
  --include config.json pytorch_model.bin
