#!/bin/bash
set -euo pipefail
exec >/dev/ttyS0 2>&1
B=gs://agrosbio-morphot-data/experiments/density_decomp
cloud(){ gcloud --project=agrosbio storage "$@"; }
mkdir -p /ssd/p1 /ssd/code
cd /ssd/code
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MOLF_GENES=/ssd/code/genes.yaml
apt-get -o Acquire::Retries=3 update -qq
apt-get -o DPkg::Lock::Timeout=120 install -y -qq python3-venv
python3 -m venv /ssd/env
source /ssd/env/bin/activate
pip install -q numpy==2.4.6 scipy==1.17.1 pyyaml==6.0.5
curl -fsSL https://raw.githubusercontent.com/susuhu/MoLF/a59ed24c67f91d7dd1ac912b634f18a6152f2167/data/Hallmark/Hallmark_n_HVG50_genes.yaml -o genes.yaml
cloud cp -r $B/{features,spots,molf,ridge} $B/logs/sections.json /ssd/p1/ -q
echo INPUT_READY
for stage in ridge eval; do
  until cloud cp "$B/v2_fixed/code/$stage.sh" . -q 2>/dev/null; do sleep 6; done
  bash "$stage.sh"
done

