#!/usr/bin/env bash
set -euo pipefail

mkdir -p ~/f_work/f1 ~/f_work/f2 ~/f_out
echo "HOME=$HOME USER=$USER"
df -h /

echo "=== [$(date -u +%FT%TZ)] Installing dependencies ==="
sudo apt-get update -qq
sudo apt-get install -y -qq python3-pip curl libgl1 libglib2.0-0
python3 -m pip install --break-system-packages -q \
  numpy pandas pyarrow tifffile imagecodecs pillow opencv-python-headless scipy

echo "=== [$(date -u +%FT%TZ)] Running Cohort F1 (GSE335979) ==="
python3 -u ~/stage_and_gate_f.py \
  --cohort f1 \
  --workdir ~/f_work/f1 \
  --outdir ~/f_out \
  --geo-meta ~/geo_metadata 2>&1 | tee ~/f_out/run_f1.log

echo "=== [$(date -u +%FT%TZ)] Running Cohort F2 (GSE268014) ==="
python3 -u ~/stage_and_gate_f.py \
  --cohort f2 \
  --workdir ~/f_work/f2 \
  --outdir ~/f_out \
  --geo-meta ~/geo_metadata 2>&1 | tee ~/f_out/run_f2.log

echo "=== [$(date -u +%FT%TZ)] ALL_DONE ==="
