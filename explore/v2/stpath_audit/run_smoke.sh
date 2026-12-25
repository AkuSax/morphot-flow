#!/bin/bash
set -eo pipefail
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
while [ ! -f /ssd/MODELS_READY ] || [ ! -f /ssd/P1_CACHE_READY ] || [ ! -f /ssd/P2_CACHE_READY ] || [ ! -f /ssd/P2_LUNG_RAW_READY ] || [ ! -f /ssd/P2_ZEN_RAW_READY ] || [ ! -f /ssd/P2_BRCA_RAW_READY ]; do
  echo "WAITING: $(ls /ssd/*_READY 2>/dev/null | tr '\n' ' ')"
  sleep 10
done
chmod -R a+rX /ssd/model_cache
mkdir -p /ssd/code /ssd/logs
gcloud storage cp -q "gs://agrosbio-morphot-data/experiments/stpath_multibackbone/code/*" /ssd/code/
cp -f /ssd/code/molf_genes.yaml /ssd/molf_genes.yaml
cp -f /ssd/code/gene_strata.json /ssd/gene_strata.json
cd /ssd/code
echo "STPATH_COMMIT=$(cat /ssd/stpath_commit.txt)"
python3 vm_smoke.py 2>&1 | tee /ssd/logs/smoke.log
gcloud storage cp -q /ssd/work/smoke_test.json gs://agrosbio-morphot-data/experiments/stpath_multibackbone/smoke_test.json
gcloud storage cp -q /ssd/logs/smoke.log gs://agrosbio-morphot-data/experiments/stpath_multibackbone/logs/smoke.log
cat /ssd/work/smoke_test.json
