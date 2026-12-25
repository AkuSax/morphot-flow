#!/bin/bash
set -eo pipefail
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
mkdir -p /ssd/code /ssd/logs
gcloud storage cp -q "gs://agrosbio-morphot-data/experiments/stpath_multibackbone/code/*" /ssd/code/
cp -f /ssd/code/molf_genes.yaml /ssd/molf_genes.yaml
cp -f /ssd/code/gene_strata.json /ssd/gene_strata.json
cd /ssd/code

# Wait for liver zip & all raw caches
while [ ! -f /ssd/P2_LIVER_RAW_READY ]; do
  echo "WAITING P2_LIVER_RAW_READY..."
  sleep 5
done

echo "=== STAGE 1: FULL EXTRACTION (P1 + P2) ==="
python3 vm_extract_all.py 2>&1 | tee /ssd/logs/extract.log
gcloud storage cp -q /ssd/logs/extract.log gs://agrosbio-morphot-data/experiments/stpath_multibackbone/logs/extract.log

echo "=== STAGE 2: P1 ANALYSIS (STPath vs MoLF + 4-Encoder LOSO/Local) ==="
python3 vm_analyze_p1.py 2>&1 | tee /ssd/logs/analyze_p1.log
gcloud storage cp -q /ssd/work/p1_results.json gs://agrosbio-morphot-data/experiments/stpath_multibackbone/p1_results.json
gcloud storage cp -q /ssd/logs/analyze_p1.log gs://agrosbio-morphot-data/experiments/stpath_multibackbone/logs/analyze_p1.log

echo "=== STAGE 3: P2 ANALYSIS (STPath vs MoLF + 4-Encoder A4) ==="
python3 vm_analyze_p2.py 2>&1 | tee /ssd/logs/analyze_p2.log
gcloud storage cp -q /ssd/work/p2_results.json gs://agrosbio-morphot-data/experiments/stpath_multibackbone/p2_results.json
gcloud storage cp -q /ssd/logs/analyze_p2.log gs://agrosbio-morphot-data/experiments/stpath_multibackbone/logs/analyze_p2.log

echo "ALL_STAGES_DONE" | tee /ssd/logs/PIPELINE_DONE
gcloud storage cp -q /ssd/logs/PIPELINE_DONE gs://agrosbio-morphot-data/experiments/stpath_multibackbone/PIPELINE_DONE
