#!/bin/bash
shutdown -h +120
mkdir -p /ssd/{code,p1_stored,p1_cache,p2_cache/sections,work/p1,work/p2,logs}
chmod -R 777 /ssd
exec > /ssd/startup.log 2>&1

B=gs://agrosbio-morphot-data
OUT=$B/experiments/stpath_multibackbone/v2_repaired

(while true; do
  sleep 30
  gcloud storage cp -q /ssd/startup.log "$OUT/startup.log" 2>/dev/null || true
done) &
SYNC_PID=$!

on_exit() {
  rc=$?
  kill $SYNC_PID 2>/dev/null || true
  echo "=== EXIT rc=$rc at $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="
  gcloud storage cp -q /ssd/startup.log "$OUT/startup.log" || true
  if [ "$rc" -ne 0 ]; then
    echo "$rc" > /ssd/REPAIR_FAILED
    gcloud storage cp -q /ssd/REPAIR_FAILED "$OUT/REPAIR_FAILED" || true
  fi
}
trap on_exit EXIT
set -euxo pipefail

apt-get update -qq && apt-get install -y -qq python3-pip python3-venv > /dev/null 2>&1
python3 -m venv /ssd/venv
/ssd/venv/bin/pip install -q numpy scipy scikit-learn pandas pyyaml

gcloud storage cp -q "$B/experiments/stpath_multibackbone/code/allocation.py" "$B/experiments/stpath_multibackbone/code/gene_strata.json" "$B/experiments/stpath_multibackbone/code/molf_genes.yaml" /ssd/code/
gcloud storage cp -q "$OUT/code/*" /ssd/code/
cp -f /ssd/code/gene_strata.json /ssd/gene_strata.json
cp -f /ssd/code/molf_genes.yaml /ssd/molf_genes.yaml

gcloud storage cp -q "$B/b_data/stored/a1_manifest.json" /ssd/p1_stored/a1_manifest.json &
gcloud storage cp -q -r "$B/experiments/density_decomp/spots" "$B/experiments/density_decomp/features" "$B/experiments/density_decomp/molf" "$B/experiments/density_decomp/ridge" /ssd/p1_cache/ &
gcloud storage cp -q -r "$B/experiments/stpath_multibackbone/p1/*" /ssd/work/p1/ &
gcloud storage cp -q -r "$B/experiments/visium_prospective/run/sections/*" /ssd/p2_cache/sections/ &
gcloud storage cp -q -r "$B/experiments/stpath_multibackbone/p2/*" /ssd/work/p2/ &
wait

export PYTHONPATH=/ssd/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export P1_LOSO_WORKERS=24 P1_WORKERS=24 P2_WORKERS=16

echo "=== STARTING 24-WORKER PARALLEL P1 at $(date -u +%H:%M:%S) ==="
/ssd/venv/bin/python /ssd/code/vm_analyze_p1.py
gcloud storage cp -q /ssd/work/p1_results.json "$OUT/p1_results.json"
gcloud storage cp -q /ssd/startup.log "$OUT/startup.log"

echo "=== STARTING 16-WORKER PARALLEL P2 at $(date -u +%H:%M:%S) ==="
/ssd/venv/bin/python /ssd/code/vm_analyze_p2.py
gcloud storage cp -q /ssd/work/p2_results.json "$OUT/p2_results.json"
gcloud storage cp -q /ssd/startup.log "$OUT/startup.log"

touch /ssd/REPAIR_DONE
gcloud storage cp -q /ssd/REPAIR_DONE "$OUT/REPAIR_DONE"
echo "=== ALL_DONE at $(date -u +%H:%M:%S) ==="
