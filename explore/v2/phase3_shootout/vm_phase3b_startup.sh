#!/bin/bash
# Phase 3B on one GPU VM. PHASE3B_STAGE: all, pseudobulk, curves_bench or curves.
set -euo pipefail
cd "${PHASE3B_DIR:-/opt/phase3b}"
stage="${PHASE3B_STAGE:-all}"
root=gs://agrosbio-morphot-data/experiments/phase3b
inputs="$PWD/phase3_inputs.json"
mkdir -p out logs
exec >logs/startup.log 2>&1
heartbeat() { bash vm_heartbeat.sh "$@" || echo "Heartbeat '$1' failed. The run continues."; }
sync_outputs() {
    timeout 900 gcloud storage rsync --recursive --exclude='.*\.tmp$' out "$root"
}
vm_id=
finish() {
    rc=$?
    trap - EXIT
    # Finish the uploads even if systemd asks this unit to stop.
    trap : TERM INT
    set +e
    # The worker is gone. This script is the live process during the last uploads.
    heartbeat pid "$$"
    echo "$rc" > logs/exit_code
    synced=no
    for attempt in 1 2 3; do
        sync_outputs && timeout 900 gcloud storage rsync --recursive logs "$root/logs" && synced=yes && break
        sleep 10
    done
    # Results that never reached GCS are lost with the VM, so that is a failure too.
    if [ "$rc" -eq 0 ] && [ "$synced" = no ]; then rc=74; fi
    echo "$rc" > logs/exit_code
    if [ "$rc" -eq 0 ]; then heartbeat stop finished; else heartbeat stop failed; fi
    printf '{"rc":%d,"vm_id":"%s","utc_ts":"%s"}\n' "$rc" "$vm_id" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > exit_status.json
    for attempt in 1 2 3; do
        timeout 120 gcloud storage cp -q exit_status.json "$root/exit_status.json" && break
        sleep 10
    done
    if [ "$rc" -ne 0 ]; then
        timeout 120 gcloud storage cp -q exit_status.json "$root/PHASE3B_FAILED"
    fi
    # Compute Engine also enforces DELETE at the lifetime limit.
    shutdown -h now
    exit "$rc"
}
trap finish EXIT
# Without this, a stopped unit reaches finish with the status of its last command, often 0.
trap 'exit 143' TERM INT
# The launcher accepts an exit status only from the VM it created.
vm_id=$(curl -sf --retry 5 -H 'Metadata-Flavor: Google' \
    http://metadata.google.internal/computeMetadata/v1/instance/id || true)
case "$stage" in
all | pseudobulk | curves_bench | curves) ;;
*) echo "Unknown PHASE3B_STAGE: $stage"; exit 64 ;;
esac
# A separate systemd unit, never a child of this script.
heartbeat start --dest "$root" --log logs/startup.log --log logs/results.jsonl --log logs/run.err
for attempt in $(seq 1 90); do
    nvidia-smi && break
    sleep 10
done
python3 -m pip install --quiet anndata gcsfs scipy
python3 -c 'import torch; assert torch.cuda.is_available()'
export PYTORCH_ALLOC_CONF=expandable_segments:True
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m pip freeze > logs/environment.txt
gcloud storage cp -q gs://agrosbio-morphot-data/experiments/phase3_pilot/inputs.json "$inputs"

# Finished checkpoints of an earlier VM. The runners validate each one before reuse.
restore() {
    mkdir -p "out/$1"
    gcloud storage rsync --recursive "$root/$1" "out/$1" || echo "Nothing restored from $1."
}
restore pseudobulk/done
# A run with every checkpoint present reads its input hashes from here.
gcloud storage cp -q "$root/pseudobulk/inputs.json" out/pseudobulk/inputs.json || echo "No earlier inputs.json."
# Pin the input hashes. phase3b_pseudobulk.py compares every download with
# out/pseudobulk/inputs.json before it trains, but only if that file exists.
python3 - "$inputs" out/pseudobulk/inputs.json <<'PIN_INPUTS'
import sys
from pathlib import Path

import manifest
import phase3b_pseudobulk as bulk

EXPECTED = "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"
source, target = map(Path, sys.argv[1:])
known = manifest.read(source)
if manifest.digest(known) != EXPECTED:
    raise SystemExit("Phase 3 inputs.json hash mismatch")
ids = {r["id"] for r in bulk.required_rows(*bulk.load_locked())}
subset = {k: v for k, v in known.items() if k.split("/")[-2] in ids}
if len(ids) != 66 or len(subset) != 264 or {k.split("/")[-2] for k in subset} != ids:
    raise SystemExit(f"Expected 66 sections and 264 files, found {len(ids)} and {len(subset)}")
if not target.exists():
    bulk.phase3.atomic(target, subset)
elif manifest.read(target) != subset:
    raise SystemExit("The restored pseudobulk/inputs.json differs from the pinned hashes")
print(f"Pinned {len(subset)} input files of {len(ids)} sections")
PIN_INPUTS
# phase3b_curves.py keeps its checkpoints in curves3b/, not done/.
restore curves/curves3b

run_stage() {
    local name=$1 job
    shift
    if [ "$stage" != all ] && [ "$stage" != "$name" ]; then return 0; fi
    setsid nohup python3 -u "$@" >>logs/results.jsonl 2>>logs/run.err </dev/null &
    job=$!
    heartbeat pid "$job"
    heartbeat stage "$name"
    while kill -0 "$job" 2>/dev/null; do
        sync_outputs || echo "Sync failed. Retry in 60 seconds."
        # 60 seconds, but notice the end of the worker within 5.
        for _ in $(seq 1 12); do
            kill -0 "$job" 2>/dev/null || break
            sleep 5
        done
    done
    # A failed stage ends the run here, through finish.
    wait "$job"
}
run_stage pseudobulk phase3b_pseudobulk.py --mode run --out out/pseudobulk --device cuda
run_stage curves_bench phase3b_curves.py --mode benchmark_one --data cached --fold 1 --repeats 1 --inputs "$inputs" --out out/curves_bench --device cuda
if [ "$stage" = all ] || [ "$stage" = curves_bench ]; then
    python3 - out/curves_bench/phase3b_benchmark.json <<'CHECK_PARITY'
import json
import sys

worst = json.load(open(sys.argv[1], encoding="utf8"))["parity_max"]
if not 0 <= worst <= 1e-12:
    raise SystemExit(f"Parity failure: parity_max is {worst}")
print(f"Parity passed: parity_max is {worst}")
CHECK_PARITY
fi
run_stage curves phase3b_curves.py --mode run --inputs "$inputs" --out out/curves --device cuda
