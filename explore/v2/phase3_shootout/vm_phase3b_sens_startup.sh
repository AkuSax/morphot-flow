#!/bin/bash
# Phase 3B sensitivity curves on one GPU VM: parity check, then six checkpoints.
set -euo pipefail
cd "${PHASE3B_SENS_DIR:-/opt/phase3b_sens}"
root=gs://agrosbio-morphot-data/experiments/phase3b_sens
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
        timeout 120 gcloud storage cp -q exit_status.json "$root/SENS_FAILED"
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
# The marker of an earlier VM says nothing about this run.
timeout 120 gcloud storage rm -q "$root/SENS_FAILED" || echo "No earlier failure marker."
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

python3 - "$inputs" <<'CHECK_INPUTS'
import sys
from pathlib import Path

import manifest

EXPECTED = "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"
if manifest.digest(manifest.read(Path(sys.argv[1]))) != EXPECTED:
    raise SystemExit("Phase 3 inputs.json hash mismatch")
CHECK_INPUTS

# Finished checkpoints of an earlier VM. The runner validates each one before reuse.
mkdir -p out/sens3b
gcloud storage rsync --recursive "$root/sens3b" out/sens3b || echo "Nothing restored."

run_stage() {
    local name=$1 job
    setsid nohup python3 -u phase3b_curves_sensitivity.py --mode "$name" \
        --inputs "$inputs" --out out --device cuda \
        >>logs/results.jsonl 2>>logs/run.err </dev/null &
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
# The benchmark fails above a parity of 1e-12, and then nothing else runs.
run_stage benchmark_one
run_stage run
