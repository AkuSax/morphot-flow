#!/bin/bash
set -euo pipefail
cd "${PHASE3_DIR:-/opt/phase3}"
mode="${PHASE3_MODE:-shootout}"
root=gs://agrosbio-morphot-data/experiments/phase3_shootout
if [ -n "${PHASE3_ROOT:-}" ]; then root="$PHASE3_ROOT"; fi
# A shard shares done/ with the others. Its logs, heartbeat and exit status stay separate.
folds="${PHASE3_FOLDS:-}"
status_root="$root"
run_args=()
if [ -n "$folds" ]; then
    status_root="$root/shards/folds-${folds//,/-}"
    run_args=(--folds "$folds")
fi
mkdir -p out/done logs
exec >logs/startup.log 2>&1
heartbeat() { bash vm_heartbeat.sh "$@" || echo "Heartbeat '$1' failed. The run continues."; }
sync_outputs() {
    timeout 900 gcloud storage rsync --recursive --exclude='.*\.tmp$' out "$root"
}
vm_id=
finish() {
    rc=$?
    trap - EXIT
    set +e
    echo "$rc" > logs/exit_code
    synced=no
    for attempt in 1 2 3; do
        sync_outputs && timeout 900 gcloud storage rsync --recursive logs "$status_root/logs" && synced=yes && break
        sleep 10
    done
    # Results that never reached GCS are lost with the VM, so that is a failure too.
    if [ "$rc" -eq 0 ] && [ "$synced" = no ]; then rc=74; fi
    echo "$rc" > logs/exit_code
    if [ "$rc" -eq 0 ]; then heartbeat stop finished; else heartbeat stop failed; fi
    printf '{"rc":%d,"vm_id":"%s","utc_ts":"%s"}\n' "$rc" "$vm_id" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > exit_status.json
    for attempt in 1 2 3; do
        timeout 120 gcloud storage cp -q exit_status.json "$status_root/exit_status.json" && break
        sleep 10
    done
    if [ "$rc" -ne 0 ]; then
        timeout 120 gcloud storage cp -q exit_status.json "$status_root/PHASE3_FAILED"
    fi
    # Compute Engine also enforces DELETE at the lifetime limit.
    shutdown -h now
    exit "$rc"
}
trap finish EXIT
# The launcher accepts an exit status only from the VM it created.
vm_id=$(curl -sf --retry 5 -H 'Metadata-Flavor: Google' \
    http://metadata.google.internal/computeMetadata/v1/instance/id || true)
# A separate systemd unit, never a child of this script.
heartbeat start --dest "$status_root" --log logs/startup.log --log logs/results.jsonl --log logs/run.err
for attempt in $(seq 1 90); do
    nvidia-smi && break
    sleep 10
done
python3 -m pip install --quiet anndata gcsfs scipy
if [ "$mode" = "gpu_pilot" ]; then
    python3 -m pip install --quiet timm transformers h5py pyyaml
fi
python3 -c 'import torch; assert torch.cuda.is_available()'
export PYTORCH_ALLOC_CONF=expandable_segments:True
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m pip freeze > logs/environment.txt
gcloud storage rsync --recursive "$root/done" out/done || true
cp MANIFEST_V1.json out/
setsid nohup python3 -u run.py --mode "$mode" --out out "${run_args[@]}" >logs/results.jsonl 2>logs/run.err </dev/null &
job=$!
heartbeat pid "$job"
heartbeat stage "$mode"
while kill -0 "$job" 2>/dev/null; do
    sync_outputs || echo "Sync failed. Retry in 60 seconds."
    sleep 60
done
wait "$job"
if [ "$mode" = "gpu_pilot" ]; then
    heartbeat stage hest_2a_equiv
    python3 -u vm_hest_2a_equiv.py out/hest_2a_gpu_equiv.json >>logs/results.jsonl 2>>logs/run.err
fi
