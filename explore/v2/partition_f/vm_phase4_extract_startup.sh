#!/bin/bash
# Phase 4 image and coordinate extraction on one GPU VM. No count file is ever read.
set -euo pipefail
cd "${PHASE4_DIR:-/opt/phase4/partition_f}"
export PHASE4_ON_VM=1
root=gs://agrosbio-morphot-data/experiments/phase4_blinded_images
staging=gs://agrosbio-morphot-data/staging_f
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
        timeout 900 gcloud storage rsync --recursive logs "$root/logs" && sync_outputs && synced=yes && break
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
        timeout 120 gcloud storage cp -q exit_status.json "$root/EXTRACT_FAILED"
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
# A separate systemd unit, never a child of this script.
heartbeat start --dest "$root" --log logs/startup.log --log logs/tests.log --log logs/extract.log

# Run one worker, watch it and sync out/ every 60 seconds. Returns the worker's exit code.
run_stage() {
    local name=$1 log=$2 job
    shift 2
    heartbeat stage "$name"
    setsid nohup "$@" >>"$log" 2>&1 </dev/null &
    job=$!
    heartbeat pid "$job"
    while kill -0 "$job" 2>/dev/null; do
        if [ "$name" = extract ]; then sync_outputs || echo "Sync failed. Retry in 60 seconds."; fi
        # 60 seconds, but notice the end of the worker within 5.
        for _ in $(seq 1 12); do
            kill -0 "$job" 2>/dev/null || break
            sleep 5
        done
    done
    # A failed stage ends the run here, through finish.
    wait "$job"
}

# 1. Packages and GPU
for attempt in $(seq 1 90); do
    nvidia-smi && break
    sleep 10
done
python3 -m pip install --quiet timm==1.0.32 h5py pyyaml opencv-python-headless tifffile imagecodecs \
    pyarrow pandas pytest scipy
python3 -m pip uninstall --quiet -y torchaudio
python3 -c 'import torch; assert torch.cuda.is_available()'
python3 -m pip freeze > logs/environment.txt

# 2. The offline tests must pass here before anything in the staging area is read.
run_stage tests logs/tests.log python3 -B -m pytest -p no:dash -p no:cacheprovider -v test_phase4_extract_images.py
if [ "$(grep -c '::test_real_symlink.* PASSED' logs/tests.log)" -lt 3 ] || grep -q SKIPPED logs/tests.log; then
    echo "The Linux tests skipped something or did not run the real symlink tests."
    exit 65
fi

# 3. Unpack the two encoders into private scratch and hash the exact files that timm will load.
heartbeat stage weights
WORK=$(mktemp -d "$PWD/work.XXXXXXXX")
python3 -B - "$WORK" logs/weights.json <<'VERIFY_WEIGHTS'
import json
import sys

import phase4_extract_images as ex

ex.prepare_model_cache(sys.argv[1])
with open(sys.argv[2], "w", encoding="utf8") as f:
    json.dump(ex.verify_weights(sys.argv[1]), f, indent=2)
VERIFY_WEIGHTS

# Finished grids of an earlier VM. The extractor checks every digest before it reuses one.
for cohort in F1 F2; do
    mkdir -p "out/$cohort"
    gcloud storage rsync --recursive "$root/$cohort" "out/$cohort" || echo "Nothing restored from $cohort."
done
# An interrupted upload can leave a meta.json without its arrays. Redo that grid.
for meta in out/F?/*/meta.json; do
    [ -f "$meta" ] || continue
    grid=$(dirname "$meta")
    if [ ! -f "$grid/units.npz" ] || [ ! -f "$grid/embeddings.npz" ]; then rm -f "$meta"; fi
done

# 4. Extraction. It repeats the boundary preflight and the weight check before the first image.
run_stage extract logs/extract.log python3 -B -u phase4_extract_images.py --mode extract --cohort all \
    --out out --staging-root "$staging" --work "$WORK"
