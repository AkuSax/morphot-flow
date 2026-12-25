#!/bin/bash
set -euo pipefail
cd /opt/phase4
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# The extraction tests run without their own launcher, which needs a full checkout.
export PHASE4_ON_VM=1
export PYTORCH_ALLOC_CONF=expandable_segments:True
root=gs://agrosbio-morphot-data/experiments/phase4_blinded_predictions_v2
mkdir logs release
exec >logs/startup.log 2>&1
heartbeat() { bash vm_heartbeat.sh "$@" || echo "Heartbeat '$1' failed. The run continues."; }
sync_outputs() {
    timeout 900 gcloud storage rsync --recursive --exclude='.*\.tmp$' release "$root/runs/$vm_id"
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
        timeout 900 gcloud storage rsync --recursive logs "$root/runs/$vm_id/logs" && sync_outputs && synced=yes && break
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
        timeout 120 gcloud storage cp -q exit_status.json "$root/PREDICT_FAILED"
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
    http://metadata.google.internal/computeMetadata/v1/instance/id)
# A separate systemd unit, never a child of this script.
[[ "$vm_id" =~ ^[0-9]+$ ]] || exit 70
heartbeat start --dest "$root" --log logs/startup.log --log logs/tests.log --log logs/predict.log --log logs/pack.log \
    --log logs/parity.log --log logs/external.log --log logs/evidence.log --log logs/assemble.log

# Keep every command, one per line. execution.json records them.
record() { printf '%q ' "$@" >>logs/commands.log; echo >>logs/commands.log; }
# Run one worker, watch it and sync predictions every 60 seconds. Returns the worker's exit code.
run_stage() {
    local name=$1 log=$2 job
    shift 2
    record "$@"
    setsid nohup "$@" >>"$log" 2>&1 </dev/null &
    job=$!
    heartbeat pid "$job"
    heartbeat stage "$name"
    while kill -0 "$job" 2>/dev/null; do
        if [ "$name"  = predict ]; then sync_outputs || echo "Sync failed. Retry in 60 seconds."; fi
        # 60 seconds, but notice the end of the worker within 5.
        for _ in $(seq 1 12); do
            kill -0 "$job" 2>/dev/null || break
            sleep 5
        done
    done
    # A failed stage ends the run here, through finish.
    wait "$job"
    heartbeat pid "$$"
}

# The launcher verified predict_auth.json. Use only the signed content address.
heartbeat stage inputs
sha=$(python3 -B -c 'import json; print(json.load(open("predict_auth.json"))["bundle_sha256"])')
[[ "$sha" =~ ^[a-f0-9]{64}$ ]] || exit 65
gcloud storage cp "gs://agrosbio-morphot-data/experiments/phase4_milestone1/$sha.tar" bundle.tar
echo "$sha  bundle.tar" | sha256sum -c -
python3 -B - <<'UNPACK'
from pathlib import Path
import tarfile, shutil
with tarfile.open("bundle.tar", "r:") as archive:
    for item in archive:
        path = Path(item.name)
        if not path.parts or path.parts[0] not in {"code", "source", "release", "models"} or ".." in path.parts:
            raise ValueError("Invalid bundle member")
        if item.isdir():
            continue
        if not item.isfile() or item.name != path.as_posix():
            raise ValueError("Require regular files")
        path.parent.mkdir(parents=True, exist_ok=True)
        with archive.extractfile(item) as src, path.open("xb") as dst:
            shutil.copyfileobj(src, dst)
UNPACK
sha256sum -c code.sha256
for attempt in $(seq 1 90); do
    nvidia-smi && break
    sleep 10
done
install=(python3 -B -m pip install --require-hashes -r code/requirements.lock)
record "${install[@]}"
"${install[@]}"
python3 -B -m pip freeze > logs/environment.txt
# The exact boot image, for example projects/P/global/images/NAME-v20260101. It has no container digest.
image=$(curl -sf --retry 5 -H 'Metadata-Flavor: Google' \
    http://metadata.google.internal/computeMetadata/v1/instance/image)
base=$PWD
export PYTHONPATH="$base/code/partition_f"
python3 -B - <<'VERIFY'
import torch
import phase4_predict as p
import launch_phase4_predict_vm as vm
# Milestone 1, the catalogs, the panels and the grids must be the signed ones in these exact bytes.
vm.verify_prediction_auth("predict_auth.json", "coordinator.pem", "release")
gpu = torch.cuda.get_device_properties(0)
p.require(torch.cuda.device_count() == 1 and "A100" in gpu.name and gpu.total_memory >= 79 * 1024**3, "Need A100 80GB")
p.require(p.run.code_hash() == "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd", "Phase 3 code")
VERIFY
release=(python3 -B -u code/partition_f/phase4_release.py)
# Fail fast on the executing code. A failed or skipped test ends the run before any GPU work.
run_stage tests logs/tests.log "${release[@]}" evidence --folder code/partition_f --output logs/gate
run_stage stage logs/tests.log "${release[@]}" stage --release release
export PHASE4_EXTERNAL_CONFIG="$base/models/config.json"
# Run the target-device checks before downloading HEST. Recheck in the prediction process.
run_stage parity logs/parity.log python3 -B -u -c '
import phase4_predict as p
import phase4_external_models as models
from pathlib import Path
cfg = p.run.lock.load()
report = p.verify_gpu_parity(cfg, "cuda")
p.require(len(report["predictions"]) == 27, "Candidate parity")
active = models._get_adapters(roots=(Path("release"), Path("source"), Path("hest_bank")))
from stpath.model.encoder.spatial_transformer import Attention
layer = next(a for a in active["stpath"].model.modules() if isinstance(a, Attention))
errors = models.attention_parity(layer)
p.require(set(errors) == {"64","128","256"} and max(errors.values()) < 1e-5, "STPath parity")
p.images.write_json(Path("logs/parity.json"), dict(report, attention_errors=errors))
'
# Write external_models.json on this GPU. Prediction recomputes the same record and compares it.
run_stage external logs/external.log "${release[@]}" external --release release --source source --cache hest_bank
# Verify all 389 archives for replay. V2 retains 381 from gs://agrosbio-morphot-data/features/hest_visium_389/
run_stage pack logs/pack.log python3 -B -u code/partition_f/pack_hest_bank.py --source source --output hest_bank
run_stage predict logs/predict.log python3 -B -u -c 'import phase4_predict as p; p.main()' \
    --v2 --v2-protocol release/phase4_protocol_v2.json --source source --cache hest_bank --release release \
    --trusted-public-key coordinator.pem --adapters phase4_external_models --device cuda
# Test the frozen bytes again from the release root, with the bound IDs and the archived selection.
# The extraction tests read two older scripts beside the folder that holds them.
cp -r code/hest_cache code/molf_audit code/phase3_shootout .
run_stage evidence logs/evidence.log "${release[@]}" evidence --folder release --output release/evidence
# Write the five evidence files. This fails unless the complete unsigned V2 release verifies.
run_stage assemble logs/assemble.log "${release[@]}" assemble --release release --public-key coordinator.pem \
    --freeze logs/environment.txt --commands logs/commands.log --image "$image"
