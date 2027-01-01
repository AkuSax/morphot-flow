"""Dry-run-by-default GCP Spot VM launcher for JEPA-Zero on Official STP-Bench (`ncche/xenium`).

Follows `docs/GCP_COST_GUIDE.md` strictly:
- Runs on `--project=hande-519404` (`1055931643914-compute@developer.gserviceaccount.com`).
- Downloads ONLY the 16 `stp-ncche-xenium` development slides listed in pinned `ids.csv`
  (zero access to held-out `ncche/visium`, `snu/GBM`, `wustl`, or sealed cohorts).
- Reuses precomputed `UNI2-h` features (`global`, `target`, `neighbor` — 7.77 GiB total) from
  `gs://agrosbio-morphot-data/experiments/icml_stp_neural/features/` ($0 same-region egress).
- Spot GPU + 100 GB `pd-balanced` + `--boot-disk-auto-delete` + `--max-run-duration=2h` +
  `--instance-termination-action=DELETE`.

SAFETY: Prints dry-run command by default. NEVER creates a VM without `--launch`
and explicit owner approval (`AGENTS.md`).
"""

from __future__ import annotations

import argparse
import base64
import io
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path
from typing import Dict, List, Sequence

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
PROJECT = "hande-519404"
OUT_ROOT = "gs://agrosbio-morphot-data/experiments/jepa_stp_ncche_xenium_v4"
SERVICE_ACCOUNT = "1055931643914-compute@developer.gserviceaccount.com"

STP_META_GCS = "gs://agrosbio-morphot-data/external/stpbench_3f552ae/_code_a8b4097/input/ncche/xenium"
STP_ST_GCS = "gs://agrosbio-morphot-data/external/stpbench_3f552ae/st"
STP_FEAT_GCS = "gs://agrosbio-morphot-data/experiments/icml_stp_neural/features/emb"
STP_MODELS_GCS = "gs://agrosbio-morphot-data/experiments/icml_stp_neural/models"

BUNDLE_FILES: Dict[str, Path] = {
    "explore/v2/jepa/__init__.py": HERE / "__init__.py",
    "explore/v2/jepa/losses.py": HERE / "losses.py",
    "explore/v2/jepa/masking.py": HERE / "masking.py",
    "explore/v2/jepa/model.py": HERE / "model.py",
    "explore/v2/jepa/train.py": HERE / "train.py",
    "explore/v2/jepa/eval_bridge.py": HERE / "eval_bridge.py",
    "explore/v2/jepa/zero_shot_baselines.py": HERE / "zero_shot_baselines.py",
    "explore/v2/jepa/zero_shot_model.py": HERE / "zero_shot_model.py",
    "explore/v2/jepa/stp_bench_jepa.py": HERE / "stp_bench_jepa.py",
    "explore/v2/jepa/stp_bench_jepa_v4.py": HERE / "stp_bench_jepa_v4.py",
    "explore/v2/phase3_shootout/metrics.py": REPO_ROOT / "explore/v2/phase3_shootout/metrics.py",
    "explore/method.py": REPO_ROOT / "explore/method.py",
}

GPU_PRESETS: Dict[str, Dict[str, object]] = {
    "a100": {
        "machine_type": "a2-highgpu-1g",
        "extra_flags": [],
        "approx_usd_hr": "~$1.10 spot",
    },
    "l4": {
        "machine_type": "g2-standard-8",
        "extra_flags": [],
        "approx_usd_hr": "~$0.25 spot",
    },
}


def build_startup_script(
    out_root: str = OUT_ROOT,
    epochs: int = 35,
    d_model: int = 512,
    seeds: str = "0",
    ablations: str = "jepa_sadl,supervised_only",
    runner: str = "v4",
) -> str:
    runner_mod = "explore.v2.jepa.stp_bench_jepa_v4" if runner == "v4" else "explore.v2.jepa.stp_bench_jepa"
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:xz") as archive:
        for arcname, src in BUNDLE_FILES.items():
            payload = src.read_bytes()
            info = tarfile.TarInfo(arcname)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    blob = base64.b64encode(stream.getvalue()).decode("ascii")

    script = f"""#!/bin/bash
set -euo pipefail
mkdir -p /opt/morphot-stp/out /opt/morphot-stp/logs /data/stp_meta /data/stp_data/st /data/stp_data/emb /data/upstream_models
cd /opt/morphot-stp
base64 -d <<'PAYLOAD' | tar xJ
{blob}
PAYLOAD

exec >/opt/morphot-stp/logs/startup.log 2>&1
finish() {{
  rc=$?
  set +e
  gcloud storage rsync --recursive /opt/morphot-stp/out "{out_root}/out" || true
  gcloud storage rsync --recursive /opt/morphot-stp/logs "{out_root}/logs" || true
  printf '{{"rc":%d}}\\n' "$rc" > /opt/morphot-stp/exit_status.json
  gcloud storage cp /opt/morphot-stp/exit_status.json "{out_root}/exit_status.json" || true
  shutdown -h now
}}
trap finish EXIT

for i in $(seq 1 60); do nvidia-smi && break; sleep 10; done
python3 -m pip install --quiet anndata h5py scipy
export PYTHONPATH=/opt/morphot-stp
export PYTORCH_ALLOC_CONF=expandable_segments:True

# 1. Fetch pinned official ncche/xenium split & gene files (SHA-256 verified in Python)
gcloud storage cp "{STP_META_GCS}/ids.csv" "{STP_META_GCS}/genes.json" /data/stp_meta/

# 2. Fetch ONLY the 16 ncche/xenium dev ST files listed in ids.csv (never touch held-out cohorts!)
python3 - <<'PY'
import csv, subprocess
ids = [r["sample_id"] for r in csv.DictReader(open("/data/stp_meta/ids.csv"))]
assert len(ids) == 16 and all(s.startswith("Xenium_") for s in ids), ids
urls = [f"{STP_ST_GCS}/{{s}}.h5ad" for s in ids]
subprocess.run(["gcloud", "storage", "cp", *urls, "/data/stp_data/st/"], check=True)
PY

# 3. Fetch precomputed UNI2-h multi-scale features for the 16 lung slides (7.77 GiB, $0 egress)
gcloud storage rsync --recursive "{STP_FEAT_GCS}" /data/stp_data/emb

# 4. Fetch saved official upstream test-slide predictions for identical density-audit table
for m in LinearProb Path2Space DeepSpot TRIPLEX; do
  for f in 0 1 2 3 4; do
    mkdir -p "/data/upstream_models/${{m}}/fold${{f}}/test_slides"
    gcloud storage rsync --recursive "{STP_MODELS_GCS}/${{m}}/fold${{f}}/test_slides" "/data/upstream_models/${{m}}/fold${{f}}/test_slides" || true
  done
done

# Pull any prior Spot checkpoints to resume cleanly
gcloud storage rsync --recursive "{out_root}/out/done" /opt/morphot-stp/out/done || true
gcloud storage rsync --recursive "{out_root}/out/preds" /opt/morphot-stp/out/preds || true
gcloud storage rsync --recursive "{out_root}/out/weights" /opt/morphot-stp/out/weights || true

# Background sync loop every 60s
(while true; do sleep 60; gcloud storage rsync --recursive /opt/morphot-stp/out/done "{out_root}/out/done" || true; gcloud storage rsync --recursive /opt/morphot-stp/out/preds "{out_root}/out/preds" || true; gcloud storage rsync --recursive /opt/morphot-stp/out/weights "{out_root}/out/weights" || true; gcloud storage cp /opt/morphot-stp/logs/startup.log "{out_root}/logs/startup.log" || true; done) &
SYNC_PID=$!

python3 -u -m {runner_mod} \\
  --mode ncche_xenium \\
  --data-dir /data/stp_data \\
  --meta-dir /data/stp_meta \\
  --upstream-models-dir /data/upstream_models \\
  --out /opt/morphot-stp/out \\
  --epochs {int(epochs)} \\
  --d-model {int(d_model)} \\
  --seeds "{seeds}" \\
  --ablations "{ablations}" \\
  --device cuda

kill "$SYNC_PID" 2>/dev/null || true
"""
    if len(script) >= 256 * 1024:
        raise ValueError(f"Startup script exceeds GCE 256 KiB metadata limit ({len(script)} bytes)")
    return script


def build_gcloud_command(
    gpu: str = "a100",
    zone: str = "us-central1-c",
    spot: bool = True,
    vm_name: str = "morphot-jepa-stp-gpu",
    max_duration: str = "2h",
    startup_script_path: str = "/tmp/stp_jepa_startup.sh",
    gcloud: str = "gcloud",
    board_person: str = "bnovey",
    board_question: str = "",
) -> List[str]:
    if not vm_name.startswith("morphot-"):
        raise ValueError("All VMs must be named morphot-*")
    if not zone.startswith("us-central1-"):
        raise ValueError("Use us-central1 zones for $0 GCS egress")
    preset = GPU_PRESETS[gpu]
    cmd = [
        gcloud,
        "compute",
        "instances",
        "create",
        vm_name,
        "--project=" + PROJECT,
        "--zone=" + zone,
        "--machine-type=" + str(preset["machine_type"]),
        *list(preset["extra_flags"]),
        "--provisioning-model=" + ("SPOT" if spot else "STANDARD"),
        "--maintenance-policy=TERMINATE",
        "--no-restart-on-failure",
        "--max-run-duration=" + max_duration,
        "--instance-termination-action=DELETE",
        "--boot-disk-auto-delete",
        "--boot-disk-size=100GB",
        "--boot-disk-type=pd-balanced",
        "--image-project=deeplearning-platform-release",
        "--image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580",
        "--service-account=" + SERVICE_ACCOUNT,
        "--scopes=https://www.googleapis.com/auth/devstorage.read_write",
        "--metadata=install-nvidia-driver=True",
        "--metadata-from-file=startup-script=" + startup_script_path,
    ]
    labels = []
    if board_person:
        labels.append(f"board-person={board_person.lower()}")
    if board_question:
        labels.append(f"board-question={board_question.lower()}")
    if labels:
        cmd.append("--labels=" + ",".join(labels))
    return cmd


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Dry-run-by-default JEPA-Zero STP-Bench launcher")
    parser.add_argument("--gpu", choices=sorted(GPU_PRESETS.keys()), default="a100")
    parser.add_argument("--zone", choices=["us-central1-" + z for z in "abcf"], default="us-central1-c")
    parser.add_argument("--vm-name", type=str, default="morphot-jepa-stp-gpu")
    parser.add_argument("--epochs", type=int, default=35)
    parser.add_argument("--d-model", type=int, default=512)
    parser.add_argument("--runner", choices=["v3", "v4"], default="v4")
    parser.add_argument("--seeds", type=str, default="0")
    parser.add_argument("--ablations", type=str, default="jepa_sadl,supervised_only")
    parser.add_argument("--max-duration", type=str, default="2h")
    parser.add_argument("--out-root", type=str, default=OUT_ROOT)
    parser.add_argument("--board-person", type=str, default="bnovey")
    parser.add_argument("--board-question", type=str, default="")
    parser.add_argument("--launch", action="store_true")
    args = parser.parse_args(argv)

    gcloud = shutil.which("gcloud") or "gcloud"
    script_text = build_startup_script(
        out_root=args.out_root,
        epochs=args.epochs,
        d_model=args.d_model,
        seeds=args.seeds,
        ablations=args.ablations,
        runner=args.runner,
    )
    with tempfile.TemporaryDirectory() as tmp:
        script_path = Path(tmp) / "startup.sh"
        script_path.write_bytes(script_text.encode("utf-8"))
        cmd = build_gcloud_command(
            gpu=args.gpu,
            zone=args.zone,
            spot=True,
            vm_name=args.vm_name,
            max_duration=args.max_duration,
            startup_script_path=str(script_path),
            gcloud=gcloud,
            board_person=args.board_person,
            board_question=args.board_question,
        )
        if not args.launch:
            print(f"[DRY RUN] Project={PROJECT}, GPU={args.gpu} ({GPU_PRESETS[args.gpu]['approx_usd_hr']}), Spot=True")
            print(f"[DRY RUN] Output={args.out_root}")
            print(f"[DRY RUN] Startup bundle size: {len(script_text)} bytes (<256 KiB limit)")
            print("  " + " \\\n    ".join(cmd))
            return 0
        res = subprocess.run(cmd, check=False)
        return int(res.returncode)


if __name__ == "__main__":
    sys.exit(main())
