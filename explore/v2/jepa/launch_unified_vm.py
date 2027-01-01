"""Dry-run-by-default GCP Spot VM launcher for Unified MorphoJEPA (`stp` and `hest` dev suites).

Follows `docs/GCP_COST_GUIDE.md` strictly:
- Runs on `--project=hande-519404` (`1055931643914-compute@developer.gserviceaccount.com`).
- Strictly Spot-only (`a2-highgpu-1g` 40 GB A100 or `g2-standard-8` L4), `us-central1-*`,
  100 GB `pd-balanced`, `--boot-disk-auto-delete`, `--max-run-duration`,
  `--instance-termination-action=DELETE`.
- Strictly limited to dev datasets (`stp-ncche-xenium` 16 slides OR `hest-381` dev folds 0-2).
  NEVER touches sealed cohorts or reserved folds.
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
    "explore/v2/jepa/hest_loader.py": HERE / "hest_loader.py",
    "explore/v2/jepa/zero_shot_baselines.py": HERE / "zero_shot_baselines.py",
    "explore/v2/jepa/zero_shot_model.py": HERE / "zero_shot_model.py",
    "explore/v2/jepa/stp_bench_jepa.py": HERE / "stp_bench_jepa.py",
    "explore/v2/jepa/stp_bench_jepa_v4.py": HERE / "stp_bench_jepa_v4.py",
    "explore/v2/jepa/unified_model.py": HERE / "unified_model.py",
    "explore/v2/jepa/run_unified_stp.py": HERE / "run_unified_stp.py",
    "explore/v2/jepa/run_unified_hest.py": HERE / "run_unified_hest.py",
    "explore/v2/phase3_shootout/metrics.py": REPO_ROOT / "explore/v2/phase3_shootout/metrics.py",
    "explore/v2/phase3_shootout/MANIFEST_V1.json": REPO_ROOT / "explore/v2/phase3_shootout/MANIFEST_V1.json",
    "explore/method.py": REPO_ROOT / "explore/method.py",
}

GPU_PRESETS: Dict[str, Dict[str, object]] = {
    "a100": {"machine_type": "a2-highgpu-1g", "approx_usd_hr": "~$1.10 spot"},
    "l4": {"machine_type": "g2-standard-8", "approx_usd_hr": "~$0.25 spot"},
}


def build_startup_script(
    benchmark: str,
    out_root: str,
    arm_seeds: str = "full_jepa:0,1,2;supervised_only:0,1,2;no_spatial:0;single_head:0;no_skip:0",
    hest_seeds: str = "0,1,2",
    hest_ablations: str = "masked_jepa,supervised_only",
    seed_baselines_from: str = "gs://agrosbio-morphot-data/experiments/jepa_zero_v2/out/baselines",
    epochs: int = 30,
    d_model: int = 512,
) -> str:
    if benchmark not in ("stp", "hest"):
        raise ValueError(f"Unknown benchmark: {benchmark}")
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:xz") as archive:
        for arcname, src in BUNDLE_FILES.items():
            payload = src.read_bytes()
            info = tarfile.TarInfo(arcname)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    blob = base64.b64encode(stream.getvalue()).decode("ascii")

    if benchmark == "stp":
        body = f"""
mkdir -p /data/stp_meta /data/stp_data/st /data/stp_data/emb /data/upstream_models
python3 -m pip install --quiet anndata h5py scipy

gcloud storage cp "{STP_META_GCS}/ids.csv" "{STP_META_GCS}/genes.json" /data/stp_meta/
python3 - <<'PY'
import csv, subprocess
ids = [r["sample_id"] for r in csv.DictReader(open("/data/stp_meta/ids.csv"))]
assert len(ids) == 16 and all(s.startswith("Xenium_") for s in ids), ids
urls = [f"{STP_ST_GCS}/{{s}}.h5ad" for s in ids]
subprocess.run(["gcloud", "storage", "cp", *urls, "/data/stp_data/st/"], check=True)
PY
gcloud storage rsync --recursive "{STP_FEAT_GCS}" /data/stp_data/emb
for m in LinearProb Path2Space DeepSpot TRIPLEX; do
  for f in 0 1 2 3 4; do
    mkdir -p "/data/upstream_models/${{m}}/fold${{f}}/test_slides"
    gcloud storage rsync --recursive "{STP_MODELS_GCS}/${{m}}/fold${{f}}/test_slides" "/data/upstream_models/${{m}}/fold${{f}}/test_slides" || true
  done
done

gcloud storage rsync --recursive "{out_root}/out/done" /opt/morphot-unified/out/done || true
gcloud storage rsync --recursive "{out_root}/out/preds" /opt/morphot-unified/out/preds || true
gcloud storage rsync --recursive "{out_root}/out/weights" /opt/morphot-unified/out/weights || true

(while true; do sleep 60; gcloud storage rsync --recursive /opt/morphot-unified/out/done "{out_root}/out/done" || true; gcloud storage rsync --recursive /opt/morphot-unified/out/preds "{out_root}/out/preds" || true; gcloud storage rsync --recursive /opt/morphot-unified/out/weights "{out_root}/out/weights" || true; gcloud storage cp /opt/morphot-unified/logs/startup.log "{out_root}/logs/startup.log" || true; done) &
SYNC_PID=$!

python3 -u -m explore.v2.jepa.run_unified_stp \\
  --mode ncche_xenium \\
  --data-dir /data/stp_data \\
  --meta-dir /data/stp_meta \\
  --upstream-models-dir /data/upstream_models \\
  --out /opt/morphot-unified/out \\
  --arm-seeds "{arm_seeds}" \\
  --epochs {int(epochs)} \\
  --batch-size 256 \\
  --lr 3e-4 \\
  --d-model {int(d_model)} \\
  --device cuda

kill "$SYNC_PID" 2>/dev/null || true
"""
    else:
        src = seed_baselines_from.rstrip("/")
        seed_cmd = (
            f'mkdir -p /opt/morphot-unified/out/baselines\n'
            f'gcloud storage cp "{src}/fold*.pt" /opt/morphot-unified/out/baselines/ || true\n'
            if src
            else ""
        )
        body = f"""
python3 -m pip install --quiet anndata gcsfs scipy

{seed_cmd}gcloud storage rsync --recursive "{out_root}/out/done" /opt/morphot-unified/out/done || true
gcloud storage rsync --recursive "{out_root}/out/baselines" /opt/morphot-unified/out/baselines || true
gcloud storage rsync --recursive "{out_root}/out/weights" /opt/morphot-unified/out/weights || true

(while true; do sleep 60; gcloud storage rsync --recursive /opt/morphot-unified/out/done "{out_root}/out/done" || true; gcloud storage rsync --recursive /opt/morphot-unified/out/baselines "{out_root}/out/baselines" || true; gcloud storage rsync --recursive /opt/morphot-unified/out/weights "{out_root}/out/weights" || true; gcloud storage cp /opt/morphot-unified/logs/startup.log "{out_root}/logs/startup.log" || true; done) &
SYNC_PID=$!

python3 -u -m explore.v2.jepa.run_unified_hest \\
  --mode dev \\
  --out /opt/morphot-unified/out \\
  --epochs {int(epochs)} \\
  --steps-per-epoch 200 \\
  --oof-folds 2 \\
  --oof-epochs 10 \\
  --d-model {int(d_model)} \\
  --seeds "{hest_seeds}" \\
  --ablations "{hest_ablations}" \\
  --device cuda

kill "$SYNC_PID" 2>/dev/null || true
"""

    script = f"""#!/bin/bash
set -euo pipefail
mkdir -p /opt/morphot-unified/out /opt/morphot-unified/logs
cd /opt/morphot-unified
base64 -d <<'PAYLOAD' | tar xJ
{blob}
PAYLOAD

exec >/opt/morphot-unified/logs/startup.log 2>&1
finish() {{
  rc=$?
  set +e
  gcloud storage rsync --recursive /opt/morphot-unified/out "{out_root}/out" || true
  gcloud storage rsync --recursive /opt/morphot-unified/logs "{out_root}/logs" || true
  printf '{{"rc":%d}}\\n' "$rc" > /opt/morphot-unified/exit_status.json
  gcloud storage cp /opt/morphot-unified/exit_status.json "{out_root}/exit_status.json" || true
  shutdown -h now
}}
trap finish EXIT

for i in $(seq 1 60); do nvidia-smi && break; sleep 10; done
export PYTHONPATH=/opt/morphot-unified
export PYTORCH_ALLOC_CONF=expandable_segments:True
{body}
"""
    if len(script) >= 256 * 1024:
        raise ValueError(f"Startup script exceeds GCE 256 KiB metadata limit ({len(script)} bytes)")
    return script


def build_gcloud_command(
    gpu: str = "a100",
    zone: str = "us-central1-f",
    vm_name: str = "morphot-unified-gpu",
    max_duration: str = "3h",
    startup_script_path: str = "/tmp/unified_startup.sh",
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
        "--provisioning-model=SPOT",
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
    parser = argparse.ArgumentParser(description="Dry-run-by-default Unified MorphoJEPA Spot launcher")
    parser.add_argument("--benchmark", choices=["stp", "hest"], required=True)
    parser.add_argument("--gpu", choices=sorted(GPU_PRESETS.keys()), default="a100")
    parser.add_argument("--zone", choices=["us-central1-" + z for z in "abcf"], default="us-central1-f")
    parser.add_argument("--vm-name", type=str, default=None)
    parser.add_argument("--out-root", type=str, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=512)
    parser.add_argument(
        "--arm-seeds",
        type=str,
        default="full_jepa:0,1,2;supervised_only:0,1,2;no_spatial:0;single_head:0;no_skip:0",
    )
    parser.add_argument("--hest-seeds", type=str, default="0,1,2")
    parser.add_argument("--hest-ablations", type=str, default="masked_jepa,supervised_only")
    parser.add_argument(
        "--seed-baselines-from",
        type=str,
        default="gs://agrosbio-morphot-data/experiments/jepa_zero_v2/out/baselines",
    )
    parser.add_argument("--max-duration", type=str, default="3h")
    parser.add_argument("--board-person", type=str, default="bnovey")
    parser.add_argument("--board-question", type=str, default="")
    parser.add_argument("--launch", action="store_true")
    args = parser.parse_args(argv)

    vm_name = args.vm_name or f"morphot-unified-{args.benchmark}"
    out_root = args.out_root or f"gs://agrosbio-morphot-data/experiments/morpho_jepa_unified_{args.benchmark}"
    epochs = args.epochs or (30 if args.benchmark == "stp" else 20)

    gcloud = shutil.which("gcloud") or "gcloud"
    script_text = build_startup_script(
        benchmark=args.benchmark,
        out_root=out_root,
        arm_seeds=args.arm_seeds,
        hest_seeds=args.hest_seeds,
        hest_ablations=args.hest_ablations,
        seed_baselines_from=args.seed_baselines_from,
        epochs=epochs,
        d_model=args.d_model,
    )
    with tempfile.TemporaryDirectory() as tmp:
        script_path = Path(tmp) / "startup.sh"
        script_path.write_bytes(script_text.encode("utf-8"))
        cmd = build_gcloud_command(
            gpu=args.gpu,
            zone=args.zone,
            vm_name=vm_name,
            max_duration=args.max_duration,
            startup_script_path=str(script_path),
            gcloud=gcloud,
            board_person=args.board_person,
            board_question=args.board_question,
        )
        if not args.launch:
            print(f"[DRY RUN] Benchmark={args.benchmark}, Project={PROJECT}, GPU={args.gpu} ({GPU_PRESETS[args.gpu]['approx_usd_hr']})")
            print(f"[DRY RUN] Output={out_root}")
            print(f"[DRY RUN] Startup bundle size: {len(script_text)} bytes (<256 KiB limit)")
            print("  " + " \\\n    ".join(cmd))
            return 0
        res = subprocess.run(cmd, check=False)
        return int(res.returncode)


if __name__ == "__main__":
    sys.exit(main())
