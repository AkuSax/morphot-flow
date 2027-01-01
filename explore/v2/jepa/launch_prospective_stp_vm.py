"""Dry-run-by-default GCP Spot VM launcher for Locked Prospective Multi-Organ STP-Bench.

Follows `docs/GCP_COST_GUIDE.md` & `PROSPECTIVE_STP_PROTOCOL.md` strictly:
- Runs on `--project=hande-519404` (`1055931643914-compute@developer.gserviceaccount.com`).
- Strictly Spot-only (`a2-highgpu-1g` 40 GB A100 or `g2-standard-8` L4), `us-central1-*`,
  100 GB `pd-balanced`, `--boot-disk-auto-delete`, `--max-run-duration`,
  `--instance-termination-action=DELETE`.
- Fetches offline `UNI2-h` weights from `gs://agrosbio-morphot-data/models/encoders_v1/uni2h/`
  ($0 egress, zero HF token needed) and ONLY the specified authorized cohort's `patches/*.h5`
  & `st/*.h5ad` files listed in its pinned `ids.csv`.
- Strictly blocks `gse250346`.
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

STP_ROOT_GCS = "gs://agrosbio-morphot-data/external/stpbench_3f552ae"
UNI2H_GCS = "gs://agrosbio-morphot-data/models/encoders_v1/uni2h"

ALLOWED_COHORTS = ("snu/GBM", "ncche/visium", "wustl/BRCA", "wustl/PDAC", "lausanne/breast_xenium")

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
    "explore/v2/jepa/unified_model.py": HERE / "unified_model.py",
    "explore/v2/jepa/run_unified_stp.py": HERE / "run_unified_stp.py",
    "explore/v2/jepa/run_prospective_stp.py": HERE / "run_prospective_stp.py",
    "explore/v2/phase3_shootout/metrics.py": REPO_ROOT / "explore/v2/phase3_shootout/metrics.py",
    "explore/method.py": REPO_ROOT / "explore/method.py",
}

GPU_PRESETS: Dict[str, Dict[str, object]] = {
    "a100": {"machine_type": "a2-highgpu-1g", "approx_usd_hr": "~$1.10 spot"},
    "l4": {"machine_type": "g2-standard-8", "approx_usd_hr": "~$0.25 spot"},
}


def cohort_slug(cohort: str) -> str:
    return cohort.lower().replace("/", "_")


def build_startup_script(
    cohort: str,
    out_root: str,
    jepa_seeds: str = "0,1,2",
    baselines: str = "LinearProb,Path2Space,DeepSpot,TRIPLEX-UNI2h",
    gene_set: str = "hmhvg_1000",
    epochs: int = 30,
) -> str:
    if cohort not in ALLOWED_COHORTS:
        raise ValueError(f"Cohort {cohort!r} not in allowed list {ALLOWED_COHORTS}")
    if "gse250346" in cohort.lower():
        raise PermissionError("Strictly sealed cohort blocked")

    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:xz") as archive:
        for arcname, src in BUNDLE_FILES.items():
            payload = src.read_bytes()
            info = tarfile.TarInfo(arcname)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    blob = base64.b64encode(stream.getvalue()).decode("ascii")

    meta_gcs = f"{STP_ROOT_GCS}/_code_a8b4097/input/{cohort}"
    script = f"""#!/bin/bash
set -euo pipefail
mkdir -p /opt/morphot-prosp/out /opt/morphot-prosp/logs /data/stp_meta /data/stp_data/patches /data/stp_data/st /data/stp_data/emb /data/uni2h
cd /opt/morphot-prosp
base64 -d <<'PAYLOAD' | tar xJ
{blob}
PAYLOAD

exec >/opt/morphot-prosp/logs/startup.log 2>&1
finish() {{
  rc=$?
  set +e
  gcloud storage rsync --recursive /opt/morphot-prosp/out "{out_root}/out" || true
  gcloud storage rsync --recursive /opt/morphot-prosp/logs "{out_root}/logs" || true
  gcloud storage rsync --recursive /data/stp_data/emb "{out_root}/features/emb" || true
  printf '{{"rc":%d}}\\n' "$rc" > /opt/morphot-prosp/exit_status.json
  gcloud storage cp /opt/morphot-prosp/exit_status.json "{out_root}/exit_status.json" || true
  shutdown -h now
}}
trap finish EXIT

for i in $(seq 1 60); do nvidia-smi && break; sleep 10; done
python3 -m pip install --quiet anndata h5py scipy timm
export PYTHONPATH=/opt/morphot-prosp
export PYTORCH_ALLOC_CONF=expandable_segments:True

# 1. Fetch pinned cohort metadata & offline UNI2-h weights ($0 same-region egress)
gcloud storage cp "{meta_gcs}/ids.csv" "{meta_gcs}/genes.json" /data/stp_meta/
gcloud storage rsync --recursive "{UNI2H_GCS}" /data/uni2h

# 2. Resume any previously extracted UNI2-h features & checkpoints from GCS
gcloud storage rsync --recursive "{out_root}/features/emb" /data/stp_data/emb || true
gcloud storage rsync --recursive "{out_root}/out/done" /opt/morphot-prosp/out/done || true
gcloud storage rsync --recursive "{out_root}/out/preds" /opt/morphot-prosp/out/preds || true

# 3. Fetch ONLY the sample_ids listed in pinned ids.csv for this cohort (st up front; patches stream 1-by-1 during extraction to keep disk <5 GB)
python3 - <<'PY'
import csv, subprocess
ids = [r["sample_id"] for r in csv.DictReader(open("/data/stp_meta/ids.csv", encoding="utf-8-sig"))]
assert len(ids) > 0 and all("gse250346" not in s.lower() for s in ids)
st_urls = [f"{STP_ROOT_GCS}/st/{{s}}.h5ad" for s in ids]
subprocess.run(["gcloud", "storage", "cp", *st_urls, "/data/stp_data/st/"], check=True)
print(f"Fetched {{len(ids)}} st files (patches will stream 1-by-1 and unlink after extraction)", flush=True)
PY

# Background sync every 60s so Spot preemption preserves extracted features & finished folds
(while true; do sleep 60; gcloud storage rsync --recursive /data/stp_data/emb "{out_root}/features/emb" || true; gcloud storage rsync --recursive /opt/morphot-prosp/out/done "{out_root}/out/done" || true; gcloud storage rsync --recursive /opt/morphot-prosp/out/preds "{out_root}/out/preds" || true; gcloud storage cp /opt/morphot-prosp/logs/startup.log "{out_root}/logs/startup.log" || true; done) &
SYNC_PID=$!

python3 -u -m explore.v2.jepa.run_prospective_stp \\
  --cohort "{cohort}" \\
  --data-dir /data/stp_data \\
  --meta-dir /data/stp_meta \\
  --uni2h-dir /data/uni2h \\
  --patches-gcs "{STP_ROOT_GCS}/patches" \\
  --gene-set "{gene_set}" \\
  --jepa-seeds "{jepa_seeds}" \\
  --baselines "{baselines}" \\
  --epochs {int(epochs)} \\
  --out /opt/morphot-prosp/out \\
  --device cuda

kill "$SYNC_PID" 2>/dev/null || true
"""
    if len(script) >= 256 * 1024:
        raise ValueError(f"Startup script exceeds GCE 256 KiB metadata limit ({len(script)} bytes)")
    return script


def build_gcloud_command(
    gpu: str = "a100",
    zone: str = "us-central1-f",
    vm_name: str = "morphot-prosp-stp",
    max_duration: str = "3h",
    startup_script_path: str = "/tmp/prosp_stp_startup.sh",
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
    parser = argparse.ArgumentParser(description="Dry-run-by-default Locked Prospective STP-Bench Launcher")
    parser.add_argument("--cohort", choices=ALLOWED_COHORTS, required=True)
    parser.add_argument("--gpu", choices=sorted(GPU_PRESETS.keys()), default="a100")
    parser.add_argument("--zone", choices=["us-central1-" + z for z in "abcf"], default="us-central1-f")
    parser.add_argument("--vm-name", type=str, default=None)
    parser.add_argument("--out-root", type=str, default=None)
    parser.add_argument("--jepa-seeds", type=str, default="0,1,2")
    parser.add_argument("--baselines", type=str, default="LinearProb,Path2Space,DeepSpot,TRIPLEX-UNI2h")
    parser.add_argument("--gene-set", type=str, default="hmhvg_1000")
    parser.add_argument("--epochs", type=int, default=30)
    parser.add_argument("--max-duration", type=str, default="3h")
    parser.add_argument("--board-person", type=str, default="bnovey")
    parser.add_argument("--board-question", type=str, default="")
    parser.add_argument("--launch", action="store_true")
    args = parser.parse_args(argv)

    slug = cohort_slug(args.cohort)
    vm_name = args.vm_name or f"morphot-prosp-{slug.replace('_', '-')}"
    out_root = args.out_root or f"gs://agrosbio-morphot-data/experiments/prospective_stp_{slug}"

    gcloud = shutil.which("gcloud") or "gcloud"
    script_text = build_startup_script(
        cohort=args.cohort,
        out_root=out_root,
        jepa_seeds=args.jepa_seeds,
        baselines=args.baselines,
        gene_set=args.gene_set,
        epochs=args.epochs,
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
            print(f"[DRY RUN] Cohort={args.cohort}, Project={PROJECT}, GPU={args.gpu} ({GPU_PRESETS[args.gpu]['approx_usd_hr']})")
            print(f"[DRY RUN] Output={out_root}")
            print(f"[DRY RUN] Startup bundle size: {len(script_text)} bytes (<256 KiB limit)")
            print("  " + " \\\n    ".join(cmd))
            return 0
        res = subprocess.run(cmd, check=False)
        return int(res.returncode)


if __name__ == "__main__":
    sys.exit(main())
