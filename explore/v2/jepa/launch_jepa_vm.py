"""Dry-run-by-default GCP launcher for Phase 1 Multimodal Spatial JEPA (cheap L4 / T4 GPUs).

Because UNI2-h features are already cached (no ViT-H image pass), training a
compact Spatial Transformer on ~294 HEST Visium dev slides needs only ~2-4 GB VRAM:
- Default: `l4`  -> g2-standard-8 (1x NVIDIA L4 24 GB, ~$0.85/hr standard, ~$0.25/hr --spot)
- Option:  `t4`  -> n1-standard-8 + 1x NVIDIA T4 16 GB (~$0.55/hr standard, ~$0.18/hr --spot)
- Option:  `a100`-> a2-highgpu-1g (1x A100 40 GB)

SAFETY: Prints dry-run command by default. NEVER creates a VM without `--launch`
and explicit owner approval (AGENTS.md).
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
PROJECT = "agrosbio"
OUT_ROOT = "gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean"
SERVICE_ACCOUNT = "784323310453-compute@developer.gserviceaccount.com"

# Exact self-contained files bundled onto the VM (read-only copies of metrics & SlideCal).
BUNDLE_FILES: Dict[str, Path] = {
    "explore/v2/jepa/__init__.py": HERE / "__init__.py",
    "explore/v2/jepa/losses.py": HERE / "losses.py",
    "explore/v2/jepa/masking.py": HERE / "masking.py",
    "explore/v2/jepa/model.py": HERE / "model.py",
    "explore/v2/jepa/train.py": HERE / "train.py",
    "explore/v2/jepa/eval_bridge.py": HERE / "eval_bridge.py",
    "explore/v2/jepa/hest_loader.py": HERE / "hest_loader.py",
    "explore/v2/jepa/run_phase1.py": HERE / "run_phase1.py",
    "explore/v2/phase3_shootout/metrics.py": REPO_ROOT / "explore/v2/phase3_shootout/metrics.py",
    "explore/v2/phase3_shootout/MANIFEST_V1.json": REPO_ROOT / "explore/v2/phase3_shootout/MANIFEST_V1.json",
    "explore/method.py": REPO_ROOT / "explore/method.py",
}

GPU_PRESETS: Dict[str, Dict[str, object]] = {
    "l4": {
        "machine_type": "g2-standard-8",
        "extra_flags": [],
        "approx_usd_hr": "0.85 standard / ~0.25 spot",
    },
    "t4": {
        "machine_type": "n1-standard-8",
        "extra_flags": ["--accelerator=type=nvidia-tesla-t4,count=1"],
        "approx_usd_hr": "0.55 standard / ~0.18 spot",
    },
    "a100": {
        "machine_type": "a2-highgpu-1g",
        "extra_flags": [],
        "approx_usd_hr": "3.67 standard / ~1.10 spot",
    },
}


def build_startup_script(
    out_root: str = OUT_ROOT,
    epochs: int = 20,
    d_model: int = 256,
    seeds: str = "0,1,2",
    ablations: str = "jepa_sadl,jepa_sigreg_only,supervised_only",
) -> str:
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
mkdir -p /opt/morphot-jepa/out /opt/morphot-jepa/logs
cd /opt/morphot-jepa
base64 -d <<'PAYLOAD' | tar xJ
{blob}
PAYLOAD

exec >/opt/morphot-jepa/logs/startup.log 2>&1
finish() {{
  rc=$?
  set +e
  gcloud storage rsync --recursive /opt/morphot-jepa/out "{out_root}/out" || true
  gcloud storage rsync --recursive /opt/morphot-jepa/logs "{out_root}/logs" || true
  printf '{{"rc":%d}}\\n' "$rc" > /opt/morphot-jepa/exit_status.json
  gcloud storage cp /opt/morphot-jepa/exit_status.json "{out_root}/exit_status.json" || true
  shutdown -h now
}}
trap finish EXIT

for i in $(seq 1 60); do nvidia-smi && break; sleep 10; done
python3 -m pip install --quiet anndata gcsfs scipy
export PYTHONPATH=/opt/morphot-jepa
export PYTORCH_ALLOC_CONF=expandable_segments:True

# Pull any prior Spot checkpoints, cached baselines, and weights to resume cleanly
gcloud storage rsync --recursive "{out_root}/out/done" /opt/morphot-jepa/out/done || true
gcloud storage rsync --recursive "{out_root}/out/baselines" /opt/morphot-jepa/out/baselines || true
gcloud storage rsync --recursive "{out_root}/out/weights" /opt/morphot-jepa/out/weights || true

# Background sync loop every 60s so Spot preemption loses at most one checkpoint & logs stay live
(while true; do sleep 60; gcloud storage rsync --recursive /opt/morphot-jepa/out/done "{out_root}/out/done" || true; gcloud storage rsync --recursive /opt/morphot-jepa/out/baselines "{out_root}/out/baselines" || true; gcloud storage rsync --recursive /opt/morphot-jepa/out/weights "{out_root}/out/weights" || true; gcloud storage cp /opt/morphot-jepa/logs/startup.log "{out_root}/logs/startup.log" || true; done) &
SYNC_PID=$!

python3 -u -m explore.v2.jepa.run_phase1 \\
  --mode dev \\
  --out /opt/morphot-jepa/out \\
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
    gpu: str = "l4",
    zone: str = "us-central1-a",
    spot: bool = True,
    vm_name: str = "morphot-jepa-p1-gpu",
    max_duration: str = "6h",
    startup_script_path: str = "/tmp/jepa_startup.sh",
    gcloud: str = "gcloud",
    board_person: str = "bnovey",
    board_question: str = "",
) -> List[str]:
    if not vm_name.startswith("morphot-"):
        raise ValueError("All VMs must be named morphot-* (DATA_STORAGE.md rule 2)")
    if not zone.startswith("us-central1-"):
        raise ValueError("Use us-central1 zones for $0 GCS egress (DATA_STORAGE.md rule 1)")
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
    parser = argparse.ArgumentParser(description="Dry-run-by-default Phase 1 JEPA VM launcher")
    parser.add_argument("--gpu", choices=sorted(GPU_PRESETS.keys()), default="l4")
    parser.add_argument("--zone", choices=["us-central1-" + z for z in "abcf"], default="us-central1-a")
    parser.add_argument("--spot", action="store_true", default=True, help="Use cheaper Spot VM (default)")
    parser.add_argument("--standard", action="store_true", help="Use on-demand STANDARD provisioning")
    parser.add_argument("--epochs", type=int, default=20)
    parser.add_argument("--d-model", type=int, default=256)
    parser.add_argument("--seeds", type=str, default="0,1,2")
    parser.add_argument("--ablations", type=str, default="jepa_sadl,supervised_only")
    parser.add_argument("--max-duration", type=str, default="6h")
    parser.add_argument("--out-root", type=str, default=OUT_ROOT)
    parser.add_argument("--board-person", type=str, default="bnovey")
    parser.add_argument("--board-question", type=str, default="")
    parser.add_argument("--launch", action="store_true", help="Actually create the GCP VM (needs owner OK)")
    args = parser.parse_args(argv)

    use_spot = not args.standard
    gcloud = shutil.which("gcloud") or "gcloud"
    script_text = build_startup_script(
        out_root=args.out_root,
        epochs=args.epochs,
        d_model=args.d_model,
        seeds=args.seeds,
        ablations=args.ablations,
    )

    with tempfile.TemporaryDirectory() as tmp:
        script_path = Path(tmp) / "startup.sh"
        script_path.write_bytes(script_text.encode("utf-8"))
        cmd = build_gcloud_command(
            gpu=args.gpu,
            zone=args.zone,
            spot=use_spot,
            max_duration=args.max_duration,
            startup_script_path=str(script_path),
            gcloud=gcloud,
            board_person=args.board_person,
            board_question=args.board_question,
        )
        if not args.launch:
            print(f"[DRY RUN] GPU={args.gpu} ({GPU_PRESETS[args.gpu]['approx_usd_hr']}), Spot={use_spot}")
            print(f"[DRY RUN] Startup bundle size: {len(script_text)} bytes (<256 KiB limit)")
            print("[DRY RUN] Command:")
            print("  " + " \\\n    ".join(cmd))
            return 0

        res = subprocess.run(cmd, check=False)
        return int(res.returncode)


if __name__ == "__main__":
    sys.exit(main())
