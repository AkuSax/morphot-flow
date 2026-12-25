"""Build a self-contained GCE startup script for Phase 3B. Only --launch creates a VM.

Exit code: 0 only if the VM reported success. Otherwise the run's own code, or one of:
70  the VM ended without reporting a result
75  Google Cloud could not be reached for 10 minutes
77  the gcloud login expired; log in, then use --supervise with the instance ID
"""

import argparse
import base64
import io
import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = (
    "run.py",
    "models.py",
    "metrics.py",
    "learning_curves.py",
    "manifest.py",
    "MANIFEST_V1.json",
    "phase3b_curves.py",
    "phase3b_pseudobulk.py",
    "build_pseudobulk_splits.py",
    "pseudobulk_splits.json",
    "vm_heartbeat.sh",
    "vm_phase3b_startup.sh",
)
STAGES = ("all", "pseudobulk", "curves_bench", "curves")
VM_NAME = "morphot-p3b-gpu"
ROOT = "gs://agrosbio-morphot-data/experiments/phase3b"
NO_RESULT, UNREACHABLE, LOGIN_EXPIRED = 70, 75, 77
MAX_ERRORS = 10
AUTH = re.compile(
    r"reauthentication|refreshing your current auth tokens|invalid_grant|"
    r"gcloud auth login|active account|could not find default credentials",
    re.I,
)


class SupervisorError(RuntimeError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def check_login(stderr):
    if AUTH.search(stderr or ""):
        raise SupervisorError(LOGIN_EXPIRED, "The gcloud login has expired.")


def startup(stage="all"):
    if stage not in STAGES:
        raise ValueError(f"Unknown stage {stage}")
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:gz") as archive:
        for name in FILES:
            payload = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
            entry = tarfile.TarInfo(name)
            entry.size = len(payload)
            archive.addfile(entry, io.BytesIO(payload))
    blob = base64.b64encode(stream.getvalue()).decode()
    script = f"""#!/bin/bash
set -eu
mkdir -p /opt/phase3b
cd /opt/phase3b
base64 -d <<'PAYLOAD' | tar xz
{blob}
PAYLOAD
systemd-run --unit=phase3b --working-directory=/opt/phase3b --setenv=PHASE3B_STAGE={stage} bash vm_phase3b_startup.sh
"""
    if len(script) >= 256 * 1024:
        raise ValueError("Startup metadata too large")
    return script


def cleanup_when_stopped(gcloud, zone, instance_id):
    """Wait for the VM to end. Only remove the stopped VM created by this invocation."""
    common = [VM_NAME, "--zone=" + zone, "--project=agrosbio"]
    errors = 0
    while True:
        time.sleep(60)
        status = subprocess.run(
            [
                gcloud,
                "compute",
                "instances",
                "describe",
                *common,
                "--format=value(id,status)",
            ],
            capture_output=True,
            text=True,
            stdin=subprocess.DEVNULL,
        )
        if status.returncode:
            if "was not found" in status.stderr or "NOT_FOUND" in status.stderr:
                return
        else:
            current, state = status.stdout.split()
            if current != instance_id:
                raise RuntimeError("VM ownership changed")
            if state != "TERMINATED":
                errors = 0
                continue
            status = subprocess.run(
                [
                    gcloud,
                    "compute",
                    "instances",
                    "delete",
                    *common,
                    "--delete-disks=all",
                    "--quiet",
                ],
                capture_output=True,
                text=True,
                stdin=subprocess.DEVNULL,
            )
            if not status.returncode:
                return
        check_login(status.stderr)
        errors += 1
        print(f"gcloud error {errors} of {MAX_ERRORS}: {status.stderr.strip()[-300:]}", flush=True)
        if errors >= MAX_ERRORS:
            raise SupervisorError(UNREACHABLE, f"gcloud failed {MAX_ERRORS} times in a row.")


def remote_exit_code(gcloud, instance_id):
    """The run's exit code, or NO_RESULT unless this very VM reported one."""
    for attempt in range(3):
        if attempt:
            time.sleep(10)
        found = subprocess.run(
            [gcloud, "storage", "cat", ROOT + "/exit_status.json", "--project=agrosbio"],
            capture_output=True,
            text=True,
            stdin=subprocess.DEVNULL,
        )
        if found.returncode:
            check_login(found.stderr)
            continue
        try:
            status = json.loads(found.stdout)
            if str(status["vm_id"]) == instance_id:
                rc = int(status["rc"])
                return rc if 0 <= rc <= 255 else 1
        except (ValueError, KeyError, TypeError):
            pass
    return NO_RESULT


def supervise(gcloud, zone, instance_id):
    """Follow one VM to its end. Returns the exit code for this process."""
    try:
        cleanup_when_stopped(gcloud, zone, instance_id)
        rc = remote_exit_code(gcloud, instance_id)
    except SupervisorError as error:
        print(
            f"{error}\nThe VM may still be running, or stopped with a billed disk. "
            "Compute Engine deletes a running VM at its 6-hour limit.\n"
            "Run gcloud auth login if needed, then resume with:\n"
            f"  python -B launch_phase3b_vm.py --zone {zone} --supervise {instance_id}",
            file=sys.stderr,
            flush=True,
        )
        return error.code
    if rc == NO_RESULT:
        print("The VM ended without reporting a result.", file=sys.stderr, flush=True)
    print(f"Phase 3B {'succeeded' if rc == 0 else 'FAILED'} (exit code {rc})", flush=True)
    return rc


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--zone", required=True)
    parser.add_argument(
        "--machine",
        choices=["a2-highgpu-1g", "a2-ultragpu-1g"],
        default="a2-highgpu-1g",
    )
    parser.add_argument(
        "--stage", choices=STAGES, default="all", help="run one stage instead of all three"
    )
    parser.add_argument("--launch", action="store_true")
    parser.add_argument(
        "--supervise", metavar="INSTANCE_ID", help="resume supervision of a launched VM"
    )
    args = parser.parse_args()
    gcloud = shutil.which("gcloud") or "gcloud"
    if args.supervise:
        return supervise(gcloud, args.zone, args.supervise)
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "startup.sh"
        script.write_bytes(startup(args.stage).encode())
        cmd = [
            gcloud,
            "compute",
            "instances",
            "create",
            VM_NAME,
            "--project=agrosbio",
            "--zone=" + args.zone,
            "--machine-type=" + args.machine,
            "--provisioning-model=STANDARD",
            "--maintenance-policy=TERMINATE",
            "--no-restart-on-failure",
            "--max-run-duration=6h",
            "--instance-termination-action=DELETE",
            "--boot-disk-auto-delete",
            "--boot-disk-size=150GB",
            "--boot-disk-type=pd-balanced",
            "--image-project=deeplearning-platform-release",
            "--image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580",
            "--scopes=https://www.googleapis.com/auth/devstorage.read_write",
            "--metadata=install-nvidia-driver=True",
            "--metadata-from-file=startup-script=" + str(script),
        ]
        if args.launch:
            created = subprocess.run(
                cmd + ["--format=value(id)"],
                capture_output=True,
                text=True,
                stdin=subprocess.DEVNULL,
            )
            if created.returncode:
                print(created.stderr, file=sys.stderr, flush=True)
                return LOGIN_EXPIRED if AUTH.search(created.stderr) else created.returncode
            instance_id = created.stdout.strip()
            print(f"Created {VM_NAME}, instance ID {instance_id}", flush=True)
            return supervise(gcloud, args.zone, instance_id)
        else:
            print("Dry run", cmd)
    return 0


if __name__ == "__main__":
    sys.exit(main())
