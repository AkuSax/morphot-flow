#!/usr/bin/env python3
"""Launch one On-Demand GPU shard for Stream 2A with guaranteed VM cleanup."""
import argparse
import shutil
import subprocess
import sys
import time
from pathlib import Path

GCLOUD = shutil.which("gcloud")
assert GCLOUD, "gcloud not found"
PROJ = "agrosbio"
BASE = Path(r"C:\Users\Saxen\Documents\Codex\2026-12-16\new-chat\morphot_flow\explore\v2\hest_cache")
TOK_LOCAL = r"C:\Users\Saxen\.t3\userdata\secrets\files\f8ca0fee2645df3e3a8dfc3e6fe31de4"
GCS_OUT = "gs://agrosbio-morphot-data/features/hest_visium_389"


def run(cmd, check=True, capture=False):
    return subprocess.run([GCLOUD] + cmd, check=check, capture_output=capture, text=True)


def ssh(vm, zone, remote_cmd, check=True, capture=False):
    return run(["compute", "ssh", f"--project={PROJ}", f"--zone={zone}", "--quiet", vm, f"--command={remote_cmd}"], check=check, capture=capture)


def count_done():
    r = run(["storage", "ls", f"--project={PROJ}", f"{GCS_OUT}/done/*.json"], check=False, capture=True)
    if r.returncode != 0:
        return 0
    return len([x for x in r.stdout.splitlines() if x.strip().endswith(".json")])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vm", required=True)
    ap.add_argument("--machine_type", required=True)
    ap.add_argument("--zones", required=True, help="Comma-separated zones to try")
    ap.add_argument("--start_idx", type=int, required=True)
    ap.add_argument("--end_idx", type=int, required=True)
    ap.add_argument("--bundled_ssd", action="store_true", help="Omit --local-ssd flag (e.g. a2-ultragpu-1g)")
    args = ap.parse_args()

    zones = [z.strip() for z in args.zones.split(",") if z.strip()]
    created_zone = None
    exit_code = 1
    try:
        for z in zones:
            print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] Trying {args.machine_type} (On-Demand) in {z} for [{args.start_idx}:{args.end_idx}]...", flush=True)
            run(["compute", "instances", "delete", args.vm, f"--project={PROJ}", f"--zone={z}", "--delete-disks=all", "--quiet"], check=False, capture=True)
            cmd = [
                "compute", "instances", "create", args.vm,
                f"--project={PROJ}", f"--zone={z}",
                f"--machine-type={args.machine_type}",
                "--maintenance-policy=TERMINATE",
                "--boot-disk-size=100GB", "--boot-disk-type=pd-balanced",
                "--image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580",
                "--image-project=deeplearning-platform-release",
                "--service-account=784323310453-compute@developer.gserviceaccount.com",
                "--scopes=https://www.googleapis.com/auth/devstorage.read_write",
                "--metadata=install-nvidia-driver=True",
                f"--metadata-from-file=startup-script={BASE / 'hest389_startup.sh'}",
            ]
            if not args.bundled_ssd:
                cmd.append("--local-ssd=interface=NVME")
            r = run(cmd, check=False, capture=True)
            if r.returncode == 0:
                created_zone = z
                print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] CREATED in {z}!", flush=True)
                break
            err = (r.stderr or r.stdout or "").strip().splitlines()
            print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] {z} unavailable: {' | '.join(err[-3:])}", flush=True)

        if not created_zone:
            raise RuntimeError(f"Could not create {args.vm} ({args.machine_type}) in any of {zones}")

        ready = False
        for w in range(45):
            r = ssh(args.vm, created_zone, "test -f /ssd/READY && echo READY || (tail -n 2 /ssd/startup.log 2>/dev/null || echo BOOTING)", check=False, capture=True)
            out = (r.stdout or "").strip()
            if "READY" in out.splitlines():
                ready = True
                print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] VM READY!", flush=True)
                break
            if w % 4 == 0:
                print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] boot wait {w}: {out.splitlines()[-1:] or (r.stderr or '').splitlines()[-1:]}", flush=True)
            time.sleep(15)
        if not ready:
            ssh(args.vm, created_zone, "tail -n 40 /ssd/startup.log", check=False)
            raise RuntimeError(f"{args.vm} did not reach /ssd/READY")

        print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] Copying HF token to /tmp/.hf_tok...", flush=True)
        run(["compute", "scp", f"--project={PROJ}", f"--zone={created_zone}", "--quiet", TOK_LOCAL, f"{args.vm}:/tmp/.hf_tok"])

        print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] Running build_hest389_fast_vm.py [{args.start_idx}:{args.end_idx}]...", flush=True)
        r = ssh(
            args.vm,
            created_zone,
            f"chmod 600 /tmp/.hf_tok && HF_HOME=/ssd/hf python3 /ssd/code/build_hest389_fast_vm.py --start_idx {args.start_idx} --end_idx {args.end_idx} --worker_name {args.vm}",
            check=False,
        )
        print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] Exited code={r.returncode} | total GCS done={count_done()}/389", flush=True)
        exit_code = r.returncode
    except Exception as e:
        print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] ERROR: {e}", flush=True)
        exit_code = 1
    finally:
        if created_zone:
            print(f"[{time.strftime('%H:%M:%S')}] [{args.vm}] Deleting {args.vm} in {created_zone}...", flush=True)
            run(["compute", "instances", "delete", args.vm, f"--project={PROJ}", f"--zone={created_zone}", "--delete-disks=all", "--quiet"], check=False)
    sys.exit(exit_code)


if __name__ == "__main__":
    main()
