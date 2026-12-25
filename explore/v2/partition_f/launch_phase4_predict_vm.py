"""Offline Phase 4 V2 launcher. Only --launch may create an instance.

Two coordinator signatures come before a launch, in this order:

1. Milestone 1 is catalogs/amendment_v2.json. It is signed while everything is sealed, before any
   catalog is read. It locks the V2 design and the source plan. Its text_sha256 is the digest of
   milestone1_statement.json, which lists the code. It grants catalog access only.
2. predict_auth.json is signed after the catalogs, the panels and the image grids are complete. It pins
   Milestone 1, the six assay, panel and unit inventories, the bundle and the code. It grants the
   blinded prediction run. It never grants count access.

phase4_release.py drafts both files and builds the bundle: a tar of regular files below code/, source/,
release/ and models/, named <sha256>.tar under INPUT_ROOT. models/config.json uses absolute
/opt/phase4/models paths.
"""
import hashlib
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
VM_NAME = "morphot-f-predict-gpu"
ROOT = "gs://agrosbio-morphot-data/experiments/phase4_blinded_predictions_v2"
INPUT_ROOT = "gs://agrosbio-morphot-data/experiments/phase4_milestone1"
SERVICE_ACCOUNT = "784323310453-compute@developer.gserviceaccount.com"
# Every file that the VM imports, tests or freezes. A release holds the same bytes.
CODE = (
    "CATALOG_AMENDMENT_V1_1_DRAFT.md", "catalog_amendment_v1_1_draft.json",
    "PHASE4_PROTOCOL.md", "phase4_protocol.json", "test_phase4_protocol.py",
    "PHASE4_PROTOCOL_V2.md", "phase4_protocol_v2.json", "test_phase4_protocol_v2.py",
    "gates_f_results.json", "eligibility_amendment.json", "eligibility_amendment_v2.json",
    "f2_quarantine_review.json", "manifests/gse335979.json", "manifests/gse268014.json",
    "stage_and_gate_f.py", "verify_f2_quarantine.py",
    "phase4_catalogs.py", "phase4_eval.py", "phase4_external_models.py", "phase4_extract_images.py",
    "phase4_predict.py", "phase4_release.py", "pack_hest_bank.py", "launch_phase4_predict_vm.py",
    "test_phase4_catalogs.py", "test_phase4_eval.py", "test_phase4_external_models.py",
    "test_phase4_extract_images.py", "test_phase4_predict.py", "test_phase4_v2_integration.py",
    "test_pack_hest_bank.py", "test_launch_phase4_predict_vm.py",
    "vm_phase4_predict_startup.sh", "launch_phase4_extract_vm.py", "vm_phase4_extract_startup.sh",
)
PHASE3 = tuple("phase3_shootout/" + name for name in (
    "MANIFEST_V1.json", "manifest.py", "run.py", "metrics.py", "models.py", "learning_curves.py",
    "gpu_pilot_report.json", "vm_heartbeat.sh"))
# Only the extraction tests read these two older scripts, always beside their own folder.
SIBLINGS = ("hest_cache/build_hest389_vm.py", "molf_audit/vm_extract_uni2h.py")
MILESTONE1 = "catalogs/amendment_v2.json"  # Same path in every release.
STATEMENT = "milestone1_statement.json"
PINS = tuple(f"{kind}_{cohort}.json" for kind in ("assay", "panel", "units") for cohort in ("F1", "F2"))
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


def bundle_code():
    """{path below code/ in the bundle: local file}. A release holds its own Phase 3 snapshot."""
    out = {"partition_f/" + name: HERE / name for name in CODE}
    for name in (*PHASE3, *SIBLINGS):
        out[name] = HERE / name if (HERE / name).is_file() else HERE.parent / name
    return out


def code_digests():
    return {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in bundle_code().items()}


def code_checks():
    return "".join(f"{sha}  code/{name}\n" for name, sha in code_digests().items())


def code_sha256():
    return hashlib.sha256(code_checks().encode()).hexdigest()


def statement():
    """What Milestone 1 signs through text_sha256: the design, the source plan and the code."""
    import phase4_eval as ev
    plan = ev.PROTOCOL_V2["source_correction"]
    return dict(
        title="Phase 4 V2 Milestone 1 statement", protocol_version=2,
        design=ev.catalog_amendment_design_v2()["amends"],
        source_plan={k: plan[k] for k in ("MANIFEST_V2_sha256", "inputs_v2_sha256", "sections", "components")},
        code=code_digests(), code_sha256=code_sha256(),
        count_release_authorized=False, unseal_authorized=False)


def verify_milestone1(amendment, trusted_key, statement_file=None):
    """Require the signed V2 amendment. No catalog, panel, grid or bundle exists at this point.

    Returns (amendment, public key PEM, amendment digest, code files changed since the statement).
    """
    if not amendment or not trusted_key:
        raise ValueError("Require the signed Milestone 1 amendment and an independent public key")
    import phase4_eval as ev
    import phase4_extract_images as images
    pem = images.read_bytes(Path(trusted_key))
    obj = ev._object(images.read_bytes(Path(amendment)), "Milestone 1")
    if ev.amendment_version(obj) != "2.0":
        raise ValueError("Milestone 1 is the V2 catalog amendment")
    sha = ev.check_catalog_amendment(obj, pem)
    if obj["count_release_authorized"] is not False or obj["unseal_authorized"] is not False:
        raise ValueError("Milestone 1 must not grant count access")
    changed = None
    if statement_file is not None:
        raw, now = images.read_bytes(Path(statement_file)), statement()
        signed = ev._object(raw, STATEMENT)
        if (hashlib.sha256(raw).hexdigest() != obj["text_sha256"] or set(signed) != set(now)
                or any(signed[k] != now[k] for k in set(now) - {"code", "code_sha256"})):
            raise ValueError("Milestone 1 did not sign this statement")
        names = set(signed["code"]) | set(now["code"])
        changed = sorted(n for n in names if signed["code"].get(n) != now["code"].get(n))
    return obj, pem, sha, changed


def release_pins(release, pem):
    """Authenticate the count-free inputs in a release. Returns ({name: digest}, last access time)."""
    import phase4_catalogs as catalogs
    import phase4_eval as ev
    root, manifest = ev._release_root(release), catalogs.load_phase3_manifest()
    amendment = ev._object(ev._read(root, MILESTONE1), MILESTONE1)
    last, weights = ev._utc(amendment["utc_ts"], "Milestone 1"), []
    reader = hashlib.sha256((HERE / "phase4_catalogs.py").read_bytes()).hexdigest()
    for cohort, grids in ev.expected_grids().items():
        assay, rows = ev.check_assay(catalogs._reader(root, f"assay_{cohort}.json"), cohort, pem)
        if ev._digest(amendment) != assay["amendment_sha256"] or assay["reader_sha256"] != reader:
            raise ValueError(f"assay_{cohort}.json has another amendment or catalog reader")
        last = max([last, *(ev._utc(e["utc_ts"], "The catalog access log") for e in assay["catalog_access_log"])])
        ev.check_panel(catalogs._reader(root, f"panel_{cohort}.json"), cohort, rows, manifest)
        name = f"units_{cohort}.json"
        units = ev._object(ev._read(root, name), name)
        ev._reject_synthetic(units, name)
        files = {f"{g}/{n}" for g in grids for n in ("units.npz", "embeddings.npz", "meta.json")}
        files |= {ev.RECONCILIATION} if cohort == "F2" else set()
        if (set(ev._members(units, name)) != files or units.get("zero_rna_count_access") is not True
                or units.get("rna_files_touched") != []):
            raise ValueError(f"{name} is incomplete or lacks its seal record")
        weights.append(units.get("encoder_weights_sha256"))
    if not weights[0] or weights[0] != weights[1]:
        raise ValueError("F1 and F2 used different encoder weights")
    return {name: ev._file_hash(root, name) for name in PINS}, last


def authorization(amendment_sha256, pins, bundle_sha256, changed):
    """Every locked field of predict_auth.json. The coordinator adds signer, utc_ts and signature."""
    return dict(
        authorization="phase4_v2_blinded_prediction", protocol_version=2, authorized_prediction=True,
        count_access_authorized=False, count_release_authorized=False, unseal_authorized=False,
        synthetic=False, isolated_worker=True, grids=49, sections=381,
        service_account=SERVICE_ACCOUNT, milestone1_amendment_sha256=amendment_sha256,
        release_sha256=pins, bundle_sha256=bundle_sha256, code_sha256=code_sha256(),
        code_changed_since_milestone1=changed)


def verify_prediction_auth(auth, trusted_key, release):
    """Verify predict_auth.json against the exact release bytes. The launcher and the VM both call this."""
    if not auth or not trusted_key or not release:
        raise ValueError("Require a signed predict_auth.json, its release and an independent public key")
    import phase4_eval as ev
    import phase4_extract_images as images
    release = Path(release)
    _, pem, sha, changed = verify_milestone1(release / MILESTONE1, trusted_key, release / STATEMENT)
    obj = ev._object(images.read_bytes(Path(auth)), "predict_auth.json")
    ev._verify_signature(ev._public_key(pem), ev.authorization_message(obj),
                         obj.get("signature"), "predict_auth.json")
    when = ev._utc(obj.get("utc_ts"), "predict_auth.json")
    if not isinstance(obj.get("signer"), str) or not obj["signer"].strip() or not ev._is_digest(obj.get("bundle_sha256")):
        raise ValueError("predict_auth.json lacks a signer or a bundle digest")
    pins, last = release_pins(release, pem)
    expected = authorization(sha, pins, obj["bundle_sha256"], changed)
    # Compare JSON text, because Python equates 1, 1.0 and true.
    wrong = sorted(k for k, v in expected.items() if k not in obj or ev._digest(obj[k]) != ev._digest(v))
    if wrong or set(obj) != set(expected) | {"signer", "utc_ts", "signature"}:
        raise ValueError(f"predict_auth.json does not authorize this run: {wrong or 'other fields'}")
    if when < last:
        raise ValueError("predict_auth.json was signed before its inputs existed")
    return obj, pem


def startup(verified=None):
    obj, pem = verified or ({}, b"")
    payloads = {"vm_phase4_predict_startup.sh": (HERE / "vm_phase4_predict_startup.sh").read_bytes(),
                "vm_heartbeat.sh": (HERE.parent / "phase3_shootout/vm_heartbeat.sh").read_bytes(),
                "coordinator.pem": pem, "predict_auth.json": json.dumps(obj).encode(),
                "code.sha256": code_checks().encode()}
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:gz") as archive:
        for name, payload in payloads.items():
            if name.endswith(".sh") and b"\r" in payload:
                raise ValueError("Require LF scripts")
            entry = tarfile.TarInfo(name)
            entry.size = len(payload)
            archive.addfile(entry, io.BytesIO(payload))
    blob = base64.b64encode(stream.getvalue()).decode()
    script = f"""#!/bin/bash
set -euo pipefail
mkdir /opt/phase4
cd /opt/phase4
base64 -d <<'PAYLOAD' | tar xz
{blob}
PAYLOAD
systemd-run --unit=phase4-predict --working-directory=/opt/phase4 bash vm_phase4_predict_startup.sh
"""
    if len(script.encode()) >= 256 * 1024:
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
            if status["vm_id"] == instance_id and type(status["rc"]) is int:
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
            "Compute Engine deletes a running VM at its 24-hour limit.\n"
            "Run gcloud auth login if needed, then resume with:\n"
            f"  python -B launch_phase4_predict_vm.py --zone {zone} --supervise {instance_id}",
            file=sys.stderr,
            flush=True,
        )
        return error.code
    if rc == NO_RESULT:
        print("The VM ended without reporting a result.", file=sys.stderr, flush=True)
    print(f"Phase 4 prediction {'succeeded' if rc == 0 else 'FAILED'} (exit code {rc})", flush=True)
    return rc


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--zone", choices=["us-central1-" + z for z in "abcf"], default="us-central1-a")
    parser.add_argument("--machine", choices=["a2-ultragpu-1g"], default="a2-ultragpu-1g")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--launch", action="store_true")
    mode.add_argument("--supervise", metavar="INSTANCE_ID")
    parser.add_argument("--predict-auth", type=Path, help="Signed after the catalogs, panels and grids")
    parser.add_argument("--release", type=Path, help="Local copy of the release/ folder in the bundle")
    parser.add_argument("--trusted-public-key", type=Path)
    args = parser.parse_args(argv)
    verified = None
    if args.launch:
        verified = verify_prediction_auth(args.predict_auth, args.trusted_public_key, args.release)
    if args.supervise is not None and not re.fullmatch("[1-9][0-9]*", args.supervise):
        parser.error("Invalid instance ID")
    gcloud = shutil.which("gcloud") or "gcloud"
    if args.supervise:
        return supervise(gcloud, args.zone, args.supervise)
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "startup.sh"
        script.write_bytes(startup(verified).encode())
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
            "--max-run-duration=24h",
            "--instance-termination-action=DELETE",
            "--boot-disk-auto-delete",
            "--boot-disk-size=1000GB",
            "--boot-disk-type=pd-balanced",
            "--image-project=deeplearning-platform-release",
            "--image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580",
            "--service-account=" + SERVICE_ACCOUNT,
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
            if not re.fullmatch("[1-9][0-9]*", instance_id):
                raise RuntimeError("Missing instance ID")
            print(f"Created {VM_NAME}, instance ID {instance_id}", flush=True)
            return supervise(gcloud, args.zone, instance_id)
        else:
            print("Dry run", cmd)
    return 0


if __name__ == "__main__":
    sys.exit(main())
