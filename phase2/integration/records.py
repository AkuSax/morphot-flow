"""Local records for synthetic experiments. Never capture env, argv or error text."""
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
LOCAL = ROOT / "local/phase2"
PACKAGES = ("numpy", "scipy", "scikit-learn", "threadpoolctl")


def encode(obj):
    return (json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT)

    rev = git("rev-parse", "HEAD").decode().strip()
    paths = ("phase2", "requirements.txt", "run.ps1", "tools")
    patch = hashlib.sha256(git("diff", "--no-ext-diff", "--binary", rev, "--", *paths))
    extra = git("ls-files", "-z", "--others", "--exclude-standard", "--", *paths)
    for name in sorted(filter(None, extra.split(b"\0"))):
        patch.update(name + b"\0")
        patch.update(hashlib.sha256((ROOT / os.fsdecode(name)).read_bytes()).digest())
    return dict(revision=rev, patch_sha256=patch.hexdigest(),
                clean=patch.hexdigest() == digest(b""))


def utc():
    return datetime.now(timezone.utc).isoformat()


def folder(run):
    if not re.fullmatch(r"exp-[a-z0-9][a-z0-9-]{0,47}", run):
        raise ValueError("expected exp-<lowercase run ID>")
    path = LOCAL / run
    if path.resolve() != path:
        raise ValueError("linked directory")
    return path


def save(path, record):
    tmp = path / "manifest.tmp"
    tmp.write_bytes(encode(record))
    tmp.replace(path / "manifest.json")


def inventory(path):
    hashes = {}
    for file in sorted(path.iterdir()):
        if file.is_symlink() or not file.is_file():
            raise ValueError("unexpected artifact")
        if file.name != "manifest.json":
            with file.open("rb") as stream:
                hashes[file.name] = hashlib.file_digest(stream, "sha256").hexdigest()
    return hashes


def command(run, seed, draws):
    if (type(seed) is not int or not 0 <= seed <= 2**32 - 1001
            or type(draws) is not int or not 1 <= draws <= 5):
        raise ValueError("invalid seed or draw count")
    return f"python -m phase2.integration {run} --seed {seed} --draws {draws}"


def validate(record, path):
    """Verify a completed record and its local artifacts."""
    encode(record)  # reject NaN and Infinity, including nested metrics
    if record["record_sha256"] != checksum(record):
        raise ValueError("manifest mismatch")
    if (record["version"] != 1 or record["status"] != "complete"
            or record["run"] != path.name or record["duration_s"] < 0
            or record["command"] != command(path.name, record["seed"], record["draws"])
            or not re.fullmatch("[0-9a-f]{40,64}", record["source"]["revision"])
            or not re.fullmatch("[0-9a-f]{64}", record["source"]["patch_sha256"])
            or not all(record["packages"][p] for p in PACKAGES)
            or not all(record[k] for k in ("hardware", "python", "dataset", "encoder",
                                          "preprocessing", "parameters", "metrics"))
            or not isinstance(record["exclusions"], list)):
        raise ValueError("invalid experiment metadata")
    for key in ("start_utc", "end_utc"):
        if datetime.fromisoformat(record[key]).tzinfo != timezone.utc:
            raise ValueError("expected UTC")
    hashes = record["artifacts"]
    if (inventory(path) != hashes or hashes["splits.json"] != record["split_sha256"]
            or hashes["panel.json"] != record["panel_sha256"]
            or hashes["config.json"] != record["config_sha256"]):
        raise ValueError("artifact mismatch")
    config = json.loads((path / "config.json").read_bytes())
    if any(record[key] != value for key, value in config.items()):
        raise ValueError("configuration mismatch")
    expected = {(draw, k, method) for draw in range(record["draws"])
                for k in (1, 2, 4, 8, "all") if not draw or k != "all"
                for method in record["parameters"]}
    for row in record["metrics"]:
        key = row["draw"], row["k"], row["method"]
        if key not in expected:
            raise ValueError("unexpected or duplicate fit")
        expected.remove(key)
        if (row["predictions"] != "d{}-k{}-{}.npy".format(*key)
                or row["predictions"] not in hashes or row["mse"] < 0
                or not 0 <= row["n_pcc"] <= row["n_patients"]
                or (row["pcc"] is None) != (row["n_pcc"] == 0)
                or row["n_degenerate"] < 0
                or (row["pcc"] is not None and abs(row["pcc"]) > 1.0000001)):
            raise ValueError("invalid metric")
    if expected:
        raise ValueError("missing fit")


def checksum(record):
    return digest(encode({k: v for k, v in record.items() if k != "record_sha256"}))


def run_experiment(run, seed, draws, evaluate):
    path = folder(run)
    cmd = command(run, seed, draws)
    path.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    record = dict(version=1, run=run, seed=seed, draws=draws, command=cmd,
                  start_utc=utc(), status="running", python=platform.python_version(),
                  hardware=dict(machine=platform.machine(), os=platform.system(),
                                logical_cpus=os.cpu_count(), processor=platform.processor()))
    save(path, record)
    try:
        record.update(source=source(), packages={p: importlib.metadata.version(p) for p in PACKAGES})
        result = evaluate(path, seed, draws)
        hashes = inventory(path)
        complete = dict(**record, **result, artifacts=hashes, end_utc=utc(),
                        duration_s=time.monotonic() - start)
        complete["status"] = "complete"
        complete["record_sha256"] = checksum(complete)
        validate(complete, path)
        save(path, complete)
        return complete
    except BaseException as error:
        record.update(status="failed", error=type(error).__name__, end_utc=utc(),
                      duration_s=time.monotonic() - start)
        try:
            record["artifacts"] = inventory(path)
        except (OSError, ValueError):
            record["artifacts"] = None
        save(path, record)
        raise


def verify(run):
    path = folder(run)
    record = json.loads((path / "manifest.json").read_bytes())
    validate(record, path)
    return record
