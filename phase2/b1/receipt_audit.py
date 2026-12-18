"""Verify sealed feasibility receipts against the commit that added them. Offline, read-only."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SEALS = {"recovery-s01": "ec5bcec", "reconstruction-s01": "ec5bcec", "reference-s01": "ec5bcec",
         "recovery-s02": "e0b91f1", "reconstruction-s02": "e0b91f1", "reference-s02": "e0b91f1"}
SUFFIXES = {".py", ".md", ".json", ".csv", ".txt"}


def _git(*args, root=ROOT):
    return subprocess.check_output(["git", *args], cwd=root)


def digest(data):
    return hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def tree_files(commit, base, root=ROOT):
    """Hash every receipt-eligible file under base as committed at commit."""
    names = _git("ls-tree", "-r", "--name-only", commit, "--", base, root=root).decode().split("\n")
    out = {}
    for name in filter(None, names):
        rel = name[len(base) + 1:]
        if "__pycache__" in rel.split("/") or Path(rel).name == "receipt.json":
            continue
        if Path(rel).suffix not in SUFFIXES:
            raise ValueError(f"disallowed committed file {name}")
        out[rel] = digest(_git("show", f"{commit}:{name}", root=root))
    return out


def audit(run, commit, root=ROOT):
    role = run.split("-")[0]
    receipt_name = f"phase2/feasibility/receipts/{run}.json"
    committed = json.loads(_git("show", f"{commit}:{receipt_name}", root=root))
    live = json.loads((root / receipt_name).read_bytes())
    added = _git("log", "--diff-filter=A", "--format=%h", "--", receipt_name, root=root).decode().split()
    files = tree_files(commit, f"phase2/feasibility/{role}", root)
    contract = digest(_git("show", f"{commit}:phase2/feasibility/CONTRACT.md", root=root))
    checks = {
        "receipt_unchanged_since_seal": committed == live,
        "added_in_commit": [c[:7] for c in added] == [commit[:7]],
        "run_field": live.get("run") == run,
        "file_set_complete": set(files) == set(live["files"]),
        "file_hashes_equal": files == live["files"],
        "contract_hash_at_commit": contract == live["contract"],
    }
    return {"run": run, "commit": commit, "status": live["status"], "files": len(files),
            "missing": sorted(set(live["files"]) - set(files)),
            "extra": sorted(set(files) - set(live["files"])),
            "checks": checks, "pass": all(checks.values())}


def main():
    results = [audit(run, commit) for run, commit in SEALS.items()]
    print(json.dumps(results, indent=1))
    sys.exit(0 if all(r["pass"] for r in results) else 1)


if __name__ == "__main__":
    main()
