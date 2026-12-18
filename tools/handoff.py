"""Publish small Phase 2 handoffs. No shared mutable ledger or network."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
STATES = ("complete", "partial", "blocked")


def folder(run):
    if not re.fullmatch(r"(data|design|models|integration)-[a-z0-9][a-z0-9-]{0,47}", run):
        raise ValueError("use <role>-<unique-lowercase-id>")
    base = ROOT / "phase2" / "runs" / run
    if base.resolve() != base:
        raise ValueError("linked handoff directory")
    return base


def inventory(base):
    if not (base / "summary.md").is_file() or not (base / "summary.md").stat().st_size:
        raise ValueError("write summary.md first")
    result = {}
    for p in sorted(base.rglob("*")):
        if p.resolve() != p:
            raise ValueError("linked evidence")
        if p.is_dir() or p == base / "receipt.json":
            continue
        if not p.is_file() or p.stat().st_size > 250_000 or p.suffix not in {".md", ".json", ".csv"}:
            raise ValueError("keep only compact reports here")
        result[p.relative_to(base).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    return result


def sources(role):
    # Normalize line endings as Git does for Phase 2 Python and Markdown.
    root = ROOT / "phase2"
    paths = [root / "CONTRACT.md", root / "briefs" / (role + ".md")]
    paths.extend(sorted((root / role).rglob("*.py")))
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(
        p.read_bytes().replace(b"\r\n", b"\n")).hexdigest() for p in paths}


def validate(run, current=False):
    base = folder(run)
    r = json.loads((base / "receipt.json").read_text(encoding="utf-8"))
    if (r["version"] != 1 or r["run"] != run or r["status"] not in STATES
            or not all(isinstance(r[k], str) and r[k].strip() for k in
                       ("command", "finding", "limit", "next", "base_commit", "utc", "python"))
            or not r["sources"] or r["artifacts"] != inventory(base)):
        raise ValueError(f"invalid handoff {run}")
    if current and r["sources"] != sources(run.split("-")[0]):
        raise ValueError(f"source changed since {run}")
    return r


def publish(run, status, command, finding, limit, next_step):
    base = folder(run)
    fields = dict(command=command, finding=finding, limit=limit, next=next_step)
    if status not in STATES or not all(v.strip() for v in fields.values()):
        raise ValueError("missing handoff field")
    record = dict(version=1, run=run, status=status, **fields,
                  utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                  base_commit=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                      cwd=ROOT, text=True).strip(),
                  sources=sources(run.split("-")[0]), artifacts=inventory(base))
    # Link a complete file without replacing another writer's receipt.
    with tempfile.NamedTemporaryFile(dir=base.parent, delete=False) as tmp:
        tmp.write((json.dumps(record, indent=2) + "\n").encode())
    try:
        os.link(tmp.name, base / "receipt.json")
    finally:
        Path(tmp.name).unlink()
    return validate(run, current=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("status")
    check = commands.add_parser("check")
    check.add_argument("run")
    check.add_argument("--current", action="store_true")
    put = commands.add_parser("publish")
    put.add_argument("run")
    put.add_argument("status", choices=STATES)
    for key in ("command", "finding", "limit", "next"):
        put.add_argument("--" + key, required=True)
    args = parser.parse_args()
    if args.action == "publish":
        publish(args.run, args.status, args.command, args.finding, args.limit, args.next)
    if args.action == "status":
        runs = sorted(p.name for p in (ROOT / "phase2/runs").glob("*") if p.is_dir())
        if not runs:
            print("No Phase 2 handoffs yet.")
    else:
        runs = [args.run]
    for run in runs:
        if args.action == "status" and not (folder(run) / "receipt.json").exists():
            print(run, "unsealed")
            continue
        record = validate(run, getattr(args, "current", False))
        print(run, record["status"], record["finding"][:120])


if __name__ == "__main__":
    main()
