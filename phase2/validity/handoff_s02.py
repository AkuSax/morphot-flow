"""Check and seal s02 corrective validity audit worker reports. Offline. Never prints identifiers."""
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

from phase2.validity import handoff as s01

ROOT = Path(__file__).resolve().parents[2]
ROLES = ("panel", "alignment", "leakage", "design", "provenance", "challenge")


def parse_run(run):
    match = re.fullmatch(r"(panel|alignment|leakage|design|provenance|challenge)-s[0-9]{2}", run)
    if not match:
        raise ValueError("use <role>-sNN for s02 roles")
    return match.group(1), run


def run_dir(run, root=ROOT):
    role, _ = parse_run(run)
    return root / "phase2" / "validity" / role / run


def check(run, root=ROOT):
    base = run_dir(run, root)
    inventory = s01.files(base)
    missing = [name for name in s01.REQUIRED if name not in inventory]
    if missing:
        raise ValueError("missing " + ", ".join(missing))
    if len((base / "SUMMARY.md").read_text(encoding="utf-8").split()) > 200:
        raise ValueError("SUMMARY.md exceeds 200 words")
    report = (base / "REPORT.md").read_text(encoding="utf-8")
    headings = [h.strip() for h in re.findall(r"^#{2}\s+(.+)$", report, re.M)]
    positions = []
    for section in s01.SECTIONS:
        hits = [i for i, h in enumerate(headings) if h.lower().startswith(section.lower())]
        if not hits:
            raise ValueError(f"REPORT.md lacks section {section}")
        positions.append(hits[0])
    if positions != sorted(positions):
        raise ValueError("REPORT.md sections out of order")
    obj = s01.validate_findings(
        json.loads((base / "findings.json").read_text(encoding="utf-8")), run
    )
    if not any(name.startswith("test_") and name.endswith(".py") for name in inventory):
        raise ValueError("no tests")
    count = s01.leaks(base, s01.private_ids(root / "local" / "phase2"))
    if count:
        raise ValueError(f"{count} file(s) contain real identifiers")
    return dict(
        run=run,
        status=obj["status"],
        files=len(inventory),
        findings=len(obj["findings"]),
        unresolved=len(obj["unresolved"]),
    )


def receipt_path(run, root=ROOT):
    parse_run(run)
    return root / "phase2" / "validity" / "receipts" / f"{run}.json"


def seal(run, root=ROOT):
    summary = check(run, root)
    base = run_dir(run, root)
    target = receipt_path(run, root)
    target.parent.mkdir(parents=True, exist_ok=True)
    record = dict(
        version=1,
        run=run,
        status=summary["status"],
        utc=datetime.now(timezone.utc).isoformat(),
        python=platform.python_version(),
        base_commit=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip(),
        contract=hashlib.sha256(
            (root / "phase2/validity/CONTRACT_S02.md")
            .read_bytes()
            .replace(b"\r\n", b"\n")
        ).hexdigest(),
        files=s01.files(base),
    )
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
        tmp.write((json.dumps(record, indent=2) + "\n").encode())
    try:
        os.link(tmp.name, target)
    finally:
        Path(tmp.name).unlink()
    return verify(run, root)


def verify(run, root=ROOT):
    base = run_dir(run, root)
    record = json.loads(receipt_path(run, root).read_text(encoding="utf-8"))
    if record.get("run") != run or record.get("files") != s01.files(base):
        raise ValueError(f"receipt does not match current files for {run}")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "seal", "verify"))
    parser.add_argument("run")
    args = parser.parse_args()
    try:
        result = dict(check=check, seal=seal, verify=verify)[args.action](args.run)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        raise SystemExit(f"{args.run}: {error}") from None
    if args.action != "check":
        result = dict(run=result["run"], status=result["status"], files=len(result["files"]))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
