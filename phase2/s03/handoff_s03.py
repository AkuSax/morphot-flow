"""Check, seal, and verify Phase 2 s03 production workstreams and reports.

Offline stdlib module. Never prints private donor or sample identifiers.
Seals cryptographic SHA-256 digests of BOTH ``phase2/production/<role>/`` and
``phase2/s03/reports/<run>/`` against ``phase2/s03/CONTRACT_S03.md``.
"""
from __future__ import annotations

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
from typing import Any

from phase2.validity import handoff as s01

ROOT = Path(__file__).resolve().parents[2]
ROLES = (
    "schedule",
    "draws",
    "transforms",
    "atlas",
    "isolation",
    "controls",
    "registration",
    "integrity",
    "features",
    "challenge",
)
CONTRACT_REL = "phase2/s03/CONTRACT_S03.md"


def parse_run(run: str) -> tuple[str, str]:
    pattern = r"(" + "|".join(ROLES) + r")-s[0-9]{2}"
    match = re.fullmatch(pattern, run)
    if not match:
        raise ValueError(f"expected <role>-sNN where role is in {ROLES}, got {run!r}")
    return match.group(1), run


def production_dir(run: str, root: Path = ROOT) -> Path:
    role, _ = parse_run(run)
    return root / "phase2" / "production" / role


def report_dir(run: str, root: Path = ROOT) -> Path:
    _, canonical = parse_run(run)
    return root / "phase2" / "s03" / "reports" / canonical


def receipt_path(run: str, root: Path = ROOT) -> Path:
    _, canonical = parse_run(run)
    return root / "phase2" / "s03" / "receipts" / f"{canonical}.json"


def contract_sha256(root: Path = ROOT) -> str:
    data = (root / CONTRACT_REL).read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def collect_inventory(run: str, root: Path = ROOT) -> dict[str, str]:
    """Collect normalized SHA-256 inventory across production/<role> and s03/reports/<run>."""
    role, _ = parse_run(run)
    prod = production_dir(run, root)
    rep = report_dir(run, root)
    if not prod.is_dir():
        raise ValueError(f"missing production directory: {prod.relative_to(root).as_posix()}")
    if not rep.is_dir():
        raise ValueError(f"missing report directory: {rep.relative_to(root).as_posix()}")

    prod_files = s01.files(prod)
    rep_files = s01.files(rep)
    merged: dict[str, str] = {}
    for rel, digest in prod_files.items():
        merged[f"phase2/production/{role}/{rel}"] = digest
    for rel, digest in rep_files.items():
        merged[f"phase2/s03/reports/{run}/{rel}"] = digest
    return dict(sorted(merged.items()))


def _extended_private_ids(local: Path) -> set[str]:
    ids = set(s01.private_ids(local))
    donor_map = local / "reconstruction-s01" / "documented_gsm_to_donor_lungmap.json"
    if donor_map.is_file():
        try:
            mapping = json.loads(donor_map.read_text(encoding="utf-8"))
            if isinstance(mapping, dict):
                ids.update(str(k) for k in mapping.keys())
                ids.update(str(v) for v in mapping.values() if isinstance(v, str))
        except (OSError, json.JSONDecodeError):
            pass
    return {
        v
        for v in ids
        if isinstance(v, str) and len(v.strip()) >= s01.MIN_ID and re.search(r"[0-9]", v)
    }


def check(run: str, root: Path = ROOT) -> dict[str, Any]:
    prod = production_dir(run, root)
    rep = report_dir(run, root)
    if not prod.is_dir():
        raise ValueError(f"missing production directory for {run}")
    if not rep.is_dir():
        raise ValueError(f"missing report directory for {run}")

    prod_inv = s01.files(prod)
    rep_inv = s01.files(rep)

    if "__init__.py" not in prod_inv:
        raise ValueError("production module missing __init__.py")
    py_impl = [n for n in prod_inv if n.endswith(".py") and n != "__init__.py" and not Path(n).name.startswith("test_")]
    py_tests = [n for n in prod_inv if Path(n).name.startswith("test_") and n.endswith(".py")]
    if not py_impl:
        raise ValueError("production module has no implementation .py file")
    if not py_tests:
        raise ValueError("production module has no test_*.py file")

    missing = [name for name in s01.REQUIRED if name not in rep_inv]
    if missing:
        raise ValueError("report directory missing " + ", ".join(missing))

    words = (rep / "SUMMARY.md").read_text(encoding="utf-8").split()
    if len(words) > 200:
        raise ValueError(f"SUMMARY.md exceeds 200 words ({len(words)})")

    report_text = (rep / "REPORT.md").read_text(encoding="utf-8")
    headings = [h.strip() for h in re.findall(r"^#{2}\s+(.+)$", report_text, re.M)]
    positions: list[int] = []
    for section in s01.SECTIONS:
        hits = [i for i, h in enumerate(headings) if h.lower().startswith(section.lower())]
        if not hits:
            raise ValueError(f"REPORT.md lacks section {section}")
        positions.append(hits[0])
    if positions != sorted(positions):
        raise ValueError("REPORT.md sections out of order")

    findings_obj = s01.validate_findings(
        json.loads((rep / "findings.json").read_text(encoding="utf-8")),
        run,
    )

    priv = _extended_private_ids(root / "local" / "phase2")
    leak_count = s01.leaks(prod, priv) + s01.leaks(rep, priv)
    if leak_count:
        raise ValueError(f"{leak_count} file(s) contain real private identifiers")

    full_inv = collect_inventory(run, root)
    return {
        "run": run,
        "status": findings_obj["status"],
        "production_files": len(prod_inv),
        "report_files": len(rep_inv),
        "total_files": len(full_inv),
        "findings": len(findings_obj["findings"]),
        "unresolved": len(findings_obj["unresolved"]),
    }


def seal(run: str, root: Path = ROOT) -> dict[str, Any]:
    summary = check(run, root)
    target = receipt_path(run, root)
    if target.exists():
        raise ValueError(f"receipt already sealed: {target.relative_to(root).as_posix()}")
    target.parent.mkdir(parents=True, exist_ok=True)

    base_commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=root, text=True
    ).strip()

    record = {
        "version": 1,
        "schema": "s03.receipt.v1",
        "run": run,
        "status": summary["status"],
        "utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "base_commit": base_commit,
        "contract_path": CONTRACT_REL,
        "contract": contract_sha256(root),
        "files": collect_inventory(run, root),
    }

    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
        tmp.write((json.dumps(record, indent=2) + "\n").encode("utf-8"))
    try:
        os.link(tmp.name, target)
    finally:
        Path(tmp.name).unlink(missing_ok=True)
    return verify(run, root)


def verify(run: str, root: Path = ROOT) -> dict[str, Any]:
    target = receipt_path(run, root)
    if not target.is_file():
        raise ValueError(f"missing receipt for {run}")
    record = json.loads(target.read_text(encoding="utf-8"))
    if record.get("version") != 1 or record.get("run") != run:
        raise ValueError(f"malformed receipt identity for {run}")
    if record.get("contract") != contract_sha256(root):
        raise ValueError(f"contract hash mismatch for {run}")
    summary = check(run, root)
    if record.get("status") != summary["status"]:
        raise ValueError(f"receipt status {record.get('status')!r} != findings status {summary['status']!r}")
    current_files = collect_inventory(run, root)
    if record.get("files") != current_files:
        raise ValueError(f"receipt file inventory/hashes do not match live files for {run}")
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "seal", "verify"))
    parser.add_argument("run")
    args = parser.parse_args()
    try:
        fn = {"check": check, "seal": seal, "verify": verify}[args.action]
        result = fn(args.run)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        raise SystemExit(f"{args.run}: {exc}") from None
    if args.action != "check":
        result = {
            "run": result["run"],
            "status": result["status"],
            "files": len(result["files"]),
        }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
