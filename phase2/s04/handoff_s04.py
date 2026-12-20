"""Check, seal, and verify Phase 2 s04 qualification workstreams and reports.

Offline stdlib module. Never prints private donor or sample identifiers.
Seals cryptographic SHA-256 digests of assigned production directories and
``phase2/s04/reports/<run>/`` against ``phase2/s04/CONTRACT_S04.md``.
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
CONTRACT_REL = "phase2/s04/CONTRACT_S04.md"

RUN_PRODUCTION_DIRS: dict[str, tuple[str, ...]] = {
    "schedule-s04": ("phase2/production/schedule",),
    "evidence-s04": ("phase2/production/evidence",),
    "qualification-s04": ("phase2/production/controls", "phase2/production/qualification"),
    "adapters-s04": ("phase2/production/adapters",),
    "review-ui-s04": ("phase2/production/registration",),
    "encoder-pilot-s04": ("phase2/production/features",),
    "composition-s04": ("phase2/production/composition",),
    "challenge-s04": ("phase2/production/challenge",),
}


def validate_run_id(run: str) -> str:
    if run not in RUN_PRODUCTION_DIRS:
        raise ValueError(f"unknown s04 run id {run!r}; expected one of {sorted(RUN_PRODUCTION_DIRS)}")
    return run


def production_dirs(run: str, root: Path = ROOT) -> tuple[Path, ...]:
    validate_run_id(run)
    return tuple(root / rel for rel in RUN_PRODUCTION_DIRS[run])


def report_dir(run: str, root: Path = ROOT) -> Path:
    validate_run_id(run)
    return root / "phase2" / "s04" / "reports" / run


def receipt_path(run: str, root: Path = ROOT) -> Path:
    validate_run_id(run)
    return root / "phase2" / "s04" / "receipts" / f"{run}.json"


def contract_sha256(root: Path = ROOT) -> str:
    data = (root / CONTRACT_REL).read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def collect_inventory(run: str, root: Path = ROOT) -> dict[str, str]:
    validate_run_id(run)
    merged: dict[str, str] = {}
    for rel_dir in RUN_PRODUCTION_DIRS[run]:
        prod = root / rel_dir
        if not prod.is_dir():
            raise ValueError(f"missing production directory: {rel_dir}")
        for rel, digest in s01.files(prod).items():
            merged[f"{rel_dir}/{rel}"] = digest
    rep = report_dir(run, root)
    if not rep.is_dir():
        raise ValueError(f"missing report directory: phase2/s04/reports/{run}")
    for rel, digest in s01.files(rep).items():
        merged[f"phase2/s04/reports/{run}/{rel}"] = digest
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
    validate_run_id(run)
    prods = production_dirs(run, root)
    rep = report_dir(run, root)
    if not rep.is_dir():
        raise ValueError(f"missing report directory for {run}")

    prod_file_count = 0
    has_impl = False
    has_test = False
    priv = _extended_private_ids(root / "local" / "phase2")
    leak_count = 0

    for prod in prods:
        if not prod.is_dir():
            raise ValueError(f"missing production directory {prod.relative_to(root).as_posix()} for {run}")
        inv = s01.files(prod)
        if "__init__.py" not in inv:
            raise ValueError(f"production module {prod.name} missing __init__.py")
        prod_file_count += len(inv)
        if any(n.endswith(".py") and n != "__init__.py" and not Path(n).name.startswith("test_") for n in inv):
            has_impl = True
        if any(Path(n).name.startswith("test_") and n.endswith(".py") for n in inv):
            has_test = True
        leak_count += s01.leaks(prod, priv)

    if not has_impl:
        raise ValueError(f"{run} has no implementation .py file")
    if not has_test:
        raise ValueError(f"{run} has no test_*.py file")

    rep_inv = s01.files(rep)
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

    leak_count += s01.leaks(rep, priv)
    if leak_count:
        raise ValueError(f"{leak_count} file(s) contain real private identifiers")

    full_inv = collect_inventory(run, root)
    return {
        "run": run,
        "status": findings_obj["status"],
        "production_files": prod_file_count,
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
        "schema": "s04.receipt.v1",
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
