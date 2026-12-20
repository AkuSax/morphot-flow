"""Regression tests for s04 receipt verification and s03->s04 supersession in unified_verifier."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from phase2.production.integrity.unified_verifier import (
    ROOT,
    digest_bytes,
    infer_layout,
    verify_all_receipts,
    verify_single_receipt,
)


def _git(args: list[str], cwd: Path) -> str:
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def _write_text(path: Path, text: str) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return digest_bytes(raw)


def _make_findings(run: str, status: str = "complete") -> str:
    return json.dumps(
        {
            "version": 1,
            "run": run,
            "status": status,
            "question": "Synthetic s04 check",
            "recommendation": "Keep verified",
            "next": "Proceed",
            "findings": [],
            "unresolved": [],
            "tests": {"count": 1, "failures": 0, "command": "unittest"},
        },
        indent=2,
    ) + "\n"


class TestUnifiedVerifierS04(unittest.TestCase):
    def test_infer_layout_s04_dual_and_multi_dir(self) -> None:
        lay_q = infer_layout("qualification-s04")
        self.assertEqual(lay_q["generation"], "s04")
        self.assertEqual(
            lay_q["artifact_rels"],
            (
                "phase2/production/controls",
                "phase2/production/qualification",
                "phase2/s04/reports/qualification-s04",
            ),
        )
        self.assertTrue(lay_q["dual_dir"])

    def test_s03_superseded_by_s04_verifies_historical_commit_but_detects_report_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp) / "repo"
            repo.mkdir()
            _git(["init"], repo)
            _git(["config", "user.email", "test@example.com"], repo)
            _git(["config", "user.name", "Test User"], repo)

            c3_hash = _write_text(repo / "phase2/s03/CONTRACT_S03.md", "# S03\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "s03 contract"], repo)
            base_s03 = _git(["rev-parse", "HEAD"], repo)

            prod = repo / "phase2/production/schedule"
            rep3 = repo / "phase2/s03/reports/schedule-s03"
            files_s03 = {
                "phase2/production/schedule/__init__.py": _write_text(prod / "__init__.py", ""),
                "phase2/production/schedule/controller.py": _write_text(prod / "controller.py", "V = 3\n"),
                "phase2/s03/reports/schedule-s03/__init__.py": _write_text(rep3 / "__init__.py", ""),
                "phase2/s03/reports/schedule-s03/SUMMARY.md": _write_text(rep3 / "SUMMARY.md", "s03\n"),
                "phase2/s03/reports/schedule-s03/REPORT.md": _write_text(rep3 / "REPORT.md", "s03\n"),
                "phase2/s03/reports/schedule-s03/findings.json": _write_text(
                    rep3 / "findings.json", _make_findings("schedule-s03")
                ),
            }
            rec3 = {
                "version": 1,
                "schema": "s03.receipt.v1",
                "run": "schedule-s03",
                "status": "complete",
                "utc": "2026-12-19T00:00:00+00:00",
                "python": "3.12.0",
                "base_commit": base_s03,
                "contract_path": "phase2/s03/CONTRACT_S03.md",
                "contract": c3_hash,
                "files": dict(sorted(files_s03.items())),
            }
            _write_text(repo / "phase2/s03/receipts/schedule-s03.json", json.dumps(rec3, indent=2) + "\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "seal schedule-s03"], repo)
            seal_s03 = _git(["rev-parse", "HEAD"], repo)

            # Now introduce s04 contract and upgrade live production/schedule/controller.py
            _write_text(repo / "phase2/s04/CONTRACT_S04.md", "# S04\n")
            _write_text(prod / "controller.py", "V = 4\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "s04 upgrade schedule"], repo)

            res = verify_single_receipt("schedule-s03", repo, generation="s03")
            self.assertTrue(res["live_tree_superseded"])
            self.assertEqual(res["verified_against"], "git_commit")
            self.assertEqual(res["verified_commit"], seal_s03)
            self.assertEqual(res["classification"], "full_pass")

            # Tampering with historical s03 report MUST fail even when s04 exists!
            (rep3 / "SUMMARY.md").write_text("tampered\n", encoding="utf-8")
            tamp = verify_single_receipt("schedule-s03", repo, generation="s03")
            self.assertFalse(tamp["live_tree_superseded"])
            self.assertFalse(tamp["artifact_integrity_pass"])
            self.assertEqual(tamp["classification"], "integrity_failure")

    def test_require_s04_count_gate(self) -> None:
        report = verify_all_receipts(root=ROOT, require_s04_count=99)
        self.assertFalse(report["summary"]["s04_count_ok"])
        self.assertFalse(report["summary"]["overall_pass"])


if __name__ == "__main__":
    unittest.main()
