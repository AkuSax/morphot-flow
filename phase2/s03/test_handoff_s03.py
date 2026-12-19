"""Unit tests for phase2.s03.handoff_s03 check, seal, and verify."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from phase2.s03 import handoff_s03


def _init_temp_repo(tmp: Path) -> None:
    subprocess.run(["git", "init"], cwd=tmp, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=tmp, check=True)
    subprocess.run(["git", "config", "user.name", "Test"], cwd=tmp, check=True)
    contract = tmp / "phase2" / "s03" / "CONTRACT_S03.md"
    contract.parent.mkdir(parents=True, exist_ok=True)
    contract.write_text("# Contract s03\n", encoding="utf-8")
    subprocess.run(["git", "add", "."], cwd=tmp, check=True)
    subprocess.run(["git", "commit", "-m", "init"], cwd=tmp, check=True, capture_output=True)


def _populate_valid_run(tmp: Path, role: str = "schedule", run: str = "schedule-s03") -> None:
    prod = tmp / "phase2" / "production" / role
    rep = tmp / "phase2" / "s03" / "reports" / run
    prod.mkdir(parents=True, exist_ok=True)
    rep.mkdir(parents=True, exist_ok=True)

    (prod / "__init__.py").write_text("", encoding="utf-8")
    (prod / "impl.py").write_text("VALUE = 1\n", encoding="utf-8")
    (prod / "test_impl.py").write_text("import unittest\nclass T(unittest.TestCase):\n    def test_ok(self): self.assertEqual(1, 1)\n", encoding="utf-8")

    (rep / "__init__.py").write_text("", encoding="utf-8")
    (rep / "SUMMARY.md").write_text("Complete synthetic verification.", encoding="utf-8")
    (rep / "REPORT.md").write_text(
        "# Report\n\n## Question\nQ\n\n## Evidence inventory\nE\n\n## Assessment\nA\n\n"
        "## Utilities and tests\nU\n\n## Unresolved dependencies\nD\n\n## Recommendation\nR\n",
        encoding="utf-8",
    )
    findings = {
        "version": 1,
        "run": run,
        "status": "complete",
        "question": "Does it work?",
        "findings": [
            {
                "id": "F1",
                "claim": "Verified deterministic behavior.",
                "class": "measured",
                "confidence": "high",
                "sources": ["phase2/production/schedule/impl.py"],
            }
        ],
        "unresolved": [],
        "tests": {"command": "python -m unittest", "count": 1, "failures": 0},
        "recommendation": "Accept.",
        "next": "Integrate.",
    }
    (rep / "findings.json").write_text(json.dumps(findings, indent=2), encoding="utf-8")


class TestHandoffS03(unittest.TestCase):
    def test_check_seal_verify_and_tamper_detection(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            _init_temp_repo(tmp)
            _populate_valid_run(tmp)

            res = handoff_s03.check("schedule-s03", root=tmp)
            self.assertEqual(res["status"], "complete")
            self.assertEqual(res["production_files"], 3)
            self.assertEqual(res["report_files"], 4)

            sealed = handoff_s03.seal("schedule-s03", root=tmp)
            self.assertEqual(sealed["run"], "schedule-s03")

            # Duplicate seal rejected
            with self.assertRaises(ValueError):
                handoff_s03.seal("schedule-s03", root=tmp)

            # Tamper with production code -> verify must fail
            (tmp / "phase2" / "production" / "schedule" / "impl.py").write_text("VALUE = 2\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                handoff_s03.verify("schedule-s03", root=tmp)

            # Restore code, tamper with contract -> verify must fail
            (tmp / "phase2" / "production" / "schedule" / "impl.py").write_text("VALUE = 1\n", encoding="utf-8")
            self.assertEqual(handoff_s03.verify("schedule-s03", root=tmp)["status"], "complete")
            (tmp / "phase2" / "s03" / "CONTRACT_S03.md").write_text("# Altered\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                handoff_s03.verify("schedule-s03", root=tmp)


if __name__ == "__main__":
    unittest.main()
