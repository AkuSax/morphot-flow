"""Tests for phase2.validity.handoff."""
import json
from pathlib import Path
import tempfile
import unittest

from phase2.validity import handoff


def _make_valid_run(root: Path, run: str = "panel-s01"):
    (root / "phase2" / "validity").mkdir(parents=True, exist_ok=True)
    (root / "phase2" / "validity" / "CONTRACT.md").write_text("# contract\n", encoding="utf-8")
    base = handoff.run_dir(run, root)
    base.mkdir(parents=True, exist_ok=True)
    (base / "__init__.py").write_text("", encoding="utf-8")
    (base / "SUMMARY.md").write_text("complete\n", encoding="utf-8")
    (base / "REPORT.md").write_text(
        "\n".join(f"## {s}\ntext" for s in handoff.SECTIONS) + "\n", encoding="utf-8"
    )
    (base / "test_dummy.py").write_text("import unittest\n", encoding="utf-8")
    findings = {
        "version": 1,
        "run": run,
        "status": "complete",
        "question": "Does it pass?",
        "findings": [
            {
                "id": "F1",
                "claim": "Checked.",
                "class": "measured",
                "sources": ["local/phase2/panel-s01/out.json"],
                "confidence": "high",
            }
        ],
        "unresolved": [],
        "tests": {"command": "python -m unittest", "count": 1, "failures": 0},
        "recommendation": "Proceed.",
        "next": "Done.",
    }
    (base / "findings.json").write_text(json.dumps(findings), encoding="utf-8")
    return base


class ValidityHandoffTests(unittest.TestCase):
    def test_check_accepts_valid_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _make_valid_run(root, "panel-s01")
            res = handoff.check("panel-s01", root=root)
            self.assertEqual(res["status"], "complete")
            self.assertEqual(res["files"], 5)

    def test_check_rejects_bad_run_name(self):
        with self.assertRaises(ValueError):
            handoff.parse_run("invalid-s01")

    def test_check_rejects_private_id_leak(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = _make_valid_run(root, "panel-s01")
            local_dir = root / "local" / "phase2" / "panel-s01"
            local_dir.mkdir(parents=True, exist_ok=True)
            (local_dir / "identifiers.json").write_text('["SECRET_DONOR_123"]', encoding="utf-8")
            (base / "REPORT.md").write_text(
                (base / "REPORT.md").read_text(encoding="utf-8") + "\nSECRET_DONOR_123\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                handoff.check("panel-s01", root=root)


if __name__ == "__main__":
    unittest.main()
