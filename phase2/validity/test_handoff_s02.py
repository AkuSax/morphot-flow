"""Tests for phase2.validity.handoff_s02."""
import json
from pathlib import Path
import tempfile
import unittest

from phase2.validity import handoff, handoff_s02


def _make_run(root: Path, run: str = "leakage-s02"):
    (root / "phase2" / "validity").mkdir(parents=True, exist_ok=True)
    (root / "phase2" / "validity" / "CONTRACT_S02.md").write_text("# s02\n", encoding="utf-8")
    base = handoff_s02.run_dir(run, root)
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
                "sources": ["local/phase2/leakage-s02/out.json"],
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


class ValidityHandoffS02Tests(unittest.TestCase):
    def test_accepts_new_roles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for run in ("panel-s02", "alignment-s02", "leakage-s02", "design-s02", "provenance-s02", "challenge-s02"):
                _make_run(root, run)
                res = handoff_s02.check(run, root=root)
                self.assertEqual(res["run"], run)
                self.assertEqual(res["status"], "complete")

    def test_rejects_unknown_role(self):
        with self.assertRaises(ValueError):
            handoff_s02.parse_run("unknown-s02")


if __name__ == "__main__":
    unittest.main()
