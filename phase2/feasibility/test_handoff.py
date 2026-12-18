import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from phase2.feasibility import handoff

REPORT = "\n".join(f"## {s}\n\ntext\n" for s in handoff.SECTIONS)


def findings(run="recovery-s01", **change):
    obj = dict(version=1, run=run, status="partial", question="q?",
               findings=[dict(id="F1", claim="c", sources=["https://example.org/a"],
                              confidence="high", **{"class": "documented"})],
               unresolved=[dict(id="U1", dependency="d", owner="authors", blocking=True)],
               tests=dict(command="cmd", count=3, failures=0), recommendation="r", next="n")
    obj.update(change)
    return obj


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.base = self.root / "phase2/feasibility/recovery"
        self.base.mkdir(parents=True)
        (self.root / "phase2/feasibility/CONTRACT.md").write_text("contract\n")
        (self.root / "local/phase2/recovery-s01").mkdir(parents=True)
        for name, text in {"SUMMARY.md": "short summary", "REPORT.md": REPORT,
                           "__init__.py": "", "test_x.py": "",
                           "findings.json": json.dumps(findings())}.items():
            (self.base / name).write_text(text)

    def tearDown(self):
        self.tmp.cleanup()

    def test_valid_report_passes(self):
        self.assertEqual(handoff.check("recovery-s01", self.root)["findings"], 1)

    def test_rejects_unknown_role_and_run(self):
        for run in ("data-s01", "recovery-1", "Recovery-s01"):
            with self.assertRaises(ValueError):
                handoff.role_of(run)

    def test_documented_claim_needs_link(self):
        bad = findings()
        bad["findings"][0]["sources"] = []
        with self.assertRaises(ValueError):
            handoff.validate_findings(bad, "recovery-s01")

    def test_rejects_bad_class_status_and_duplicates(self):
        for bad in (findings(status="done"), findings(run="reference-s01"),
                    findings(findings=[]), findings(unresolved=[dict(id="U", dependency="d",
                                                                     owner="x", blocking=True)])):
            with self.assertRaises(ValueError):
                handoff.validate_findings(bad, "recovery-s01")
        dup = findings()
        dup["findings"].append(dict(dup["findings"][0]))
        with self.assertRaises(ValueError):
            handoff.validate_findings(dup, "recovery-s01")

    def test_section_order_and_summary_length(self):
        (self.base / "REPORT.md").write_text("\n".join(
            f"## {s}\n" for s in reversed(handoff.SECTIONS)))
        with self.assertRaises(ValueError):
            handoff.check("recovery-s01", self.root)
        (self.base / "REPORT.md").write_text(REPORT)
        (self.base / "SUMMARY.md").write_text("word " * 201)
        with self.assertRaises(ValueError):
            handoff.check("recovery-s01", self.root)

    def test_detects_private_identifier_tokens(self):
        (self.root / "local/phase2/recovery-s01/identifiers.json").write_text(
            json.dumps(["SAMPLEX77"]))
        (self.base / "REPORT.md").write_text(REPORT + "\nsamplex77 appears\n")
        with self.assertRaisesRegex(ValueError, "identifiers"):
            handoff.check("recovery-s01", self.root)
        (self.base / "REPORT.md").write_text(REPORT + "\nSAMPLEX778 is another token\n")
        handoff.check("recovery-s01", self.root)

    def test_plain_words_are_not_scanned(self):
        (self.root / "local/phase2/recovery-s01/identifiers.json").write_text(
            json.dumps(["Total", "Control"]))
        (self.base / "REPORT.md").write_text(REPORT + "\nTotal Control counts\n")
        handoff.check("recovery-s01", self.root)

    def test_rejects_disallowed_files(self):
        (self.base / "data.npy").write_bytes(b"x")
        with self.assertRaises(ValueError):
            handoff.check("recovery-s01", self.root)

    def test_seal_once_and_detect_changes(self):
        subprocess.run(["git", "init", "-q"], cwd=self.root, check=True)
        subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t", "commit", "-q",
                        "--allow-empty", "-m", "t"], cwd=self.root, check=True)
        self.assertEqual(handoff.seal("recovery-s01", self.root)["status"], "partial")
        self.assertTrue((self.root / "phase2/feasibility/receipts/recovery-s01.json").is_file())
        with self.assertRaises(OSError):
            handoff.seal("recovery-s01", self.root)
        (self.base / "SUMMARY.md").write_text("changed")
        with self.assertRaises(ValueError):
            handoff.verify("recovery-s01", self.root)


if __name__ == "__main__":
    unittest.main()
