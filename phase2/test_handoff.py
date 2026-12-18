from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from tools import handoff


class HandoffTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name).resolve()
        self.enterContext(patch.object(handoff, "ROOT", root))
        self.enterContext(patch.object(handoff.subprocess, "check_output", return_value="a" * 40))
        self.base = handoff.folder("data-a")
        self.base.mkdir(parents=True)
        self.source = root / "phase2/CONTRACT.md"
        self.source.write_text("contract")
        brief = root / "phase2/briefs/data.md"
        brief.parent.mkdir()
        brief.write_text("assignment")
        (self.base / "summary.md").write_text("fixture")

    def publish(self):
        handoff.publish("data-a", "partial", "test", "ok", "synthetic", "verify")

    def test_only_one_writer(self):
        self.publish()
        with self.assertRaises(FileExistsError):
            self.publish()
        self.assertEqual(handoff.validate("data-a")["status"], "partial")

    def test_detect_source_drift(self):
        self.publish()
        self.source.write_text("new")
        handoff.validate("data-a")
        with self.assertRaises(ValueError):
            handoff.validate("data-a", current=True)

    def test_detect_extra_file(self):
        self.publish()
        (self.base / "extra.md").write_text("extra")
        with self.assertRaises(ValueError):
            handoff.validate("data-a")

    def test_changed_evidence(self):
        self.publish()
        (self.base / "summary.md").write_text("new")
        with self.assertRaises(ValueError):
            handoff.validate("data-a")

    def test_reject_invalid_paths(self):
        for run in ("../foo", "data-../xx", "data-", "other-1"):
            with self.assertRaises(ValueError):
                handoff.folder(run)
