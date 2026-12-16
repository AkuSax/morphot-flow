import json
import tempfile
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from tools import project


class ProjectTests(TestCase):
    def test_streams_have_briefs(self):
        for name in project.PLAN["streams"]:
            self.assertTrue((project.ROOT/"briefs"/(name+".md")).is_file())

    def test_receipt_integrity(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(project, "ROOT", Path(tmp)):
            base = Path(tmp)/"results"/"data"
            base.mkdir(parents=True)
            cfg = Path(tmp)/"config"/"plan.json"
            cfg.parent.mkdir()
            cfg.write_text("{}")
            note = base/"summary.md"
            note.write_text("synthetic fixture")
            r = {"stream":"data","status":"partial","command":"demo","finding":"test",
                 "limitation":"fixture","next":"test","input_revision":project.digest(cfg),
                 "artifacts":{"summary.md":project.digest(note)}}
            dest = base/"receipt.json"
            dest.write_text(json.dumps(r))
            self.assertEqual(project.validate("data")["status"],"partial")
            note.write_text("modified")
            with self.assertRaises(ValueError):
                project.validate("data")
            r["artifacts"] = {"summary.md":project.digest(note), "../../config/plan.json":project.digest(cfg)}
            dest.write_text(json.dumps(r))
            with self.assertRaises(ValueError):
                project.validate("data")

    def test_worker_roundtrip(self):
        from tools import receipt
        with tempfile.TemporaryDirectory() as tmp, patch.object(project, "ROOT", Path(tmp)), patch.object(receipt, "ROOT", Path(tmp)):
            base = Path(tmp)/"results"/"review"
            base.mkdir(parents=True)
            cfg = Path(tmp)/"config"/"plan.json"
            cfg.parent.mkdir()
            cfg.write_text("{}")
            (base/"summary.md").write_text("dummy")
            cmd = ["receipt", "review", "blocked", "--finding","demo", "--command","demo",
                   "--limitation","fixture", "--next","rerun"]
            with patch("sys.argv",cmd), patch("builtins.print"):
                receipt.main()
            self.assertEqual(project.validate("review")["status"],"blocked")
            cfg.write_text('{"version":2}')
            with self.assertRaises(ValueError):
                project.validate("review")

    def test_pilot_separation(self):
        p = project.PLAN
        self.assertNotIn(p["extra"],p["pilot"])
        self.assertNotIn(p["development"],p["replication"])
        self.assertEqual(len(set(p["pilot"])),11)
