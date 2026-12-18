"""Untrained control and lock-gated driver tests. Fixture config and synthetic patches only;
no real weights are used. Outputs are written under local/vision/_scratch and removed afterwards."""
import json
import shutil
import tempfile
from pathlib import Path
from unittest import TestCase

import numpy as np

from streams.vision import extract as ex
from streams.vision import phikon as ph
from streams.vision import untrained as un
from streams.vision import run_slides as rs
from streams.vision.tests.test_extract import make_patch
from streams.vision.tests.test_phikon import FIX_CFG

SCRATCH = ex.OUT_ROOT / "_scratch"
VISION_DIR = ex.ROOT / "streams" / "vision"


def code_map():
    out = {}
    for f in sorted(VISION_DIR.glob("*.py")):
        out[f.relative_to(ex.ROOT).as_posix()] = ex.file_sha256(f)
    return out


class Base(TestCase):
    @classmethod
    def setUpClass(cls):
        from transformers import ViTConfig
        SCRATCH.mkdir(parents=True, exist_ok=True)
        cls.tmp = Path(tempfile.mkdtemp(prefix="untrained_test_", dir=SCRATCH))
        cfg_dir = cls.tmp / "cfg"
        cfg_dir.mkdir()
        ViTConfig(**FIX_CFG).to_json_file(str(cfg_dir / "config.json"))
        cls.config = cfg_dir / "config.json"
        cls.pins = dict(ph.PINNED, config_sha256=ex.file_sha256(cls.config))
        cls.patches = {}
        for i, s in enumerate(["S1", "S2"]):
            p = cls.tmp / f"{s}.h5"
            make_patch(p, [f"{s}-{k}" for k in range(4)], n_img=4, size=224, seed=i + 3)
            cls.patches[s] = p

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def setUp(self):
        self._t = tempfile.TemporaryDirectory(dir=self.tmp)
        self.out = Path(self._t.name) / "out"
        self.lock = Path(self._t.name) / "lock.json"
        self.lock.write_text(json.dumps({"code": code_map()}), encoding="utf-8")

    def tearDown(self):
        self._t.cleanup()

    def run_driver(self, **kw):
        return rs.run_encoder("untrained_vitb16", self.lock, ["S1", "S2"],
                              patch_for=lambda s: self.patches[s], out_root=self.out,
                              config_path=self.config, pins=self.pins, batch_size=2, chunk_size=3, **kw)


class UntrainedTests(Base):
    def test_seeded_digest_is_reproducible_in_process(self):
        cfg = un.load_config(self.config, self.pins)
        d1 = un.state_digest(un.init_model(cfg))
        d2 = un.state_digest(un.init_model(cfg))
        self.assertEqual(d1, d2)

    def test_outputs_labelled_control_and_shape(self):
        self.run_driver()
        meta = json.loads((self.out / "untrained_vitb16" / "S1" / "metadata.json").read_text())
        self.assertFalse(meta["evidence"])
        self.assertIn("UNTRAINED CONTROL", meta["weight_note"])
        self.assertEqual(meta["encoder"], "untrained_vitb16")
        ids, emb, _ = ex.load_embeddings(self.out / "untrained_vitb16" / "S1")
        self.assertEqual(emb.shape, (4, 768))
        self.assertEqual(emb.dtype, np.float32)
        self.assertEqual(ids, [f"S1-{k}" for k in range(4)])

    def test_digest_change_refused(self):
        rec = self.out / "untrained_vitb16" / "init_digest.json"
        rec.parent.mkdir(parents=True, exist_ok=True)
        rec.write_text(json.dumps({"weight_sha256": "0" * 64}))
        with self.assertRaises(un.UntrainedDigestChanged):
            un.run_untrained(self.patches["S1"], "S1", out_root=self.out, config_path=self.config,
                             pins=self.pins)

    def test_mixing_refused(self):
        folder = self.out / "untrained_vitb16" / "S1"
        folder.mkdir(parents=True)
        (folder / "metadata.json").write_text(json.dumps({"encoder": "phikon", "status": "complete"}))
        with self.assertRaises(ex.VisionError) as cm:
            un.run_untrained(self.patches["S1"], "S1", out_root=self.out, config_path=self.config,
                             pins=self.pins)
        self.assertIn("mix", str(cm.exception))


class DriverTests(Base):
    def test_refuses_missing_lock_before_any_work(self):
        missing = Path(self.lock.parent) / "absent.json"
        with self.assertRaises(rs.LockError):
            rs.run_encoder("untrained_vitb16", missing, ["S1"], lambda s: self.patches[s],
                           out_root=self.out, config_path=self.config, pins=self.pins)
        self.assertFalse((self.out / "untrained_vitb16").exists())

    def test_refuses_wrong_code_hash(self):
        bad = dict(code_map())
        bad["streams/vision/extract.py"] = "0" * 64
        self.lock.write_text(json.dumps({"code": bad}))
        with self.assertRaises(rs.LockError) as cm:
            self.run_driver()
        self.assertIn("mismatch", str(cm.exception))
        self.assertFalse((self.out / "untrained_vitb16").exists())

    def test_refuses_empty_or_foreign_code_entries(self):
        self.lock.write_text(json.dumps({"code": {}}))
        with self.assertRaises(rs.LockError):
            self.run_driver()
        self.lock.write_text(json.dumps({"code": {"config/plan.json": "0" * 64}}))
        with self.assertRaises(rs.LockError):
            self.run_driver()

    def test_resume_skips_verified_and_refuses_corruption(self):
        self.run_driver()
        lines = (self.out / "untrained_vitb16" / "progress.txt").read_text().splitlines()
        self.assertEqual(len(lines), 2)
        self.assertTrue(all(" complete " in l for l in lines))
        self.run_driver()
        lines = (self.out / "untrained_vitb16" / "progress.txt").read_text().splitlines()
        self.assertEqual(len(lines), 4)
        self.assertTrue(all("skip-verified" in l for l in lines[2:]))
        np.save(self.out / "untrained_vitb16" / "S2" / "embeddings.npy", np.zeros((4, 768), np.float32),
                allow_pickle=False)
        with self.assertRaises(ex.VisionError):
            self.run_driver()
        lines = (self.out / "untrained_vitb16" / "progress.txt").read_text().splitlines()
        self.assertIn("verify-failed", lines[-1])

    def test_partial_slide_resumes_via_extractor(self):
        self.lock.write_text(json.dumps({"code": code_map()}))
        part = un.run_untrained(self.patches["S1"], "S1", out_root=self.out, config_path=self.config,
                                pins=self.pins, batch_size=2, chunk_size=3, max_chunks=1)
        self.assertEqual(part["status"], "partial")
        self.run_driver()
        lines = (self.out / "untrained_vitb16" / "progress.txt").read_text().splitlines()
        self.assertIn("S1 complete", lines[0])
        _, emb, _ = ex.load_embeddings(self.out / "untrained_vitb16" / "S1")
        self.assertEqual(emb.shape, (4, 768))

    def test_unknown_encoder_refused(self):
        with self.assertRaises(rs.LockError):
            rs.run_encoder("phikon-x", self.lock, ["S1"], lambda s: self.patches[s], out_root=self.out)

    def test_phikon_requires_weights_dir(self):
        with self.assertRaises(rs.LockError):
            rs.run_encoder("phikon", self.lock, ["S1"], lambda s: self.patches[s], out_root=self.out)
