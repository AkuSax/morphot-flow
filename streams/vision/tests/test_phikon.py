"""Phikon adapter tests. Weights are a RANDOM-INIT FIXTURE ViT-B/16 (same config as owkin/phikon),
written to a temporary directory under local/vision and deleted in tearDownClass.
These tests check plumbing only; the fixture is not Phikon and produces no evidence."""
import json
import shutil
import tempfile
from pathlib import Path
from unittest import TestCase

import numpy as np
import torch

from streams.vision import extract as ex
from streams.vision import phikon as ph
from streams.vision.tests.test_extract import make_patch

SCRATCH = ex.OUT_ROOT / "_scratch"  # under local/vision only, never the shared scratch
FIX_CFG = dict(hidden_size=768, num_hidden_layers=12, num_attention_heads=12, intermediate_size=3072,
               image_size=224, patch_size=16, layer_norm_eps=1e-6, hidden_act="gelu", qkv_bias=True,
               hidden_dropout_prob=0.0, attention_probs_dropout_prob=0.0)


def build_fixture_dir(parent):
    from transformers import ViTConfig, ViTModel
    d = Path(parent) / "FIXTURE_phikon_weights"
    d.mkdir(parents=True)
    torch.manual_seed(0)
    ViTModel(ViTConfig(**FIX_CFG), add_pooling_layer=False).save_pretrained(d, safe_serialization=True)
    pre = {"do_normalize": True, "do_resize": True, "image_mean": ph.PINNED["mean"],
           "image_std": ph.PINNED["std"], "size": 224}
    (d / "preprocessor_config.json").write_text(json.dumps(pre), encoding="utf-8")
    (d / "REVISION").write_text("FIXTURE-REVISION-NOT-PHIKON", encoding="utf-8")
    # drop any non-pinned extra files so only the fixture artefacts remain
    for f in list(d.iterdir()):
        if f.name not in ("config.json", "model.safetensors", "preprocessor_config.json", "REVISION"):
            f.unlink()
    return d


def fixture_pins(d):
    pins = dict(ph.PINNED)
    pins.update(revision="FIXTURE-REVISION-NOT-PHIKON",
                weights_bytes=(d / "model.safetensors").stat().st_size,
                weights_sha256=ex.file_sha256(d / "model.safetensors"),
                config_sha256=ex.file_sha256(d / "config.json"),
                preprocessor_sha256=ex.file_sha256(d / "preprocessor_config.json"))
    return pins


class PhikonTests(TestCase):
    @classmethod
    def setUpClass(cls):
        SCRATCH.mkdir(parents=True, exist_ok=True)
        cls.tmp = Path(tempfile.mkdtemp(prefix="phikon_fixture_", dir=SCRATCH))
        cls.wdir = build_fixture_dir(cls.tmp)
        cls.pins = fixture_pins(cls.wdir)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)  # deletes fixture weights

    def setUp(self):
        self._t = tempfile.TemporaryDirectory(dir=SCRATCH)
        self.out = Path(self._t.name) / "out"

    def tearDown(self):
        self._t.cleanup()

    def test_shape_dtype_determinism_on_fixture(self):
        be = ph.PhikonBackend(self.wdir)
        x = np.random.default_rng(1).standard_normal((2, 3, 224, 224)).astype(np.float32)
        a = be.embed(x)
        b = be.embed(x)
        self.assertEqual(a.shape, (2, 768))
        self.assertEqual(a.dtype, np.float32)
        self.assertTrue(np.isfinite(a).all())
        np.testing.assert_array_equal(a, b)

    def test_pinned_transform_has_no_resize_or_crop(self):
        spec = ph.make_spec(ph.PINNED, canonical=True)
        self.assertFalse(spec.transform.allow_resize)
        self.assertEqual(spec.transform.input_size, 224)
        with self.assertRaises(ex.VisionError):
            ex.preprocess(np.zeros((1, 200, 200, 3), dtype=np.uint8), spec.transform)
        x = ex.preprocess(np.full((1, 224, 224, 3), 255, dtype=np.uint8), spec.transform)
        self.assertAlmostEqual(float(x[0, 0, 0, 0]), (1 - 0.485) / 0.229, places=5)

    def test_hash_and_revision_refusal(self):
        self.assertTrue(ph.verify_dir(self.wdir, self.pins))
        with self.assertRaises(ph.PinMismatch):
            ph.verify_dir(self.wdir, ph.PINNED)  # revision differs
        bad = dict(self.pins, weights_sha256="0" * 64)
        with self.assertRaises(ph.PinMismatch):
            ph.verify_dir(self.wdir, bad)
        bad_pre = dict(self.pins, preprocessor_sha256="1" * 64)
        with self.assertRaises(ph.PinMismatch):
            ph.verify_dir(self.wdir, bad_pre)

    def test_barcode_order_and_resume(self):
        ids = [f"PH{i:02d}" for i in range(6)]
        patch = Path(self.out).parent / "p.h5"
        make_patch(patch, ids, n_img=6, size=224, seed=5)
        frozen = list(reversed(ids))
        full = ph.run_phikon(patch, "S", self.wdir, out_root=Path(self.out).parent / "full",
                             pins=self.pins, frozen_ids=frozen, batch_size=2, chunk_size=2)
        self.assertEqual(full["status"], "complete")
        part = ph.run_phikon(patch, "S", self.wdir, out_root=self.out, pins=self.pins,
                             frozen_ids=frozen, batch_size=2, chunk_size=2, max_chunks=1)
        self.assertEqual(part["status"], "partial")
        res = ph.run_phikon(patch, "S", self.wdir, out_root=self.out, pins=self.pins,
                            frozen_ids=frozen, batch_size=2, chunk_size=2)
        self.assertEqual(res["status"], "complete")
        self.assertEqual(res["resumed_chunks"], 1)
        got_ids, emb, meta = ex.load_embeddings(self.out / "FIXTURE_phikon" / "S")
        self.assertEqual(got_ids, frozen)
        _, emb_full, _ = ex.load_embeddings(Path(self.out).parent / "full" / "FIXTURE_phikon" / "S")
        np.testing.assert_allclose(emb, emb_full, rtol=1e-5, atol=1e-6)
        self.assertEqual(emb.shape, (6, 768))
        self.assertFalse(meta["evidence"])
        self.assertEqual(meta["encoder"], "FIXTURE_phikon")

    def test_fixture_cannot_write_canonical_directory(self):
        canonical = ex.OUT_ROOT / "phikon"
        def listing():
            return sorted((str(p), p.stat().st_mtime_ns) for p in canonical.rglob("*") if p.is_file())
        before = listing()  # real embeddings may already exist here
        patch = Path(self.out).parent / "q.h5"
        make_patch(patch, ["A", "B"], n_img=2, size=224, seed=2)
        with self.assertRaises(ex.VisionError):
            ph.run_phikon(patch, "S", self.wdir, out_root=ex.OUT_ROOT, pins=self.pins)
        self.assertEqual(listing(), before)

    def test_fixture_spec_is_labelled(self):
        spec = ph.make_spec(self.pins, canonical=False)
        self.assertFalse(spec.evidence)
        self.assertTrue(spec.name.startswith("FIXTURE"))
