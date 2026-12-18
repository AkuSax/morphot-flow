"""Vision extractor tests. All inputs are synthetic FIXTURE data written to temp dirs."""
import json
import tempfile
from pathlib import Path
from unittest import TestCase

import h5py
import numpy as np

from streams.vision import extract as ex
from streams.vision import patch_audit

SIZE = 32  # fixture patch size; never a real patch geometry


def make_patch(path, barcodes, n_img=None, size=SIZE, seed=1, attrs=None):
    rng = np.random.default_rng(seed)
    n = len(barcodes) if n_img is None else n_img
    imgs = rng.integers(0, 256, size=(n, size, size, 3), dtype=np.uint8)
    with h5py.File(path, "w") as f:
        f.create_dataset("barcode", data=np.array(barcodes, dtype=object).reshape(-1, 1),
                         dtype=h5py.string_dtype("utf-8"))
        d = f.create_dataset("img", data=imgs)
        for k, v in (attrs or {}).items():
            d.attrs[k] = v
        f.create_dataset("coords", data=np.zeros((n, 2), dtype=np.int64))
    return imgs


class CountingBackend:
    def __init__(self, dim=8, fail_after=None):
        self.calls = 0
        self.rows = 0
        self.inner = ex.FixtureBackend(dim=dim)
        self.fail_after = fail_after

    def embed(self, x):
        self.calls += 1
        self.rows += x.shape[0]
        if self.fail_after is not None and self.calls > self.fail_after:
            raise RuntimeError("simulated crash")
        return self.inner.embed(x)


def spec_for(name="FIXTURE_test", weight="FIXTURE-WEIGHTS-A", mean=(0.5, 0.5, 0.5), dim=8,
             evidence=False):
    t = ex.Transform(input_size=SIZE, mean=mean, std=(0.5, 0.5, 0.5))
    return ex.EncoderSpec(name=name, weight_sha256=weight, dim=dim, transform=t,
                          pooling="fixture", evidence=evidence)


class ExtractorTests(TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.out = self.tmp / "out"

    def tearDown(self):
        self._tmp.cleanup()

    def test_ordered_digest_contract(self):
        self.assertEqual(ex.ordered_digest(["a"]), ex._sha_text("a\n"))
        self.assertEqual(ex.ordered_digest(["a", "b"]), ex._sha_text("a\nb\n"))

    def test_exact_barcodes_and_join(self):
        ids = ["AAAC-1", "AAAC-1 ", "ÄÖ-2", "X3"]
        imgs = make_patch(self.tmp / "p.h5", ids)
        frozen = ["X3", "AAAC-1 ", "AAAC-1"]
        be = CountingBackend()
        res = ex.extract_slide(self.tmp / "p.h5", "S1", spec_for(), be, out_root=self.out,
                               frozen_ids=frozen, batch_size=2, chunk_size=2)
        self.assertEqual(res["status"], "complete")
        got_ids, emb, meta = ex.load_embeddings(self.out / "FIXTURE_test" / "S1")
        self.assertEqual(got_ids, frozen)  # exact strings, trailing whitespace preserved
        self.assertEqual(emb.shape, (3, 8))
        self.assertEqual(emb.dtype, np.float32)
        self.assertTrue(np.isfinite(emb).all())
        self.assertEqual(be.rows, 3)  # only frozen IDs encoded, not the unlisted one
        # row for X3 must equal embedding of exactly that image (join by barcode)
        ref = be.inner.embed(ex.preprocess(imgs[[3]], spec_for().transform))
        np.testing.assert_allclose(emb[0], ref[0], rtol=1e-6)
        self.assertTrue(meta["image_only"])
        self.assertFalse(meta["evidence"])

    def test_row_mismatch_refused(self):
        with h5py.File(self.tmp / "bad.h5", "w") as f:
            f.create_dataset("barcode", data=np.array([b"A", b"B", b"C"], dtype=object).reshape(-1, 1),
                             dtype=h5py.string_dtype("utf-8"))
            f.create_dataset("img", data=np.zeros((4, SIZE, SIZE, 3), dtype=np.uint8))
        with self.assertRaises(ex.RowMismatchError):
            ex.extract_slide(self.tmp / "bad.h5", "S1", spec_for(), CountingBackend(), out_root=self.out)
        self.assertFalse((self.out / "FIXTURE_test" / "S1").exists())

    def test_duplicates_refused(self):
        make_patch(self.tmp / "dup.h5", ["A", "B", "A"])
        with self.assertRaises(ex.DuplicateBarcodeError):
            ex.extract_slide(self.tmp / "dup.h5", "S1", spec_for(), CountingBackend(), out_root=self.out)
        make_patch(self.tmp / "ok.h5", ["A", "B"])
        with self.assertRaises(ex.DuplicateBarcodeError):
            ex.extract_slide(self.tmp / "ok.h5", "S1", spec_for(), CountingBackend(), out_root=self.out,
                             frozen_ids=["A", "A"])

    def test_missing_keys_reported_not_truncated(self):
        make_patch(self.tmp / "m.h5", ["A", "B", "C"])
        with self.assertRaises(ex.MissingKeysError) as cm:
            ex.extract_slide(self.tmp / "m.h5", "S1", spec_for(), CountingBackend(), out_root=self.out,
                             frozen_ids=["A", "ZZZ", "C"])
        self.assertEqual(cm.exception.missing, ["ZZZ"])
        self.assertFalse((self.out / "FIXTURE_test" / "S1").exists())

    def test_resume_after_partial_matches_uninterrupted(self):
        ids = [f"BC{i:03d}" for i in range(10)]
        make_patch(self.tmp / "r.h5", ids, seed=7)
        full = ex.extract_slide(self.tmp / "r.h5", "S1", spec_for(), CountingBackend(),
                                out_root=self.tmp / "full", batch_size=3, chunk_size=4)
        self.assertEqual(full["n_chunks"], 3)
        part = ex.extract_slide(self.tmp / "r.h5", "S1", spec_for(), CountingBackend(),
                                out_root=self.out, batch_size=3, chunk_size=4, max_chunks=1)
        self.assertEqual(part["status"], "partial")
        self.assertFalse((self.out / "FIXTURE_test" / "S1" / "metadata.json").exists())
        be = CountingBackend()
        res = ex.extract_slide(self.tmp / "r.h5", "S1", spec_for(), be,
                               out_root=self.out, batch_size=3, chunk_size=4)
        self.assertEqual(res["status"], "complete")
        self.assertEqual(res["resumed_chunks"], 1)
        self.assertEqual(be.rows, 6)  # only the two remaining chunks recomputed
        _, e_resume, _ = ex.load_embeddings(self.out / "FIXTURE_test" / "S1")
        _, e_full, _ = ex.load_embeddings(self.tmp / "full" / "FIXTURE_test" / "S1")
        np.testing.assert_array_equal(e_resume, e_full)

    def test_cache_invalidation_on_weight_and_transform(self):
        make_patch(self.tmp / "c.h5", ["A", "B"])
        base = self.out / "FIXTURE_test" / "S1"
        be = CountingBackend()
        ex.extract_slide(self.tmp / "c.h5", "S1", spec_for(), be, out_root=self.out)
        self.assertEqual(be.rows, 2)
        be2 = CountingBackend()
        r = ex.extract_slide(self.tmp / "c.h5", "S1", spec_for(), be2, out_root=self.out)
        self.assertEqual(r["status"], "cached")
        self.assertEqual(be2.rows, 0)
        be3 = CountingBackend()
        r = ex.extract_slide(self.tmp / "c.h5", "S1", spec_for(weight="FIXTURE-WEIGHTS-B"), be3,
                             out_root=self.out)
        self.assertEqual(r["status"], "complete")
        self.assertEqual(be3.rows, 2)
        stale = [p for p in base.parent.iterdir() if ".stale-" in p.name]
        self.assertEqual(len(stale), 1)
        be4 = CountingBackend()
        ex.extract_slide(self.tmp / "c.h5", "S1", spec_for(weight="FIXTURE-WEIGHTS-B",
                                                          mean=(0.4, 0.5, 0.5)), be4, out_root=self.out)
        self.assertEqual(be4.rows, 2)
        meta = json.loads((base / "metadata.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["weight_sha256"], spec_for(weight="FIXTURE-WEIGHTS-B").weight_sha256)

    def test_nonfinite_embedding_refused(self):
        class Bad(CountingBackend):
            def embed(self, x):
                return np.full((x.shape[0], 8), np.nan, dtype=np.float32)
        make_patch(self.tmp / "n.h5", ["A"])
        with self.assertRaises(ex.VisionError):
            ex.extract_slide(self.tmp / "n.h5", "S1", spec_for(), Bad(), out_root=self.out)
        self.assertFalse((self.out / "FIXTURE_test" / "S1" / "metadata.json").exists())

    def test_wrong_dimension_refused(self):
        class Wrong(CountingBackend):
            def embed(self, x):
                return np.zeros((x.shape[0], 3), dtype=np.float32)
        make_patch(self.tmp / "w.h5", ["A"])
        with self.assertRaises(ex.VisionError):
            ex.extract_slide(self.tmp / "w.h5", "S1", spec_for(), Wrong(), out_root=self.out)

    def test_refuses_silent_resize(self):
        t = ex.Transform(input_size=224)
        with self.assertRaises(ex.VisionError):
            ex.preprocess(np.zeros((1, SIZE, SIZE, 3), dtype=np.uint8), t)
        t2 = ex.Transform(input_size=24, allow_resize=True)
        self.assertEqual(ex.preprocess(np.zeros((2, SIZE, SIZE, 3), dtype=np.uint8), t2).shape,
                         (2, 3, 24, 24))

    def test_fixture_guard_and_evidence_flag(self):
        make_patch(self.tmp / "g.h5", ["A"])
        with self.assertRaises(ex.VisionError):
            ex.extract_slide(self.tmp / "g.h5", "S1", spec_for(name="REAL_x", evidence=False),
                             CountingBackend(), out_root=self.out)
        with self.assertRaises(ex.VisionError):
            ex.extract_slide(self.tmp / "g.h5", "S1",
                             spec_for(name="REAL_x", weight="FIXTURE-X", evidence=True),
                             CountingBackend(), out_root=self.out)

    def test_missing_weights_refused_without_download(self):
        with self.assertRaises(FileNotFoundError):
            ex.weights_digest(self.tmp / "absent")
        with self.assertRaises(FileNotFoundError):
            ex.LocalWeightsBackend(self.tmp / "absent", "transformers", "hf_cls")
        empty = self.tmp / "empty"
        empty.mkdir()
        (empty / "config.json").write_text("{}")
        with self.assertRaises(FileNotFoundError):
            ex.weights_digest(empty)

    def test_weights_digest_changes_with_file(self):
        d = self.tmp / "w"
        d.mkdir()
        (d / "model.safetensors").write_bytes(b"abc")
        (d / "config.json").write_text("{}")
        h1 = ex.weights_digest(d)
        (d / "model.safetensors").write_bytes(b"abd")
        self.assertNotEqual(h1, ex.weights_digest(d))

    def test_load_embeddings_detects_tampered_ids(self):
        make_patch(self.tmp / "t.h5", ["A", "B"])
        ex.extract_slide(self.tmp / "t.h5", "S1", spec_for(), CountingBackend(), out_root=self.out)
        folder = self.out / "FIXTURE_test" / "S1"
        np.save(folder / "spot_ids.npy", np.array(["B", "A"], dtype=str), allow_pickle=False)
        with self.assertRaises(ex.VisionError):
            ex.load_embeddings(folder)


class PatchAuditTests(TestCase):
    def test_audit_fixture_pixel_size(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "fx.h5"
            make_patch(p, ["A", "B"], size=224, attrs={"pixel_size": 0.5, "downsample": 1.0,
                                                       "patch_size_target": 224})
            row, ids = patch_audit.audit_one(p)
            self.assertEqual(ids, ["A", "B"])
            self.assertEqual(row["n_patches"], 2)
            self.assertTrue(row["square_patch"])
            self.assertTrue(row["patch_size_matches_img"])
            self.assertEqual(row["derived_target_um_per_px"], 0.5)
            self.assertEqual(row["derived_patch_extent_um"], 112.0)
