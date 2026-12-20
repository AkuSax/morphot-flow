from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock

import numpy as np

from phase2.production.runner.prepared_inputs import SuppliedEmbeddings

from .cache import EmbeddingCache
from .embed_dir import (
    MANIFEST_FILENAME,
    ROW_IDS_FILENAME,
    X_FILENAME,
    EmbeddingDirectoryError,
    write_embedding_directory,
)
from phase2.production.features.extractor import DeterministicMockEncoder, preprocess_tiles

STRATEGY = "fov_preserving_resize_224"
INFERENCE = {"precision": "float32"}
SAMPLES = {"S1": ["t03", "t00", "t05"], "S2": ["t01", "t06", "t02", "t04"]}


class EmbedDirTest(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "emb"
        self.cache = EmbeddingCache(self.root / "cache")
        rng = np.random.default_rng(7)
        self.tiles = {f"t{i:02d}": rng.integers(0, 256, size=(256, 256, 3), dtype=np.uint8) for i in range(9)}
        self.encoder = DeterministicMockEncoder()
        self.encoder.encode_batch = Mock(wraps=self.encoder.encode_batch)
        self.reads = []

    def read_tiles(self, ids):
        self.reads.append(tuple(ids))
        return tuple(ids), np.stack([self.tiles[i] for i in ids])

    def write(self, samples=SAMPLES, batch_size=2):
        return write_embedding_directory(
            self.out, samples, self.read_tiles, self.encoder, self.cache,
            batch_size=batch_size, strategy=STRATEGY, inference_config=INFERENCE,
        )

    def snapshot(self):
        return {p.relative_to(self.out).as_posix(): p.read_bytes()
                for p in sorted(self.out.rglob("*")) if p.is_file()}

    def test_layout_round_trips_through_supplied_embeddings(self):
        manifest = self.write()
        files = sorted(self.snapshot())
        self.assertEqual(files, sorted([MANIFEST_FILENAME,
                                        "S1/" + X_FILENAME, "S1/" + ROW_IDS_FILENAME,
                                        "S2/" + X_FILENAME, "S2/" + ROW_IDS_FILENAME]))
        for code, ids in SAMPLES.items():
            x = np.load(self.out / code / X_FILENAME, allow_pickle=False)
            self.assertEqual(x.dtype, np.float32)
            self.assertEqual(x.shape, (len(ids), self.encoder.embed_dim))
            lines = (self.out / code / ROW_IDS_FILENAME).read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines, ids)
            self.assertEqual(manifest["samples"][code]["n_rows"], len(ids))

        # Test-only labels: the mock encoder's own id is rejected by the anti-mock guard.
        supplied = SuppliedEmbeddings.from_directory(
            self.out, list(SAMPLES),
            encoder_name="layout-roundtrip-fixture",
            encoder_digest=manifest["encoder_config_digest"],
            feature_source="frozen-embedding-layout-test",
            mmap=False,
        )
        for code, ids in SAMPLES.items():
            np.testing.assert_array_equal(supplied.by_sample[code],
                                          np.load(self.out / code / X_FILENAME, allow_pickle=False))
            self.assertEqual(list(supplied.row_ids[code]), ids)

    def test_row_order_is_preserved(self):
        self.write(batch_size=2)
        reference = DeterministicMockEncoder()
        for code, ids in SAMPLES.items():
            pixels, _ = preprocess_tiles(np.stack([self.tiles[i] for i in ids]), STRATEGY)
            expected = reference.encode_batch(pixels)
            got = np.load(self.out / code / X_FILENAME, allow_pickle=False)
            np.testing.assert_array_equal(got, expected)

    def test_resume_skips_valid_samples(self):
        self.write()
        calls = self.encoder.encode_batch.call_count
        reads = len(self.reads)
        before = self.snapshot()

        self.write()
        self.assertEqual(self.encoder.encode_batch.call_count, calls)
        self.assertEqual(len(self.reads), reads)
        self.assertEqual(self.snapshot(), before)

        # A new sample is the only one computed.
        self.write({**SAMPLES, "S3": ["t07", "t08"]})
        self.assertEqual(self.encoder.encode_batch.call_count, calls + 1)
        self.assertEqual(self.snapshot()[f"S1/{X_FILENAME}"], before[f"S1/{X_FILENAME}"])

    def test_tampered_embeddings_raise(self):
        self.write()
        x = np.load(self.out / "S1" / X_FILENAME, allow_pickle=False)
        np.save(self.out / "S1" / X_FILENAME, x + np.float32(1.0), allow_pickle=False)
        with self.assertRaises(EmbeddingDirectoryError):
            self.write()

    def test_tampered_row_ids_raise(self):
        self.write()
        path = self.out / "S2" / ROW_IDS_FILENAME
        path.write_text("\n".join(reversed(SAMPLES["S2"])) + "\n", encoding="utf-8")
        with self.assertRaises(EmbeddingDirectoryError):
            self.write()

    def test_changed_tile_list_for_existing_sample_raises(self):
        self.write()
        with self.assertRaises(EmbeddingDirectoryError):
            self.write({**SAMPLES, "S1": ["t00", "t03", "t05"]})

    def test_cross_sample_duplicate_rejected_before_any_write(self):
        with self.assertRaisesRegex(ValueError, "duplicate tile id 't01'"):
            self.write({"A": ["t00", "t01"], "B": ["t01", "t02"]})
        self.assertFalse(self.out.exists())
        self.assertEqual(self.reads, [])
        self.assertEqual(self.encoder.encode_batch.call_count, 0)

    def test_duplicate_within_sample_rejected(self):
        with self.assertRaisesRegex(ValueError, "within sample 'A'"):
            self.write({"A": ["t00", "t00"]})
        self.assertFalse(self.out.exists())

    def test_header_mismatch_on_resume_raises(self):
        self.write(batch_size=2)
        with self.assertRaises(EmbeddingDirectoryError):
            self.write(batch_size=3)
