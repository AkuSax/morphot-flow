"""Deterministic offline unit tests for phase2.production.s05.cache (synthetic data only)."""
from __future__ import annotations

import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np

from phase2.production.s05 import cache as cache_mod
from phase2.production.s05.cache import (
    CacheIntegrityError,
    CacheKey,
    EmbeddingCache,
    config_digest,
    make_cache_key,
    validate_embeddings,
)

ENC = config_digest({"encoder": "synthetic-a", "weights": "v1"})
ENC_B = config_digest({"encoder": "synthetic-a", "weights": "v2"})
PRE = config_digest({"strategy": "fov_preserving_resize_224"})
PRE_B = config_digest({"strategy": "center_crop_224"})
IDS = ("tile_0003", "tile_0001", "tile_0002")


def _key(ids=IDS, enc=ENC, pre=PRE) -> CacheKey:
    return make_cache_key(ids, encoder_digest=enc, preprocessing_digest=pre)


def _emb(n=3, dim=4, seed=0, dtype=np.float32) -> np.ndarray:
    return np.random.default_rng(seed).normal(size=(n, dim)).astype(dtype)


class CacheKeyTests(unittest.TestCase):
    def test_digest_is_deterministic(self):
        self.assertEqual(_key().digest, _key().digest)
        self.assertRegex(_key().digest, r"^[0-9a-f]{64}$")

    def test_tile_order_changes_digest(self):
        self.assertNotEqual(_key().digest, _key(ids=tuple(reversed(IDS))).digest)

    def test_tile_membership_changes_digest(self):
        self.assertNotEqual(_key().digest, _key(ids=IDS[:2]).digest)

    def test_encoder_and_preprocessing_digests_change_digest(self):
        base = _key().digest
        self.assertNotEqual(base, _key(enc=ENC_B).digest)
        self.assertNotEqual(base, _key(pre=PRE_B).digest)

    def test_tile_ids_are_stored_as_tuple(self):
        self.assertEqual(_key(ids=list(IDS)).tile_ids, IDS)

    def test_rejects_duplicates(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            _key(ids=("a", "b", "a"))

    def test_rejects_empty(self):
        with self.assertRaisesRegex(ValueError, "at least one"):
            _key(ids=())

    def test_rejects_bad_tile_ids(self):
        for bad in ("", " a", "a ", "a\x00b", 7, None):
            with self.subTest(bad=bad), self.assertRaises((ValueError, TypeError)):
                _key(ids=("ok", bad))

    def test_rejects_single_string_as_ids(self):
        with self.assertRaises(TypeError):
            _key(ids="tile_1")

    def test_rejects_bad_digests(self):
        for bad in ("A" * 64, "abc", "g" * 64, 123, ENC.upper()):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                _key(enc=bad)
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                _key(pre=bad)

    def test_config_digest_is_order_insensitive_for_dict_keys(self):
        self.assertEqual(config_digest({"a": 1, "b": 2}), config_digest({"b": 2, "a": 1}))
        self.assertNotEqual(config_digest({"a": 1}), config_digest({"a": 2}))


class ValidateEmbeddingsTests(unittest.TestCase):
    def test_accepts_supported_float_dtypes(self):
        for dtype in (np.float16, np.float32, np.float64):
            out = validate_embeddings(_emb(dtype=dtype), 3)
            self.assertEqual(out.dtype, dtype)
            self.assertTrue(out.flags["C_CONTIGUOUS"])

    def test_rejects_wrong_shape_rows_dtype_and_nonfinite(self):
        with self.assertRaisesRegex(ValueError, "2-D"):
            validate_embeddings(np.zeros(3, dtype=np.float32), 3)
        with self.assertRaisesRegex(ValueError, "rows"):
            validate_embeddings(_emb(n=2), 3)
        with self.assertRaisesRegex(ValueError, "dimension"):
            validate_embeddings(np.zeros((3, 0), dtype=np.float32), 3)
        with self.assertRaisesRegex(ValueError, "dtype"):
            validate_embeddings(np.zeros((3, 2), dtype=np.int64), 3)
        with self.assertRaisesRegex(ValueError, "dtype"):
            validate_embeddings(np.zeros((3, 2), dtype=object), 3)
        bad = _emb()
        bad[1, 2] = np.nan
        with self.assertRaisesRegex(ValueError, "non-finite"):
            validate_embeddings(bad, 3)


class _TempCacheMixin:
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name) / "cache"
        self.cache = EmbeddingCache(self.root)

    def tearDown(self):
        self._tmp.cleanup()


class RoundTripTests(_TempCacheMixin, unittest.TestCase):
    def test_miss_returns_none(self):
        self.assertIsNone(self.cache.load(_key()))
        self.assertFalse(self.cache.contains(_key()))

    def test_store_then_load_round_trip_preserves_values_and_dtype(self):
        for dtype in (np.float16, np.float32, np.float64):
            with self.subTest(dtype=dtype):
                key = _key(enc=config_digest({"d": dtype.__name__}))
                emb = _emb(dtype=dtype, seed=5)
                self.cache.store(key, emb)
                self.assertTrue(self.cache.contains(key))
                loaded = self.cache.load(key)
                self.assertEqual(loaded.dtype, dtype)
                np.testing.assert_array_equal(loaded, emb)

    def test_entry_directory_is_named_by_key_digest(self):
        entry = self.cache.store(_key(), _emb())
        self.assertEqual(entry, self.root / _key().digest)
        self.assertTrue((entry / cache_mod.MANIFEST_FILENAME).is_file())

    def test_reordered_ids_are_a_miss_not_a_false_hit(self):
        self.cache.store(_key(), _emb())
        self.assertIsNone(self.cache.load(_key(ids=tuple(reversed(IDS)))))

    def test_store_rejects_invalid_embeddings_and_writes_nothing(self):
        with self.assertRaises(ValueError):
            self.cache.store(_key(), _emb(n=2))
        self.assertFalse(self.root.exists() and any(self.root.iterdir()))

    def test_manifest_records_provenance(self):
        key = _key()
        self.cache.store(key, _emb(dtype=np.float64))
        manifest = json.loads((self.cache.entry_dir(key) / cache_mod.MANIFEST_FILENAME).read_text())
        self.assertEqual(manifest["key_digest"], key.digest)
        self.assertEqual(manifest["encoder_digest"], ENC)
        self.assertEqual(manifest["preprocessing_digest"], PRE)
        self.assertEqual(manifest["tile_ids"], list(IDS))
        self.assertEqual((manifest["n_tiles"], manifest["dim"], manifest["dtype"]), (3, 4, "float64"))


class GetOrComputeTests(_TempCacheMixin, unittest.TestCase):
    def test_computes_once_then_serves_from_cache(self):
        calls = []

        def compute(ids):
            calls.append(ids)
            return _emb(n=len(ids), seed=1)

        key = _key()
        first = self.cache.get_or_compute(key, compute)
        second = self.cache.get_or_compute(key, compute)
        self.assertEqual(calls, [IDS])
        np.testing.assert_array_equal(first, second)

    def test_bad_compute_output_is_never_cached(self):
        key = _key()
        with self.assertRaises(ValueError):
            self.cache.get_or_compute(key, lambda ids: np.zeros((1, 4), dtype=np.float32))
        self.assertFalse(self.cache.contains(key))

    def test_compute_receives_ids_in_key_order(self):
        seen = []
        self.cache.get_or_compute(_key(), lambda ids: (seen.append(ids), _emb())[1])
        self.assertEqual(seen, [IDS])


class EvictTests(_TempCacheMixin, unittest.TestCase):
    def test_evict_removes_entry(self):
        key = _key()
        self.cache.store(key, _emb())
        self.assertTrue(self.cache.evict(key))
        self.assertIsNone(self.cache.load(key))
        self.assertFalse(self.cache.entry_dir(key).exists())
        self.assertFalse(self.cache.evict(key))


class IntegrityTests(_TempCacheMixin, unittest.TestCase):
    def _stored(self):
        key = _key()
        self.cache.store(key, _emb(seed=9))
        return key, self.cache.entry_dir(key)

    def _payload(self, entry: Path) -> Path:
        manifest = json.loads((entry / cache_mod.MANIFEST_FILENAME).read_text())
        return entry / manifest["payload_file"]

    def test_corrupted_payload_bytes_raise(self):
        key, entry = self._stored()
        p = self._payload(entry)
        data = bytearray(p.read_bytes())
        data[-1] ^= 0xFF
        p.write_bytes(bytes(data))
        with self.assertRaisesRegex(CacheIntegrityError, "SHA-256"):
            self.cache.load(key)

    def test_missing_payload_raises(self):
        key, entry = self._stored()
        self._payload(entry).unlink()
        with self.assertRaisesRegex(CacheIntegrityError, "missing"):
            self.cache.load(key)

    def test_unreadable_manifest_raises(self):
        key, entry = self._stored()
        (entry / cache_mod.MANIFEST_FILENAME).write_text("{not json")
        with self.assertRaisesRegex(CacheIntegrityError, "unreadable"):
            self.cache.load(key)

    def test_manifest_tile_id_tampering_raises(self):
        key, entry = self._stored()
        mp = entry / cache_mod.MANIFEST_FILENAME
        m = json.loads(mp.read_text())
        m["tile_ids"] = list(reversed(m["tile_ids"]))
        mp.write_text(json.dumps(m))
        with self.assertRaisesRegex(CacheIntegrityError, "tile_ids"):
            self.cache.load(key)

    def test_manifest_key_digest_tampering_raises(self):
        key, entry = self._stored()
        mp = entry / cache_mod.MANIFEST_FILENAME
        m = json.loads(mp.read_text())
        m["encoder_digest"] = ENC_B
        mp.write_text(json.dumps(m))
        with self.assertRaisesRegex(CacheIntegrityError, "encoder_digest"):
            self.cache.load(key)

    def test_path_traversal_in_payload_name_raises(self):
        key, entry = self._stored()
        mp = entry / cache_mod.MANIFEST_FILENAME
        m = json.loads(mp.read_text())
        m["payload_file"] = "../../evil.npy"
        mp.write_text(json.dumps(m))
        with self.assertRaisesRegex(CacheIntegrityError, "payload_file"):
            self.cache.load(key)

    def test_pickled_payload_is_rejected(self):
        key, entry = self._stored()
        obj = np.empty(3, dtype=object)
        obj[:] = [1, 2, 3]
        buf = io.BytesIO()
        np.save(buf, obj, allow_pickle=True)
        payload = buf.getvalue()
        import hashlib

        sha = hashlib.sha256(payload).hexdigest()
        mp = entry / cache_mod.MANIFEST_FILENAME
        m = json.loads(mp.read_text())
        m["payload_file"] = f"embeddings.{sha}.npy"
        m["payload_sha256"] = sha
        (entry / m["payload_file"]).write_bytes(payload)
        mp.write_text(json.dumps(m))
        with self.assertRaises(CacheIntegrityError):
            self.cache.load(key)


class AtomicityTests(_TempCacheMixin, unittest.TestCase):
    def test_interrupted_overwrite_keeps_previous_valid_entry(self):
        key = _key()
        original = _emb(seed=1)
        self.cache.store(key, original)

        import os as real_os

        real_replace = real_os.replace
        calls = {"n": 0}

        def flaky_replace(src, dst):
            calls["n"] += 1
            if Path(dst).name == cache_mod.MANIFEST_FILENAME:
                raise OSError("simulated crash before manifest commit")
            return real_replace(src, dst)

        with mock.patch.object(cache_mod.os, "replace", side_effect=flaky_replace):
            with self.assertRaises(OSError):
                self.cache.store(key, _emb(seed=2))

        self.assertGreaterEqual(calls["n"], 2)
        np.testing.assert_array_equal(self.cache.load(key), original)
        leftovers = [p.name for p in self.cache.entry_dir(key).iterdir() if p.name.startswith(".")]
        self.assertEqual(leftovers, [], "temporary files must be cleaned up after failure")

    def test_crash_before_any_commit_is_a_clean_miss(self):
        key = _key()
        with mock.patch.object(cache_mod.os, "replace", side_effect=OSError("boom")):
            with self.assertRaises(OSError):
                self.cache.store(key, _emb())
        self.assertIsNone(self.cache.load(key))
        self.assertFalse(self.cache.contains(key))

    def test_overwrite_with_same_content_is_idempotent(self):
        key = _key()
        emb = _emb(seed=4)
        self.cache.store(key, emb)
        self.cache.store(key, emb)
        np.testing.assert_array_equal(self.cache.load(key), emb)


if __name__ == "__main__":
    unittest.main()
