"""Deterministic unit tests for encoder-s01 audit utilities. Offline, no real IDs."""

import unittest

import numpy as np

try:
    from . import encoder_audit as ea
except ImportError:
    import encoder_audit as ea


class TestGeometry(unittest.TestCase):
    def test_b1_fov_um(self):
        self.assertAlmostEqual(ea.fov_um(256, 0.2125), 54.4, places=10)

    def test_resize_preserves_fov_and_rna_match(self):
        g = ea.resize_geometry(256, 0.2125, 224)
        self.assertAlmostEqual(g["fov_um"], 54.4, places=10)
        self.assertAlmostEqual(g["um_per_px_out"], 256 * 0.2125 / 224, places=10)
        self.assertEqual(g["area_retained"], 1.0)
        self.assertEqual(g["area_discarded"], 0.0)
        self.assertTrue(g["rna_footprint_match"])

    def test_center_crop_discards_boundary_area(self):
        g = ea.center_crop_geometry(256, 0.2125, 224)
        self.assertAlmostEqual(g["fov_um"], 47.6, places=10)
        self.assertAlmostEqual(g["area_retained"], 0.765625, places=10)
        self.assertAlmostEqual(g["area_discarded"], 0.234375, places=10)
        self.assertFalse(g["rna_footprint_match"])

    def test_center_crop_rejects_oversized_crop(self):
        with self.assertRaises(ValueError):
            ea.center_crop_geometry(224, 0.2125, 256)

    def test_scale_mismatch_against_midnight_and_phikon(self):
        eff = 256 * 0.2125 / 224
        m_pct = ea.scale_mismatch_pct(eff, (2.0, 1.0, 0.5, 0.25))
        p_pct = ea.scale_mismatch_pct(eff, (0.5,))
        self.assertAlmostEqual(m_pct, -2.857142857, places=6)
        self.assertAlmostEqual(p_pct, -51.428571429, places=6)

    def test_invalid_inputs_raise_value_error(self):
        with self.assertRaises(ValueError):
            ea.fov_um(0, 0.2125)
        with self.assertRaises(ValueError):
            ea.fov_um(256, -0.1)
        with self.assertRaises(ValueError):
            ea.scale_mismatch_pct(0.25, ())


class TestProvenanceAndEstimation(unittest.TestCase):
    def test_tma_tile_counts_sum_to_b1_total(self):
        self.assertEqual(sum(ea.B1_TMA_TILES.values()), ea.B1_TOTAL_TILES)

    def test_midnight_only_permissive_ungated(self):
        self.assertTrue(ea.is_permissive_ungated("midnight-12k"))
        self.assertFalse(ea.is_permissive_ungated("phikon-v2"))
        self.assertFalse(ea.is_permissive_ungated("uni2-h"))
        self.assertFalse(ea.is_permissive_ungated("ctranspath-port"))
        with self.assertRaises(ValueError):
            ea.is_permissive_ungated("nonexistent")

    def test_checkpoint_completeness_partial_detected(self):
        partial = ea.checkpoint_completeness(259_911_680, ea.MIDNIGHT_EXPECTED_BYTES)
        self.assertFalse(partial["complete"])
        self.assertAlmostEqual(partial["fraction"], 259_911_680 / ea.MIDNIGHT_EXPECTED_BYTES, places=8)
        full = ea.checkpoint_completeness(ea.MIDNIGHT_EXPECTED_BYTES, ea.MIDNIGHT_EXPECTED_BYTES)
        self.assertTrue(full["complete"])

    def test_estimate_extraction_midnight_vm_cpu(self):
        est = ea.estimate_extraction(ea.B1_TOTAL_TILES, 2.066, 3072, dtype_bytes=2)
        self.assertAlmostEqual(est["hours"], 56_707 / 2.066 / 3600.0, places=6)
        self.assertAlmostEqual(est["total_mb"], 56_707 * 6144 / 1_000_000.0, places=6)
        self.assertEqual(est["bytes_per_tile"], 6144)


class TestEmbeddingHealth(unittest.TestCase):
    def test_healthy_synthetic_embeddings_pass(self):
        rng = np.random.default_rng(0)
        emb = rng.normal(size=(8, 16)).astype(np.float32)
        res = ea.check_embeddings(emb, expected_dim=16)
        self.assertTrue(res["ok"])
        self.assertTrue(res["finite"])
        self.assertEqual(res["zero_rows"], 0)
        self.assertFalse(res["all_rows_identical"])

    def test_non_finite_embeddings_fail(self):
        emb = np.ones((4, 8), dtype=np.float32)
        emb[1, 3] = np.nan
        res = ea.check_embeddings(emb)
        self.assertFalse(res["ok"])
        self.assertFalse(res["finite"])

    def test_collapsed_identical_rows_fail(self):
        row = np.arange(8, dtype=np.float32)
        emb = np.tile(row, (4, 1))
        res = ea.check_embeddings(emb)
        self.assertFalse(res["ok"])
        self.assertTrue(res["all_rows_identical"])

    def test_zero_row_padding_fails(self):
        rng = np.random.default_rng(1)
        emb = rng.normal(size=(4, 8)).astype(np.float32)
        emb[2] = 0.0
        res = ea.check_embeddings(emb)
        self.assertFalse(res["ok"])
        self.assertEqual(res["zero_rows"], 1)

    def test_dimension_mismatch_raises(self):
        with self.assertRaises(ValueError):
            ea.check_embeddings(np.ones((2, 4)), expected_dim=8)

    def test_reproducibility_check(self):
        rng = np.random.default_rng(2)
        a = rng.normal(size=(4, 8))
        self.assertTrue(ea.check_reproducibility(a, a + 1e-7)["reproducible"])
        self.assertFalse(ea.check_reproducibility(a, a + 1e-3)["reproducible"])


if __name__ == "__main__":
    unittest.main()
