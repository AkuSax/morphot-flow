"""Tests for correlated noise (H2 bound) and the transfer gate (H3). Synthetic only."""
import unittest
from unittest import mock

import numpy as np

from streams.baseline.config import COUNT_COLS, DENSITY_COLS, FRACTION_COLS
from streams.methods import correlated_noise as cn
from streams.methods import transfer_gate as tg
from streams.methods.simulate import simulate


def synthetic_cells(n=300, seed=3):
    rng = np.random.default_rng(seed)
    cells = np.zeros((n, 28))
    for off, col_count, col_frac, col_den in ((0, COUNT_COLS[:5], FRACTION_COLS[:5], DENSITY_COLS[0]),
                                              (14, COUNT_COLS[5:], FRACTION_COLS[5:], DENSITY_COLS[1])):
        c = rng.poisson(4.0, size=(n, 5)).astype(float)
        k = c.sum(1)
        f = np.where(k[:, None] > 0, c / np.maximum(k[:, None], 1e-300), 0.0)
        cells[:, col_count] = np.log1p(c)
        cells[:, col_frac] = f
        cells[:, col_den] = np.log1p(k)
    cells[:, [11, 12, 13, 25, 26, 27]] = rng.uniform(0, 1, (n, 6))
    return cells


class NoiseIdentities(unittest.TestCase):
    def test_zero_noise_is_identity(self):
        cells = synthetic_cells()
        n35, n150 = cn.raw_counts(cells)
        rng = np.random.default_rng(1)
        self.assertTrue(np.array_equal(cn.noise_independent(n35, 0.0, rng), n35))
        self.assertTrue(np.array_equal(cn.noise_confusion(n35, 0.0, 0.0, rng), n35))

    def test_rebuild_reproduces_original_blocks(self):
        cells = synthetic_cells()
        n35, n150 = cn.raw_counts(cells)
        rebuilt = cn.rebuild_cells(cells, n35, n150)
        from streams.baseline.features import base_blocks
        xy = np.random.default_rng(0).uniform(0, 1000, (cells.shape[0], 2))
        a = base_blocks(cells, xy)["combined"]
        b = base_blocks(rebuilt, xy)["combined"]
        self.assertLess(np.abs(a - b).max(), 1e-8)

    def test_confusion_conserves_nuclei_per_spot(self):
        cells = synthetic_cells()
        n35, _ = cn.raw_counts(cells)
        noisy = cn.noise_confusion(n35, 0.4, 0.5, np.random.default_rng(2))
        self.assertTrue(np.allclose(noisy.sum(1), np.rint(n35).sum(1)))

    def test_independent_noise_changes_fractions(self):
        cells = synthetic_cells()
        n35, n150 = cn.raw_counts(cells)
        noisy = cn.rebuild_cells(cells, cn.noise_independent(n35, 0.5, np.random.default_rng(3)),
                                 cn.noise_independent(n150, 0.5, np.random.default_rng(4)))
        self.assertGreater(np.abs(noisy[:, FRACTION_COLS] - cells[:, FRACTION_COLS]).max(), 0.01)


class Calibration(unittest.TestCase):
    def test_bisect_finds_target_for_decreasing_function(self):
        x = cn.bisect(lambda s: np.exp(-s), 0.0, 4.0, 0.5, increasing=False)
        self.assertAlmostEqual(x, np.log(2), places=4)

    def test_reliability_drops_with_noise(self):
        cells = synthetic_cells(400)
        clean = {"a": cn.fractions_from(cells)}
        n35, n150 = cn.raw_counts(cells)
        low = cn.rebuild_cells(cells, cn.noise_independent(n35, 0.2, np.random.default_rng(5)),
                               cn.noise_independent(n150, 0.2, np.random.default_rng(6)))
        high = cn.rebuild_cells(cells, cn.noise_independent(n35, 1.5, np.random.default_rng(5)),
                                cn.noise_independent(n150, 1.5, np.random.default_rng(6)))
        r_low = cn.reliability(clean, {"a": cn.fractions_from(low)}, slice(0, 10))
        r_high = cn.reliability(clean, {"a": cn.fractions_from(high)}, slice(0, 10))
        self.assertGreater(r_low, r_high)


class RegionNoise(unittest.TestCase):
    def test_fields_are_unit_variance_and_smooth(self):
        xy = np.random.default_rng(0).uniform(0, 1000, (800, 2))
        f = cn.smooth_class_fields(xy, 500.0, np.random.default_rng(1))
        self.assertTrue(np.allclose(f.std(axis=0), 1.0, atol=1e-6))
        # neighbouring spots are more alike than distant spots
        near = np.corrcoef(f[:, 0], f[:, 0])[0, 1]
        self.assertEqual(round(near, 6), 1.0)
        d = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
        close = d < 60
        far = d > 600
        prod = np.outer(f[:, 0], f[:, 0])
        self.assertGreater(prod[close].mean(), prod[far].mean())

    def test_region_zero_is_identity_and_same_field_both_radii(self):
        n = np.arange(12, dtype=float).reshape(4, 3)
        self.assertTrue(np.array_equal(cn.noise_region(n, np.ones((4, 3)), 0.0), n))
        field = np.ones((4, 3))
        out = cn.noise_region(n, field, 0.5)
        self.assertTrue(np.allclose(out, n * np.exp(0.5)))

    def test_region_calibration_reaches_target_on_small_set(self):
        cells = synthetic_cells(250)
        xy = np.random.default_rng(7).uniform(0, 1000, (250, 2))
        cells_by = {"a": cells, "b": synthetic_cells(250, seed=8)}
        xy_by = {"a": xy, "b": xy}
        cal = cn.calibrate_kind(cells_by, xy_by, "region", targets=(0.74,), ell=500.0)
        self.assertGreater(cal[0.74], 0.0)


class GateLogic(unittest.TestCase):
    def rows_for(self, deficits, arm="full"):
        out = []
        for (a, b), d in zip(tg.PAIRS, deficits):
            for held in (a, b):
                out.append({"block": "combined", "pair": f"{a}/{b}", "held_out": held, "mate": a if held == b else b,
                            "arm": arm, "seed": 0, "deficit": d})
        return out

    def test_gate_passes_with_three_pairs_above_threshold(self):
        s = tg.summarize(self.rows_for([0.05, 0.05, 0.05, 0.0]))
        self.assertTrue(s["gate"]["combined"]["full"]["passes"])
        self.assertEqual(s["gate"]["combined"]["full"]["pairs_above_0.03"], 3)

    def test_gate_fails_with_two_pairs(self):
        s = tg.summarize(self.rows_for([0.05, 0.05, 0.0, 0.01]))
        self.assertFalse(s["gate"]["combined"]["full"]["passes"])

    def test_gate_threshold_is_strict(self):
        s = tg.summarize(self.rows_for([0.03, 0.03, 0.03, 0.03]))
        self.assertEqual(s["gate"]["combined"]["full"]["pairs_above_0.03"], 0)


class TransferRunSmall(unittest.TestCase):
    def test_pair_block_runs_and_excludes_pair_from_training(self):
        slides, genes = simulate(9, "c_real_signal", n_studies=4, slides_per_study=2, n_spots=120, d=12, n_genes=120)
        data = {}
        study_of = {}
        for s in slides:
            C = np.asarray(s.C, float)
            data[s.slide_id] = {"C": {"combined": C, "fractions": C[:, :5]}, "E": np.asarray(s.E, float),
                                "Y": np.asarray(s.Y, float), "spots": np.asarray(s.barcodes),
                                "donor": None, "xy": np.asarray(s.xy, float), "study": s.study_id}
            study_of[s.slide_id] = s.study_id
        pairs = tuple((f"s{k}_0", f"s{k}_1") for k in range(4))
        with mock.patch.object(tg, "PAIRS", pairs):
            rows = tg.run_pair_block(data, genes, study_of, "combined", {s: data[s]["C"]["combined"] for s in data},
                                     rng_seeds=(1, 2))
        full = [r for r in rows if r["arm"] == "full"]
        size = [r for r in rows if r["arm"] == "size_matched"]
        self.assertEqual(len(full), 8)
        self.assertEqual(len(size), 8 * 2)
        self.assertTrue(all(np.isfinite(r["deficit"]) for r in rows))
        for r in size:
            self.assertEqual(r["n_mate_spots"], 120)


class EncoderHook(unittest.TestCase):
    def test_phikon_block_refused_until_embeddings_exist(self):
        import tempfile
        from pathlib import Path
        from streams.methods import phikon_eval as pe
        from streams.methods import alignment as al
        data = {"s1": {"spots": np.array(["a", "b", "c"]), "C": {"combined": np.ones((3, 2)), "fractions": np.ones((3, 1))},
                       "E": np.ones((3, 2))}}
        with tempfile.TemporaryDirectory() as tmp:
            old = pe.VISION
            pe.VISION = Path(tmp)
            try:
                with self.assertRaises(al.BlockedError):
                    tg.build_blocks(data, "phikon")
            finally:
                pe.VISION = old


if __name__ == "__main__":
    unittest.main()
