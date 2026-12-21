"""Unit tests for the matching and field side of phase2/s06/geometry/core.py.

Synthetic data only. Sign convention: d = H&E - Xenium (um).
Run from the repository root:
    python -B -W error -m unittest phase2.s06.geometry.test_fields -v
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import unittest  # noqa: E402

import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402
from scipy.spatial import distance  # noqa: E402

from phase2.s06.geometry import core  # noqa: E402


# ----------------------------------------------------------------------------- helpers
def _vote_scene(seed=11, offset=(1.0, -2.0), size=800.0, dens=0.004, sd=0.7,
                extra=0.2, drop=0.2, dfun=None):
    """Poisson nuclei in a size x size field. H&E = Xenium + d + N(0, sd), plus extra random H&E
    points and a fraction of Xenium points removed (their H&E partners stay in the H&E set)."""
    rng = np.random.default_rng(seed)
    n = int(rng.poisson(dens * size * size))
    xe_all = rng.uniform(0.0, size, (n, 2))
    if dfun is None:
        d = np.tile(np.asarray(offset, dtype=float), (n, 1))
    else:
        d = dfun(xe_all)
    he_true = xe_all + d + rng.normal(0.0, sd, (n, 2))
    keep = rng.random(n) >= drop
    m = int(round(extra * n))
    he = np.vstack([he_true, rng.uniform(0.0, size, (m, 2))])
    return xe_all[keep], he, d


def _xcorr_scene(seed=3):
    """Positive smooth image H (600x600, 1-um bins) and counts C with C(p) = H(p + s), s = (2, -3)
    in (dx, dy) bins, plus Poisson noise."""
    rng = np.random.default_rng(seed)
    big = ndi.gaussian_filter(rng.normal(size=(620, 620)), 4.0)
    big = (big - big.min()) / (big.max() - big.min()) + 0.05
    H = big[10:610, 10:610]
    # H[y - 3, x + 2] == big[y + 7, x + 12]
    lam = 20.0 * big[7:607, 12:612]
    C = rng.poisson(lam).astype(np.int64)
    return H.astype(np.float64), C


# ------------------------------------------------------------------------- 1. matching
class MatchTest(unittest.TestCase):
    def test_one_to_one_and_mutual_only(self):
        rng = np.random.default_rng(1)
        xe = rng.uniform(0, 100, (300, 2))
        he = np.vstack([xe + rng.normal(0, 1.5, (300, 2)), rng.uniform(0, 100, (60, 2))])
        ia, ib = core.mutual_nn(xe, he, 5.0)
        self.assertEqual(len(np.unique(ia)), len(ia))
        self.assertEqual(len(np.unique(ib)), len(ib))
        # brute-force mutual nearest neighbours within radius
        D = distance.cdist(xe, he)
        nn_x = np.argmin(D, axis=1)
        nn_h = np.argmin(D, axis=0)
        brute = {(i, int(nn_x[i])) for i in range(len(xe))
                 if nn_h[nn_x[i]] == i and D[i, nn_x[i]] < 5.0}
        self.assertEqual(set(zip(ia.tolist(), ib.tolist())), brute)
        self.assertTrue(len(brute) > 100)
        self.assertTrue((D[ia, ib] < 5.0).all())

    def test_not_plain_nearest_neighbour(self):
        # xe0 and xe1 both nearest to he0, but he0's nearest is xe0: only (0, 0) is mutual
        xe = np.array([[0.0, 0.0], [1.0, 0.0]])
        he = np.array([[0.4, 0.0]])
        ia, ib = core.mutual_nn(xe, he, 3.0)
        self.assertEqual(ia.tolist(), [0])
        self.assertEqual(ib.tolist(), [0])

    def test_radius_respected(self):
        xe, he = np.array([[0.0, 0.0]]), np.array([[5.0, 0.0]])
        ia, ib = core.mutual_nn(xe, he, 3.0)
        self.assertEqual(len(ia), 0)
        ia, ib = core.mutual_nn(xe, he, 6.0)
        self.assertEqual(ia.tolist(), [0])
        self.assertEqual(ib.tolist(), [0])

    def test_sign_is_he_minus_xenium(self):
        rng = np.random.default_rng(2)
        xe = rng.uniform(0, 200, (150, 2))
        he = xe + np.array([1.0, -2.0]) + rng.normal(0, 0.01, (150, 2))
        d, ix, ih = core.match(he, xe, 5.0)
        self.assertGreater(len(d), 130)  # a few noisy pairs are not mutual NN
        # a few chance mutual matches exist; the median and the inlier fraction carry the sign check
        np.testing.assert_allclose(np.median(d, axis=0), [1.0, -2.0], atol=0.02)
        self.assertGreater((np.hypot(*(d - [1.0, -2.0]).T) < 0.2).mean(), 0.9)
        np.testing.assert_allclose(d, he[ih] - xe[ix])

    def test_empty_inputs(self):
        e = np.empty((0, 2))
        some = np.array([[1.0, 1.0], [2.0, 2.0]])
        for a, b in ((e, some), (some, e), (e, e)):
            ia, ib = core.mutual_nn(a, b, 5.0)
            self.assertEqual(ia.size, 0)
            self.assertEqual(ib.size, 0)
            d, ix, ih = core.match(b, a, 5.0)
            self.assertEqual(len(d), 0)
            self.assertEqual(len(ix), 0)
            self.assertEqual(len(ih), 0)


# ----------------------------------------------------------------------- 2. distances
class DistanceStatsTest(unittest.TestCase):
    def test_known_vector(self):
        d = np.array([1.0, 3.0, 4.0, 6.0, 11.0])
        s = core.distance_stats(d)
        self.assertEqual(s["n"], 5)
        self.assertAlmostEqual(s["mean"], 5.0)
        self.assertAlmostEqual(s["median"], 4.0)
        self.assertAlmostEqual(s["p90"], np.percentile(d, 90))
        self.assertAlmostEqual(s["p95"], np.percentile(d, 95))
        self.assertAlmostEqual(s["max"], 11.0)
        self.assertAlmostEqual(s["frac_le_2"], 1 / 5)
        self.assertAlmostEqual(s["frac_le_4"], 3 / 5)
        self.assertAlmostEqual(s["frac_le_5"], 3 / 5)
        self.assertAlmostEqual(s["frac_le_10"], 4 / 5)

    def test_empty(self):
        self.assertEqual(core.distance_stats(np.empty(0)), {"n": 0})


# ------------------------------------------------------------------------ 3. centroids
class CentroidsTest(unittest.TestCase):
    def setUp(self):
        self.xy = np.array([[0.0, 0.0], [2.0, 0.0], [10.0, 10.0], [12.0, 10.0], [100.0, 100.0]])
        self.groups = np.array([0, 0, 1, 1, -1])

    def test_means_and_ignored_minus_one(self):
        c, n = core.centroids(self.xy, self.groups, min_n=2)
        np.testing.assert_allclose(c, [[1.0, 0.0], [11.0, 10.0]])
        self.assertEqual(n.tolist(), [2, 2])

    def test_min_n_filter(self):
        c, n = core.centroids(self.xy, np.array([0, 0, 1, 2, -1]), min_n=2)
        np.testing.assert_allclose(c, [[1.0, 0.0]])
        self.assertEqual(n.tolist(), [2])
        c, n = core.centroids(self.xy, self.groups, min_n=3)
        self.assertEqual(c.shape, (0, 2))
        self.assertEqual(len(n), 0)


# ---------------------------------------------------------------------- 4. count maps
class CountMapTest(unittest.TestCase):
    def test_binning_origin_and_drop(self):
        origin = (10.0, 20.0)
        xy = np.array([
            [10.5, 20.5],    # bin (x0, y0)
            [13.9, 22.1],    # x floor(3.9)=3, y floor(2.1)=2
            [9.9, 20.5],     # left of grid: dropped
            [15.0, 20.5],    # x == shape[1]: dropped
            [10.0, 24.0],    # y == shape[0]: dropped
        ])
        cm = core.count_map(xy, origin, (4, 5), 1.0)
        self.assertEqual(cm.shape, (4, 5))
        self.assertEqual(int(cm.sum()), 2)
        self.assertEqual(cm[0, 0], 1)
        self.assertEqual(cm[2, 3], 1)

    def test_bin_is_floor_of_offset_over_bin(self):
        origin = np.array([0.0, 0.0])
        xy = np.array([[4.2, 0.5], [5.9, 0.5], [6.0, 0.5]])
        cm = core.count_map(xy, origin, (1, 4), 2.0)
        # bins: floor(4.2/2)=2, floor(5.9/2)=2, floor(6/2)=3
        self.assertEqual(cm[0].tolist(), [0, 0, 2, 1])

    def test_add_counts_in_place(self):
        c = np.zeros((2, 2), dtype=np.int32)
        out = core.add_counts(c, np.array([[0.5, 0.5], [1.5, 1.5]]), (0.0, 0.0), 1.0)
        self.assertIs(out, c)
        self.assertEqual(c.tolist(), [[1, 0], [0, 1]])


# -------------------------------------------------------------------------- 5. tiles
class TileFieldTest(unittest.TestCase):
    def test_recovers_constant_offset(self):
        rng = np.random.default_rng(5)
        xe = rng.uniform(0, 400, (3000, 2))
        d = np.array([1.5, -0.7]) + rng.normal(0, 0.3, (3000, 2))
        f = core.tile_field(xe, d, 100.0, 15)
        self.assertEqual(len(f["tx"]), 16)
        self.assertEqual(int(f["n"].sum()), 3000)
        self.assertTrue((np.abs(f["dx"] - 1.5) < 0.3).all())
        self.assertTrue((np.abs(f["dy"] + 0.7) < 0.3).all())
        np.testing.assert_allclose(f["mag"], np.hypot(f["dx"], f["dy"]))
        self.assertTrue((f["se"] >= 0).all())

    def test_sparse_tiles_omitted_and_eligible_count(self):
        rng = np.random.default_rng(6)
        a = rng.uniform([0, 0], [100, 100], (20, 2))     # tile (0, 0): 20 nuclei
        b = rng.uniform([100, 0], [200, 100], (10, 2))   # tile (1, 0): 10 nuclei
        xe = np.vstack([a, b])
        d = np.tile([1.0, 1.0], (30, 1))
        f = core.tile_field(xe, d, 100.0, 15)
        self.assertEqual(f["tx"].tolist(), [0])
        self.assertEqual(f["ty"].tolist(), [0])
        self.assertEqual(f["n"].tolist(), [20])
        self.assertNotIn("eligible_tiles", f)
        f = core.tile_field(xe, d, 100.0, 15, xe_all=xe)
        self.assertEqual(f["eligible_tiles"], 1)

    def test_empty(self):
        f = core.tile_field(np.empty((0, 2)), np.empty((0, 2)), 100.0, 15)
        self.assertEqual(len(f["tx"]), 0)


# ------------------------------------------------------------------ neighbour variation
class NeighbourVariationTest(unittest.TestCase):
    @staticmethod
    def _grid(dx, dy):
        tx, ty = np.meshgrid(np.arange(5), np.arange(5))
        return dict(tx=tx.ravel(), ty=ty.ravel(),
                    dx=np.asarray(dx, float).ravel(), dy=np.asarray(dy, float).ravel())

    def test_constant_field_zero(self):
        f = self._grid(np.full((5, 5), 1.0), np.full((5, 5), -0.5))
        v = core.neighbour_variation(f)
        self.assertEqual(len(v), 25)
        np.testing.assert_allclose(v, 0.0, atol=1e-12)

    def test_single_outlier_tile(self):
        dx = np.full((5, 5), 1.0)
        dx[2, 2] = 5.0
        f = self._grid(dx, np.full((5, 5), -0.5))
        v = core.neighbour_variation(f)
        self.assertAlmostEqual(float(v.max()), 4.0, places=6)
        self.assertEqual(int((v > 1.0).sum()), 1)

    def test_empty(self):
        f = dict(tx=np.array([], int), ty=np.array([], int), dx=np.array([]), dy=np.array([]))
        self.assertEqual(core.neighbour_variation(f).size, 0)


# ------------------------------------------------------------------- 7. vote field
class VoteFieldTest(unittest.TestCase):
    OFFSET = (1.0, -2.0)

    def test_recovers_offset_median(self):
        xe, he, _ = _vote_scene(offset=self.OFFSET)
        f = core.vote_field(xe, he, 100.0)
        self.assertGreater(len(f["dx"]), 40)
        self.assertLess(abs(np.median(f["dx"]) - self.OFFSET[0]), 0.3)
        self.assertLess(abs(np.median(f["dy"]) - self.OFFSET[1]), 0.3)

    def test_shift_injection_moves_dx_by_minus_three(self):
        xe, he, _ = _vote_scene(offset=self.OFFSET)
        base = core.vote_field(xe, he, 100.0)
        inj = core.vote_field(xe, he, 100.0, shift=(3.0, 0.0))
        delta = np.median(inj["dx"]) - np.median(base["dx"])
        self.assertLess(abs(delta - (-3.0)), 0.4)

    def test_parity_halves_each_recover_offset(self):
        xe, he, _ = _vote_scene(offset=self.OFFSET)
        for par in (0, 1):
            f = core.vote_field(xe, he, 200.0, parity=par)
            self.assertGreater(len(f["dx"]), 8)
            self.assertLess(abs(np.median(f["dx"]) - self.OFFSET[0]), 0.6)
            self.assertLess(abs(np.median(f["dy"]) - self.OFFSET[1]), 0.6)

    def test_smoothly_varying_field_tracked(self):
        def dfun(xy):
            return np.stack([3.0 * np.sin(xy[:, 0] / 400.0), np.full(len(xy), -2.0)], axis=1)

        xe, he, _ = _vote_scene(dfun=dfun, seed=21)
        f = core.vote_field(xe, he, 100.0)
        xc = (f["tx"] + 0.5) * 100.0
        true_dx = 3.0 * np.sin(xc / 400.0)
        self.assertLess(np.median(np.abs(f["dx"] - true_dx)), 0.7)
        self.assertLess(np.median(np.abs(f["dy"] + 2.0)), 0.7)

    def test_confident_mask(self):
        xe, he, _ = _vote_scene(offset=self.OFFSET)
        f = core.vote_field(xe, he, 100.0)
        m = core.confident(f)
        self.assertEqual(m.dtype, bool)
        self.assertEqual(len(m), len(f["tx"]))
        self.assertGreater(m.mean(), 0.5)

    def test_confident_empty(self):
        m = core.confident(dict(tx=[], contrast=[]))
        self.assertEqual(m.dtype, bool)
        self.assertEqual(len(m), 0)


# ------------------------------------------------------------ 8. window correlation
class XcorrTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.H, cls.C = _xcorr_scene()

    def test_window_xcorr_peak(self):
        m = 12
        cwin = self.C[100:300, 100:300]
        hext = self.H[100 - m:300 + m, 100 - m:300 + m]
        r = core.window_xcorr(hext, cwin, m)
        self.assertEqual(r.shape, (2 * m + 1, 2 * m + 1))
        pk = core.surface_peak(r, m)
        self.assertLess(abs(pk["dx"] - 2.0), 0.3)
        self.assertLess(abs(pk["dy"] + 3.0), 0.3)
        self.assertGreater(pk["r"], 0.1)
        self.assertFalse(pk["edge"])

    def test_window_xcorr_bad_shape_raises(self):
        with self.assertRaises(ValueError):
            core.window_xcorr(np.zeros((100, 100)), np.zeros((50, 50)), 12)

    def test_surface_peak_all_nan(self):
        self.assertIsNone(core.surface_peak(np.full((5, 5), np.nan), 2))

    def test_xcorr_field_recovers_shift(self):
        valid = np.ones(self.H.shape, bool)
        rows = core.xcorr_field(self.H, self.C, valid, win=200, max_shift=12,
                                min_points=50, min_r=0.1)
        conf = [r for r in rows if r["confident"]]
        self.assertGreaterEqual(len(conf), 1)
        for r in conf:
            self.assertLess(abs(r["dx"] - 2.0), 0.3)
            self.assertLess(abs(r["dy"] + 3.0), 0.3)

    def test_xcorr_field_injection_moves_dx_by_minus_three(self):
        valid = np.ones(self.H.shape, bool)
        kw = dict(win=200, max_shift=12, min_points=50, min_r=0.1)
        base = [r for r in core.xcorr_field(self.H, self.C, valid, **kw) if r["confident"]]
        inj = [r for r in core.xcorr_field(self.H, self.C, valid, inject_px=3, **kw) if r["confident"]]
        self.assertTrue(base and inj)
        delta = np.median([r["dx"] for r in inj]) - np.median([r["dx"] for r in base])
        self.assertLess(abs(delta - (-3.0)), 0.3)


# ---------------------------------------------------------------------- 9. core mask
class CoreMaskTest(unittest.TestCase):
    def test_ring_with_holes_filled_and_noise_excluded(self):
        bin_um = 10.0
        n = 200
        rng = np.random.default_rng(9)
        yy, xx = np.mgrid[:n, :n]
        cy = cx = 1000.0
        ycen = (yy + 0.5) * bin_um
        xcen = (xx + 0.5) * bin_um
        rr = np.hypot(xcen - cx, ycen - cy)
        ring = (rr >= 500.0) & (rr <= 800.0)
        tissue = ring & (rng.random((n, n)) < 0.3)      # sparse, alveolar-like holes
        for (i, j) in ((2, 2), (2, 197), (197, 2)):     # isolated far-away noise pixels
            tissue[i, j] = True
        mask = core.core_mask(tissue, bin_um)
        self.assertEqual(mask.shape, (n, n))
        self.assertEqual(mask.dtype, bool)
        self.assertTrue(mask[100, 100])                  # hollow centre filled
        self.assertTrue(mask[100, 165])                  # mid-ring, 650 um out
        self.assertFalse(mask[100, 190])                 # 900 um out, beyond the ring
        for (i, j) in ((2, 2), (2, 197), (197, 2)):
            self.assertFalse(mask[i, j])
        expected = np.pi * 800.0 ** 2 / bin_um ** 2
        self.assertLess(abs(mask.sum() - expected) / expected, 0.15)


if __name__ == "__main__":
    unittest.main()
