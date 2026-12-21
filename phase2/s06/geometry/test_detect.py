"""Unit tests for the detection side of phase2/s06/geometry/core.py. Synthetic arrays only."""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import unittest  # noqa: E402

import numpy as np  # noqa: E402

from phase2.s06.geometry import core as C  # noqa: E402

DS = C.PARAMS["ds"]
STEP_UM = C.PX_UM * DS           # 0.425 um per detection pixel
SIG_PX = 2.5 / STEP_UM           # nucleus-scale blob sigma in detection pixels (~5.88)
SP = dict(C.PARAMS, chunk_rows=64, margin_rows=48)


def gaussian_blobs(h, w, centres, amp=None):
    """Unit-amplitude (or given) Gaussian blobs at sub-pixel (x=col, y=row) centres."""
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float64)
    img = np.zeros((h, w), np.float64)
    for i, (cx, cy) in enumerate(centres):
        a = 1.0 if amp is None else amp[i]
        img += a * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * SIG_PX ** 2))
    return img.astype(np.float32)


def sort_det(det):
    return det[np.lexsort((det[:, 0], det[:, 1]))]


class StainBandTest(unittest.TestCase):
    def test_padding_gives_zero_and_pad_flag(self):
        rgb = np.array([[[5, 5, 5], [9, 0, 9]]], np.uint8)
        hem, tissue, pad = C.stain_band(rgb)
        np.testing.assert_array_equal(pad, [[True, True]])
        np.testing.assert_array_equal(hem, [[0.0, 0.0]])
        self.assertFalse(tissue.any())

    def test_dark_blue_higher_haematoxylin_than_pink(self):
        rgb = np.array([[[30, 30, 120], [230, 120, 170]]], np.uint8)
        hem, tissue, pad = C.stain_band(rgb)
        self.assertGreater(hem[0, 0], hem[0, 1])
        self.assertTrue(tissue.all())
        self.assertFalse(pad.any())

    def test_white_is_not_tissue(self):
        rgb = np.full((2, 2, 3), 255, np.uint8)
        hem, tissue, pad = C.stain_band(rgb)
        self.assertFalse(tissue.any())
        self.assertFalse(pad.any())
        np.testing.assert_allclose(hem, 0.0, atol=1e-7)


class Pool2Test(unittest.TestCase):
    def _brute(self, a):
        h, w = a.shape[0] // 2, a.shape[1] // 2
        out = np.zeros((h, w))
        for i in range(h):
            for j in range(w):
                out[i, j] = a[2 * i:2 * i + 2, 2 * j:2 * j + 2].mean()
        return out

    def test_even_shape_2x2_mean(self):
        a = np.arange(4 * 6, dtype=np.float64).reshape(4, 6) ** 1.5
        np.testing.assert_allclose(C.pool2(a), self._brute(a), rtol=1e-5)

    def test_drops_trailing_odd_row_and_column(self):
        a = np.arange(5 * 7, dtype=np.float64).reshape(5, 7)
        out = C.pool2(a)
        self.assertEqual(out.shape, (2, 3))
        np.testing.assert_allclose(out, self._brute(a[:4, :6]), rtol=1e-5)


class DetectBlockTest(unittest.TestCase):
    CENTRES = [(20.3, 25.6), (70.8, 30.2), (45.5, 75.1), (85.25, 85.7)]

    def _match(self, det, centres):
        for cx, cy in centres:
            d = np.hypot(det[:, 0] - cx, det[:, 1] - cy)
            self.assertLess(d.min(), 0.25, f"no detection within 0.25 px of ({cx}, {cy})")

    def test_recovers_subpixel_centres(self):
        img = gaussian_blobs(100, 100, self.CENTRES)
        det = C.detect_block(img, 0, 0, 100, SP, C.PX_UM)
        self.assertEqual(len(det), len(self.CENTRES))
        self._match(det, self.CENTRES)

    def test_isolated_blob_subpixel_sweep(self):
        for f in (0.0, 0.1, 0.3, 0.7, 0.9):
            with self.subTest(frac=f):
                img = gaussian_blobs(60, 60, [(30 + f, 30.0)])
                det = C.detect_block(img, 0, 0, 60, SP, C.PX_UM)
                self.assertEqual(len(det), 1)
                self.assertAlmostEqual(det[0, 0], 30 + f, delta=0.05)
                self.assertAlmostEqual(det[0, 1], 30.0, delta=0.05)

    @unittest.expectedFailure
    def test_neighbour_tail_biases_subpixel_centre(self):
        # Suspected limitation (core.detect_block): the 3-point parabolic vertex uses LoG response
        # values one pixel either side of each peak. The LoG response of a sigma~5.9 px blob is still
        # ~1% of its peak 25 px away, which tilts those neighbours and shifts a nearby centre by up to
        # ~0.5 px. Input: blobs at (45.04, 19.62) amp 1.0 and (20.01, 20.36) amp 0.98, 25 px apart.
        # Alone each is recovered to 0.002 px; together the first is at x = 45.358 (err 0.32).
        cs = [(45.04, 19.62), (20.01, 20.36)]
        img = gaussian_blobs(60, 80, cs, [1.0, 0.98])
        det = C.detect_block(img, 0, 0, 60, SP, C.PX_UM)
        for cx, cy in cs:
            self.assertLess(np.hypot(det[:, 0] - cx, det[:, 1] - cy).min(), 0.25)

    def test_keep_range_and_row0_offset(self):
        img = gaussian_blobs(100, 100, self.CENTRES)
        row0 = 1000
        # all rows kept: four detections, global rows = centre rows + row0
        det = C.detect_block(img, row0, 1000, 1100, SP, C.PX_UM)
        self.assertEqual(len(det), 4)
        self._match(det, [(x, y + row0) for x, y in self.CENTRES])
        # only the blob centred at global row ~1075.1 lies in [1040, 1080)
        det = C.detect_block(img, row0, 1040, 1080, SP, C.PX_UM)
        self.assertEqual(len(det), 1)
        self.assertAlmostEqual(det[0, 0], 45.5, delta=0.25)
        self.assertAlmostEqual(det[0, 1], 75.1 + row0, delta=0.25)
        # keep_hi is exclusive: [1000, 1075) excludes that blob (peak at global row 1075)
        det = C.detect_block(img, row0, 1000, 1075, SP, C.PX_UM)
        self.assertEqual(len(det), 2)
        self.assertTrue(np.all(det[:, 1] < 1075))


class StreamDetectorTest(unittest.TestCase):
    H, W = 400, 90

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(12345)
        n = 40
        cx = rng.uniform(8, cls.W - 8, n)
        cy = rng.uniform(8, cls.H - 8, n)
        amp = rng.uniform(0.5, 1.0, n)
        img = gaussian_blobs(cls.H, cls.W, list(zip(cx, cy)), amp)
        img = img + rng.normal(0.0, 0.01, img.shape).astype(np.float32)
        cls.img = img.astype(np.float32)
        cls.ref = sort_det(C.detect_block(cls.img, 0, 0, cls.H, SP, C.PX_UM))

    def _stream(self, sizes):
        sd = C.StreamDetector(SP, C.PX_UM)
        pos = 0
        for n in sizes:
            sd.push(self.img[pos:pos + n])
            pos += n
        self.assertEqual(pos, self.H)
        return sort_det(sd.finish())

    def _chunks(self, n):
        return [min(n, self.H - i) for i in range(0, self.H, n)]

    def test_reference_is_nontrivial(self):
        # 40 blobs with sigma ~5.9 px overlap often, so fewer maxima than blobs is expected.
        self.assertGreaterEqual(len(self.ref), 15)

    def test_chunking_independent_of_push_sizes(self):
        for sizes in ([self.H], self._chunks(7), self._chunks(100), [333, 67]):
            with self.subTest(push_sizes=sizes[:3]):
                got = self._stream(sizes)
                self.assertEqual(len(got), len(self.ref))
                np.testing.assert_allclose(got, self.ref, rtol=0, atol=1e-6)


class DetectionsToUmTest(unittest.TestCase):
    def test_pixel_centre_mapping(self):
        det = np.array([[10.0, 4.0, 1.0, 0.5], [0.0, 0.0, 0.0, 0.0]])
        x0 = (10 * DS + DS / 2.0) * C.PX_UM   # 4.4625
        y0 = (4 * DS + DS / 2.0) * C.PX_UM    # 1.9125
        expected = np.array([[x0, y0], [C.PX_UM, C.PX_UM]])
        np.testing.assert_allclose(C.detections_to_um(det, (0, 0)), expected, rtol=1e-12)
        np.testing.assert_allclose(C.detections_to_um(det, (4080, 10200)),
                                   expected + np.array([4080.0, 10200.0]), rtol=1e-12)

    def test_empty(self):
        out = C.detections_to_um(np.empty((0, 4)), (0, 0))
        self.assertEqual(out.shape, (0, 2))


class OtsuTest(unittest.TestCase):
    def test_bimodal_threshold_between_modes(self):
        rng = np.random.default_rng(7)
        sample = np.r_[rng.normal(0.0, 1.0, 1000), rng.normal(10.0, 1.0, 1000)]
        t = C.otsu(sample)
        self.assertGreater(t, 2.0)
        self.assertLess(t, 8.0)

    def test_constant_input_does_not_crash(self):
        self.assertEqual(C.otsu(np.full(50, 0.3)), 0.3)
        self.assertEqual(C.otsu(np.zeros(5)), 0.0)


class BinAccumulatorTest(unittest.TestCase):
    H, W, PIX, BIN = 8, 6, 1.0, 2.0

    def _brute(self, V, Wt, rows=None):
        rb = np.floor((np.arange(self.H) + 0.5) * self.PIX / self.BIN).astype(int)
        cb = np.floor((np.arange(self.W) + 0.5) * self.PIX / self.BIN).astype(int)
        S = np.zeros((rb.max() + 1, cb.max() + 1))
        N = np.zeros_like(S)
        for r in range(self.H):
            if rows is not None and r not in rows:
                continue
            for c in range(self.W):
                S[rb[r], cb[c]] += V[r, c]
                N[rb[r], cb[c]] += Wt[r, c]
        return S, N

    def setUp(self):
        rng = np.random.default_rng(3)
        self.V = rng.uniform(-1, 1, (self.H, self.W)).astype(np.float32)
        self.Wt = (rng.random((self.H, self.W)) > 0.3).astype(np.float32)

    def test_two_bands_match_brute_force(self):
        acc = C.BinAccumulator(self.W, self.H, self.PIX, self.BIN)
        acc.add(0, self.V[0:3], self.Wt[0:3])
        acc.add(3, self.V[3:8], self.Wt[3:8])   # band starting at r0 > 0
        S, N = self._brute(self.V, self.Wt)
        np.testing.assert_allclose(acc.sum, S, rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(acc.cnt, N, rtol=0, atol=1e-6)
        mean = np.where(N > 0, S / np.maximum(N, 1), 0)
        np.testing.assert_allclose(acc.mean(), mean, rtol=1e-5, atol=1e-6)

    def test_band_starting_mid_image_only(self):
        acc = C.BinAccumulator(self.W, self.H, self.PIX, self.BIN)
        acc.add(2, self.V[2:6], self.Wt[2:6])   # r0 = 2, only rows 2..5 contribute
        S, N = self._brute(self.V, self.Wt, rows=set(range(2, 6)))
        np.testing.assert_allclose(acc.sum, S, rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(acc.cnt, N, rtol=0, atol=1e-6)

    def test_empty_bins_mean_is_zero(self):
        acc = C.BinAccumulator(self.W, self.H, self.PIX, self.BIN)
        acc.add(0, np.zeros((2, self.W), np.float32), np.zeros((2, self.W), np.float32))
        np.testing.assert_array_equal(acc.mean(), 0)


if __name__ == "__main__":
    unittest.main()
