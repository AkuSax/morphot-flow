"""Adversarial checks on s06 local methods. Synthetic in-memory fixtures only; reads no data.

    .\run.ps1 python -B -m unittest phase2.s06.adversary.test_adversary
"""
import unittest
from math import comb

import numpy as np
from scipy.ndimage import gaussian_filter

from phase2.s06.specificity import compare
from phase2.s06.sensitivity import miss
from phase2.s06.verify import estimate
from phase2.feasibility.reconstruction.single_sample import shift_correlation


def disc(n, um, cx, cy, r):
    y, x = (np.mgrid[:n, :n] + .5) * um
    return (x - cx) ** 2 + (y - cy) ** 2 <= r * r


class SignAndAxes(unittest.TestCase):
    def test_dominant_blob_reports_spatial_minus_he(self):
        n, um = 300, .1
        he = np.full((n, n, 3), 245, np.uint8)
        he[disc(n, um, 10, 12, 3)] = (70, 40, 130)        # haematoxylin-like nucleus
        tx = np.full((n, n, 3), 255, np.uint8)
        rng = np.random.default_rng(0)
        for px, py in rng.normal((13, 10), .8, (40, 2)):
            tx[disc(n, um, px, py, .25)] = 0                  # dot cluster at (13, 10)
        dx, dy, q = estimate(he, tx, um)
        self.assertAlmostEqual(dx, 3, delta=.5)
        self.assertAlmostEqual(dy, -2, delta=.5)
        self.assertGreater(q, .2)

    def test_b1_grid_peak_is_he_minus_spatial(self):
        # status.py copies this peak into shift_xy_um. Contract sign is spatial - H&E.
        h = np.zeros((20, 20))
        h[10, 10] = 1                                         # H&E content at x = 10.5 um
        pts_x, pts_y = np.array([6.5]), np.array([10.5])      # spatial point 4 um to the left
        shifts = np.arange(-6, 7, 1.)
        c = shift_correlation(h, pts_x, pts_y, 1., shifts)
        i, j = np.unravel_index(np.nanargmax(c), c.shape)
        self.assertEqual((shifts[j], shifts[i]), (4., 0.))   # spatial - H&E is -4: sign flipped


class SpecificityIsNotShiftSensitive(unittest.TestCase):
    def test_native_beats_mismatch_after_material_shift(self):
        """Coarse tissue structure lets a 6 um-shifted native panel win most comparisons."""
        rng = np.random.default_rng(1)
        n, um, shift_px = 100, .3, 20                         # 20 px = 6 um
        h, d = [], []
        for _ in range(12):
            edge = rng.uniform(.3, .7) * n
            tissue = np.zeros((n + shift_px, n))
            tissue[:, :int(edge)] = 1
            nuc = np.zeros_like(tissue)
            for cx, cy in rng.uniform(0, (n + shift_px) * um, (15, 2)):
                if cx / um < edge:
                    nuc[disc(n + shift_px, um, cx, cy, 2.5)[:, :n]] = 1
            field = gaussian_filter(tissue * .3 + nuc, 3)
            h.append(field[:n])
            d.append(field[shift_px:])                          # spatial displaced 6 um in y
        r = compare(np.stack(h), np.stack(d), np.ones((n, n), bool))
        self.assertGreater(r["native"], r["mismatch"])
        self.assertGreater(r["wins"], .7 * r["pairs"])


class Hypergeometric(unittest.TestCase):
    def test_extension_claim(self):
        self.assertAlmostEqual(miss(3, 7, 1), comb(9, 7) / comb(12, 7))
        self.assertAlmostEqual(miss(3, 7, 1), 36 / 792)

    def test_seven_draws_fail_at_80pct_sensitivity(self):
        self.assertGreater(miss(3, 7, .8), .05)


if __name__ == "__main__":
    unittest.main()
