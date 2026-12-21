import math
import unittest

import numpy as np

from phase2.s07.standards import geometry_budget as gb


class GeometryBudgetTest(unittest.TestCase):
    def test_square_matches_monte_carlo(self):
        rng = np.random.default_rng(0)
        side, s = 54.4, 5.0
        th = rng.uniform(0, 2 * np.pi, 20000)
        mc = np.mean([gb.square_retained(s * math.cos(t), s * math.sin(t), side) for t in th])
        self.assertAlmostEqual(mc, gb.square_retained_isotropic(s, side), places=3)

    def test_disk_matches_monte_carlo(self):
        rng = np.random.default_rng(1)
        d, s = 15.0, 5.0
        pts = rng.uniform(-d / 2, d / 2, (400000, 2))
        inside = (pts ** 2).sum(1) <= (d / 2) ** 2
        moved = ((pts - [s, 0]) ** 2).sum(1) <= (d / 2) ** 2
        self.assertAlmostEqual((inside & moved).sum() / inside.sum(), gb.disk_retained(s, d), places=2)

    def test_limits(self):
        self.assertEqual(gb.disk_retained(0, 10), 1.0)
        self.assertEqual(gb.disk_retained(10, 10), 0.0)
        self.assertEqual(gb.square_retained(54.4, 0, 54.4), 0.0)
        self.assertAlmostEqual(gb.binom_ge(12, 10, 1.0), 1.0)

    def test_constants_from_production(self):
        c = gb.production_constants()
        self.assertEqual(c["tile_px"], 256)
        self.assertEqual(c["stride_px"], c["tile_px"])
        self.assertAlmostEqual(c["tile_um"], 54.4)
        self.assertEqual(c["landmark_tol_um"], 5.0)
        self.assertEqual(c["landmark_min"], 10)


if __name__ == "__main__":
    unittest.main()
