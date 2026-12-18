import unittest

import numpy as np

from streams.vision.orion import build as bd


class RegionTest(unittest.TestCase):
    def test_tile_grid_follows_hest_spacing(self):
        boxes, n = bd.tile_origins(1000.0, 2000.0, bd.REGION_UM / bd.SRC_UM)
        self.assertEqual(len(boxes), n * n)
        self.assertEqual(bd.TILE_SRC, 800); self.assertEqual(bd.STRIDE_SRC, 750)
        self.assertEqual(boxes[0], (1000, 2000))
        self.assertEqual(boxes[1][0] - boxes[0][0], bd.STRIDE_SRC)
        self.assertGreaterEqual(boxes[-1][0] + bd.TILE_SRC, 1000 + bd.REGION_UM / bd.SRC_UM)

    def test_region_lands_on_tissue_not_on_empty_space(self):
        r = np.random.default_rng(0); side = bd.REGION_UM / bd.SRC_UM
        dense = r.uniform(0, 2 * side, (40000, 2))                       # a dense block
        sparse = r.uniform(4 * side, 6 * side, (60, 2))                  # a thin smear far away
        xy = np.vstack([dense, sparse])
        x, y, s = bd.choose_region(xy)
        self.assertAlmostEqual(s, side)
        self.assertLess(x, 2 * side + 1); self.assertLess(y, 2 * side + 1)

    def test_region_is_the_same_every_time(self):
        r = np.random.default_rng(1); xy = r.uniform(0, 8000, (20000, 2))
        self.assertEqual(bd.choose_region(xy), bd.choose_region(xy))

    def test_refuses_when_nothing_passes(self):
        with self.assertRaises(Exception):
            bd.choose_region(np.zeros((0, 2)))

    def test_kept_columns_cover_every_marker_the_classes_use(self):
        from streams.methods import orion_eval as oe
        for m in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL:
            self.assertIn(m, bd.KEEP)


if __name__ == "__main__":
    unittest.main()
