import unittest

import numpy as np

from streams.vision.cellvit import infer, step0 as s


class Step0Test(unittest.TestCase):
    def setUp(self):
        r = np.random.default_rng(0)
        g = np.stack(np.meshgrid(np.arange(20, 950, 30), np.arange(20, 950, 30)), -1).reshape(-1, 2).astype(float)
        self.c, self.k = g, r.choice(list(s.TYPES.values()), len(g)).astype(object)

    def test_identical_is_perfect(self):
        a = s.agreement([(self.c, self.k)], [(self.c, self.k)])
        self.assertEqual((a["f1"], a["class_agreement"], a["kappa"]), (1.0, 1.0, 1.0))

    def test_shift_beyond_radius_fails_and_within_passes(self):
        far = s.agreement([(self.c + [13, 0], self.k)], [(self.c, self.k)])
        near = s.agreement([(self.c + [8, 0], self.k)], [(self.c, self.k)])
        self.assertLess(far["f1"], 0.05); self.assertGreater(near["f1"], 0.99)
        self.assertAlmostEqual(near["median_distance_um"], 4.0)

    def test_missing_extra_and_wrong_class(self):
        half = np.arange(len(self.c)) % 2 == 0
        a = s.agreement([(self.c[half], self.k[half])], [(self.c, self.k)])
        self.assertEqual(a["precision"], 1.0); self.assertAlmostEqual(a["recall"], 0.5, delta=0.02)
        wrong = np.where(half, "Dead", self.k).astype(object)
        self.assertAlmostEqual(s.agreement([(self.c, wrong)], [(self.c, self.k)])["class_agreement"],
                               (wrong == self.k).mean(), delta=0.02)

    def test_shuffled_classes_have_no_kappa(self):
        k = np.random.default_rng(1).permutation(self.k)
        self.assertLess(abs(s.agreement([(self.c, k)], [(self.c, self.k)])["kappa"]), 0.1)

    def test_matching_is_one_to_one_and_prefers_nearest(self):
        m = s.match(np.array([[0., 0], [3, 0]]), np.array([[2.5, 0]]), 12)
        self.assertEqual(m.tolist(), [[1, 0]])

    def test_windows_cover_tile_and_map_back(self):
        t = np.zeros((960, 960, 3), np.uint8); t[700:704, 100:104] = 255
        w = dict(infer.windows(t, 0.25)); self.assertEqual(len(w), 4)
        y, x = np.argwhere(w["w10"][..., 0] > 200).mean(0)          # i = row 1, j = column 0
        self.assertAlmostEqual((x + 0.5) / 2 - 0.5, 101.5, delta=0.3)
        self.assertAlmostEqual((y + 896 + 0.5) / 2 - 0.5, 701.5, delta=0.3)
        y, x = np.argwhere(infer.windows(t, 0.5)[0][1][..., 0] > 200).mean(0)
        self.assertEqual((x - 32, y - 32), (101.5, 701.5))


if __name__ == "__main__":
    unittest.main()
