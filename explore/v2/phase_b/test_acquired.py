import unittest
import numpy as np
from scipy.sparse import csr_matrix
from .acquired import prepare, predict
from .compare import compare
from .windows import select_windows, cell_rows


class TestAcquired(unittest.TestCase):
    def setUp(self):
        self.xy = np.stack(np.meshgrid(np.arange(0, 3100, 56), np.arange(0, 1450, 56)), -1).reshape(-1, 2)
        rng = np.random.default_rng(54)
        self.z = rng.normal(size=(len(self.xy), 5))
        self.p = self.z @ rng.normal(size=(5, 8))
        self.counts = rng.poisson(np.exp(2 + self.p * .3))
        self.panel = np.arange(8)
        self.plan = select_windows("test", self.xy, self.z, len(self.xy))
        self.rows = cell_rows(self.plan, 0, self.xy)

    def test_replacement(self):
        target, windows = self.rows["target"], self.rows["vopt"]
        altered = self.counts.copy()
        altered[target] = 0
        for method in ("ridge", "cap800"):
            (f, a), (g, b) = [predict(c, self.z, self.p, windows, target, self.panel, 53, method)
                              for c in (csr_matrix(self.counts), altered)]
            self.assertNotEqual(f.status, "failed")
            np.testing.assert_array_equal(a, b)
            np.testing.assert_array_equal(f.losses, g.losses)
        train = np.concatenate(windows)
        self.assertFalse(np.array_equal(prepare(altered, train, self.panel, 53)[1],
                                        prepare(altered, train, self.panel, 53, scoring=True)[1]))
        with self.assertRaises(ValueError):
            predict(altered, self.z, self.p, windows, train, self.panel, 53)

    def test_draws(self):
        for half in (0, 1):
            result = compare(self.plan, half, self.xy, self.counts, self.z, self.p, self.panel, 53)
            v, *random = result["records"]
            self.assertEqual(len(random), 20)
            self.assertAlmostEqual(result["gain"], v["corrected"] - np.mean([r["corrected"] for r in random]))

    def test_no_evidence(self):
        result = compare(self.plan, 0, self.xy, self.counts * 0, self.z, self.p, self.panel, 53)
        self.assertIsNone(result["gain"])
        self.assertTrue(all(x["status"] == "failed" for x in result["records"]))
