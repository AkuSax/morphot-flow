import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from phase2.models import fit_predict


METHODS = ("mean", "ridge", "mlp")


class ModelTests(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0, 10], [1, 10], [2, 10], [3, 10]], dtype=np.float32)
        self.y = np.array([[0, 7], [2, 6], [4, 5], [6, 4]], dtype=np.float32)
        self.query = np.array([[0.5, 10], [2.5, 10], [1, 10]], dtype=np.float32)

    def test_training_mean(self):
        pred = fit_predict("mean", self.x, self.y, self.query, 17)
        assert_array_equal(pred, [[3, 5.5]] * 3)

    def test_ridge_uses_standardized_training_features(self):
        # The standardized first column has squared norm 4. Ridge shrinks by 4/5.
        pred = fit_predict("ridge", self.x, self.y, self.query, 17)
        assert_allclose(pred, [[1.4, 6.3], [4.6, 4.7], [2.2, 5.9]])

    def test_mlp_learns_both_targets(self):
        pred = fit_predict("mlp", self.x, self.y, self.x, 17)
        self.assertLess(np.mean((pred - self.y) ** 2), 0.05)

    def test_shape_finite_and_reproducible(self):
        for method in METHODS:
            with self.subTest(method=method):
                pred = fit_predict(method, self.x, self.y, self.query, 17)
                self.assertEqual(pred.shape, (3, 2))
                self.assertTrue(np.isfinite(pred).all())
                assert_array_equal(pred, fit_predict(method, self.x, self.y, self.query, 17))

    def test_single_gene_and_one_training_row(self):
        for method in METHODS:
            with self.subTest(method=method):
                pred = fit_predict(method, self.x[:1], self.y[:1, 1:], self.query[:1], 17)
                self.assertEqual(pred.shape, (1, 1))
                self.assertTrue(np.isfinite(pred).all())

    def test_query_batch_invariance(self):
        batch = np.vstack(([10000, -10000], self.query[::-1]))
        for method in METHODS:
            with self.subTest(method=method):
                alone = fit_predict(method, self.x, self.y, self.query[:1], 17)
                together = fit_predict(method, self.x, self.y, batch, 17)
                assert_allclose(alone, together[-1:], rtol=1e-10, atol=1e-10)

    def test_empty_query(self):
        for method in METHODS:
            with self.subTest(method=method):
                pred = fit_predict(method, self.x, self.y, self.query[:0], 17)
                self.assertEqual(pred.shape, (0, 2))

    def test_reject_empty_or_misaligned_training_data(self):
        for method in METHODS:
            for y in (self.y[:0], self.y[:3]):
                with self.subTest(method=method, rows=len(y)), self.assertRaises(ValueError):
                    fit_predict(method, self.x[:0] if not len(y) else self.x, y, self.query, 17)

    def test_reject_invalid_matrices(self):
        for method in METHODS:
            for index, matrix in enumerate((self.x, self.y, self.query)):
                for bad in (matrix[:, 0], matrix[:, :0], matrix[None], matrix.astype(str),
                            matrix.astype(complex), matrix + np.nan, matrix + np.inf):
                    args = [self.x, self.y, self.query]
                    args[index] = bad
                    with self.subTest(method=method, index=index, shape=bad.shape, dtype=bad.dtype):
                        with self.assertRaises(ValueError):
                            fit_predict(method, *args, 17)
            with self.subTest(method=method), self.assertRaises(ValueError):
                fit_predict(method, self.x, self.y, self.query[:, :1], 17)

    def test_reject_unknown_method_and_invalid_seed(self):
        with self.assertRaises(ValueError):
            fit_predict("unknown", self.x, self.y, self.query, 17)
        for seed in (None, True, -1, 2**32, 1.5, np.nan):
            with self.subTest(seed=seed), self.assertRaises(ValueError):
                fit_predict("mlp", self.x, self.y, self.query, seed)
