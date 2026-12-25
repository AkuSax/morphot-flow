"""python test_phase_b.py   (from any folder; synthetic data only)

Failure policy of the calibrator: failed folds are explicit, the strength comes from valid folds only, and the public model stays if nothing valid is left."""
import sys
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import calibrator as K
from test_calibrator import data

EMPTY = np.array([], dtype=int)
KINDS = ("ridge", "cap800")


def norm(c):
    return np.log1p(100 * c / np.maximum(c.sum(1, keepdims=True), 1))


def counts(n, G, seed=0):
    """Counts with four shared programmes and their normalised thinned halves."""
    r = np.random.default_rng(seed)
    c = r.poisson(3 * np.exp(.5 * r.normal(size=(n, 4)) @ r.normal(size=(4, G))))
    b = r.binomial(c, .5)
    return c, (norm(b), norm(c - b))


class Test(unittest.TestCase):
    def setUp(self):
        guard = warnings.catch_warnings()
        guard.__enter__()
        self.addCleanup(guard.__exit__, None, None, None)
        warnings.simplefilter("error")                                      # no failure may pass as a numpy warning

    def public_stays(self, fit, shape):
        self.assertEqual((fit.status, fit.ok, fit.g, fit.index), ("failed", False, 0., None))
        self.assertTrue(fit.reason)
        np.testing.assert_array_equal(fit.D, np.zeros(shape))
        self.assertTrue(np.isfinite(fit.center).all())

    def test_valid_fits_did_not_change(self):
        """Values of the version before the failure policy."""
        Z, Y, H, P, _ = data(64, 10, 24)
        for kind, g, size, loss in (("ridge", .6812920690579612, 2.185817690168889, 99.59768437825272), ("cap800", .4641588833612779, 2.157473333668493, 97.4971737099425)):
            fit = K.calibrate(Z, Y, P, np.array_split(np.arange(64), 4), kind, halves=H)
            self.assertEqual((fit.status, fit.ok, fit.reason, fit.failures), ("fitted", True, None, {}))
            np.testing.assert_allclose([fit.g, np.linalg.norm(fit.D), fit.losses.sum()], [g, size, loss], rtol=1e-9)

    def test_empty_window(self):
        """The empty fold is reported. The choice is that of the other folds alone."""
        Z, Y, H, P, _ = data(64, 10, 24)
        folds = np.array_split(np.arange(64), 3)
        for kind in KINDS:
            for rule in ("argmin", "one_se", "jack"):
                want = K.calibrate(Z, Y, P, folds, kind, rule, H)
                got = K.calibrate(Z, Y, P, [folds[0], EMPTY, *folds[1:]], kind, rule, H)
                self.assertEqual((got.status, got.g, got.failures), (want.status, want.g, {1: "no held-out cells"}))
                self.assertGreater(got.g, 0)
                np.testing.assert_array_equal(got.D, want.D)
                self.assertTrue(np.isnan(got.losses[1]).all())
                np.testing.assert_array_equal(got.losses[[0, 2, 3]], want.losses)

    def test_no_valid_fold(self):
        Z, Y, H, P, _ = data(64, 10, 24)
        for kind in KINDS:
            for folds in ([], [EMPTY, EMPTY], [np.arange(64), EMPTY]):      # the last one leaves no training cells
                fit = K.calibrate(Z, Y, P, folds, kind, halves=H)
                self.public_stays(fit, (10, 24))
                self.assertEqual(sorted(fit.failures), list(range(len(folds))))
                self.assertEqual(fit.losses.shape, (len(folds), len(K.GRID)))

    def test_nonfinite_values(self):
        """A bad cell spoils the score of its own fold and the training of the others."""
        Z, Y, H, P, _ = data(64, 10, 24)
        folds = np.array_split(np.arange(64), 4)
        for name in "ZYPH":
            for bad in (np.nan, np.inf):
                a = dict(Z=Z.copy(), Y=Y.copy(), P=P.copy(), H=[h.copy() for h in H])
                (a["H"][0] if name == "H" else a[name])[3, 2] = bad
                fit = K.calibrate(a["Z"], a["Y"], a["P"], folds, "cap800", halves=a["H"])
                self.public_stays(fit, (10, 24))
                self.assertEqual({fit.failures[q] for q in (1, 2, 3)}, {"nonfinite training values"})
                self.assertEqual(fit.failures.get(0), None if name == "H" else "nonfinite held-out values")     # the halves are not scored

    def test_nonfinite_loss_never_wins(self):
        L = np.array([[3, 1, 2.], [3, 1, 2], [np.nan, np.nan, np.nan], [0, np.inf, 9]])
        for rule in ("argmin", "one_se", "jack"):
            self.assertEqual(K.choose(rule, L), 1)
            with self.assertRaises(K.CalibrationError):
                K.choose(rule, L[2:])
        for rule in ("one_se", "jack"):                                     # one fold has no spread
            with self.assertRaises(K.CalibrationError):
                K.choose(rule, L[:1])
        self.assertEqual(K.choose("argmin", L[:1]), 1)
        self.assertEqual(K.choose("gcv", gcv=[np.nan, 2, 1, np.inf]), 2)
        with self.assertRaises(K.CalibrationError):
            K.choose("loo", loo=[np.nan, np.inf])

    def test_zero_is_not_a_failure(self):
        r = np.random.default_rng(0)
        Z, Y = r.normal(size=(80, 10)), 5 + r.normal(size=(80, 60))
        good = K.calibrate(Z, Y, np.zeros_like(Y), np.array_split(np.arange(80), 4), "ridge", grid=np.array([0., 1.]))
        self.assertEqual((good.status, good.ok, good.g, good.index, good.reason), ("zero", True, 0., 0, None))
        self.public_stays(K.calibrate(Z, Y, np.zeros_like(Y), [EMPTY], "ridge", grid=np.array([0., 1.])), (10, 60))

    def test_few_cells_wide_panel(self):
        """Against the full eigendecomposition, from three cells to more than MAX_RANK cells."""
        for n in (3, 4, 6, 9, 10, 12, 16, 20, 21, 25):
            _, H = counts(n, 80, n)
            V, lam, tau, edge, trace = K.spectrum(*H)
            B, C = ((h - h.mean(0)) / np.maximum(h.std(0), 1e-6) for h in H)
            w, E = np.linalg.eigh((B.T @ C + C.T @ B) / 2 / n)
            w, E = w[::-1][:20], E[:, ::-1][:, :20]
            self.assertLessEqual(len(lam), min(K.MAX_RANK, n - 1))
            np.testing.assert_allclose(lam, w[:len(lam)], atol=1e-8)
            self.assertLess(np.maximum(w[len(lam):], 0).max(initial=0), 1e-6)
            np.testing.assert_allclose(V.T @ V, np.eye(len(lam)), atol=1e-8)
            top = np.maximum(w[:K.RANK], 0)
            V, l, d = K.sigma("cap800", (V, lam, tau, edge, trace), 80, n)
            want = K.SHARE * 80 * (E[:, :K.RANK] * top / top.sum()) @ E[:, :K.RANK].T + .9 * np.eye(80)
            np.testing.assert_allclose(d * np.eye(80) + (V * (l - d)) @ V.T, want, atol=1e-7)

    def test_few_cells_calibrate(self):
        for n in (12, 16, 24):
            c, H = counts(n, 80, n)
            Z = np.random.default_rng(n).normal(size=(n, 10))
            for kind in K.SIGMAS:
                fit = K.calibrate(Z, norm(c), np.zeros(c.shape), np.array_split(np.arange(n), 4), kind, halves=H)
                self.assertTrue(fit.ok, fit.reason)
                self.assertEqual(fit.failures, {})
                self.assertTrue(np.isfinite(fit.losses).all() and np.isfinite(fit.D).all())

    def test_zero_and_one_eligible_gene(self):
        c, _ = counts(64, 24)
        Z, folds = np.random.default_rng(1).normal(size=(64, 10)) + np.log1p(c[:, :1]), np.array_split(np.arange(64), 4)
        r = np.random.default_rng(2)
        for keep in (0, 1):
            x = c.copy()
            x[:, keep:] = 0
            b, fits = r.binomial(x, .5), {}
            Y, H = np.log1p(x), (np.log1p(b), np.log1p(x - b))
            for kind in KINDS:
                fits[kind] = K.calibrate(Z, Y, np.zeros(Y.shape), folds, kind, halves=H)
            if keep:                                                        # one gene has no co-expression, so the prior is that of ridge
                self.assertEqual(fits["ridge"].status, "fitted")
                np.testing.assert_allclose(fits["cap800"].D, fits["ridge"].D, atol=1e-12)
                self.assertTrue((fits["cap800"].D[:, 1:] == 0).all())
            for fit in () if keep else fits.values():
                self.public_stays(fit, (10, 24))
                self.assertIn("no eligible genes", fit.reason)
                self.assertEqual(sorted(fit.failures), [0, 1, 2, 3])

    def test_constant_inputs(self):
        Z, Y, H, P, _ = data(40, 10, 100)
        folds = np.array_split(np.arange(40), 4)
        fit = K.calibrate(np.ones_like(Z), Y, P, folds, halves=H)
        self.public_stays(fit, (10, 100))
        self.assertEqual(fit.reason, "0 valid folds, argmin needs 1 (folds: training features do not vary)")
        flat = [np.ones_like(h) for h in H]                                 # no co-expression: Sigma = 0.9 I
        V, l, d = K.sigma("cap800", K.spectrum(*flat), 100, 40)
        self.assertEqual((V.shape, len(l), d), ((100, 0), 0, .9))
        self.assertTrue(K.calibrate(Z, Y, P, folds, halves=flat).ok)
        V, lam, *_ = K.spectrum(H[0], -H[0])                                # only negative co-expression
        self.assertEqual((V.shape, len(lam)), ((100, 0), 0))

    def test_spectrum_failure_spares_ridge(self):
        Z, Y, H, P, _ = data(64, 10, 24)
        folds, failed = np.array_split(np.arange(64), 4), {}
        want = K.fold_losses(Z, Y, P, folds, ["ridge"])["ridge"]
        with mock.patch.object(K, "spectrum", side_effect=np.linalg.LinAlgError("no convergence")):
            out = K.fold_losses(Z, Y, P, folds, KINDS, H, failures=failed)
            self.public_stays(K.calibrate(Z, Y, P, folds, halves=H), (10, 24))
        np.testing.assert_array_equal(out["ridge"], want)
        self.assertTrue(np.isnan(out["cap800"]).all())
        self.assertEqual(sorted(failed), [("cap800", q) for q in range(4)])

    def test_final_fit_failure_keeps_the_losses(self):
        Z, Y, H, P, _ = data(64, 10, 24)
        with mock.patch.object(K.Block, "weights", return_value=np.full((10, 24), np.nan)):
            fit = K.calibrate(Z, Y, P, np.array_split(np.arange(64), 4), halves=H)
        self.public_stays(fit, (10, 24))
        self.assertEqual((fit.reason, np.isfinite(fit.losses).all()), ("nonfinite weights", True))

    def test_silence_and_wrong_arguments(self):
        Z, Y, H, P, _ = data(64, 10, 24)
        folds = [np.arange(32), EMPTY]
        with self.assertWarnsRegex(RuntimeWarning, "failed folds"):         # callers that do not ask for the reasons are told
            K.fold_losses(Z, Y, P, folds, ["ridge"])
        with self.assertRaises(ValueError):
            K.calibrate(Z, Y, P, None, "ridge")
        with self.assertRaises(ValueError):
            K.calibrate(Z, Y, P, folds, "cap800")
        with self.assertRaises(ValueError):
            K.calibrate(Z, Y, P, folds, "ridge", "typo")
        with self.assertRaises(IndexError):                                 # a bug in the folds is not a failed fold
            K.calibrate(Z, Y, P, [np.array([64])], "ridge")


if __name__ == "__main__":
    unittest.main()
