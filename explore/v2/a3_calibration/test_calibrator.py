"""python test_calibrator.py   (from any folder; synthetic data only)"""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.linalg import solve_sylvester

sys.path.insert(0, str(Path(__file__).parent))
import calibrator as K


def data(n, p, G, seed=0):
    r = np.random.default_rng(seed)
    Z, L = r.normal(size=(n, p)) * np.linspace(2, .3, p), r.normal(size=(5, G))
    rate = np.exp(.3 * Z @ r.normal(size=(p, 5)) @ L / np.sqrt(p) + .4 * r.normal(size=(n, 5)) @ L * .5)
    counts = r.poisson(3 * rate)
    B = r.binomial(counts, .5)
    norm = lambda c: np.log1p(100 * c / np.maximum(c.sum(1, keepdims=True), 1))
    return Z, norm(counts), (norm(B), norm(counts - B)), Z @ r.normal(size=(p, G)) * .02, r


class Test(unittest.TestCase):
    def test_sylvester_both_sides(self):
        """D solves a Gamma Z'Z D + D Sigma^-1 = a Gamma Z'R."""
        for n, p in ((25, 40), (40, 40), (150, 40)):
            for gamma in (False, True):
                for kind in K.SIGMAS:
                    Z, Y, H, P, r = data(n, p, 70)
                    f = np.linalg.cholesky(np.cov(r.normal(size=(p, 90)))) if gamma else None
                    b = K.Block(Z, Y, P, H, f)
                    self.assertEqual(b.dual, n <= p)
                    V, l, d, *_ = b.part(kind)
                    S = d * np.eye(len(b.genes)) + (V * (l - d)) @ V.T
                    z, a = Z - Z.mean(0), .1 / b.size
                    g = a * (np.eye(p) if f is None else f @ f.T)
                    want = solve_sylvester(g @ z.T @ z, np.linalg.inv(S), g @ z.T @ b.R)
                    self.assertLess(np.abs(want - b.weights(kind, .1, b.genes)).max(), 1e-9)

    def test_losses_against_plain_loops(self):
        for n, p in ((40, 60), (160, 30)):
            Z, Y, H, P, _ = data(n, p, 70, 1)
            folds, grid = np.array_split(np.arange(n), 4), K.GRID[[0, 6, 14, 22]]
            for kind in ("ridge", "cap", "signal"):
                got = K.fold_losses(Z, Y, P, folds, [kind], H, None, grid)[kind]
                for q, v in enumerate(folds):
                    t = np.setdiff1d(np.arange(n), v)
                    b = K.Block(Z[t], Y[t], P[t], [h[t] for h in H])
                    m, sd = Y[t].mean(0), np.maximum(Y[t].std(0), 1e-6)
                    R = ((Y[v] - m) / sd - (P[v] - P[t].mean(0)))[:, b.genes]
                    want = [((R - (Z[v] - Z[t].mean(0)) @ b.weights(kind, g, b.genes)) ** 2).mean() for g in grid]
                    np.testing.assert_allclose(got[q], want, rtol=1e-9)

    def test_gcv_and_loo_against_hat_matrix(self):
        for n, p in ((40, 60), (90, 30)):
            Z, Y, H, P, _ = data(n, p, 70, 2)
            b, z = K.Block(Z, Y, P, H), Z - Z.mean(0)
            gcv, loo = b.analytic("ridge", [.03, .3])
            for q, g in enumerate((.03, .3)):
                hat = z @ np.linalg.solve(z.T @ z + b.size / g * np.eye(p), z.T) + 1 / n
                e = b.R - hat @ b.R
                self.assertAlmostEqual(gcv[q], (e ** 2).mean() / (1 - np.trace(hat) / n) ** 2, 9)
                self.assertAlmostEqual(loo[q], ((e / (1 - np.diag(hat))[:, None]) ** 2).mean(), 9)
                i = 7                                                       # leave the cell out for real, the ridge with a free intercept
                k = np.delete(np.arange(n), i)
                x = Z[k] - Z[k].mean(0)
                w = np.linalg.solve(x.T @ x + b.size / g * np.eye(p), x.T @ (b.R[k] - b.R[k].mean(0)))
                np.testing.assert_allclose(b.R[i] - b.R[k].mean(0) - (Z[i] - Z[k].mean(0)) @ w, e[i] / (1 - hat[i, i]), rtol=1e-8)
            V, l, d, *_ = b.part("signal")                                  # GCV with Sigma, one eigen-direction of the genes at a time
            G, full = len(b.genes), np.linalg.qr(np.c_[V, np.eye(len(b.genes))])[0][:, :len(b.genes)]
            rss = df = 0
            for k in range(G):
                lk = l[k] if k < len(l) else d
                hat = z @ np.linalg.solve(z.T @ z + b.size / (.1 * lk) * np.eye(p), z.T)
                rss, df = rss + (((np.eye(n) - hat) @ b.R @ full[:, k]) ** 2).sum(), df + np.trace(hat)
            self.assertAlmostEqual(b.analytic("signal", [.1])[0][0], rss / n / G / (1 - 1 / n - df / n / G) ** 2, 9)

    def test_held_out_targets_never_reach_the_fold(self):
        """Changing the held-out RNA changes the loss of that fold but nothing that the fold fits."""
        Z, Y, H, P, r = data(80, 30, 70, 3)
        folds, seen = np.array_split(np.arange(80), 4), []
        v, plain = folds[2], K.Block
        Y2, H2 = Y.copy(), [h.copy() for h in H]
        Y2[v], H2[0][v], H2[1][v] = 7 * r.random(Y[v].shape), 9 * r.random(Y[v].shape), 0

        class Spy(plain):
            def __init__(self, *a, **k):
                super().__init__(*a, **k)
                seen.append([self.weights(q, .1, np.arange(70)) for q in ("ridge", "cap", "signal")] + [self.ym, self.ys, self.genes])
        K.Block = Spy
        try:
            one = K.fold_losses(Z, Y, P, [v], ["ridge", "signal"], H)
            two = K.fold_losses(Z, Y2, P, [v], ["ridge", "signal"], H2)
        finally:
            K.Block = plain
        for a, b in zip(*seen):
            np.testing.assert_array_equal(a, b)
        self.assertGreater(np.abs(one["ridge"] - two["ridge"]).min(), 1e-3)

    def test_spectrum(self):
        """All three routes against the full eigendecomposition."""
        for n, G in ((60, 200), (300, 200), (760, 1600)):
            Z, Y, H, P, _ = data(n, 20, G, 4)
            V, lam, tau, edge, tr = K.spectrum(*H)
            B, C = ((h - h.mean(0)) / np.maximum(h.std(0), 1e-6) for h in H)
            M, T = (B.T @ C + C.T @ B) / 2 / n, (B.T @ B + C.T @ C) / 2 / n
            w, E = np.linalg.eigh(M)
            np.testing.assert_allclose(lam, w[::-1][:20], rtol=1e-6)
            np.testing.assert_allclose(tau, np.diag(V.T @ T @ V), rtol=1e-9)
            np.testing.assert_allclose(V.T @ V, np.eye(20), atol=1e-9)
            self.assertAlmostEqual(tr, np.trace(M), 9)
            np.testing.assert_allclose(np.abs((V[:, :4] * E[:, ::-1][:, :4]).sum(0)), 1, atol=1e-6)

    def test_rules(self):
        L = np.array([[3, 1, 0, 2.], [3, 1, 2, 5], [3, 1, .5, 0], [3, 1, 1.2, 2]])
        self.assertEqual(K.choose("argmin", L), 2)
        self.assertEqual(K.choose("one_se", L), 1)
        self.assertIn(K.choose("jack", L), (1, 2))
        self.assertEqual(K.choose("argmin", np.array([[0, 1.], [0, 1]])), 0)

    def test_no_signal_keeps_the_public_model(self):
        r = np.random.default_rng(0)
        Z, Y = r.normal(size=(200, 30)), 5 + r.normal(size=(200, 300))
        self.assertLessEqual(K.calibrate(Z, Y, np.zeros((200, 300)), np.array_split(np.arange(200), 4), halves=(Y, 5 + r.normal(size=Y.shape))).g, 1e-3)      # the default
        for select in ("argmin", "one_se", "gcv", "loo"):
            self.assertLessEqual(K.calibrate(Z, Y, np.zeros((200, 300)), np.array_split(np.arange(200), 4), "ridge", select).g, 1e-3)


if __name__ == "__main__":
    unittest.main()
