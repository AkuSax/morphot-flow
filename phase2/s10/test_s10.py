"""python -B -m unittest phase2.s10.test_s10"""
import unittest

import numpy as np

from phase2.s10 import core, run


def world(n=4000, genes=6, seed=0, state=0.5):
    """Poisson counts whose log rate is type + a smooth spatial field + a per-cell state."""
    r = np.random.default_rng(seed)
    xy = r.uniform(0, 1000, (n, 2))
    lab = r.integers(0, 2, n)
    field = np.sin(xy[:, 0] / 80)
    f = r.standard_normal(n)
    eta = 1.0 + 0.8 * lab[:, None] + 0.4 * field[:, None] + state * f[:, None] + np.zeros((n, genes))
    return r, xy, lab, np.exp(eta) * 3


def prepared(r, xy, lab, lam):
    Y = r.poisson(lam)
    _, B, C = core.thirds(Y, r)
    cells = core.Cells(xy, np.log1p(Y / 3).astype(np.float32), lab, np.zeros(len(xy), np.float32), 2)
    q = cells.by[0]
    Z, V = cells.design(0, q)
    yB, yC = (np.log1p(x).astype(np.float32) for x in (B, C))
    s = core.stats(Z, V, yB[q], yC[q])
    b = core.fit_baseline([s])
    base = core.predict_baseline(b, Z, V)
    return q, s, b, yB[q] - base, yC[q] - base


class S10(unittest.TestCase):
    def test_thirds(self):
        r = np.random.default_rng(1)
        Y = r.poisson(20, (20000, 3))
        T, B, C = core.thirds(Y, r)
        np.testing.assert_array_equal(T + B + C, Y)
        self.assertLess(abs(np.corrcoef(T.ravel(), B.ravel())[0, 1]), 0.02)

    def test_moments_match_direct_residuals(self):
        q, s, b, rB, rC = prepared(*world())
        cov, vb, _ = core.moments(s, b)
        np.testing.assert_allclose(vb, rB.astype(float).var(0), rtol=1e-3)
        np.testing.assert_allclose(cov, (core.centre(rB) * core.centre(rC)).mean(0), rtol=2e-3)

    def test_ceiling_matches_perfect_predictor(self):
        r, xy, lab, lam = world(20000)
        q, s, b, rB, _ = prepared(r, xy, lab, lam)
        oracle = np.mean([np.log1p(r.poisson(lam[q] / 3)) for _ in range(300)], 0)
        fit = np.column_stack([np.ones(len(q)), np.sin(xy[q, 0] / 80)])
        oracle = oracle - fit @ np.linalg.lstsq(fit, oracle, rcond=None)[0]
        np.testing.assert_allclose(core.corr(oracle, rB), np.sqrt(core.reliability([s], b)), atol=0.03)

    def test_context_is_removed_and_null_stays_null(self):
        r, xy, lab, lam = world(20000, state=0.0)
        q, s, b, rB, _ = prepared(r, xy, lab, lam)
        self.assertLess(np.abs(core.corr(np.tile(np.sin(xy[q, 0] / 80)[:, None], 6), rB)).max(), 0.06)
        self.assertLess(core.reliability([s], b).max(), 0.05)

    def test_ridge_planted_and_null(self):
        r = np.random.default_rng(2)
        Z = [r.standard_normal((600, 30)).astype(np.float32) for _ in range(5)]
        Y = [(0.3 * z[:, :1] + r.standard_normal((600, 4))).astype(np.float32) for z in Z]
        self.assertGreater(core.corr(Z[4] @ core.ridge(Z[:4], Y[:4]), Y[4]).mean(), 0.2)
        N = [r.standard_normal((600, 4)).astype(np.float32) for _ in range(5)]
        self.assertLess(abs(core.corr(Z[4] @ core.ridge(Z[:4], N[:4]), N[4]).mean()), 0.08)

    def test_neighbours_exclude_self_and_excluded(self):
        r = np.random.default_rng(3)
        xy = r.uniform(0, 100, (200, 2))
        cells = core.Cells(xy, r.random((200, 2)).astype(np.float32), np.zeros(200, int),
                           np.zeros(200, np.float32), 1)
        q, ex = np.arange(50), np.arange(50, 100)
        N = core.nearest(cells.tree, xy, q, 10, exclude=ex)
        self.assertFalse((N == q[:, None]).any() or (N == ex[:, None]).any())

    def test_own_counts_never_enter_own_baseline(self):
        r, xy, lab, lam = world(600)
        full = core.scale(r.poisson(lam))
        i = np.flatnonzero(lab == 0)[:1]
        changed = full.copy()
        changed[i] += 100
        zero = np.zeros(600, np.float32)
        a = core.Cells(xy, full, lab, zero, 2).design(0, i)
        b = core.Cells(xy, changed, lab, zero, 2).design(0, i)
        np.testing.assert_array_equal(a[1], b[1])

    def test_verdict_rule(self):
        s = lambda m, lo, hi, above=9: dict(mean=m, lo=lo, hi=hi, n=9, above=above)
        good, null, ratio = s(0.08, 0.05, 0.11), s(0.0, -0.01, 0.01, 4), s(0.3, 0.2, 0.4)
        self.assertEqual(core.verdict(good, ratio, good, 0.9, good, 0.4, True), "CLEAR SIGNAL")
        self.assertEqual(core.verdict(good, ratio, null, 0.0, good, 0.4, True), "SIGNAL NOT CELL-SPECIFIC")
        self.assertEqual(core.verdict(null, null, null, 0.0, null, 0.4, True), "NO SIGNAL")
        self.assertEqual(core.verdict(null, null, null, 0.0, null, 0.4, False), "CANNOT TELL")
        self.assertEqual(core.verdict(good, ratio, good, 0.9, good, 0.1, True), "CANNOT TELL")


class NoTestDonorLeak(unittest.TestCase):
    def test_model_ignores_test_donor_targets(self):
        r = np.random.default_rng(4)
        genes = sorted({g for m in core.MARKERS.values() for g in m.split()})
        data = {}
        for c in run.CLEAN:
            Y = r.poisson(2 * r.gamma(1.0, 1.0, (700, len(genes))))  # real cell-to-cell variation
            Y[:, genes.index("COL1A1")] += 300
            data[c] = dict(xy=r.uniform(0, 500, (700, 2)), Y=Y, cell=np.arange(150),
                           X=r.standard_normal((150, 20)).astype(np.float32))
        samples = {c: run.prepare_sample(d, genes, 0, c, False) for c, d in data.items()}
        proj = {("both", t): {c: data[c]["X"] for c in run.CLEAN} for t in run.CLEAN}
        seen, real = [], core.ridge

        def spy(Zs, Ys):
            seen.append(real(Zs, Ys))
            return seen[-1]

        core.ridge = spy
        try:
            run.run_seed(samples, proj, 0, "nodepth")
            first = seen[:]
            seen.clear()
            for e in samples[run.CLEAN[0]]["types"].values():
                e["yB"], e["yC"] = e["yB"][::-1] * 3, e["yC"][::-1] * 5
                for k in ("XB", "XC", "B", "C", "BB", "CC", "BC"):
                    e["stats"][k] = e["stats"][k] * 1.1
            run.run_seed(samples, proj, 0, "nodepth")
        finally:
            core.ridge = real
        self.assertGreater(len(first), 0)
        # the first fold holds out CLEAN[0]: its model must be identical
        np.testing.assert_array_equal(first[0], seen[0])


if __name__ == "__main__":
    unittest.main()
