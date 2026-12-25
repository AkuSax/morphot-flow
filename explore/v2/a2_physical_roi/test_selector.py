"""python test_selector.py    unit tests of the selector, and its running time against the n x n formula of region.py"""
import inspect
import json
import sys
import time
import unittest
from pathlib import Path

import numpy as np

import selector as S


def toy(n=900, p=40, side=250, seed=0, width=3000):
    rng = np.random.default_rng(seed)
    g = np.stack(np.meshgrid(np.arange(0, width, 56.), np.arange(0, width / 2, 56.)), -1).reshape(-1, 2)
    Z = rng.normal(size=(len(g), p)) * np.linspace(3, .2, p) + 2 * np.sin(g[:, :1] / 400) * rng.normal(size=p)
    ax, c, a, b = S.cut(g)
    lo, hi = g[a].min(0), g[a].max(0)
    hi[ax] = c - 100
    return g, Z, a, b, S.windows(g, (lo, hi), side), rng


def cell_space(Z, target, members, a, kappa):
    """gain() of explore/vm/region.py."""
    t = Z[target] - Z[target].mean(0)
    C, p = t.T @ t / len(t), (Z[members] - Z[members].mean(0)) * (a * kappa) ** .5
    return float((np.linalg.solve(p @ p.T + np.eye(len(p)), a * kappa * p @ C) * p).sum()) / kappa


class Selector(unittest.TestCase):
    def test_equals_inversion_at_every_step(self):
        for a in (1e-5, 1e-3, 1e-1):
            for K in (None, "general"):
                g, Z, _, b, pool, rng = toy()
                f = None
                if K:
                    q = rng.normal(size=(40, 40))
                    f = np.linalg.cholesky(q @ q.T / 40 + .2 * np.eye(40))
                v, ch = S.VOptimal(Z, b, pool, a, 2.5, f), []
                for _ in range(4):
                    opt = S.allowed(pool, ch, 4)
                    fast = v(ch, opt)
                    base = S.direct_gain(Z, b, np.concatenate([pool.members[c] for c in ch]), a, 2.5, None if f is None else f @ f.T) if ch else 0
                    slow = np.array([S.direct_gain(Z, b, np.concatenate([pool.members[c] for c in ch + [j]]), a, 2.5, None if f is None else f @ f.T) for j in opt]) - base
                    np.testing.assert_allclose(fast * a, slow, rtol=1e-6, atol=1e-9 * max(slow))
                    self.assertEqual(int(np.argmax(fast)), int(np.argmax(slow)))
                    ch.append(int(opt[np.argmax(fast)]))

    def test_more_rows_than_features(self):
        g, Z, _, b, pool, _ = toy(p=12, side=500)
        self.assertGreater(min(len(m) for m in pool.members), 12)
        v, ch = S.VOptimal(Z, b, pool, 1e-2, 1.), []
        for _ in range(2):
            opt = S.allowed(pool, ch, 2)
            total = [S.direct_gain(Z, b, np.concatenate([pool.members[c] for c in ch + [j]]), 1e-2, 1.) for j in opt]
            base = S.direct_gain(Z, b, np.concatenate([pool.members[c] for c in ch]), 1e-2, 1.) if ch else 0
            np.testing.assert_allclose(v(ch, opt) * 1e-2, np.array(total) - base, rtol=1e-8)
            ch.append(int(opt[np.argmax(total)]))

    def test_equals_formula_of_H22(self):
        g, Z, _, b, pool, _ = toy()
        v = S.VOptimal(Z, b, pool)
        np.testing.assert_allclose(v([], np.arange(len(pool))) * 1e-4, [cell_space(Z, b, m, 1e-4, 2.5) for m in pool.members], rtol=1e-9)

    def test_designs_are_disjoint_and_complete(self):
        for geometry in ("lattice", "fov"):
            for seed in range(3):
                g, Z, a, b, _, rng = toy(seed=seed)
                ax, c, _, _ = S.cut(g)
                hi = g[a].max(0)
                hi[ax] = c - 100
                pool = S.windows(g, (g[a].min(0), hi), 300, geometry)
                r = S.Rivals(Z, a, b, pool, 4, rng, S.clusters(Z, np.concatenate([a, b]), rng, 5, 10), dims=10)
                v = S.greedy(pool, 4, S.VOptimal(Z, b, pool))
                far = np.abs(pool.lo[:, ax] - c)
                for ch in (v, r.random(), r.mix_target(), r.mix_section(), r.s2(True), r.s2(False), r.kmeans(), r.kmeans(True), r.tissue(), r.matched(v, far)):
                    self.assertEqual(len(set(ch)), 4)
                    self.assertFalse(any(pool.clash[x, y] for x in ch for y in ch if x != y))
                    rows = np.concatenate([pool.inside(g, j) for j in ch])
                    self.assertEqual(len(rows), len(set(rows)))
                    self.assertTrue((g[rows][:, ax] < c - 100).all())                  # nothing from the guard band or the target side
                    self.assertTrue((pool.lo[ch][:, ax] + 300 <= c - 100 + 1e-6).all())

    def test_fov_candidates_never_overlap(self):
        g, Z, a, _, _, _ = toy()
        pool = S.windows(g, (g[a].min(0), g[a].max(0)), 300, "fov")
        self.assertEqual(int(pool.clash.sum()), len(pool))

    def test_no_dead_end(self):
        """A window in the middle would leave no room for a second one."""
        lo = np.array([[0., 0], [50, 0], [100, 0]])
        pool = S.Pool(lo, 100., [np.arange(3)] * 3, np.ones(3))
        self.assertEqual(S.greedy(pool, 2, lambda ch, opt: -np.abs(lo[opt, 0] - 50)), [0, 2])

    def test_no_rna_in_the_interface(self):
        for f in (S.windows, S.VOptimal.__init__, S.Rivals.__init__, S.cut):
            self.assertFalse({"y", "counts", "genes", "cells", "B"} & set(inspect.signature(f).parameters))


def clock():
    """Four windows among 60, p = 512."""
    rng, out = np.random.default_rng(0), {}
    for n in (80, 500, 2000):
        Z = rng.normal(size=(60 * n + 2000, 512)) * np.linspace(3, .2, 512)
        lo = np.stack(np.meshgrid(np.arange(10) * 100., np.arange(6) * 100.), -1).reshape(-1, 2)
        pool, target = S.Pool(lo, 100., [np.arange(j * n, (j + 1) * n) for j in range(60)], np.ones(60)), np.arange(60 * n, len(Z))
        t = time.perf_counter()
        v = S.VOptimal(Z, target, pool)
        t1 = time.perf_counter()
        ch = S.greedy(pool, 4, v)
        t2 = time.perf_counter()
        rows = np.concatenate([pool.members[c] for c in ch])[:4000]             # one candidate at the last step; memory limits n
        cell_space(Z, target, rows, 1e-4, 2.5)
        t3 = time.perf_counter()
        out[n] = dict(rows_per_window=n, setup_ms=1e3 * (t1 - t), greedy_ms=1e3 * (t2 - t1), per_candidate_ms=1e3 * (t2 - t1) / 240,
                      one_candidate_n_by_n_ms=1e3 * (t3 - t2), n_by_n_rows=len(rows))
        print({k: round(x, 2) for k, x in out[n].items()}, flush=True)
    (Path(__file__).parent / ".cache/clock.json").write_text(json.dumps(out))


if __name__ == "__main__":
    ok = unittest.main(argv=sys.argv[:1], exit=False).result.wasSuccessful()
    clock()
    sys.exit(not ok)
