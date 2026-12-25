"""python -m unittest -v test_trust_gate   (after build.py; about a minute). One class at a time can run in parallel."""
import builtins
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
from scipy import sparse

import build as B
import core as K
import evaluate as E

TARGETS = ("ND07", "NI03", "NG01")


class Leakage(unittest.TestCase):
    """The real pipeline on real slides, with the target's RNA replaced by noise on disk."""

    @classmethod
    def setUpClass(cls):
        cls.h, cls.M, cls.H = B.table(), np.load(K.CACHE / "members.npy", mmap_mode="r"), np.load(K.CACHE / "histories.npz")
        cls.W = B.public(None, cls.h["genes"])
        X, R, _ = E.load(K.IDS)
        alpha, kind, _ = E.choose(X, R)
        cls.model = E.fit_hest(E.Trees if kind == "trees" else lambda c: E.Ridge(c, alpha), tuple(K.FAMILIES), X, R)      # the evaluated model

    def rank(self, i, x):
        g, X = B.pre_rna(K.Slide(i, x=x), self.h, self.M, self.H["None"], self.W)
        s = self.model.predict(X)
        return g, X, s, np.argsort(-s, kind="stable")

    def noisy(self, i, folder):
        """Every array that depends on RNA is replaced: the counts, the totals per cell and the nuclear counts."""
        src, rng = K.D.NEW / "x", np.random.default_rng(1)
        with np.load(src / f"{i}.cells.npz") as z:
            d = {k: z[k] for k in z.files}
        Y = sparse.csr_matrix(sparse.load_npz(src / f"{i}.counts.npz"))
        N = sparse.csr_matrix(rng.poisson(.7, Y.shape))
        self.assertGreater(abs(N - Y).sum(), 0)
        d["total"], d["nuc"] = rng.permutation(d["total"]) + 7, rng.permutation(d["nuc"]) + 3
        np.savez(folder / f"{i}.cells.npz", **d)
        sparse.save_npz(folder / f"{i}.counts.npz", N)
        shutil.copy(src / f"{i}.json", folder / f"{i}.json")

    def test_noise_rna_gives_bit_identical_features_and_ranking(self):
        for i in TARGETS:
            with tempfile.TemporaryDirectory() as t:
                self.noisy(i, Path(t))
                a, b = self.rank(i, None), self.rank(i, Path(t))
                for x, y in zip(a, b):
                    self.assertEqual(x.tobytes(), y.tobytes())
            stored = np.load(K.CACHE / f"features/{i}.npz")
            np.testing.assert_allclose(stored["X"], a[1], rtol=1e-5, atol=1e-6)        # what was evaluated is what this test ran

    def test_the_same_noise_changes_the_evaluation(self):
        """So the noise test is not passing because the noise goes nowhere."""
        s, i = K.D.Section("NI03"), "NI03"
        with tempfile.TemporaryDirectory() as t:
            (Path(t) / "x").mkdir()
            self.noisy(i, Path(t) / "x")
            shutil.copytree(K.D.NEW / f"features/{K.D.ENC}", Path(t) / f"features/{K.D.ENC}", ignore=lambda d, n: [x for x in n if x != f"{i}.npy"])
            with mock.patch.object(K.D, "NEW", Path(t)):
                f = K.D.Section(i)
        c = s.Z - s.Z.mean(0)
        g = np.flatnonzero(np.isin(s.genes, self.h["genes"]))
        W = np.nan_to_num(self.W[:, np.searchsorted(self.h["genes"], s.genes[g])])
        true, fake = (B.Truth(c, [q.y[:, g].tocsr()]).r(W)[0] for q in (s, f))
        self.assertGreater(true.mean(), .1)
        self.assertLess(abs(fake.mean()), .02)

    def test_no_count_file_is_opened_and_counts_may_be_missing(self):
        opened, real = [], builtins.open

        def spy(p, *a, **k):
            opened.append(str(p))
            return real(p, *a, **k)
        with tempfile.TemporaryDirectory() as t:
            shutil.copy(K.D.NEW / "x/ND07.cells.npz", t)                                  # no counts next to it
            with mock.patch.object(builtins, "open", spy), mock.patch.object(sparse, "load_npz", side_effect=AssertionError("counts were read")):
                self.rank("ND07", Path(t))
        self.assertTrue(any("ND07" in p for p in opened))
        self.assertFalse([p for p in opened if "counts" in p])

    def test_image_does_matter(self):
        """The invariance is not trivial: another image changes the features and the ranking."""
        a = self.rank("ND07", None)
        s = K.Slide("ND07")
        s.Z = K.Slide("NI03").Z[:len(s.Z)]
        s.um = s.um[:len(s.Z)]
        X = B.pre_rna(s, self.h, self.M, self.H["None"], self.W)[1]
        self.assertFalse(np.array_equal(np.argsort(-self.model.predict(X)), a[3]))


class Nesting(unittest.TestCase):
    def test_history_never_contains_the_target_unit(self):
        H = np.load(K.CACHE / "histories.npz")
        for u in range(len(K.NAMES)):
            self.assertTrue(np.isnan(H[str(u)][u]).all())
        self.assertTrue(np.isfinite(H["None"]).any(1).sum() >= 14)

    def test_nested_history_equals_a_direct_fit(self):
        """One pair of units, a few genes, plain normal equations on the stored sums and np.corrcoef on cells."""
        H, h = np.load(K.CACHE / "histories.npz"), B.table()
        u, v = 13, 12
        rng, at = np.random.default_rng(0), {str(g): k for k, g in enumerate(h["genes"])}
        g = rng.choice(np.flatnonzero(np.isfinite(H[str(u)][v])), 4, replace=False)
        T = {i: np.load(K.D.HEST / f"sums/{K.D.ENC}/{i}.npz") for i in K.IDS}
        got = {k: [] for k in g}
        for i in (i for i, q in zip(K.IDS, K.UID) if q == v):
            s = K.D.Section(i)
            for k in g:
                G, c = 1e6 * np.eye(512), 0
                for j, q in zip(K.IDS, K.UID):
                    names = [str(x) for x in T[j]["genes"]]
                    if q not in (u, v) and str(h["genes"][k]) in names:
                        G, c = G + T[j]["gram"], c + T[j]["cross"][:, names.index(str(h["genes"][k]))]
                y = s.y[:, list(s.genes).index(str(h["genes"][k]))].toarray().ravel()
                got[k].append(np.corrcoef(s.Z @ np.linalg.solve(G, c), y)[0, 1])
        for k in g:
            self.assertAlmostEqual(np.mean(got[k]), H[str(u)][v, k], places=4)


class Scores(unittest.TestCase):
    def test_repeats_the_frozen_h19_rows(self):
        """Corrected public, in-section and 300-cell means of all 39 sections, against the stored confirmation run."""
        rows = json.loads((K.D.NEW / "H19.rows.json").read_text())["rows"]
        genes = B.table()["genes"]
        for r in rows:
            z = np.load(K.CACHE / f"outcomes/{r['id']}.npz")
            k = np.flatnonzero(np.isin(genes[z["g"]], r["genes"]))
            self.assertEqual(len(k), len(r["genes"]))
            for mine, theirs, a in (("public", "all_public", 5), ("within", "within", 4), ("cal300", "adapted_300", 4)):
                m = (z[f"{r['half']}|{mine}"][1][k] / np.sqrt(z[f"{r['half']}|rel"][k])).mean()
                self.assertAlmostEqual(m, r["r"][theirs][a], places=4)

    def test_repeats_the_cached_lora_scores_gene_by_gene(self):
        d, genes = np.load(K.D.CACHE / "designs.npz"), B.table()["genes"]
        for i in K.KEEP:
            z = np.load(K.CACHE / f"outcomes/{i}.npz")
            for q in "01":
                if f"lora:{i}|{q}|genes" in d:
                    at = {str(g): k for k, g in enumerate(genes[z["g"]])}
                    k = [at[str(g)] for g in d[f"lora:{i}|{q}|genes"]]
                    np.testing.assert_allclose(z[f"{q}|lora"][1][k], d[f"lora:{i}|{q}|public"], atol=1e-4)

    def test_raw_r_against_numpy(self):
        s, z, h = K.D.Section("NI03"), np.load(K.CACHE / "outcomes/NI03.npz"), B.table()
        W, te = B.public(None, h["genes"]), s.halves()[0][1]
        for k in np.random.default_rng(0).choice(len(z["g"]), 8, replace=False):
            y = s.y[te][:, list(s.genes).index(str(h["genes"][z["g"][k]]))].toarray().ravel()
            r = np.corrcoef(s.Z[te] @ W[:, z["g"][k]], y)[0, 1] if y.std() else 0
            self.assertAlmostEqual(r, z["0|public"][0][k], places=5)


class Features(unittest.TestCase):
    def test_ensemble_from_covariance_equals_explicit_maps(self):
        rng = np.random.default_rng(0)
        Z, W, M = rng.normal(size=(400, 12)) @ rng.normal(size=(12, 12)), rng.normal(size=(12, 5)), rng.normal(size=(4, 12, 5))
        have = np.ones((4, 5), bool)
        have[2:, 1], have[1:, 2], have[:, 3] = False, False, False
        c = Z - Z.mean(0)
        f = K.ensemble_features(dict(cov=c.T @ c / 400, lag=np.eye(12)), W, M, have, np.eye(12))
        for g in range(5):
            P = [c @ M[k][:, g] for k in range(4) if have[k, g]]
            r = [np.corrcoef(P[a], P[b])[0, 1] for a in range(len(P)) for b in range(a)]
            self.assertAlmostEqual(f["pred_sd"][g], (Z @ W[:, g]).std())
            if r:
                self.assertAlmostEqual(f["agree_mean"][g], np.mean(r))
                self.assertAlmostEqual(f["agree_min"][g], np.min(r))
                self.assertAlmostEqual(f["disagree"][g], np.var(P, 0).mean() / np.mean(np.var(P, 1)))
            else:
                self.assertTrue(np.isnan(f["agree_mean"][g]))
            if P:
                self.assertAlmostEqual(f["agree_pool"][g], np.mean([np.corrcoef(p, Z @ W[:, g])[0, 1] for p in P]))


class Blocks(unittest.TestCase):
    def test_components_join_through_donor_and_slide(self):
        m = lambda i, d, s, u="A": dict(id=i, donor=d, slide=s, study=u)
        b = E.blocks([m("a", "1", "x"), m("b", "1", "y"), m("c", "2", "y"), m("d", "3", "z"), m("e", None, None), m("f", None, None), m("g", "1", "x", "B")])
        self.assertEqual(b["a"], b["c"])                                                  # a-b by donor, b-c by slide
        self.assertEqual(len(set(b.values())), 5)                                          # missing values never join, nor do equal names in other studies

    def test_external_blocks(self):
        g = E.external_groups()
        n = {}
        for u, b in g.values():
            n.setdefault(u.split()[0] + u.split()[-1], set()).add(b)
        self.assertEqual({k: len(v) for k, v in n.items()}, {"GSE351850atlas": 6, "GSE311609breast": 2, "GSE349917tumours": 8, "GSE312932skin": 2, "GSE335962marrow": 3, "GSE300147neck": 3, "Zenodokidney": 1, "Zenodoskin": 1})
        self.assertEqual(g["NC05"], g["NC08"])
        self.assertNotEqual(g["NC05"], g["NC07"])

    def test_studies_weigh_the_same_whatever_their_size(self):
        g = {"a": ("A", 0), "b": ("A", 0), "c": ("A", 1), "d": ("B", 2)}
        self.assertEqual(E.average(dict(a=0., b=2., c=3., d=10.), g), {"A": 2., "B": 10.})


class Curves(unittest.TestCase):
    def test_hand_example_and_full_coverage(self):
        np.testing.assert_allclose(E.curve(np.array([3., 1, 2, 0]), np.array([.4, .2, .6, 0]), [.25, .5, .75, 1]), [.4, .5, .4, .3])

    def test_ties_give_the_random_expectation(self):
        rng = np.random.default_rng(0)
        s, v = rng.integers(0, 3, 40).astype(float), rng.normal(size=40)
        sim = np.mean([E.curve(s + 1e-6 * rng.random(40), v, [.1, .3, .6]) for _ in range(20000)], 0)
        np.testing.assert_allclose(E.curve(s, v, [.1, .3, .6]), sim, atol=.01)
        np.testing.assert_allclose(E.curve(np.zeros(40), v), v.mean())

    def test_oracle_is_best_and_reversed_is_worst(self):
        rng = np.random.default_rng(1)
        v = rng.normal(size=99)
        best, mid, bad = (E.curve(s, v) for s in (v, rng.normal(size=99), -v))
        self.assertTrue((best >= mid - 1e-12).all() and (mid >= bad - 1e-12).all())
        self.assertTrue((np.diff(best) <= 1e-12).all())

    def test_auroc_and_signflip(self):
        self.assertEqual(E.auroc(np.array([1., 2, 2, 3]), np.array([False, False, True, True])), .875)
        self.assertEqual(E.signflip(np.ones(8)), 1 / 256)

    def test_ridge_equals_least_squares_and_handles_missing(self):
        rng = np.random.default_rng(2)
        X = rng.normal(size=(200, 3))
        y = X @ [1., -2, .5] + 3
        np.testing.assert_allclose(E.Ridge([0, 1, 2], 1e-12).fit(X, y, np.ones(200)).predict(X), y, atol=1e-6)
        X[:20, 1] = np.nan
        self.assertTrue(np.isfinite(E.Ridge([0, 1, 2], 1e-3).fit(X, y, np.ones(200)).predict(X)).all())


if __name__ == "__main__":
    unittest.main()
