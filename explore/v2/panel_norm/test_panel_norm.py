"""Tests: python -B -m unittest test_panel_norm -v   (from this folder; the last class needs the cached data)."""
import unittest

import numpy as np
import torch

import panel_norm as P
from panel_norm import F

rng = np.random.default_rng(0)


class Normalization(unittest.TestCase):
    Y = np.array([[1, 3, 0, 6], [0, 0, 0, 0], [5, 0, 5, 0]], dtype=np.int32)

    def test_std_is_repository_target(self):
        Y = rng.poisson(2.0, (50, 20))
        np.testing.assert_array_equal(P.normalize(Y, "std"), P.L.scale(Y))

    def test_subpanel_denominator(self):
        got = P.normalize(self.Y, "std", denom=np.array([0, 1]), cols=np.array([1]))
        np.testing.assert_allclose(got[:, 0], np.log1p([100 * 3 / 4, 0, 0]), rtol=1e-6)

    def test_cell_without_counts_in_panel_is_zero_not_nan(self):
        for kind in ("std", "med", "raw", "sqrt"):
            v = P.normalize(self.Y, kind, denom=np.array([1, 3]))
            self.assertTrue(np.isfinite(v).all(), kind)
            self.assertEqual(float(np.abs(v[1]).sum()), 0.0)

    def test_full_denominator_equals_none(self):
        np.testing.assert_array_equal(P.normalize(self.Y, "std", np.arange(4)), P.normalize(self.Y, "std"))

    def test_raw_and_sqrt_do_not_depend_on_the_panel(self):
        for kind in ("raw", "sqrt"):
            a = P.normalize(self.Y, kind, denom=np.array([0]), cols=np.array([1, 2]))
            b = P.normalize(self.Y[:, [1, 2]], kind)
            np.testing.assert_array_equal(a, b)

    def test_median_total(self):
        got = P.normalize(self.Y, "med")
        np.testing.assert_allclose(got[0], np.log1p(10 * self.Y[0] / 10), rtol=1e-6)     # totals 10, 0, 10: median 10

    def test_dominant_gene_shifts_only_the_panel_that_holds_it(self):
        Y = np.array([[10, 990], [10, 0]])
        alone = P.normalize(Y, "std", denom=np.array([0]), cols=np.array([0]))
        both = P.normalize(Y, "std", cols=np.array([0]))
        self.assertEqual(float(alone[0, 0]), float(alone[1, 0]))
        self.assertLess(float(both[0, 0]), float(both[1, 0]))

    def test_unknown_kind(self):
        with self.assertRaises(ValueError):
            P.normalize(self.Y, "nope")


class Panels(unittest.TestCase):
    def test_positions_keep_order_of_genes(self):
        np.testing.assert_array_equal(P.positions(["c", "a", "b"], {"b", "c", "z"}), [0, 2])

    def test_intersection_normalization_is_identical_for_both_panels(self):
        genes_s, genes_t = ["g1", "g2", "g3", "g4"], ["g4", "g2", "g9"]
        base = rng.poisson(3.0, (40, 5))                       # g1 g2 g3 g4 g9 of the same cells
        Ys, Yt = base[:, [0, 1, 2, 3]], base[:, [3, 1, 4]]
        ds, dt = P.intersection(genes_s, genes_t), P.intersection(genes_t, genes_s)
        self.assertEqual([genes_s[i] for i in ds], ["g2", "g4"])
        self.assertEqual(sorted(genes_t[i] for i in dt), ["g2", "g4"])
        for g in ("g2", "g4"):
            np.testing.assert_array_equal(P.normalize(Ys, "std", ds, np.array([genes_s.index(g)])),
                                          P.normalize(Yt, "std", dt, np.array([genes_t.index(g)])))

    def test_core_genes_counts_panels_not_duplicates(self):
        self.assertEqual(P.core_genes([["a", "a", "b"], ["b", "c"], ["b", "a"]], 2), {"a", "b"})
        self.assertEqual(P.core_genes([["a"], ["b"]], 2), set())


class CountSplit(unittest.TestCase):
    def test_split_is_a_partition_and_halves_are_uncorrelated(self):
        Y = rng.poisson(5.0, (100_000, 3))
        B = np.random.default_rng(1).binomial(Y, 0.5)
        C = Y - B
        self.assertTrue((C >= 0).all())
        np.testing.assert_array_equal(B + C, Y)
        self.assertLess(abs(np.corrcoef(B[:, 0], C[:, 0])[0, 1]), .01)      # Poisson thinning: independent halves

    def test_each_half_uses_only_its_own_denominator(self):
        Y = rng.poisson(4.0, (30, 6))
        B = np.random.default_rng(2).binomial(Y, 0.5)
        before = P.normalize(B, "std", np.array([0, 1, 2]))
        C = Y - B
        C[:] = 1000                                           # anything in the other half
        np.testing.assert_array_equal(before, P.normalize(B, "std", np.array([0, 1, 2])))


class Scoring(unittest.TestCase):
    def setUp(self):
        g = torch.Generator().manual_seed(0)
        r = lambda *s: torch.randn(*s, generator=g, dtype=F)
        self.Z, self.Ztr, self.W = r(200, 8), r(150, 8), r(3, 8, 5)
        self.B, self.C, self.Btr, self.Ctr = r(200, 5), r(200, 5), r(150, 5), r(150, 5)

    def test_scorer_matches_numpy(self):
        got = P.Test(self.Z, self.B, self.C)(self.W)
        for a in range(3):
            pred = (self.Z @ self.W[a]).numpy()
            for k in range(5):
                want = (np.corrcoef(pred[:, k], self.B[:, k])[0, 1] + np.corrcoef(pred[:, k], self.C[:, k])[0, 1]) / 2
                self.assertAlmostEqual(float(got[a, k]), want, 10)

    def test_constant_gene_scores_zero(self):
        B = self.B.clone()
        B[:, 0] = 1
        C = B.clone()
        self.assertEqual(float(P.Test(self.Z, B, C)(self.W)[0, 0]), 0.0)

    def test_rescaled_matches_numpy_and_uses_disjoint_data(self):
        W = self.W[0]
        mse, r2 = P.rescaled(W, self.Ztr, self.Btr, self.Ctr, self.Z, self.B, self.C)
        ptr, pte = (self.Ztr - self.Ztr.mean(0)) @ W, (self.Z - self.Z.mean(0)) @ W
        want = []
        for fit, score in ((self.Btr, self.C), (self.Ctr, self.B)):
            b, a = np.polyfit(ptr[:, 2].numpy(), fit[:, 2].numpy(), 1)
            want.append(np.mean((score[:, 2].numpy() - a - b * pte[:, 2].numpy()) ** 2))
        self.assertAlmostEqual(float(mse[2]), float(np.mean(want)), 10)
        self.assertLess(float(r2[2]), 1)

    def test_rescale_fit_does_not_see_test_labels(self):
        W = self.W[0]
        a = P.rescaled(W, self.Ztr, self.Btr, self.Ctr, self.Z, self.B, self.C)[0]
        shift = torch.ones_like(self.B) * 7
        b = P.rescaled(W, self.Ztr, self.Btr, self.Ctr, self.Z, self.B + shift, self.C + shift)[0]
        self.assertTrue((b > a + 20).all())                    # a fit that saw them would absorb the shift


class Experiments(unittest.TestCase):
    genes = [f"g{k:04d}" for k in range(1200)]

    def panels(self):
        import exp1
        cov = {g: len(self.genes) - k for k, g in enumerate(self.genes)}
        real = {"SMALL": set(self.genes[50:400])}
        kinds = dict(immune=set(self.genes[600:640]), epithelial=set(self.genes[700:760]), stromal=set(self.genes[800:830]))
        return exp1, exp1.panels_of("X", self.genes, cov, real, kinds), kinds

    def test_fixed_genes_are_in_every_panel_and_sizes_match(self):
        exp1, (G, a, b), kinds = self.panels()
        self.assertEqual(len(G), exp1.N_FIX)
        for name, p in a.items():
            self.assertTrue(G <= p, name)
            if name.startswith("random") or name in kinds:
                self.assertEqual(len(p), exp1.SIZE, name)
        for name, marks in kinds.items():
            self.assertTrue(marks - G <= a[name], name)
        self.assertNotEqual(a["random0"], a["random1"])
        self.assertEqual(b["SMALL"], set(self.genes[50:400]))

    def test_every_pair_changes_the_training_panel(self):
        exp1, (_, a, b), _ = self.panels()
        for train, test in exp1.pairs_a(a) + exp1.pairs_b({"full": set(self.genes), **b}):
            self.assertNotEqual(train, test)

    def test_intersection_and_core_denominators(self):
        import exp2
        genes = ["a", "b", "c", "d"]
        self.assertIsNone(exp2.denominator("std", genes, {}))
        np.testing.assert_array_equal(exp2.denominator("core10", genes, {10: {"d", "b"}}), [1, 3])
        np.testing.assert_array_equal(exp2.denominator("inter", genes, {}, {"c", "z"}), [2])
        Y = np.array([[1, 2, 3, 4]])
        np.testing.assert_allclose(exp2.target_values(Y, "inter", np.array([2, 3]), np.array([2])), np.log1p([[300 / 7]]), rtol=1e-6)


class Grouping(unittest.TestCase):
    def rows(self, *x):
        return [dict(id=i, study=s, donor=d, slide=sl) for i, s, d, sl in x]

    def test_components_join_donor_and_slide(self):
        b = P.blocks(self.rows(("a", "s", "d1", "x"), ("b", "s", "d2", "x"), ("c", "s", "d2", "y"), ("d", "s", "d3", None)))
        self.assertEqual(len({b["a"], b["b"], b["c"]}), 1)
        self.assertNotEqual(b["a"], b["d"])

    def test_unknown_donors_are_not_merged(self):
        b = P.blocks(self.rows(("a", "s", None, None), ("b", "s", "None", None), ("c", "t", "d", None), ("e", "u", "d", None)))
        self.assertEqual(len(set(b.values())), 4)              # the same donor label in two studies is two donors

    def test_nested_means(self):
        items = [(("s", "p1", "i"), 0.0), (("s", "p1", "i"), 2.0), (("s", "p2", "j"), 5.0), (("t", "q", "k"), 1.0)]
        self.assertEqual(P.aggregate(items, 3), {"s": 3.0, "t": 1.0})


@unittest.skipUnless((P.home.X / "NCBI783.cells.npz").exists() and (P.confirm.NEW / "x/NB01.cells.npz").exists(), "cached data absent")
class CachedData(unittest.TestCase):
    def check(self, i, want):
        s = P.raw_section(i)
        self.assertEqual(s["genes"], want["genes"])
        for mine, theirs in (("Y", "y"), ("B", "B"), ("C", "C")):
            np.testing.assert_array_equal(P.normalize(s[mine], "std"), want[theirs].numpy().astype(np.float32))
        self.assertTrue(torch.equal(s["Z"], want["Z"]))
        self.assertEqual(s["patient"], want["patient"])

    def test_hest_loader_repeats_home_section(self):
        self.check("NCBI783", P.home.section("NCBI783", P.ENC))

    def test_external_loader_repeats_new_section(self):
        self.check("NB01", P.confirm.new_section("NB01"))

    def test_counts_are_integers_everywhere_and_no_sealed_study(self):
        from scipy import sparse
        import json
        ids = P.hest_ids() + P.external_ids()
        self.assertEqual((len(P.hest_ids()), len(P.external_ids())), (60, 39))
        for i in ids:
            X = (P.confirm.NEW / "x") if i not in P.home.IDS else P.home.X
            self.assertIn(sparse.load_npz(X / f"{i}.counts.npz").dtype.kind, "iu", i)
            study = json.loads((X / f"{i}.json").read_text())["study"]
            self.assertNotIn("GSE250346", study)
            self.assertNotIn("distal lung remodeling", study)


if __name__ == "__main__":
    unittest.main()
