"""Deterministic unit tests for the methods stream (synthetic fixtures only)."""
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from core.eval import panel as core_panel  # noqa: E402
from streams.methods import controls as ct  # noqa: E402
from streams.methods import evaluator as ev  # noqa: E402
from streams.methods.simulate import simulate  # noqa: E402
from streams.methods.stats import paired_summary  # noqa: E402


def small(seed=3, scenario="c_real_signal"):
    return simulate(seed, scenario, n_studies=4, slides_per_study=2, n_spots=120, d=16, n_genes=120)


class PanelAndSplits(unittest.TestCase):
    def test_panel_matches_core_for_sorted_genes(self):
        rng = np.random.default_rng(0)
        genes = np.array([f"G{j:03d}" for j in range(40)])
        Y = {i: rng.standard_normal((30, 40)) for i in ["a", "b", "c"]}
        got = ev.select_panel(["a", "b", "c"], Y, genes, 10)
        v = np.stack([Y[i].var(axis=0, ddof=1) for i in ["a", "b", "c"]])
        self.assertEqual(got.tolist(), core_panel(["a", "b", "c"], {i: v[k] for k, i in enumerate("abc")}, 10).tolist())

    def test_panel_ignores_gene_input_order_for_ties(self):
        Y = {"a": np.zeros((5, 3)), "b": np.zeros((5, 3))}
        genes = np.array(["G3", "G1", "G2"])
        picked = genes[ev.select_panel(["a", "b"], Y, genes, 3)]
        self.assertEqual(list(picked), ["G1", "G2", "G3"])

    def test_loso_refuses_donor_overlap(self):
        from core.eval import loso
        with self.assertRaises(ValueError):
            list(loso({"a": "s1", "b": "s2"}, {"a": "d", "b": "d"}))

    def test_candidate_budget_equal(self):
        for m in ev.METHODS:
            self.assertEqual(len(ev.candidates(m)), 25, m)


class Validation(unittest.TestCase):
    def setUp(self):
        self.slides, self.genes = small()

    def test_barcode_mismatch_refused(self):
        s = self.slides[0]
        bad = [replace(s, E_barcodes=s.barcodes[::-1])] + self.slides[1:]
        with self.assertRaises(ValueError):
            ev.validate(bad, self.genes)

    def test_duplicate_barcode_refused(self):
        s = self.slides[0]
        bc = s.barcodes.copy()
        bc[1] = bc[0]
        with self.assertRaises(ValueError):
            ev.validate([replace(s, barcodes=bc)] + self.slides[1:], self.genes)

    def test_nonfinite_refused(self):
        s = self.slides[0]
        E = s.E.copy()
        E[0, 0] = np.nan
        with self.assertRaises(ValueError):
            ev.validate([replace(s, E=E)] + self.slides[1:], self.genes)


class SufficientStatistics(unittest.TestCase):
    def test_gram_and_cross_match_direct_stacking(self):
        slides, genes = small()
        valid, g, p, d = ev.validate(slides, genes)
        feats = ev.make_features(valid)
        ctx = ev.Context(feats)
        train = [i for i in valid if not i.startswith("s0")]
        Y = {i: valid[i].Y for i in train}
        P = ev.select_panel(train, Y, g)
        mom = ev.moments(ctx, train, Y, P)
        Z = np.vstack([ctx.Z(i) for i in train])
        Yp = np.vstack([Y[i][:, P] for i in train])
        self.assertLess(np.abs(sum(mom.G.values()) - Z.T @ Z).max(), 1e-8)
        self.assertLess(np.abs(sum(mom.H.values()) - Z.T @ Yp).max(), 1e-8)

    def test_res_matches_manual_cross_fit(self):
        slides, genes = small(seed=5)
        valid, g, p, d = ev.validate(slides, genes)
        feats = ev.make_features(valid)
        ctx = ev.Context(feats)
        studies = sorted({feats[i].study for i in feats})
        train = [i for i in feats if feats[i].study != studies[0]]
        Y = {i: valid[i].Y for i in train}
        P = ev.select_panel(train, Y, g)
        mom = ev.moments(ctx, train, Y, P)
        cand = (-1.0, 0.0)
        model = ev.fit("RES", cand, mom)
        # manual two-stage fit with explicit stacking
        n_all = sum(mom.n.values())
        rhs_rows, rhs_resid = [], []
        for st in mom.studies:
            tr_ids = [i for i in train if feats[i].study != st]
            Zc = np.vstack([feats[i].zC for i in tr_ids])
            Yc = np.vstack([Y[i][:, P] for i in tr_ids])
            Wm = np.linalg.solve(Zc.T @ Zc + (len(Zc) * 10 ** cand[0]) * np.eye(p), Zc.T @ Yc)
            for i in [j for j in train if feats[j].study == st]:
                rhs_resid.append(Y[i][:, P] - feats[i].zC @ Wm)
                rhs_rows.append(feats[i].zE)
        ZE = np.vstack(rhs_rows)
        R = np.vstack(rhs_resid)
        WE = np.linalg.solve(ZE.T @ ZE + (n_all * 10 ** cand[1]) * np.eye(d), ZE.T @ R)
        self.assertLess(np.abs(model.weights["E"] - WE).max(), 1e-6)

    def test_test_rna_never_read(self):
        slides, genes = small()
        with tempfile.TemporaryDirectory() as tmp:
            man = ev.run(slides, genes, comparator_id="C", run_dir=tmp, methods=("C", "TB"))
        for fold in man["folds"]:
            self.assertTrue(set(fold["training_rna_read"]) <= set(fold["train_ids"]))
            self.assertFalse(set(fold["training_rna_read"]) & set(fold["test_ids"]))

    def test_permuting_test_rna_is_bit_identical(self):
        slides, genes = small(seed=8)
        studies = sorted({s.study_id for s in slides})
        test_group = studies[0]
        rng = np.random.default_rng(11)
        swapped = [replace(s, Y=rng.standard_normal(s.Y.shape)) if s.study_id == test_group else s
                   for s in slides]
        with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
            ma = ev.run(slides, genes, comparator_id="C", run_dir=a, folds=[test_group])
            mb = ev.run(swapped, genes, comparator_id="C", run_dir=b, folds=[test_group])
        fa, fb = ma["folds"][0], mb["folds"][0]
        for key in ["panel_index", "choices", "tuning_scores", "weights_sha256", "predictions"]:
            self.assertEqual(fa[key], fb[key], key)


class Metrics(unittest.TestCase):
    def test_signflip_exact_p_and_minimum(self):
        d = {f"g{k}": 0.1 + 0.01 * k for k in range(7)}
        s = paired_summary(d)
        self.assertAlmostEqual(s["signflip_min_p_two_sided"], 2 / 128)
        self.assertAlmostEqual(s["signflip_min_p_one_sided"], 1 / 128)
        self.assertAlmostEqual(s["signflip_p_one_sided"], 1 / 128)
        self.assertAlmostEqual(s["signflip_p_two_sided"], 2 / 128)
        self.assertEqual(s["n_positive"], 7)

    def test_bootstrap_is_seeded(self):
        d = {f"g{k}": float(k) for k in range(7)}
        a = paired_summary(d, seed=48317)["bootstrap_ci95_descriptive"]
        b = paired_summary(d, seed=48317)["bootstrap_ci95_descriptive"]
        self.assertEqual(a, b)

    def test_degenerate_constant_prediction_counted(self):
        y = np.random.default_rng(0).standard_normal((20, 3))
        pred = np.zeros((20, 3))
        pcc, deg = ev.slide_pcc(y, pred)
        self.assertEqual(pcc, 0.0)
        self.assertEqual(deg, 3)


class Controls(unittest.TestCase):
    def setUp(self):
        self.slides, _ = small(seed=2)
        self.s = self.slides[0]

    def test_composition_shuffle_stays_within_strata(self):
        rng = np.random.default_rng(1)
        E2 = ct.composition_matched_shuffle(self.s.E, self.s.C, rng)
        bins = ct._strata(self.s.C)
        for b in np.unique(bins):
            idx = np.flatnonzero(bins == b)
            self.assertTrue(np.allclose(np.sort(E2[idx], axis=0), np.sort(self.s.E[idx], axis=0)))

    def test_full_shuffle_is_row_permutation(self):
        E2 = ct.full_shuffle(self.s.E, np.random.default_rng(4))
        self.assertTrue(np.allclose(np.sort(E2, axis=0), np.sort(self.s.E, axis=0)))

    def test_torus_shift_keeps_smoothness_better_than_shuffle(self):
        shifted = ct.torus_shift(self.s.E, self.s.xy)
        shuffled = ct.full_shuffle(self.s.E, np.random.default_rng(5))
        r_orig = ct.neighbour_roughness(self.s.E, self.s.xy)
        r_shift = ct.neighbour_roughness(shifted, self.s.xy)
        r_shuf = ct.neighbour_roughness(shuffled, self.s.xy)
        self.assertLess(r_shift, r_shuf)
        self.assertLess(abs(r_shift - r_orig), abs(r_shuf - r_orig))

    def test_gaussian_block_shape(self):
        g = ct.gaussian_block(50, 16, np.random.default_rng(0))
        self.assertEqual(g.shape, (50, 16))

    def test_smoothing_is_neighbour_average(self):
        C = self.s.C
        sm = ct.smooth_composition(C, self.s.xy, k=1)
        self.assertTrue(np.allclose(sm, C))


if __name__ == "__main__":
    unittest.main()
