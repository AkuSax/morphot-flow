"""Synthetic checks for the baseline stream. No local data required."""
import hashlib
import unittest

import numpy as np

from core.eval import correlations, panel as core_panel, predict, zscore
from streams.baseline import model
from streams.baseline.data import sha256_lines
from streams.baseline.features import smooth_fractions

G_KEY = "fractions"  # a registered comparator name, so tune() can build its grid


def toy_store(seed=1, slides=("a1", "a2", "b1", "b2", "c1", "c2"), n=60, p=4, genes=150, study=None):
    """Store entries with the same statistics that store.compute_slide writes."""
    rng = np.random.default_rng(seed)
    study = study or {"a1": "A", "a2": "A", "b1": "B", "b2": "B", "c1": "C", "c2": "C"}
    store = {}
    for i, s in enumerate(slides):
        Z = zscore(rng.normal(size=(n, p)) + i)
        Y = np.abs(rng.normal(size=(n, genes))) + Z @ rng.normal(size=(p, genes)) * 0.5
        Y[:, 0] = 0.0                       # degenerate gene: constant zero target
        Y[:, 1] = 2.0                       # constant non-zero target
        Yc = Y - Y.mean(axis=0)
        store[s] = {
            "study": study[s], "n": np.array(n), "row_sha": np.array(sha256_lines([f"{s}_{k}" for k in range(n)])),
            "v": Y.var(axis=0), "s1": Y.sum(axis=0), "s2": (Y ** 2).sum(axis=0),
            "ss": (Yc ** 2).sum(axis=0), f"Z__{G_KEY}": Z.astype(np.float32),
            f"G__{G_KEY}": Z.T @ Z, f"C__{G_KEY}": (Z.T @ Y).astype(np.float32),
            "Y": Y,
        }
    return store


class BaselineUnitTests(unittest.TestCase):
    def test_sorted_sha_lines(self):
        self.assertEqual(sha256_lines(["A1CF", "A2M"]), hashlib.sha256(b"A1CF\nA2M\n").hexdigest())

    def test_smoothing_includes_self_and_neighbours(self):
        xy = np.array([[0.0, 0.0], [100.0, 0.0], [1000.0, 0.0]])
        frac = np.array([[1.0], [0.0], [0.5]])
        out = smooth_fractions(xy, frac, radii=(150.0,))
        np.testing.assert_allclose(out[:, 0], [0.5, 0.5, 0.5])

    def test_panel_ties_break_by_gene_order(self):
        v = {"x": np.array([0.0, 0.0, 2.0, 0.0])}
        self.assertEqual(core_panel(["x"], v, 3).tolist(), [2, 0, 1])

    def test_pearson_identity_matches_dense_scoring(self):
        store = toy_store()
        fitter = model.Fitter(store, "pooled")
        train = ["a1", "a2", "b1", "b2", "c1"]
        W, P = fitter.fit(train, G_KEY, 10.0)
        for test in ["c2"]:
            r, nd, pred = fitter.score(test, G_KEY, W, P)
            dense = store[test]["Y"][:, P]
            r_ref, nd_ref = correlations(dense, store[test][f"Z__{G_KEY}"] @ W)
            np.testing.assert_allclose(r, r_ref, atol=1e-6)  # float32 cross-products
            self.assertEqual(nd, nd_ref)
            np.testing.assert_allclose(pred, store[test][f"Z__{G_KEY}"] @ W, atol=1e-5)

    def test_ridge_matches_core_predict(self):
        store = toy_store()
        fitter = model.Fitter(store, "pooled")
        train = ["a1", "a2", "b1", "b2", "c1"]
        W, P = fitter.fit(train, G_KEY, 10.0)
        feats = {s: store[s][f"Z__{G_KEY}"].astype(float) for s in store}
        ys = {s: store[s]["Y"][:, P] for s in train}
        expect = predict(train, "c2", feats, ys, alpha=10.0)
        np.testing.assert_allclose(store["c2"][f"Z__{G_KEY}"].astype(float) @ W, expect, atol=1e-4)

    def test_altering_held_out_rna_leaves_panel_settings_and_predictions_unchanged(self):
        store = toy_store()
        train = ["a1", "a2", "b1", "b2", "c1"]
        test = "c2"
        fitter = model.Fitter(store, "pooled")
        setting0, _ = model.tune(fitter, train, G_KEY)  # no RNA in test used
        W0, P0 = fitter.fit(train, G_KEY, setting0["alpha"])
        r0, _, pred0 = fitter.score(test, G_KEY, W0, P0)
        rng = np.random.default_rng(99)
        altered = toy_store()  # same features and training RNA
        Ynew = rng.normal(size=altered[test]["Y"].shape) * 5
        Yc = Ynew - Ynew.mean(axis=0)
        altered[test].update({"Y": Ynew, "v": Ynew.var(axis=0), "s1": Ynew.sum(axis=0),
                              "s2": (Ynew ** 2).sum(axis=0), "ss": (Yc ** 2).sum(axis=0),
                              f"C__{G_KEY}": (altered[test][f"Z__{G_KEY}"].T @ Ynew).astype(np.float32)})
        fitter2 = model.Fitter(altered, "pooled")
        setting1, _ = model.tune(fitter2, train, G_KEY)
        W1, P1 = fitter2.fit(train, G_KEY, setting1["alpha"])
        r1, _, pred1 = fitter2.score(test, G_KEY, W1, P1)
        self.assertEqual(setting0, setting1)
        np.testing.assert_array_equal(P0, P1)
        np.testing.assert_array_equal(W0, W1)
        np.testing.assert_array_equal(pred0, pred1)
        self.assertFalse(np.allclose(r0, r1))  # scores do change, as they should

    def test_nested_choice_ignores_outer_held_out_study(self):
        store = toy_store()
        train = ["a1", "a2", "b1", "b2", "c1", "c2"]  # every inner training set keeps two slides
        fitter = model.Fitter(store, "pooled")
        chosen, scores = model.nested_choice(fitter, train, [G_KEY])
        self.assertEqual(chosen, G_KEY)
        self.assertEqual(set(scores), {G_KEY})

    def test_degenerate_targets_score_zero_and_are_counted(self):
        store = toy_store()
        fitter = model.Fitter(store, "pooled")
        train = ["a1", "a2", "b1", "b2"]
        W, P = fitter.fit(train, G_KEY, 10.0)
        store["c1"]["ss"][P[0]] = 0.0          # force a constant target on a panel gene
        r, nd, _ = fitter.score("c1", G_KEY, W, P)
        self.assertEqual(r[0], 0.0)
        self.assertGreaterEqual(nd, 1)

    def test_equal_slide_weight_is_per_slide_scalar(self):
        store = toy_store()
        train = ["a1", "a2", "b1"]
        pooled = model.Fitter(store, "pooled").fit(train, G_KEY, 10.0)[0]
        slide = model.Fitter(store, "slide").fit(train, G_KEY, 10.0)[0]
        np.testing.assert_allclose(pooled, slide, atol=1e-10)  # equal slide sizes
        store["a1"]["n"] = np.array(30)                         # unequal sizes change the fit
        slide2 = model.Fitter(store, "slide").fit(train, G_KEY, 10.0)[0]
        self.assertFalse(np.allclose(pooled, slide2))


if __name__ == "__main__":
    unittest.main()
