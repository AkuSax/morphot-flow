"""Stage 1 checks on synthetic data: known answers, no leakage, stop rule."""
import tempfile
import unittest

import numpy as np

from streams.methods import nonlinear_eval as ne


def make(kind, seed=0, n=260, studies=5, p=5, genes=14, d=6, corrupt=None):
    """kind: 'interaction' = image only re-encodes a product of two composition columns.
    'extra' = image carries a signal absent from composition."""
    rng = np.random.default_rng(seed); B = rng.standard_normal(genes); A = rng.standard_normal(genes)
    M = np.random.default_rng(99).standard_normal((1, d))
    X, Y, E, rows, so, var, at = [], [], {}, {}, {}, {}, 0
    for k in range(studies):
        s = f"s{k}"; x = rng.standard_normal((n, p)); x = (x - x.mean(0)) / x.std(0)
        hidden = (x[:, 0] * x[:, 1])[:, None] if kind == "interaction" else rng.standard_normal((n, 1))
        base = (x[:, 0] * x[:, 1])[:, None]
        y = x[:, [2]] * A + base * B + (hidden * B if kind == "extra" else 0) + 0.7 * rng.standard_normal((n, genes))
        if corrupt == s:
            y = rng.standard_normal((n, genes)) * 1.0
        E[s] = hidden @ M + 0.3 * rng.standard_normal((n, d))
        X.append(x); var[s] = np.ones(genes); Y.append(y - y.mean(0)); rows[s] = slice(at, at + n); so[s] = f"st{k}"; at += n
    data = ne.Data(list(rows), so, rows, np.vstack(X).astype("f4"), np.vstack(Y).astype("f4"),
                   np.array([f"g{j:02d}" for j in range(genes)]), var, n_panel=10)
    return data, E


class Stage1(unittest.TestCase):
    def run_it(self, data, E, trees=True):
        with tempfile.TemporaryDirectory() as t:
            fams = {"ridge": ne.ridge_family(data), "kernel": ne.kernel_family(data, D=200)}
            if trees:
                fams["trees"] = ne.TreeFamily(data, t, workers=2, leaves=(8,), stages=(25, 100), min_leaf=10)
            rng = np.random.default_rng(5)
            return ne.evaluate(data, fams, {"img": E, "shuf": {s: e[rng.permutation(len(e))] for s, e in E.items()}}, log=lambda m: None)

    def test_redundant_image_signal_vanishes_under_nonlinear_baselines(self):
        res = self.run_it(*make("interaction"))
        g = {f: np.mean(list(ne.gains(res, "img", f).values())) for f in ("ridge", "kernel", "trees", "primary")}
        self.assertGreater(g["ridge"], 0.2)
        self.assertLess(g["kernel"], 0.25 * g["ridge"]); self.assertLess(g["trees"], 0.25 * g["ridge"])
        self.assertNotIn("ridge", {r["primary_family"] for r in res["folds"].values()})

    def test_extra_image_signal_survives_and_shuffle_is_null(self):
        res = self.run_it(*make("extra"))
        self.assertGreater(min(ne.gains(res, "img").values()), 0.05)
        self.assertLess(abs(np.mean(list(ne.gains(res, "shuf").values()))), 0.02)

    def test_test_rna_cannot_change_choices(self):
        a = self.run_it(*make("extra")); b = self.run_it(*make("extra", corrupt="s4"))
        # corrupting RNA of st4 (same draws for s0..s3) leaves every choice for outer fold st4 unchanged
        for fam in ("ridge", "kernel", "trees"):
            x, y = a["folds"]["st4"]["families"][fam], b["folds"]["st4"]["families"][fam]
            self.assertEqual(x["config"], y["config"]); self.assertEqual(x["inner_score"], y["inner_score"])
            self.assertEqual(x["arms"]["img"]["uE"], y["arms"]["img"]["uE"])
            self.assertNotEqual(x["baseline"], y["baseline"])

    def test_rule(self):
        d = {str(i): 0.05 for i in range(8)}
        self.assertEqual(ne.stage1_rule(d)[0], "PENDING_IMAGENET")
        self.assertEqual(ne.stage1_rule(d, {k: 0.01 for k in d})[0], "CONTINUE")
        self.assertEqual(ne.stage1_rule(d, {k: 0.06 for k in d})[0], "STOP")
        self.assertEqual(ne.stage1_rule({k: 0.02 for k in d})[0], "STOP")
        one = {k: -0.001 for k in d}; one["0"] = 0.6
        self.assertEqual(ne.stage1_rule(one)[0], "STOP")


if __name__ == "__main__":
    unittest.main()
