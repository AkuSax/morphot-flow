import math
import tempfile
import unittest

import numpy as np

from streams.methods import orion_eval as oe


def fixture(n=500, stromal=120, ambiguous=40, none=60, seed=0):
    """Marker flags with every group present, including cells that are only SMA or CD31 positive."""
    r = np.random.default_rng(seed)
    m = {k: np.zeros(n, bool) for k in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL}
    half = (n - stromal - ambiguous - none) // 2
    m["Pan-CK"][:half] = True
    m["CD45"][half:2 * half] = True
    lo = 2 * half
    m["SMA"][lo:lo + stromal // 2] = True                      # stromal, SMA only
    m["CD31"][lo + stromal // 2:lo + stromal] = True           # stromal, CD31 only
    lo += stromal
    m["Pan-CK"][lo:lo + ambiguous] = True; m["CD3e"][lo:lo + ambiguous] = True
    lo += ambiguous
    m["SMA"][: half // 3] = True                               # epithelial cells may also be SMA positive
    return m, dict(epithelial=half, immune=half, stromal=stromal, ambiguous=ambiguous, none=none, n=n)


class ProteinClassTest(unittest.TestCase):
    def test_stromal_is_reachable_and_counted(self):
        m, k = fixture()
        lab, share = oe.classify(None, markers=m)
        self.assertAlmostEqual(share["Stromal"], k["stromal"] / k["n"])
        self.assertGreater(share["Stromal"], 0.0)

    def test_every_group_is_present_and_the_shares_add_up(self):
        m, k = fixture()
        lab, share = oe.classify(None, markers=m)
        self.assertAlmostEqual(share["Epithelial"], k["epithelial"] / k["n"])
        self.assertAlmostEqual(share["Immune"], k["immune"] / k["n"])
        self.assertAlmostEqual(share["ambiguous"], k["ambiguous"] / k["n"])
        self.assertAlmostEqual(share["none"], k["none"] / k["n"])
        self.assertAlmostEqual(sum(share[g] for g in oe.GROUPS), 1.0)
        self.assertEqual(set(np.unique(lab)), set(oe.GROUPS))

    def test_stromal_markers_do_not_override_a_panel_call(self):
        m, k = fixture()
        lab, _ = oe.classify(None, markers=m)
        both = m["Pan-CK"] & m["SMA"]
        self.assertGreater(both.sum(), 0)
        self.assertTrue(all(lab[both] == "Epithelial"))

    def test_marker_negative_cells_are_not_silently_stromal(self):
        n = 200
        m = {k: np.zeros(n, bool) for k in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL}
        m["Pan-CK"][:50] = True
        lab, share = oe.classify(None, markers=m)
        self.assertAlmostEqual(share["none"], 0.75); self.assertEqual(share["Stromal"], 0.0)
        self.assertAlmostEqual(float((oe.resolve(lab, "none_is_stromal") == "Stromal").mean()), 0.75)
        self.assertAlmostEqual(float((oe.resolve(lab, "ambiguous_is_epithelial") == "Epithelial").mean()), 0.25)

    def test_fractions_see_the_stromal_class_end_to_end(self):
        m, _ = fixture(n=300, stromal=100, ambiguous=20, none=20, seed=3)
        lab, _ = oe.classify(None, markers=m)
        r = np.random.default_rng(4); xy = r.uniform(0, 300, (300, 2))
        F, N = oe.fractions(xy, lab, oe.spot_grid(0, 0, 300.0, 100.0))
        self.assertGreater(F[:, 2].max(), 0.0)                 # Stromal column is populated
        self.assertTrue(np.all(F[N[:, 0] > 0, 0:3].sum(1) > 0.99))

    def test_a_lost_panel_is_reported_not_zeroed(self):
        n = 300
        m = {k: np.zeros(n, bool) for k in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL}
        m["Pan-CK"][:100] = True; m["CD45"][100:200] = True       # no stromal marker fires at all
        lab, share = oe.classify(None, markers=m)
        self.assertEqual(share["Stromal"], 0.0)
        self.assertIn("Stromal", share["classes_absent"]); self.assertFalse(share["usable"])

    def test_refused_panel_is_named(self):
        r = np.random.default_rng(6)
        tab = {k: (np.concatenate([r.normal(10, 2, 200), r.normal(500, 70, 100)]) if k in oe.EPITHELIAL + oe.IMMUNE
                   else r.normal(100, 5, 300)) for k in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL}
        _, share = oe.classify(tab)
        self.assertEqual(share["panels_lost"], ["Stromal"]); self.assertFalse(share["usable"])

    def test_constant_target_column_is_refused(self):
        F = np.column_stack([np.linspace(0, 1, 20), np.zeros(20), np.linspace(1, 0, 20)])
        with self.assertRaises(oe.UnusableTarget):
            oe.check_targets(F, ["Epithelial", "Stromal", "Immune"])
        ok = np.column_stack([np.linspace(0, 1, 20), np.linspace(0.2, 0.7, 20), np.linspace(1, 0, 20)])
        self.assertTrue(oe.check_targets(ok, ["Epithelial", "Stromal", "Immune"]))

    def test_mixture_finds_the_bright_component(self):
        r = np.random.default_rng(1)
        x = np.concatenate([r.normal(10, 2, 300), r.normal(400, 60, 200)])
        p, q = oe.positive(x)
        self.assertTrue(q["ok"]); self.assertGreater(p[300:].mean(), 0.95); self.assertLess(p[:300].mean(), 0.05)

    def test_unseparated_marker_is_refused_not_guessed(self):
        r = np.random.default_rng(2)
        p, q = oe.positive(r.normal(100, 5, 400))
        self.assertFalse(q["ok"]); self.assertEqual(p.sum(), 0); self.assertIn("separated", q["reason"])
        p, q = oe.positive(np.full(300, 7.0))
        self.assertFalse(q["ok"]); self.assertEqual(p.sum(), 0)
        _, share = oe.classify({m: r.normal(100, 5, 400) for m in oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL})
        self.assertEqual(share["none"], 1.0)
        self.assertEqual(len(share["markers_refused"]), len(oe.EPITHELIAL + oe.IMMUNE + oe.STROMAL))


class MeasureTest(unittest.TestCase):
    def test_fractions_count_within_radius(self):
        xy = np.array([[0., 0], [10, 0], [200, 0]])
        lab = np.array(["Epithelial", "Immune", "Stromal"], dtype=object)
        F, N = oe.fractions(xy, lab, np.array([[0., 0]]), radii=(35., 150.))
        self.assertEqual(list(N[0]), [2, 2])
        self.assertAlmostEqual(F[0, 0], 0.5); self.assertAlmostEqual(F[0, 1], 0.5); self.assertAlmostEqual(F[0, 2], 0.0)

    def test_fractions_ignore_unassigned_labels(self):
        xy = np.array([[0., 0], [5, 0]]); lab = np.array(["Epithelial", "none"], dtype=object)
        F, N = oe.fractions(xy, lab, np.array([[0., 0]]))
        self.assertEqual(N[0, 0], 1); self.assertAlmostEqual(F[0, 0], 1.0)

    def test_agreement_scale_free_and_zero_for_noise(self):
        r = np.random.default_rng(2); A = r.normal(size=(300, 4))
        self.assertAlmostEqual(oe.agreement(A, 3 * A + 1)[0], 1.0, places=6)
        self.assertLess(oe.agreement(A, r.normal(size=(300, 4)))[0], 0.05)

    def test_error_range_grows_with_smoothness(self):
        g = np.stack(np.meshgrid(np.arange(0, 1200, 100.), np.arange(0, 1200, 100.)), -1).reshape(-1, 2)
        r = np.random.default_rng(3); out = []
        for ell in (120., 600.):
            W = r.normal(0, 1 / ell, (400, 2)); ph = r.uniform(0, 2 * np.pi, 400)
            f = np.cos(g @ W.T + ph) @ r.normal(size=(400, 3)) / 20
            out.append(oe.error_range(g, f)[0])
        self.assertLess(out[0], out[1])

    def test_registration_runs_per_checkpoint(self):
        r = np.random.default_rng(9); a = r.uniform(0, 2000, (600, 2))
        out = oe.registration_by_checkpoint({"256-x40": a + r.normal(0, 1.0, a.shape),
                                             "SAM-H-x40": r.uniform(0, 2000, (600, 2))}, a)
        self.assertTrue(out["passes"]["256-x40"]); self.assertFalse(out["passes"]["SAM-H-x40"])
        self.assertFalse(out["all_pass"])

    def test_tree_caches_are_independent(self):
        with tempfile.TemporaryDirectory() as d:
            one, two = oe.tree_cache(d, "run-a"), oe.tree_cache(d, "run-b")
            self.assertNotEqual(one, two)
            self.assertEqual(oe.tree_cache(d, "run-a"), one)
            import json as j
            (one / "fingerprint.json").write_text(j.dumps({"tag": "someone else"}))
            with self.assertRaises(RuntimeError):
                oe.tree_cache(d, "run-a")

    def test_registration_separates_real_from_shifted(self):
        r = np.random.default_rng(4); a = r.uniform(0, 2000, (800, 2))
        real = oe.registration(a + r.normal(0, 1.0, a.shape), a)
        self.assertGreater(real["matched"], 0.9); self.assertLess(real["shifted_max"], 0.2)
        rand = oe.registration(r.uniform(0, 2000, (800, 2)), a)
        self.assertLess(abs(rand["excess"]), 0.1)

    def test_bounds_and_mixed_weighting(self):
        b = oe.bounds([0.02, 0.03, 0.04, 0.05])
        self.assertAlmostEqual(b["mean"], 0.035); self.assertGreater(b["ucb"], b["mean"]); self.assertLess(b["lcb"], b["mean"])
        self.assertAlmostEqual(oe.mixed_scenario({"SAM-H-x40": 0.02, "256-x40": 0.10}), 0.02 * 6 / 8 + 0.10 * 2 / 8)
        with self.assertRaises(ValueError):
            oe.mixed_scenario({"SAM-H-x40": 0.02})


class IncrementTest(unittest.TestCase):
    """The primary endpoint, scored through the Stage 1 machinery."""

    def build(self, extra, P=8, n=300, cols=6):
        r = np.random.default_rng(5); pats = [f"p{i}" for i in range(P)]
        B = r.normal(size=(8, cols)); A = r.normal(size=(3, cols))      # one mapping shared by all patients
        rows, X, Y, E, Z, Sh, Cm = {}, [], [], {}, {}, {}, {}
        at = 0
        for p in pats:
            C = r.normal(size=(n, 8)); hid = r.normal(size=(n, 3))
            y = C @ B + extra * (hid @ A) + 0.25 * r.normal(size=(n, cols))
            rows[p] = slice(at, at + n); at += n
            X.append((C - C.mean(0)) / C.std(0)); Y.append(y - y.mean(0))
            E[p] = hid + 0.1 * r.normal(size=hid.shape)                  # carries the part composition misses
            Z[p] = r.normal(size=(n, 3))                                 # carries nothing
            Sh[p] = E[p][r.permutation(n)]                               # shuffled control
            Cm[p] = hid[:, :1] + 0.6 * r.normal(size=(n, 1))             # an active comparator, weaker
        return (np.vstack(X), np.vstack(Y),
                {"useful": E, "comparator": Cm, "shuffled": Sh, "null": Z}, pats, rows)

    def test_detects_extra_information_and_not_noise(self):
        X, Y, arms, P, rows = self.build(extra=1.0)
        with tempfile.TemporaryDirectory() as d:
            out = oe.increment(X, Y, arms, P, rows, [f"c{i}" for i in range(Y.shape[1])], d,
                               families=("ridge", "kernel"), rff_d=120, comparator="comparator",
                               tag="increment-test")
        s = out["summary"]
        self.assertGreater(s["useful"]["lcb"], 0.05)
        self.assertEqual(s["useful"]["n_positive"], len(P))
        self.assertLess(abs(s["shuffled"]["mean"]), 0.01)      # negative control only
        self.assertIn("useful_minus_comparator", s)            # comparator is contrasted, not required to fail
        self.assertGreater(s["useful_minus_comparator"]["lcb"], 0.0)
        self.assertEqual(len(s["useful_minus_comparator"]["patients"]), len(P))

    def test_no_gain_when_the_image_adds_nothing(self):
        X, Y, arms, P, rows = self.build(extra=0.0)
        with tempfile.TemporaryDirectory() as d:
            out = oe.increment(X, Y, arms, P, rows, [f"c{i}" for i in range(Y.shape[1])], d,
                               families=("ridge",), rff_d=120)
        for a in ("useful", "null", "shuffled", "comparator"):
            self.assertLess(abs(out["summary"][a]["mean"]), 0.01)
        self.assertGreater(out["folds"][P[0]]["families"]["ridge"]["baseline"], 0.5)


if __name__ == "__main__":
    unittest.main()


class ThresholdMethodTest(unittest.TestCase):
    """The locked rule stays the default; Otsu is offered as an alternative, not slipped in."""

    def test_default_is_the_locked_rule(self):
        r = np.random.default_rng(11)
        _, q = oe.positive(r.normal(100, 5, 400))
        self.assertEqual(q["method"], "gmm_valley"); self.assertFalse(q["ok"])

    def test_otsu_always_returns_a_threshold_on_a_tail(self):
        r = np.random.default_rng(12)
        x = np.exp(r.normal(3, 1, 2000))                       # background plus a long tail
        p_g, q_g = oe.positive(x, method="gmm_valley")
        p_o, q_o = oe.positive(x, method="otsu")
        self.assertFalse(q_g["ok"]); self.assertEqual(p_g.sum(), 0)
        self.assertTrue(q_o["ok"]); self.assertGreater(p_o.sum(), 0)
        self.assertLess(q_o["share"], 0.5)

    def test_otsu_agrees_with_the_mixture_when_the_marker_is_clean(self):
        r = np.random.default_rng(13)
        x = np.concatenate([r.normal(10, 2, 800), r.normal(600, 80, 200)])
        a, _ = oe.positive(x, method="gmm_valley"); b, _ = oe.positive(x, method="otsu")
        self.assertGreater(float((a == b).mean()), 0.98)

    def test_unknown_method_is_refused(self):
        with self.assertRaises(ValueError):
            oe.positive(np.linspace(0, 10, 200), method="guess")
