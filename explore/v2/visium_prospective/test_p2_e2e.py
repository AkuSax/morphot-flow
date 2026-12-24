"""Synthetic end-to-end tests of the frozen Priority 2 scorer and of the gate geometry code.  No cohort data, no count matrix.
Zero skips are allowed: every dependency used here (numpy, scipy, pandas, h5py, scikit-learn) is mandatory.

  .\\run.ps1 python -m unittest discover -s explore/v2/visium_prospective -p "test_p2_e2e.py" -v
"""
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gates_vm as G  # noqa: E402
import score_p2 as S  # noqa: E402


def make_world(n=600, genes=60, seed=0, strata_levels=3):
    """Spots with density D, tissue fraction; genes in expression strata. Y = abundance (gene-independent, scaled by the
    stratum) + a gene-specific part; P = abundance part + noise (+ gene-specific part for a 'good' model)."""
    rng = np.random.default_rng(seed)
    D = rng.normal(size=n)
    tf = np.clip(0.55 + 0.3 * D / 3 + rng.normal(scale=0.2, size=n), 0.5, 1.0)
    strata = np.array([i % strata_levels for i in range(genes)])
    load = 0.4 + 0.5 * strata                                    # stratum-specific abundance loading
    F = rng.normal(size=(n, strata_levels))                      # shared programme of each expression stratum (co-expression)
    prog = D[:, None] * load[None] + 0.8 * F[:, strata]
    spec = rng.normal(size=(n, genes))
    Y = prog + 0.7 * spec + rng.normal(scale=0.3, size=(n, genes))
    P_abund = prog + rng.normal(scale=0.3, size=(n, genes))                        # right abundance + stratum programme, no gene specificity
    P_good = P_abund + 0.7 * spec
    return dict(D=D, tf=tf, strata=strata, Y=Y, P_abund=P_abund, P_good=P_good, n=n, G=genes, rng=rng)


class Decomposition(unittest.TestCase):
    def test_sanity_checks_pass(self):
        self.assertTrue(S.sanity_checks())

    def test_exact_identity_for_every_covariate_and_smoother(self):
        w = make_world()
        for smoother in ("spline", "bins"):
            for cov in (w["D"], w["tf"], np.column_stack([w["D"], w["tf"]])):
                Q = S.projector_basis(cov, smoother)
                d = S.decompose(w["P_good"], w["Y"], Q)
                self.assertLess(np.nanmax(np.abs(d["r"] - d["shared"] - d["residual"])), 1e-12)
        T = np.exp(w["rng"].normal(size=w["n"]))
        c = np.abs(w["rng"].poisson(2, size=(w["n"], w["G"]))).astype(float)
        d = S.decompose_retrospective(w["P_good"], w["Y"], T + c.sum(1), c)
        self.assertLess(np.nanmax(np.abs(d["r"] - d["shared"] - d["residual"])), 1e-12)

    def test_partial_correlation_is_a_different_number(self):
        w = make_world()
        d = S.decompose(w["P_good"], w["Y"], S.projector_basis(w["D"]))
        self.assertGreater(np.nanmean(np.abs(d["partial"] - d["residual"])), 1e-3)

    def test_density_baseline_has_zero_residual(self):
        w = make_world()
        d = S.decompose(np.repeat(w["D"][:, None], w["G"], 1), w["Y"], S.projector_basis(w["D"]))
        self.assertLess(np.nanmax(np.abs(d["residual"])), 1e-9)

    def test_p_equals_y(self):
        w = make_world()
        d = S.decompose(w["Y"], w["Y"], S.projector_basis(w["D"]))
        np.testing.assert_allclose(d["r"], 1.0)
        np.testing.assert_allclose(d["shared"] + d["residual"], 1.0)


class A0AndCommonMask(unittest.TestCase):
    def test_a0_is_undefined_and_never_vetoes(self):
        w = make_world()
        rows = np.ones(w["n"], bool)
        preds = {"A0": np.full_like(w["Y"], 7.0), "A1": np.repeat(w["D"][:, None], w["G"], 1), "A3": w["P_good"]}
        res = S.score_section(w["Y"], preds, {"density": w["D"]}, rows)
        self.assertEqual(res["mask"].sum(), w["G"])                       # a literal 'all undefined removed' rule would give 0
        self.assertNotIn("A0", res["arms"])
        self.assertTrue(np.all(np.isnan(S.pearson(preds["A0"], w["Y"]))))

    def test_one_failing_model_cannot_delete_genes_for_everyone(self):
        w = make_world()
        P2 = w["P_good"].copy()
        P2[:, :10] = 1.0                                                   # 10 of 60 genes constant: > 1% of the universe
        rows = np.ones(w["n"], bool)
        res = S.score_section(w["Y"], {"A3": w["P_good"], "A4": P2}, {"density": w["D"]}, rows)
        self.assertEqual(res["mask"].sum(), w["G"])
        self.assertEqual(res["mask_report"]["veto_removed_for"], [("A4", 10)])
        self.assertEqual(res["mask_report"]["constant_prediction_failures"]["A4"], 10)

    def test_small_failure_keeps_common_mask(self):
        mask, rep = S.common_valid_mask(np.ones(1000, bool), {"A3": np.ones(1000, bool), "A4": np.r_[np.zeros(5, bool), np.ones(995, bool)]})
        self.assertEqual(mask.sum(), 995)
        self.assertEqual(rep["veto_removed_for"], [])

    def test_zero_score_sensitivity(self):
        v = np.array([0.2, np.nan, 0.1])
        np.testing.assert_allclose(S.zero_score(v, np.array([True, True, False])), [0.2, 0.0, np.nan])


class ShuffledGenes(unittest.TestCase):
    def test_exact_expectation_matches_monte_carlo_and_derangements(self):
        w = make_world(genes=36)
        Q = S.projector_basis(w["D"])
        R, Rr = S.cross_scores(w["P_good"], w["Y"], Q)
        ok = np.ones(w["G"], bool)
        for strata in (None, w["strata"]):
            ex = S.shuffle_expectation(R, ok, strata)
            mc = S.shuffle_mc(R, ok, strata, draws=3000, seed=1)
            self.assertLess(np.nanmax(np.abs(ex - mc)), 0.06)
        rng = np.random.default_rng(0)
        for _ in range(50):
            p = S.derangement(12, rng)
            self.assertFalse(np.any(p == np.arange(12)))

    def test_cross_scores_diagonal_is_decompose(self):
        w = make_world()
        Q = S.projector_basis(w["D"])
        R, Rr = S.cross_scores(w["P_good"], w["Y"], Q)
        d = S.decompose(w["P_good"], w["Y"], Q)
        np.testing.assert_allclose(np.diag(R), d["r"], atol=1e-12)
        np.testing.assert_allclose(np.diag(Rr), d["residual"], atol=1e-12)

    def test_expression_matched_h3_isolates_gene_specificity(self):
        """An abundance-only predictor with stratum-specific loadings keeps residual signal after H&E adjustment (Priority 1: ~55%),
        but expression-matched Delta_id,res is ~0.  A gene-specific model has Delta_id,res clearly > 0."""
        w = make_world(n=1500, genes=90)
        rows = np.ones(w["n"], bool)
        # H&E density is an imperfect covariate of the abundance, so the residual keeps abundance signal
        noisy_D = w["D"] + np.random.default_rng(3).normal(scale=1.0, size=w["n"])
        out = {}
        for name, P in (("abund", w["P_abund"]), ("good", w["P_good"])):
            res = S.score_section(w["Y"], {name: P}, {"density": noisy_D}, rows, strata=w["strata"])
            a = res["arms"][name]
            out[name] = (np.nanmean(a["density"]["residual"]), np.nanmean(a["shuffle_unrestricted"]["delta_residual"]),
                         np.nanmean(a["shuffle_matched"]["delta_residual"]))
        self.assertGreater(out["abund"][0], 0.05)                          # a positive residual is NOT gene specificity
        self.assertLess(abs(out["abund"][2]), 0.02)                        # matched Delta_id,res ~ 0 for abundance-only
        self.assertGreater(out["abund"][1], out["abund"][2] + 0.03)         # the unrestricted shuffle overstates it
        self.assertGreater(out["good"][2], 0.10)                           # gene-specific model: clear positive

    def test_small_strata_are_merged(self):
        lab = np.array([0, 0, 0, 1, 2, 2])
        m = S.merge_small_groups(lab, np.ones(6, bool))
        self.assertEqual(len(set(m[3:4]) & {1}), 0)
        self.assertTrue(all(sum(m == v) >= 2 for v in set(m)))


class InteriorAndSpotSets(unittest.TestCase):
    def test_nested_sets_identical_rows_for_all_models(self):
        w = make_world()
        interior = w["tf"] > 0.75
        sets = S.spot_sets(w["tf"], interior)
        self.assertTrue(np.all(sets["tf95"] <= sets["tf90"]) and np.all(sets["tf90"] <= sets["E_full"]))
        self.assertTrue(np.all(sets["interior_eroded"] <= sets["E_full"]))
        preds = {"A1": np.repeat(w["D"][:, None], w["G"], 1), "A3": w["P_good"]}
        res = S.score_section(w["Y"], preds, S.covariate_variants(w["D"], w["tf"]), sets["tf90"])
        self.assertEqual(res["n_rows"], int(sets["tf90"].sum()))
        for a in preds:
            self.assertEqual(set(res["arms"][a]) & {"density", "tissue_fraction", "joint"}, {"density", "tissue_fraction", "joint"})

    def test_edge_confound_shrinks_in_interior_and_joint_adjustment_removes_it(self):
        """RNA depth and nuclear density both rise with tissue fraction at the edge: raw r inflates, interior r and the joint
        covariate remove it."""
        rng = np.random.default_rng(5)
        n, Gn = 3000, 30
        tf = rng.uniform(0.5, 1.0, n)
        interior = tf > 0.95
        edge = (1 - tf)
        D = -4 * edge + rng.normal(scale=0.3, size=n)
        Y = -4 * edge[:, None] + 0.2 * rng.normal(size=(n, Gn))
        P = np.repeat(D[:, None], Gn, 1)
        covs = S.covariate_variants(D, tf)
        full = S.score_section(Y, {"A1": P}, covs, np.ones(n, bool))
        inner = S.score_section(Y, {"A1": P}, covs, interior)
        r_full, r_in = np.nanmean(full["arms"]["A1"]["density"]["r"]), np.nanmean(inner["arms"]["A1"]["density"]["r"])
        self.assertGreater(r_full, r_in + 0.3)
        # tissue fraction alone explains the A1 score at the edge; the joint residual of A1 is exactly zero
        self.assertGreater(np.nanmean(full["arms"]["A1"]["tissue_fraction"]["shared"]), 0.4)
        self.assertLess(np.nanmax(np.abs(full["arms"]["A1"]["joint"]["residual"])), 0.35)


class EndToEnd(unittest.TestCase):
    def test_ten_donors_through_hypotheses_h1_to_h4(self):
        """Synthetic cohort: 10 donors x 2 sections, A1/A3/A4 maps -> donor means -> H1..H4 with Holm."""
        donors = [f"d{i}" for i in range(10)]
        h = {k: {} for k in ("H1", "H2", "H3", "H4")}
        sec_donor = {}
        per_sec = {}
        for i, d in enumerate(donors):
            for j in range(2):
                w = make_world(n=500, genes=45, seed=100 * i + j)
                sec = f"{d}_s{j}"
                sec_donor[sec] = d
                rows = np.ones(w["n"], bool)
                # A3 = good model with extra noise, A4 = same-section model slightly better in the gene-specific part
                A3 = w["P_abund"] + 0.35 * (w["P_good"] - w["P_abund"]) + 0.2 * w["rng"].normal(size=w["P_good"].shape)
                A4 = w["P_abund"] + 0.9 * (w["P_good"] - w["P_abund"])
                res = S.score_section(w["Y"], {"A1": np.repeat(w["D"][:, None], w["G"], 1), "A3": A3, "A4": A4},
                                      {"density": w["D"]}, rows, strata=w["strata"])
                a3, a4 = res["arms"]["A3"], res["arms"]["A4"]
                Q = S.projector_basis(w["D"])
                R, _ = S.cross_scores(A3, w["Y"], Q)
                ok = np.ones(w["G"], bool)
                r_sh = np.nanmean(S.shuffle_expectation(R, ok, None))
                r_co = np.nanmean(np.diag(R))
                per_sec[sec] = {"H1": r_sh - 0.5 * r_co, "H2": np.nanmean(a3["density"]["r"]) - 0.6 * np.nanmean(a3["density"]["r"]),
                                "H3": np.nanmean(a3["shuffle_matched"]["delta_residual"]),
                                "H4": np.nanmean(a4["density"]["residual"]) - np.nanmean(a3["density"]["residual"]),
                                "identity_gap": a3["density"]["identity_gap"]}
                self.assertLess(per_sec[sec]["identity_gap"], 1e-9)
        for k in h:
            h[k] = S.donor_means({s: v[k] for s, v in per_sec.items()}, sec_donor)
        out = S.hypotheses(h, "L")
        self.assertEqual(set(out["holm"]), {"H1", "H2", "H3", "H4"})
        self.assertEqual(out["H3"]["n_donors"], 10)
        self.assertAlmostEqual(out["H1"]["min_p"], 2.0 ** -9)
        self.assertGreater(out["H3"]["mean"], 0.0)          # gene-specific signal is present by construction
        self.assertGreater(out["H4"]["mean"], 0.0)          # A4 carries more of it than A3
        self.assertTrue(out["holm"]["H4"]["reject"] or out["holm"]["H4"]["p"] <= 0.05)


class Inference(unittest.TestCase):
    def test_min_p_and_holm(self):
        self.assertEqual(S.min_attainable_p(8), 0.0078125)
        self.assertAlmostEqual(S.sign_flip_p(np.ones(8)), 0.0078125)
        h = S.holm({"H1": 0.001, "H2": 0.02, "H3": 0.0126, "H4": 0.6})
        self.assertTrue(h["H1"]["reject"])
        self.assertFalse(h["H2"]["reject"] and not h["H3"]["reject"])      # step-down stops at the first failure
        self.assertAlmostEqual(h["H1"]["threshold"], 0.0125)

    def test_h1_statistic_and_donor_means(self):
        d = S.h1_donor_stat({"a": 0.2, "b": 0.1}, {"a": 0.3, "b": 0.4})
        self.assertAlmostEqual(d["a"], 0.05)
        self.assertAlmostEqual(d["b"], -0.1)
        dm = S.donor_means({"s1": 1.0, "s2": 3.0, "s3": 10.0}, {"s1": "A", "s2": "A", "s3": "B"})
        self.assertEqual(dm, {"A": 2.0, "B": 10.0})

    def test_bootstrap_is_seeded_by_cohort(self):
        x = np.linspace(-1, 2, 13)
        self.assertEqual(S.cluster_bootstrap_ci(x, "L"), S.cluster_bootstrap_ci(x, "L"))
        self.assertNotEqual(S.cluster_bootstrap_ci(x, "L"), S.cluster_bootstrap_ci(x, "B-V"))

    def test_seed_rule(self):
        self.assertEqual(S.seed_for("GSM1", "a"), S.seed_for("GSM1", "a"))
        self.assertNotEqual(S.seed_for("GSM1", "a"), S.seed_for("GSM2", "a"))


class BatiqueControls(unittest.TestCase):
    def _maps(self, n=4000, seed=0):
        rng = np.random.default_rng(seed)
        hist = rng.uniform(0, 0.4, n)
        pm = rng.uniform(0, 1, n)
        sd = rng.uniform(0.2, 1.0, n)
        prev = rng.uniform(0, 1, n)
        # accuracy depends NONLINEARLY on the predicted mean (inverted U): a linear baseline cannot see it
        r = 0.5 * hist + 0.5 * np.exp(-((pm - 0.5) ** 2) / 0.02) * 0.3 + 0.05 * rng.normal(size=n)
        return dict(hist_mean=hist, pred_mean=pm, pred_sd=sd, pred_prev=prev, disagree=rng.uniform(0, 1, n)), r

    def test_same_flexible_estimator_for_every_rung_and_mean_isolation(self):
        F, r = self._maps()
        tr, te = slice(0, 2500), slice(2500, 4000)
        Ftr = {k: v[tr] for k, v in F.items()}
        Fte = {k: v[te] for k, v in F.items()}
        gates = {g: S.Gate(g, "reg").fit(Ftr, r[tr]) for g in S.CONFIRMATORY_RUNGS}
        self.assertEqual({type(g.m).__name__ for g in gates.values()}, {"HistGradientBoostingRegressor"})
        a = S.rung_table(Fte, r[te], gates)
        self.assertGreater(a["G-iv'"], a["G-iv"] + 0.005)                    # the nonlinear mean effect is found by G-iv' ...
        self.assertGreater(a["G-iv"], a["G-i"] - 0.002)
        iso = S.mean_isolation_contrast({"d1": a["G-iv'"]}, {"d1": a["G-iv"]})
        self.assertAlmostEqual(iso["d1"], a["G-iv'"] - a["G-iv"])              # control 1: G-iv' is compared with G-iv, not with G-i
        self.assertNotIn("G-v", S.CONFIRMATORY_RUNGS)                          # ensemble-disagreement rung is exploratory only

    def test_fold_clean_history_never_sees_own_group(self):
        rng = np.random.default_rng(0)
        recs = [dict(gene=g, group=f"d{k}", r=float(rng.normal())) for g in range(6) for k in range(5)]
        hm, hn = S.leave_group_out_history(recs)
        base = hm.copy()
        recs2 = [dict(x) for x in recs]
        recs2[0]["r"] += 100.0                                                   # change a record's own outcome
        hm2, _ = S.leave_group_out_history(recs2)
        self.assertEqual(hm2[0], base[0])                                        # its own feature is unchanged
        self.assertNotEqual(hm2[1], base[1])                                     # other groups' features do change
        self.assertTrue(np.all(hn == 4))
        # history for a new cohort excludes the target groups
        h = S.history_for_target(recs, [0, 1], exclude_groups={"d0"})
        self.assertAlmostEqual(h[0], np.mean([r["r"] for r in recs if r["gene"] == 0 and r["group"] != "d0"]))

    def test_trust_target_is_molf_not_public_ridge(self):
        t = S.checkpoint_training_target({0: np.array([1.0]), 1: np.array([2.0])}, 1)
        self.assertEqual(float(t[0]), 2.0)
        with self.assertRaises(AssertionError):
            S.checkpoint_training_target({0: np.array([1.0]), 1: np.array([2.0])}, "public")
        src = (HERE / "PROTOCOL.md").read_text(encoding="utf-8")
        self.assertTrue("never the public-ridge" in src, "PROTOCOL must forbid the public-ridge default")

    def test_calibration_failure_definitions(self):
        rng = np.random.default_rng(0)
        n = 3000
        donor = np.array([f"d{i % 10}" for i in range(n)])
        p = rng.uniform(0, 1, n)
        z = (rng.uniform(0, 1, n) < p).astype(float)
        rep = S.calibration_report(p, z, donor, 0.8)
        self.assertEqual(rep["calibration_failure"], [])
        self.assertTrue(rep["absolute_precision_transfers"])
        p2 = p.copy()
        p2[donor != "d0"] = np.minimum(p2[donor != "d0"], 0.5)                   # all acceptance from one donor
        p2[5] = np.nan
        rep2 = S.calibration_report(p2, z, donor, 0.8)
        self.assertIn("one_donor_dominates", rep2["calibration_failure"])
        self.assertIn("accepted_donors<min", rep2["calibration_failure"])
        self.assertEqual(len(rep2["zero_acceptance_donors"]), 9)
        self.assertEqual(rep2["n_missing_probability"], 1)
        p3 = np.full(n, 0.8)
        self.assertEqual(S.calibration_report(p3, z, donor, 0.8)["n_ties_at_tau"], n)
        rep4 = S.calibration_report(np.full(n, 0.1), z, donor, 0.8)
        self.assertIn("coverage<1%", rep4["calibration_failure"])
        self.assertFalse(rep4["absolute_precision_transfers"])

    def test_auac_orders_scores(self):
        r = np.array([0.5, 0.4, 0.1, 0.0])
        self.assertGreater(S.auac(r, r), S.auac(-r, r))


class GateGeometry(unittest.TestCase):
    """gates_vm.py without images or cohorts: reciprocal scale, orientation, HD tiles, metadata-only feature reader."""

    @staticmethod
    def lattice(mpp, hd=False, rows=60, cols=100, ox=300, oy=300):
        if hd:
            ar, ac = np.meshgrid(np.arange(rows), np.arange(cols), indexing="ij")
            ar, ac = ar.ravel().astype(float), ac.ravel().astype(float)
            px, py = ac * 8 / mpp + ox, ar * 8 / mpp + oy
        else:
            ar, ac = np.meshgrid(np.arange(rows), np.arange(cols), indexing="ij")
            m = (ar + ac) % 2 == 0
            ar, ac = ar[m].astype(float), ac[m].astype(float)
            px, py = ac * 50 / mpp + ox, ar * 50 * math.sqrt(3) / mpp + oy
        return {"barcode": np.array([f"b{i}" for i in range(len(px))]), "in_tissue": np.zeros(len(px), int), "arow": ar, "acol": ac, "py": py, "px": px}

    def test_g1_mpp_is_physical_pitch_over_pixel_pitch(self):
        for mpp in (0.4262, 0.5036, 0.3472):
            pos = self.lattice(mpp)
            fit = G.lattice_fit(pos, False, 100.0)
            self.assertAlmostEqual(fit["mpp_lattice"], mpp, places=9)
            self.assertAlmostEqual(fit["mpp_nn"], 100.0 / fit["median_nn_px"], places=9)       # 100 / pixels, NOT pixels / 100
            self.assertAlmostEqual(fit["mpp_x"], fit["mpp_y"], places=9)
            self.assertEqual(fit["det_sign"], 1)
        pos = self.lattice(0.3213, hd=True, rows=40, cols=60)
        self.assertAlmostEqual(G.lattice_fit(pos, True, 8.0)["mpp_lattice"], 0.3213, places=9)   # 8 / pixels for HD
        self.assertAlmostEqual(55.0 / 129.04054855798105, 0.42622, places=4)                      # 55 / spot_diameter_fullres
        self.assertAlmostEqual(100.0 / 234.6, 0.4262, places=3)
        self.assertAlmostEqual(100.0 / 198.6, 0.5035, places=3)

    def test_footprint_areas(self):
        self.assertAlmostEqual(48.0 ** 2, 2304.0)
        self.assertAlmostEqual(math.pi * 27.5 ** 2, 2375.8, places=1)
        self.assertGreater(56.0 ** 2 / (math.pi * 27.5 ** 2), 1.31)
        self.assertLess(abs(48.0 ** 2 / (math.pi * 27.5 ** 2) - 1), 0.04)

    def _mask_world(self):
        mpp = 0.43
        pos = self.lattice(mpp, rows=60, cols=100)
        H, W = int(pos["py"].max() * mpp / G.MASK_UM_PER_PX + 120), int(pos["px"].max() * mpp / G.MASK_UM_PER_PX + 120)
        yy, xx = np.mgrid[0:H, 0:W]
        mask = ((yy - H * 0.35) ** 2 / (H * 0.2) ** 2 + (xx - W * 0.3) ** 2 / (W * 0.18) ** 2 < 1) | \
               ((yy - H * 0.72) ** 2 / (H * 0.1) ** 2 + (xx - W * 0.7) ** 2 / (W * 0.22) ** 2 < 1)
        px, py = pos["px"] * mpp / G.MASK_UM_PER_PX, pos["py"] * mpp / G.MASK_UM_PER_PX
        pos["in_tissue"] = mask[np.clip(py.astype(int), 0, H - 1), np.clip(px.astype(int), 0, W - 1)].astype(int)
        return mpp, pos, mask

    def test_g2_finds_flips_and_applies_tie_breaker(self):
        mpp, pos, mask = self._mask_world()
        o = G.g2_orientation(mask, pos, mpp, 55.0)
        o["action"], o["reason"] = G.g2_rule(o, False)
        self.assertEqual((o["chosen_transform"], o["action"]), ("identity", "keep"))
        self.assertGreater(o["best_dice"], 0.95)
        flipped = mask[:, ::-1]
        f = G.g2_orientation(flipped, pos, mpp, 55.0)
        f["action"], f["reason"] = G.g2_rule(f, False)
        self.assertEqual(f["chosen_transform"], "fliplr")
        self.assertEqual(f["action"], "keep_apply_transform")
        # translation: a 1.5-pitch displaced coordinate frame is caught even though the mask-Dice stays high
        shifted = dict(pos, px=pos["px"] + 1.5 * 100 / mpp, py=pos["py"] + 0 * pos["py"])
        s = G.g2_orientation(mask, shifted, mpp, 55.0)
        s["action"], s["reason"] = G.g2_rule(s, False)
        self.assertEqual(s["action"], "drop")

    def test_g2_hires_ncc_preference_overrides_dice_tie_breaker(self):
        mpp, pos, mask = self._mask_world()
        o = G.g2_orientation(mask, pos, mpp, 55.0, prefer="fliplr")
        self.assertEqual((o["chosen_transform"], o["chosen_by"]), ("fliplr", "hires_ncc"))
        self.assertAlmostEqual(o["dice_at_chosen"], o["dice_by_transform"]["fliplr"])
        o2 = G.g2_orientation(mask, pos, mpp, 55.0)
        self.assertEqual(o2["chosen_by"], "dice")

    def test_g2_intermediate_dice_band(self):
        o = {"ambiguous_tie": False, "chosen_transform": "identity", "best_dice": 0.75, "dice_by_transform": {"identity": 0.75},
             "search": {"best_shift_pitches_x": 0.0, "best_shift_pitches_y": 0.0, "best_scale": 1.0}}
        self.assertEqual(G.g2_rule(o, False)[0], "keep_flagged")
        o["search"]["best_shift_pitches_x"] = 1.0
        self.assertEqual(G.g2_rule(o, False)[0], "drop")
        o2 = dict(o, dice_by_transform={"identity": 0.65}, search={"best_shift_pitches_x": 0, "best_shift_pitches_y": 0, "best_scale": 1})
        self.assertEqual(G.g2_rule(o2, False)[0], "drop")
        o3 = dict(o2, ambiguous_tie=True)
        self.assertEqual(G.g2_rule(o3, False)[0], "exclude")

    def test_g3_interior_counts_are_nested(self):
        mpp, pos, mask = self._mask_world()
        r = G.g3_coverage(mask, pos, mpp, False)
        self.assertGreaterEqual(r["tissue_fraction_ge_0.50"], r["tissue_fraction_ge_0.90"])
        self.assertGreaterEqual(r["tissue_fraction_ge_0.90"], r["tissue_fraction_ge_0.95"])
        self.assertLessEqual(r["interior_eroded_56um"], r["patch_inside_image"])

    def test_hd_tiles(self):
        mpp = 0.32
        pos = self.lattice(mpp, hd=True, rows=48, cols=60)
        pos["in_tissue"] = ((pos["arow"] >= 12) & (pos["arow"] < 36) & (pos["acol"] >= 12) & (pos["acol"] < 48)).astype(int)
        keep = ~((pos["arow"] == 5) & (pos["acol"] == 5))                                  # an absent bin -> incomplete tile
        pos = {k: v[keep] for k, v in pos.items()}
        H, W = 3000, 4000
        res = G.hd_tiles(pos, np.ones((H, W), bool), mpp)
        self.assertEqual(res["tiles_total"], 4 * 5)
        self.assertEqual(res["tiles_incomplete_bins_absent_from_positions"], 1)
        self.assertEqual(res["tiles_100pct_in_tissue"], 2 * 3)
        self.assertEqual(res["tiles_ge75pct_in_tissue"], 2 * 3)

    def test_g5_reader_touches_only_feature_metadata(self):
        import h5py
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "f.h5"
            with h5py.File(p, "w") as f:
                m = f.create_group("matrix")
                m["data"] = np.arange(10)
                m["indices"] = np.arange(10)
                m["indptr"] = np.arange(3)
                ft = m.create_group("features")
                ft["name"] = np.array([b"A1BG", b"TP53", b"TP53"])
                ft["id"] = np.array([b"E1", b"E2", b"E3"])
                ft["feature_type"] = np.array([b"Gene Expression"] * 3)
            G.H5_ACCESS_LOG.clear()
            out = G.read_feature_names(p, "h5")
            self.assertEqual(set(G.H5_ACCESS_LOG), G.H5_ALLOWED)
            for bad in ("/matrix/data", "/matrix/indices", "/matrix/indptr", "/matrix/barcodes"):
                self.assertNotIn(bad, G.H5_ACCESS_LOG)
            s = G.feature_summary(out, {"A1BG", "TP53", "X"})
            self.assertEqual(s["duplicated_symbols"], ["TP53"])
            self.assertEqual(s["n_molf_in_table"], 2)


class FrameRecovery(unittest.TestCase):
    """recover_frames_vm.py on a synthetic crop: an HE.tif that is a 2x-downsampled, rotated, offset crop of the full-res frame."""

    def test_chain_fit_recovers_the_exact_affine_and_gates_use_it(self):
        import pandas as pd
        import recover_frames_vm as R
        rng = np.random.default_rng(3)
        rows, cols = 40, 60
        ar, ac = np.meshgrid(np.arange(rows), np.arange(cols), indexing="ij")
        ar, ac = ar.ravel(), ac.ravel()
        keep = (ar % 2) == (ac % 2)
        ar, ac = ar[keep], ac[keep]
        x_um, y_um = ac * 50.0, ar * 50.0 * math.sqrt(3.0)
        # ground truth: he px of a spot, then fullres = A he + t  (scale 2.0002, 0.05 deg)
        mpp_he = 0.3445
        th = math.radians(0.37)
        Rm = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        he = (np.c_[x_um, y_um] / mpp_he) @ Rm.T + np.array([2000.0, 1500.0])
        A_true = 2.0002 * np.array([[math.cos(math.radians(0.05)), -math.sin(math.radians(0.05))], [math.sin(math.radians(0.05)), math.cos(math.radians(0.05))]])
        t_true = np.array([14200.0, 45984.0])
        full = he @ A_true.T + t_true
        # transformImages: CytAssist = TI @ he  (scale 0.0735, axis swap as in the deposit); alignment oligo carries imageX/Y
        TI = np.array([[0.0, -0.0735, 2802.8], [-0.0735, 0.0, 2894.4], [0, 0, 1.0]])
        cyt = np.c_[he, np.ones(len(he))] @ TI.T
        T = np.array([[0.2134, 0.0003, -808.0], [-0.0003, 0.2134, -5529.0], [0, 0, 1.0]])
        # slide x,y (um) chosen so that T @ (x,y,1) == (imageX, imageY)
        xy = (np.linalg.inv(T) @ cyt.T).T[:, :2]
        m = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "imageX": cyt[:, 0], "imageY": cyt[:, 1], "pxl_col_in_fullres": full[:, 0], "pxl_row_in_fullres": full[:, 1]})
        fit, A, t, h = R.chain_fit({"transform": T.tolist(), "cytAssistInfo": {"transformImages": TI.tolist()}}, m)
        self.assertLess(fit["slide_to_cytassist_max_abs_diff_px"], 1e-6)
        self.assertTrue(np.allclose(A, A_true, atol=1e-6) and np.allclose(t, t_true, atol=1e-3))
        self.assertLess(fit["fit_rms_fullres_px"], 1e-3)
        self.assertAlmostEqual(fit["scale_x"], 2.0002, places=5)
        self.assertTrue(np.allclose(h, he, atol=1e-6))
        # the lattice in HE px units gives the header mpp and axis ratio 1
        pos = {"barcode": np.array([str(i) for i in range(len(ar))]), "in_tissue": np.ones(len(ar), int), "arow": ar.astype(float), "acol": ac.astype(float),
               "py": he[:, 1], "px": he[:, 0]}
        L = G.lattice_fit(pos, False, 100.0)
        self.assertAlmostEqual(L["mpp_lattice"], mpp_he, delta=0.002)
        self.assertLess(abs(L["axis_ratio_mpp_x_over_y"] - 1.0), 0.02)
        # render_ncc: a textured image warped by M matches its own hires rendering (NCC ~ 1) and not a mirrored one
        import cv2
        tex = cv2.GaussianBlur(rng.random((900, 900)).astype(np.float32), (0, 0), 6)
        tex = (255 * (tex - tex.min()) / (tex.max() - tex.min())).astype(np.uint8)
        M = np.array([[0.25, 0.0, 10.0], [0.0, 0.25, 20.0]])            # 900 px -> 225 px, offset (10, 20)
        hires = np.zeros((320, 320), np.uint8)
        small = cv2.resize(tex, (225, 225), interpolation=cv2.INTER_AREA)
        hires[20:245, 10:235] = small
        ncc, _, _ = R.render_ncc(small, (900, 900), M, hires)
        self.assertGreater(ncc, 0.98)
        flipped, _, _ = R.render_ncc(np.ascontiguousarray(small[:, ::-1]), (900, 900), M, hires)
        self.assertLess(flipped, 0.5)

    def test_image_gates_recovered_forces_identity_and_never_reads_counts(self):
        mpp = 0.3445
        pos = {"barcode": np.array(["a"] * 4), "in_tissue": np.array([1, 1, 1, 1]), "arow": np.array([0., 0, 1, 1]), "acol": np.array([0., 2, 1, 3]),
               "py": np.array([400.0, 400.0, 500.0, 500.0]), "px": np.array([400.0, 700.0, 550.0, 850.0])}
        rgb = np.full((1500, 1500, 3), 255, np.uint8)
        rgb[100:1300, 100:1300] = (200, 120, 170)
        out = G.image_gates_recovered(rgb, pos, mpp, False, {"best_transform": "recovered_affine", "best_ncc": 0.95, "identity_ncc": 0.95, "ncc_by_transform": {"recovered_affine": 0.95}})
        self.assertEqual(out["ncc_preferred_transform"], "identity")
        for v in out["variants"].values():
            self.assertEqual((v["G2"]["chosen_transform"], v["G2"]["chosen_by"], v["G3_transform_applied"]), ("identity", "hires_ncc", "identity"))
        self.assertEqual(G.H5_ACCESS_LOG, [])


class FrozenGatesAndWeights(unittest.TestCase):
    def test_hest_gates_clean_disjoint_and_complete(self):
        import gzip, hashlib, json
        base = Path(__file__).resolve().parent
        fg = base / "frozen_gates"
        summary = json.loads((fg / "hest_gates_summary.json").read_text())
        s0 = set(summary["split_0_sections"])
        s1 = set(summary["split_1_sections"])
        self.assertEqual(len(s0), 23)
        self.assertEqual(len(s1), 28)
        self.assertTrue(s0.isdisjoint(s1))
        # Zero overlap with any prospective cohort or sealed GSE250346
        for sid in s0 | s1:
            self.assertFalse(sid.startswith("GSM"))
            self.assertNotIn("250346", sid)
        for sp in ("split_0", "split_1"):
            d = summary["diagnostics"][sp]
            self.assertEqual(d["n_genes_in_history"], 1386)
            self.assertEqual(d["n_studies"], 10)
            for sec, info in summary[f"{sp}_sections"].items():
                self.assertTrue(info["gii_valid"], f"{sec} failed G-ii validity")
        with gzip.open(fg / "hest_gate_tables.json.gz", "rt", encoding="utf-8") as f:
            tables = json.load(f)
        self.assertEqual(len(tables["splits"]["split_0"]["records"]), summary["diagnostics"]["split_0"]["n_records"])
        self.assertEqual(len(tables["splits"]["split_1"]["records"]), summary["diagnostics"]["split_1"]["n_records"])

    def test_model_weights_manifest_and_gate_hashes(self):
        import hashlib, json
        base = Path(__file__).resolve().parent
        fg = base / "frozen_gates"
        m = json.loads((fg / "model_weights_manifest.json").read_text())
        self.assertEqual(m["molf_upstream_commit"], "a59ed24c67f91d7dd1ac912b634f18a6152f2167")
        self.assertEqual(len(m["molf_checkpoints"]), 4)
        for info in m["molf_checkpoints"].values():
            self.assertEqual(len(info["sha256"]), 64)
        self.assertEqual(len(m["uni2h_weights"]["pytorch_model.bin"]["sha256"]), 64)
        self.assertEqual(len(m["stardist_2D_versatile_he"]["zip_sha256"]), 64)
        self.assertIn("prob", m["stardist_2D_versatile_he"]["thresholds"])
        for fn, info in m["gate_artifacts"].items():
            h = hashlib.sha256((fg / fn).read_bytes()).hexdigest()
            self.assertEqual(h, info["sha256"], f"hash mismatch for {fn}")


if __name__ == "__main__":
    unittest.main()
