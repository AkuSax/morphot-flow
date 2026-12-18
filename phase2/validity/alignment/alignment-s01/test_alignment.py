"""Unit tests for alignment-s01 audit utilities (stdlib unittest, synthetic fixtures)."""
import sys
import unittest
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import review_workflow as rw
import shift_analysis as sa
import slide_audit as sl


class TestReviewWorkflow(unittest.TestCase):
    def test_verify_overlay_framing_bounds(self):
        centres = np.array([[100.0, 200.0], [100.1, 200.15], [100.2124, 200.2124]])
        out = rw.verify_overlay_framing(centres, pixel_um=0.2125, window_um=30.0)
        self.assertEqual(out["n"], 3)
        self.assertEqual(out["crop_px"], 143)
        self.assertAlmostEqual(out["crop_um"], 30.3875, places=4)
        self.assertGreaterEqual(out["dx_min_um"], 0.0875 - 1e-3)
        self.assertLessEqual(out["dx_max_um"], 0.3001)
        self.assertLessEqual(out["radial_max_um"], 0.425)

    def test_verify_overlay_framing_validation(self):
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([], pixel_um=0.2125)
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([[1.0, 2.0]], pixel_um=0.0)
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([[np.nan, 2.0]], pixel_um=0.2125)

    def test_priority_queue_blinded_and_deterministic(self):
        all_codes = [f"c{i:02d}" for i in range(12)]
        prio = ["c01", "c05", "c09"]
        q1 = rw.build_priority_queue(all_codes, prio, seed=0)
        q2 = rw.build_priority_queue(all_codes, prio, seed=0)
        self.assertEqual(q1, q2)
        self.assertEqual({r["code"] for r in q1[:3]}, set(prio))
        self.assertTrue(all(set(r.keys()) == {"code", "batch"} for r in q1))
        self.assertTrue(all(r["batch"] == "priority" for r in q1[:3]))
        self.assertTrue(all(r["batch"] == "standard" for r in q1[3:]))

    def test_priority_queue_rejects_bad_codes(self):
        with self.assertRaises(ValueError):
            rw.build_priority_queue(["a", "a"], ["a"])
        with self.assertRaises(ValueError):
            rw.build_priority_queue(["a", "b"], ["z"])

    def test_synthetic_calibration_scoring(self):
        rows, key, samples = rw.synthetic_calibration_example()
        scores = rw.score_review_marks(rows, key, samples, tol_um=5.0, min_landmarks=10)
        self.assertEqual(scores["S_PASS"]["status"], "pass")
        self.assertEqual(scores["S_PASS"]["n_within_tol"], 12)
        self.assertAlmostEqual(scores["S_PASS"]["median_error_um"], 1.5, places=3)
        self.assertEqual(scores["S_FAIL"]["status"], "fail")
        self.assertEqual(scores["S_FAIL"]["n_within_tol"], 0)
        self.assertAlmostEqual(scores["S_FAIL"]["median_error_um"], 6.5, places=3)
        self.assertEqual(scores["S_PARTIAL"]["status"], "incomplete")
        self.assertEqual(scores["S_PARTIAL"]["n_usable"], 8)
        self.assertEqual(scores["S_PARTIAL"]["n_unusable"], 2)
        self.assertEqual(scores["S_PARTIAL"]["n_missing"], 2)

    def test_score_review_pending_when_all_blank(self):
        rows = [dict(code="a1", he_x_um="", he_y_um="", tx_x_um="", tx_y_um="", **{"usable(y/n)": ""})]
        key = {"a1": dict(sample="S1", landmark_row=0)}
        scores = rw.score_review_marks(rows, key, ["S1"], tol_um=5.0, min_landmarks=10)
        self.assertEqual(scores["S1"]["status"], "pending")
        self.assertEqual(scores["S1"]["n_missing"], 1)

    def test_score_review_rejects_duplicate_and_unknown(self):
        key = {"a1": dict(sample="S1", landmark_row=0)}
        row = dict(code="a1", he_x_um="10", he_y_um="10", tx_x_um="11", tx_y_um="10", **{"usable(y/n)": "y"})
        with self.assertRaises(ValueError):
            rw.score_review_marks([row, row], key, ["S1"])
        with self.assertRaises(ValueError):
            rw.score_review_marks([dict(row, code="zz")], key, ["S1"])

    def test_score_review_marks_out_of_window_invalid(self):
        key = {"a1": dict(sample="S1", landmark_row=0)}
        row = dict(code="a1", he_x_um="35", he_y_um="10", tx_x_um="10", tx_y_um="10", **{"usable(y/n)": "y"})
        scores = rw.score_review_marks([row], key, ["S1"], tol_um=5.0, min_landmarks=1)
        self.assertEqual(scores["S1"]["n_invalid"], 1)
        self.assertEqual(scores["S1"]["status"], "fail")


class TestShiftAnalysis(unittest.TestCase):
    def test_summarize_corr_grid_peak_and_sharpness(self):
        shifts = np.arange(-4, 5) * 2.0  # -8..+8 step 2
        yy, xx = np.meshgrid(shifts, shifts, indexing="ij")
        corr = np.exp(-((xx - 2.0) ** 2 + (yy - 4.0) ** 2) / 8.0)
        out = sa.summarize_corr_grid(corr, shifts, tol_um=4.0)
        self.assertEqual(out["dx_um"], 2.0)
        self.assertEqual(out["dy_um"], 4.0)
        self.assertAlmostEqual(out["radial_um"], np.hypot(2.0, 4.0), places=6)
        self.assertTrue(out["passed_per_axis"])
        self.assertFalse(out["peak_on_edge"])
        self.assertGreater(out["drop_1step_mean"], 0.0)
        self.assertGreater(out["drop_2step_mean"], out["drop_1step_mean"])
        self.assertGreater(out["margin_outside_3x3"], 0.0)

    def test_summarize_corr_grid_edge_fails(self):
        shifts = np.array([-4.0, -2.0, 0.0, 2.0, 4.0])
        corr = np.zeros((5, 5))
        corr[0, 2] = 0.8
        out = sa.summarize_corr_grid(corr, shifts, tol_um=4.0)
        self.assertTrue(out["peak_on_edge"])
        self.assertFalse(out["passed_per_axis"])

    def test_summarize_corr_grid_validation(self):
        with self.assertRaises(ValueError):
            sa.summarize_corr_grid(np.zeros((4, 4)), np.arange(4))
        with self.assertRaises(ValueError):
            sa.summarize_corr_grid(np.full((3, 3), np.nan), np.array([-2, 0, 2]))

    def test_shift_sensitivity_separates_edge_loss_and_reassignment(self):
        # 2x2 grid of 10 um tiles; keep top row (row 0, tiles (0,0) and (1,0))
        keep = np.array([[True, True], [False, False]])
        # Point 0: x=1, y=5 -> at dx=-2 leaves grid (edge loss)
        # Point 1: x=9, y=5 -> at dx=+2 moves from tile (0,0) to tile (1,0) (reassigned)
        # Point 2: x=15, y=5 -> stays in tile (1,0) for +-2
        x = np.array([1.0, 9.0, 15.0])
        y = np.array([5.0, 5.0, 5.0])
        g = np.array([0, 1, 0])
        res = sa.shift_sensitivity_counts(x, y, g, n_genes=2, keep_mask=keep, ncols=2, nrows=2,
                                          tile_um=10.0, shifts=[(-2, 0), (2, 0)])
        m2 = res["(-2,+0)"]
        self.assertEqual(m2["edge_loss_n"], 1)
        self.assertEqual(m2["reassigned_n"], 0)
        self.assertEqual(m2["n_common"], 2)
        p2 = res["(+2,+0)"]
        self.assertEqual(p2["edge_loss_n"], 0)
        self.assertEqual(p2["reassigned_n"], 1)
        self.assertAlmostEqual(p2["reassigned_pct_of_common"], 100.0 / 3.0, places=4)
        self.assertAlmostEqual(p2["l1_common_frac"], 2.0 / 3.0, places=4)

    def test_shift_sensitivity_validation(self):
        with self.assertRaises(ValueError):
            sa.shift_sensitivity_counts([1.0], [1.0, 2.0], [0], 1, [[True]], 1, 1, 10.0)
        with self.assertRaises(ValueError):
            sa.shift_sensitivity_counts([1.0], [1.0], [0], 1, [[False]], 1, 1, 10.0)


class TestSlideAudit(unittest.TestCase):
    def test_loso_removes_cross_slide_donor_samples(self):
        records = [
            dict(code="S1", tma=1, group="IPF", donor="D1", tiles=10),
            dict(code="S2", tma=2, group="IPF", donor="D1", tiles=10),  # same donor on slide 2!
            dict(code="S3", tma=2, group="Control", donor="D2", tiles=10),
            dict(code="S4", tma=3, group="IPF", donor="D3", tiles=10),
            dict(code="S5", tma=3, group="Control", donor="D4", tiles=10),
        ]
        loso = sl.enumerate_loso_splits(records)
        tma1 = [l for l in loso if l["held_out_tma"] == 1][0]
        self.assertEqual(tma1["cross_slide_samples_removed"], 1)
        self.assertEqual(tma1["train_donors"]["IPF"], 1)  # only D3 remains
        self.assertEqual(tma1["train_donors"]["Control"], 2)  # D2, D4
        self.assertFalse(tma1["feasible_4v8"])

    def test_cramers_v_independence_and_perfect(self):
        indep = sl.cramers_v_from_table([[10, 10], [10, 10]])
        self.assertAlmostEqual(indep["cramers_v"], 0.0, places=6)
        perf = sl.cramers_v_from_table([[10, 0], [0, 10]])
        self.assertAlmostEqual(perf["cramers_v"], 1.0, places=6)

    def test_donor_disjoint_slide_probe_detects_shift_and_null(self):
        rng = np.random.default_rng(7)
        donors = np.repeat(np.arange(12), 2)
        slides = np.repeat(np.array([1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]), 2)
        # Strong slide effect across features
        X_sig = rng.normal(0.0, 0.3, size=(24, 4))
        X_sig += slides[:, None] * 3.0
        res_sig = sl.donor_disjoint_slide_probe(X_sig, slides, donors, n_perm=99, seed=0)
        self.assertGreater(res_sig["observed_balanced_acc"], 0.9)
        self.assertLess(res_sig["perm_p_value"], 0.05)

        # Pure noise (no slide signal)
        X_null = rng.normal(0.0, 1.0, size=(24, 4))
        res_null = sl.donor_disjoint_slide_probe(X_null, slides, donors, n_perm=99, seed=0)
        self.assertGreater(res_null["perm_p_value"], 0.05)
        self.assertIn("slide predictability only", res_null["interpretation"])

    def test_slide_probe_validation(self):
        with self.assertRaises(ValueError):
            sl.donor_disjoint_slide_probe(np.zeros((4, 2)), [1, 1, 2, 2], [0, 1, 2], n_perm=10)


if __name__ == "__main__":
    unittest.main()
