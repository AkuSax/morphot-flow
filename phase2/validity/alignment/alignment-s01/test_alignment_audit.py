"""Unit tests for alignment-s01 validity audit utilities (stdlib unittest, synthetic fixtures)."""
import importlib.util
from pathlib import Path
import unittest

import numpy as np

_HERE = Path(__file__).resolve().parent


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, _HERE / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rw = _load("alignment_s01_review_workflow", "review_workflow.py")
sa = _load("alignment_s01_shift_analysis", "shift_analysis.py")
sl = _load("alignment_s01_slide_audit", "slide_audit.py")


class TestReviewWorkflow(unittest.TestCase):
    def test_verify_overlay_framing_bounds(self):
        centres = np.array([[100.0, 200.0], [100.1, 200.15], [150.2125, 250.3]])
        res = rw.verify_overlay_framing(centres, pixel_um=0.2125, window_um=30.0)
        self.assertEqual(res["n"], 3)
        self.assertEqual(res["crop_px"], 143)
        self.assertGreaterEqual(res["dx_min_um"], -0.25)
        self.assertLessEqual(res["dx_max_um"], 0.45)
        self.assertGreaterEqual(res["dy_min_um"], -0.25)
        self.assertLessEqual(res["dy_max_um"], 0.45)
        self.assertGreaterEqual(res["radial_max_um"], res["radial_min_um"])

    def test_verify_overlay_framing_validation(self):
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([[10.0, 10.0]], pixel_um=0.0)
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([], pixel_um=0.2125)
        with self.assertRaises(ValueError):
            rw.verify_overlay_framing([[float("nan"), 10.0]])

    def test_priority_queue_orders_priority_first_and_is_blinded(self):
        all_codes = [f"c{i:02d}" for i in range(10)]
        prio = ["c02", "c05", "c09"]
        q1 = rw.build_priority_queue(all_codes, prio, seed=42)
        q2 = rw.build_priority_queue(all_codes, prio, seed=42)
        self.assertEqual(q1, q2)
        self.assertEqual(len(q1), 10)
        self.assertEqual({x["code"] for x in q1[:3]}, set(prio))
        self.assertTrue(all(x["batch"] == "priority" for x in q1[:3]))
        self.assertTrue(all(x["batch"] == "standard" for x in q1[3:]))
        self.assertTrue(all(set(x.keys()) == {"code", "batch"} for x in q1))

    def test_priority_queue_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):
            rw.build_priority_queue(["a", "a"], ["a"])
        with self.assertRaises(ValueError):
            rw.build_priority_queue(["a", "b"], ["c"])

    def test_synthetic_calibration_scoring(self):
        rows, key, samples = rw.synthetic_calibration_example()
        scored = rw.score_review_marks(rows, key, samples, tol_um=5.0, min_landmarks=10)
        self.assertEqual(scored["S_PASS"]["status"], "pass")
        self.assertEqual(scored["S_PASS"]["n_within_tol"], 12)
        self.assertAlmostEqual(scored["S_PASS"]["median_error_um"], 1.5, places=3)
        self.assertEqual(scored["S_FAIL"]["status"], "fail")
        self.assertEqual(scored["S_FAIL"]["n_within_tol"], 0)
        self.assertAlmostEqual(scored["S_FAIL"]["median_error_um"], 6.5, places=3)
        self.assertEqual(scored["S_PARTIAL"]["status"], "incomplete")
        self.assertEqual(scored["S_PARTIAL"]["n_usable"], 8)
        self.assertEqual(scored["S_PARTIAL"]["n_unusable"], 2)
        self.assertEqual(scored["S_PARTIAL"]["n_missing"], 2)

    def test_pending_and_invalid_marks(self):
        key = {"a": {"sample": "S1"}, "b": {"sample": "S1"}}
        pending_rows = [
            {"code": "a", "he_x_um": "", "he_y_um": "", "tx_x_um": "", "tx_y_um": "", "usable(y/n)": ""},
            {"code": "b", "he_x_um": "", "he_y_um": "", "tx_x_um": "", "tx_y_um": "", "usable(y/n)": ""},
        ]
        res = rw.score_review_marks(pending_rows, key, ("S1",), min_landmarks=2)
        self.assertEqual(res["S1"]["status"], "pending")
        self.assertEqual(res["S1"]["n_missing"], 2)

        bad_rows = [
            {"code": "a", "he_x_um": "99.0", "he_y_um": "1.0", "tx_x_um": "1.0", "tx_y_um": "1.0", "usable(y/n)": "y"},
            {"code": "b", "he_x_um": "1.0", "he_y_um": "1.0", "tx_x_um": "1.0", "tx_y_um": "1.0", "usable(y/n)": "y"},
        ]
        res2 = rw.score_review_marks(bad_rows, key, ("S1",), min_landmarks=2)
        self.assertEqual(res2["S1"]["n_invalid"], 1)
        self.assertEqual(res2["S1"]["status"], "fail")


class TestShiftAnalysis(unittest.TestCase):
    def test_summarize_corr_grid_peak_and_edge(self):
        shifts = np.array([-4.0, -2.0, 0.0, 2.0, 4.0])
        corr = np.full((5, 5), 0.1)
        corr[3, 4] = 0.8  # dy=+2, dx=+4 (edge)
        corr[3, 3] = 0.5
        s = sa.summarize_corr_grid(corr, shifts, tol_um=4.0)
        self.assertEqual(s["dx_um"], 4.0)
        self.assertEqual(s["dy_um"], 2.0)
        self.assertAlmostEqual(s["radial_um"], np.hypot(4.0, 2.0))
        self.assertTrue(s["peak_on_edge"])
        self.assertFalse(s["passed_per_axis"])
        self.assertAlmostEqual(s["margin_outside_3x3"], 0.7)

    def test_summarize_corr_grid_interior_pass(self):
        shifts = np.array([-6.0, -4.0, -2.0, 0.0, 2.0, 4.0, 6.0])
        corr = np.full((7, 7), 0.1)
        corr[4, 4] = 0.6  # dx=+2, dy=+2
        corr[3, 3] = 0.5  # zero
        s = sa.summarize_corr_grid(corr, shifts, tol_um=4.0)
        self.assertFalse(s["peak_on_edge"])
        self.assertTrue(s["passed_per_axis"])
        self.assertAlmostEqual(s["r_diff_zero"], 0.1)
        self.assertGreater(s["drop_1step_mean"], 0.0)

    def test_summarize_corr_grid_validation(self):
        with self.assertRaises(ValueError):
            sa.summarize_corr_grid(np.zeros((4, 4)), np.arange(4))
        with self.assertRaises(ValueError):
            sa.summarize_corr_grid(np.full((3, 3), np.nan), np.array([-2.0, 0.0, 2.0]))

    def test_shift_sensitivity_separates_edge_loss_and_reassignment(self):
        # 2x1 kept tiles of width 10 um: tile 0 is [0, 10), tile 1 is [10, 20)
        # Point 0 at x=9 -> moves to tile 1 on +2 shift (reassignment)
        # Point 1 at x=19 -> leaves footprint on +2 shift (edge loss)
        # Point 2 at x=5 -> stays in tile 0 on +2 shift
        x = np.array([9.0, 19.0, 5.0])
        y = np.array([5.0, 5.0, 5.0])
        g = np.array([0, 1, 0], dtype=np.int64)
        keep = np.array([[True, True]])
        res = sa.shift_sensitivity_counts(x, y, g, n_genes=2, keep_mask=keep,
                                          ncols=2, nrows=1, tile_um=10.0, shifts=[(2, 0), (0, 0)])
        s0 = res["(+0,+0)"]
        self.assertEqual(s0["edge_loss_n"], 0)
        self.assertEqual(s0["reassigned_n"], 0)
        self.assertEqual(s0["l1_common_frac"], 0.0)

        s2 = res["(+2,+0)"]
        self.assertEqual(s2["n_in_base"], 3)
        self.assertEqual(s2["n_common"], 2)
        self.assertEqual(s2["edge_loss_n"], 1)
        self.assertEqual(s2["reassigned_n"], 1)
        self.assertAlmostEqual(s2["l1_common_frac"], 1.0)  # 1 moved point => L1 diff = 2 across 2 common = 1.0


class TestSlideAudit(unittest.TestCase):
    def test_enumerate_loso_removes_cross_slide_donors(self):
        records = [
            dict(code="S1", tma=1, group="IPF", donor="D1", tiles=10),
            dict(code="S2", tma=2, group="IPF", donor="D1", tiles=20),  # same donor on slide 2
            dict(code="S3", tma=1, group="Control", donor="D2", tiles=15),
            dict(code="S4", tma=2, group="Control", donor="D3", tiles=25),
            dict(code="S5", tma=2, group="Other ILD", donor="D4", tiles=30),
        ]
        loso = sl.enumerate_loso_splits(records)
        self.assertEqual(len(loso), 2)
        tma1 = loso[0]
        self.assertEqual(tma1["held_out_tma"], 1)
        self.assertEqual(tma1["cross_slide_samples_removed"], 1)
        self.assertEqual(tma1["train_donors"]["IPF"], 0)
        self.assertEqual(tma1["train_donors"]["Control"], 1)
        self.assertEqual(tma1["train_donors"]["Other_ILD"], 1)
        self.assertFalse(tma1["feasible_4v8"])

    def test_cramers_v_from_table(self):
        indep = np.array([[10, 10], [10, 10]])
        perf = np.array([[10, 0], [0, 10]])
        self.assertAlmostEqual(sl.cramers_v_from_table(indep)["cramers_v"], 0.0, places=6)
        self.assertAlmostEqual(sl.cramers_v_from_table(perf)["cramers_v"], 1.0, places=6)
        with self.assertRaises(ValueError):
            sl.cramers_v_from_table(np.zeros((2, 2)))

    def test_donor_disjoint_slide_probe_signal_vs_noise(self):
        rng = np.random.default_rng(7)
        # 12 donors, 2 samples each, 2 slides (6 donors per slide)
        donors = np.repeat(np.arange(12), 2)
        slides = np.repeat(np.array([0, 1]), 12)
        # Strong slide effect
        X_sig = rng.normal(0.0, 0.5, size=(24, 4))
        X_sig[slides == 1] += 3.0
        r_sig = sl.donor_disjoint_slide_probe(X_sig, slides, donors, n_perm=50, seed=0)
        self.assertGreater(r_sig["observed_balanced_acc"], 0.9)
        self.assertLess(r_sig["perm_p_value"], 0.1)
        self.assertIn("does not by itself establish RNA prediction bias", r_sig["interpretation"])

        # Pure noise
        X_noise = rng.normal(0.0, 1.0, size=(24, 4))
        r_noise = sl.donor_disjoint_slide_probe(X_noise, slides, donors, n_perm=50, seed=0)
        self.assertLess(r_noise["observed_balanced_acc"], 0.85)


if __name__ == "__main__":
    unittest.main()
