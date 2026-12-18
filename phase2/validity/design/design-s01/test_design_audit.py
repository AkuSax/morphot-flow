"""Deterministic stdlib unit tests for design_audit (no real IDs, no network)."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

_MODULE_PATH = Path(__file__).resolve().parent / "design_audit.py"
_SPEC = importlib.util.spec_from_file_location("design_audit_s01", _MODULE_PATH)
assert _SPEC is not None and _SPEC.loader is not None
da = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(da)


def _synthetic_manifest() -> list[dict]:
    return [
        {"sample": "S1", "donor": "D1", "tma": 1, "group": "IPF", "tiles_kept": 100, "zero_total_tiles": 0, "n_genes": 343, "panel_passed": True, "link_status": "documented"},
        {"sample": "S2", "donor": "D2", "tma": 1, "group": "IPF", "tiles_kept": 400, "zero_total_tiles": 1, "n_genes": 343, "panel_passed": True, "link_status": "documented"},
        {"sample": "S3", "donor": "D2", "tma": 1, "group": "IPF", "tiles_kept": 100, "zero_total_tiles": 0, "n_genes": 342, "panel_passed": False, "link_status": "documented"},
        {"sample": "S4", "donor": "D3", "tma": 2, "group": "Control", "tiles_kept": 50, "zero_total_tiles": 0, "n_genes": 343, "panel_passed": True, "link_status": "documented"},
        {"sample": "S5", "donor": "D4", "tma": 2, "group": "Control", "tiles_kept": 150, "zero_total_tiles": 0, "n_genes": 343, "panel_passed": True, "link_status": "documented"},
    ]


class TestSplitSchemes(unittest.TestCase):
    def test_compare_schemes_7_6_counts(self) -> None:
        out = da.compare_schemes(7, 6)
        self.assertEqual(out["cohort"], [7, 6])
        # Original 2+2
        self.assertEqual(out["reserve22"]["pool"], [3, 2])
        self.assertEqual(out["reserve22"]["sets4"], 3)
        self.assertEqual(out["reserve22"]["sets8"], 0)
        self.assertFalse(out["reserve22"]["five_distinct_4"])
        self.assertFalse(out["reserve22"]["four_vs_eight"])
        # Option A (cyclic & all-pairs)
        self.assertEqual(out["option_a_cyclic"]["sealed_final"], [1, 1])
        self.assertEqual(out["option_a_cyclic"]["folds"], 6)
        self.assertEqual(out["option_a_cyclic"]["pool"], [5, 4])
        self.assertEqual(out["option_a_cyclic"]["sets4"], 60)
        self.assertEqual(out["option_a_cyclic"]["sets8"], 5)
        self.assertEqual(out["option_a_cyclic"]["matched_pairs"], 180)
        self.assertEqual(out["option_a_cyclic"]["repeated_donors"], 1)
        self.assertTrue(out["option_a_cyclic"]["equal_donor_sums"])
        self.assertEqual(out["option_a_all_pairs"]["folds"], 30)
        self.assertEqual(out["option_a_all_pairs"]["repeated_donors"], 11)
        self.assertEqual(out["option_a_all_pairs"]["total_fold_donor_evals"], 60)
        # Option B (cyclic & all-pairs)
        self.assertEqual(out["option_b_cyclic"]["sealed_final"], [0, 0])
        self.assertEqual(out["option_b_cyclic"]["folds"], 7)
        self.assertEqual(out["option_b_cyclic"]["pool"], [6, 5])
        self.assertEqual(out["option_b_cyclic"]["sets4"], 150)
        self.assertEqual(out["option_b_cyclic"]["sets8"], 75)
        self.assertEqual(out["option_b_cyclic"]["matched_pairs"], 2700)
        self.assertEqual(out["option_b_all_pairs"]["folds"], 42)
        self.assertEqual(out["option_b_all_pairs"]["total_fold_donor_evals"], 84)

    def test_matched_draws_deterministic_and_nested(self) -> None:
        ipf = [f"I{i}" for i in range(5)]
        ctrl = [f"C{i}" for i in range(4)]
        d1 = da.matched_draws(ipf, ctrl, n_draws=5)
        d2 = da.matched_draws(ipf, ctrl, n_draws=5)
        self.assertEqual(d1, d2)
        self.assertEqual(len(d1), 5)
        self.assertEqual(len({d["set4"] for d in d1}), 5)
        for d in d1:
            self.assertEqual(len(d["set4"]), 4)
            self.assertEqual(len(d["set8"]), 8)
            self.assertTrue(set(d["set4"]) <= set(d["set8"]))

    def test_balanced_sets_rejects_odd_k(self) -> None:
        with self.assertRaises(ValueError):
            da.balanced_sets(["I1", "I2"], ["C1", "C2"], 3)


class TestLeakageAndExposure(unittest.TestCase):
    def test_exposure_tracker_enforces_budget_and_eval_isolation(self) -> None:
        tracker = da.ExposureTracker(eval_donors=["I9", "C9"], budget=4, sealed_donors=["I0", "C0"])
        for d in ("I1", "I2", "C1", "C2"):
            tracker.record(d, "fit")
        tracker.record("I1", "preprocess")
        self.assertEqual(tracker.summary()["paired_donors_used"], 4)
        with self.assertRaises(ValueError):
            tracker.record("I3", "tune")
        with self.assertRaises(ValueError):
            tracker.record("I9", "select")
        with self.assertRaises(ValueError):
            tracker.record("C0", "early_stop")
        with self.assertRaises(ValueError):
            tracker.record("I1", "invalid_role")

    def test_assemble_split_blocks_overlap_and_isolates_eval_rna(self) -> None:
        donors = ["I1", "I1", "C1", "I2", "C2"]
        split = da.assemble_split(
            train_donors=["I1", "C1"],
            eval_donors=["I2"],
            donor_of_row=donors,
            sealed_donors=["C2"],
            atlas_donors=["A1"],
            atlas_independence="unknown",
        )
        self.assertNotIn("Y_eval", split["model_inputs"])
        self.assertEqual(split["model_inputs"]["X_query"], [3])
        self.assertEqual(split["scoring_only"]["Y_eval"], [3])
        with self.assertRaises(ValueError):
            da.assemble_split(["I1", "I2"], ["I2"], donors)
        with self.assertRaises(ValueError):
            da.assemble_split(["I1"], ["I2"], donors, sealed_donors=["I2"])
        with self.assertRaises(ValueError):
            da.assemble_split(["I1"], ["I2"], donors, atlas_donors=["I2"])
        with self.assertRaises(ValueError):
            da.assemble_split(["I1"], ["I2"], donors, atlas_independence="assumed")

    def test_manifest_rejects_mixed_group_and_tma5(self) -> None:
        rows = _synthetic_manifest()
        rows.append({"sample": "S6", "donor": "D1", "tma": 2, "group": "Control", "tiles_kept": 10, "zero_total_tiles": 0, "n_genes": 343, "panel_passed": True, "link_status": "documented"})
        with self.assertRaises(ValueError):
            da.summarize_manifest(rows)
        bad_tma = _synthetic_manifest()
        bad_tma[0]["tma"] = 5
        with self.assertRaises(ValueError):
            da.summarize_manifest(bad_tma)


class TestWeightingAndBootstrap(unittest.TestCase):
    def test_hierarchical_weighting_invariant_to_tile_duplication(self) -> None:
        base = _synthetic_manifest()
        dup = [dict(r) for r in base]
        dup[1]["tiles_kept"] *= 5  # duplicate all tiles of S2 fivefold
        w_base_hier = da.compute_sample_weights(base, "equal_group_donor_sample")
        w_dup_hier = da.compute_sample_weights(dup, "equal_group_donor_sample")
        self.assertEqual(w_base_hier, w_dup_hier)
        self.assertAlmostEqual(sum(w_base_hier.values()), 1.0, places=12)
        d_shares = da.aggregate_donor_shares(base, w_base_hier)
        for d in ("D1", "D2", "D3", "D4"):
            self.assertAlmostEqual(d_shares[d], 0.25, places=12)
        # Equal-tile weighting is NOT invariant to tile duplication
        w_base_tile = da.compute_sample_weights(base, "equal_tile")
        w_dup_tile = da.compute_sample_weights(dup, "equal_tile")
        self.assertGreater(w_dup_tile["S2"], w_base_tile["S2"])

    def test_paired_donor_bootstrap_deterministic_and_small_n(self) -> None:
        r1 = da.paired_donor_bootstrap([0.05, -0.01, 0.03, 0.02], n_boot=1000, seed=0)
        r2 = da.paired_donor_bootstrap([0.05, -0.01, 0.03, 0.02], n_boot=1000, seed=0)
        self.assertEqual(r1, r2)
        self.assertLessEqual(r1["ci_low"], r1["mean"])
        self.assertLessEqual(r1["mean"], r1["ci_high"])
        small = da.paired_donor_bootstrap([0.05], n_boot=1000, seed=0)
        self.assertIsNone(small["ci_low"])
        self.assertIsNone(small["ci_high"])


if __name__ == "__main__":
    unittest.main()
