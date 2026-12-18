"""Deterministic offline stdlib unit tests for design-s02 (no real IDs, no network)."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

try:
    from . import design_schedule as ds
except ImportError:
    _MOD_PATH = Path(__file__).resolve().parent / "design_schedule.py"
    _SPEC = importlib.util.spec_from_file_location("design_schedule_s02", _MOD_PATH)
    assert _SPEC is not None and _SPEC.loader is not None
    ds = importlib.util.module_from_spec(_SPEC)
    _SPEC.loader.exec_module(ds)


def _valid_spec() -> dict:
    return {
        "preprocessing": "norm10k_log1p",
        "encoder": "midnight_12k_256_to_224",
        "model_architecture": "mlp_rank16_pca",
        "hyperparameters": {"lr": 1e-3, "epochs": 20},
        "weighting": "equal_group_donor_sample",
        "panel_rule": "exact_336_protocol_v2",
        "draw_seeds": [0, 1, 2, 3, 4],
        "analysis_rules": "patient_level_gene_pcc_diff_10000_boot",
    }


def _synth_ipf_ctrl() -> tuple[list[str], list[str]]:
    return ([f"I{i}" for i in range(7)], [f"C{i}" for i in range(6)])


class TestSixStageSchedule(unittest.TestCase):
    def test_happy_path_six_stages_and_confirmatory_lock(self) -> None:
        ipf, ctrl = _synth_ipf_ctrl()
        sched = ds.EvaluationSchedule(ipf, ctrl)
        self.assertEqual(sched.stage_index, 0)

        # Stage 1
        sealed = sched.select_and_seal_pair("I0", "C0", user_approved=True)
        self.assertEqual(sealed, ("I0", "C0"))
        self.assertEqual(sched.stage_index, 1)
        dev_i, dev_c = sched.dev_pool
        self.assertEqual((len(dev_i), len(dev_c)), (6, 5))

        # Stage 2
        r2 = sched.record_option_a_development(dev_i + dev_c, note="6-fold cyclic CV")
        self.assertEqual(r2["donors_used_total"], 11)
        self.assertEqual(sched.stage_index, 2)

        # Stage 3
        digest = sched.freeze_specification(_valid_spec())
        self.assertEqual(len(digest), 64)
        self.assertEqual(sched.stage_index, 3)

        # Stage 4
        r4 = sched.evaluate_sealed_pair_once(
            spec_digest=digest,
            outcomes={"I0": 0.12, "C0": 0.04},
            retain_as_confirmatory=True,
        )
        self.assertEqual(r4["sealed_evaluated_count"], 1)
        self.assertFalse(r4["ci_available"])
        self.assertEqual(sched.stage_index, 4)

        # Stage 5
        r5 = sched.run_option_b_sensitivity()
        self.assertEqual(r5["n_donors"], 13)
        self.assertEqual(r5["role"], "sensitivity_only")
        self.assertEqual(sched.stage_index, 5)

        # Stage 6: block selection from Option B while confirmatory is retained
        with self.assertRaises(ds.StageGateError):
            sched.attempt_pipeline_selection(source="option_b")

        # Allowing selection from Option A is permitted
        r6 = sched.attempt_pipeline_selection(source="option_a", rationale="pre-sealed plan")
        self.assertTrue(r6["sealed_retained_as_confirmatory"])
        self.assertEqual(sched.stage_index, 6)

    def test_stage_gates_block_premature_sealed_and_option_b_access(self) -> None:
        ipf, ctrl = _synth_ipf_ctrl()
        sched = ds.EvaluationSchedule(ipf, ctrl)

        # Stage 1 requires explicit user approval
        with self.assertRaises(ds.StageGateError):
            sched.select_and_seal_pair("I0", "C0", user_approved=False)

        # Cannot freeze or evaluate before Stage 1/2
        with self.assertRaises(ds.StageGateError):
            sched.freeze_specification(_valid_spec())
        with self.assertRaises(ds.StageGateError):
            sched.read_sealed_outcomes()
        with self.assertRaises(ds.StageGateError):
            sched.run_option_b_sensitivity()

        sched.select_and_seal_pair("I0", "C0", user_approved=True)

        # Stage 2 blocks sealed donor access
        with self.assertRaises(ds.StageGateError):
            sched.record_option_a_development(["I0", "C1"])
        with self.assertRaises(ds.StageGateError):
            sched.record_option_a_development(["I1", "C0"])
        with self.assertRaises(ds.StageGateError):
            sched.read_sealed_outcomes()
        with self.assertRaises(ds.StageGateError):
            sched.run_option_b_sensitivity()

        sched.record_option_a_development(["I1", "C1"])

        # Missing required freeze field rejected
        bad_spec = _valid_spec()
        bad_spec.pop("panel_rule")
        with self.assertRaises(ds.StageGateError):
            sched.freeze_specification(bad_spec)

        digest = sched.freeze_specification(_valid_spec())

        # Still cannot read sealed outcomes or run Option B before Stage 4
        with self.assertRaises(ds.StageGateError):
            sched.read_sealed_outcomes()
        with self.assertRaises(ds.StageGateError):
            sched.run_option_b_sensitivity()

        # Wrong digest rejected in Stage 4
        with self.assertRaises(ds.StageGateError):
            sched.evaluate_sealed_pair_once(spec_digest="0" * 64, outcomes={"I0": 0.1, "C0": 0.1})

        # Evaluate once succeeds; second evaluation forbidden
        sched.evaluate_sealed_pair_once(spec_digest=digest, outcomes={"I0": 0.1, "C0": 0.2})
        with self.assertRaises(ds.StageGateError):
            sched.evaluate_sealed_pair_once(spec_digest=digest, outcomes={"I0": 0.1, "C0": 0.2})

    def test_downgrade_to_exploratory_allows_option_b_selection(self) -> None:
        ipf, ctrl = _synth_ipf_ctrl()
        sched = ds.EvaluationSchedule(ipf, ctrl)
        sched.select_and_seal_pair("I0", "C0", user_approved=True)
        sched.record_option_a_development(["I1", "C1"])
        digest = sched.freeze_specification(_valid_spec())
        sched.evaluate_sealed_pair_once(spec_digest=digest, outcomes={"I0": 0.05, "C0": 0.01})
        sched.run_option_b_sensitivity()
        with self.assertRaises(ds.StageGateError):
            sched.downgrade_sealed_to_exploratory(user_approved=False, reason="test")
        sched.downgrade_sealed_to_exploratory(user_approved=True, reason="user waived confirmatory claim")
        rec = sched.attempt_pipeline_selection(source="option_b", rationale="exploratory redesign")
        self.assertFalse(rec["sealed_retained_as_confirmatory"])


class TestCombinatoricsDrawsAndImbalance(unittest.TestCase):
    def test_combinatorics_match_binomial_formulas(self) -> None:
        out = ds.verify_combinatorics(7, 6)
        self.assertEqual(out["reserve22"]["sets4"], 3)
        self.assertEqual(out["reserve22"]["sets8"], 0)
        self.assertEqual(out["option_a"]["pool"], [5, 4])
        self.assertEqual(out["option_a"]["sets4"], 60)
        self.assertEqual(out["option_a"]["sets8"], 5)
        self.assertEqual(out["option_a"]["matched_pairs"], 180)
        self.assertEqual(out["option_a"]["sets8_per_set4"], 3)
        self.assertEqual(out["option_b"]["pool"], [6, 5])
        self.assertEqual(out["option_b"]["sets4"], 150)
        self.assertEqual(out["option_b"]["sets8"], 75)
        self.assertEqual(out["option_b"]["matched_pairs"], 2700)
        self.assertEqual(out["option_b"]["sets8_per_set4"], 18)

    def test_raw_seed_draws_nested_and_detect_set8_repeats_in_5_4_pool(self) -> None:
        ipf5 = [f"I{i}" for i in range(5)]
        ctrl4 = [f"C{i}" for i in range(4)]
        rep_a = ds.analyze_seed_draws(ipf5, ctrl4, seeds=(0, 1, 2, 3, 4))
        self.assertTrue(rep_a["all_nested"])
        self.assertEqual(rep_a["n_unique_set4"], 5)
        self.assertLess(rep_a["n_unique_set8"], 5)
        self.assertGreater(rep_a["repeated_set8_count"], 0)

        ipf6 = [f"I{i}" for i in range(6)]
        ctrl5 = [f"C{i}" for i in range(5)]
        rep_b = ds.analyze_seed_draws(ipf6, ctrl5, seeds=(0, 1, 2, 3, 4))
        self.assertTrue(rep_b["all_nested"])
        self.assertEqual(rep_b["n_unique_set4"], 5)
        self.assertEqual(rep_b["n_unique_set8"], 5)

    def test_pairing_imbalance_detects_same_tma_and_donor_sums(self) -> None:
        ipf = ["I0", "I1", "I2", "I3", "I4", "I5"]
        ctrl = ["C0", "C1", "C2", "C3", "C4"]
        donor_to_tma = {
            "I0": 1, "I1": 2, "I2": 2, "I3": 3, "I4": 1, "I5": 4,
            "C0": 4, "C1": 2, "C2": 2, "C3": 3, "C4": 1,
        }
        cyc = ds.analyze_pairing_imbalance(donor_to_tma, ipf, ctrl, pairing="cyclic")
        ap = ds.analyze_pairing_imbalance(donor_to_tma, ipf, ctrl, pairing="all_pairs")
        self.assertTrue(cyc["equal_donor_sums"])
        self.assertTrue(ap["equal_donor_sums"])
        self.assertEqual(cyc["repeated_donors"], 1)
        self.assertEqual(ap["repeated_donors"], 11)
        self.assertGreater(cyc["same_tma_test_pairs"], 0)
        self.assertEqual(ap["n_folds"], 30)


class TestWeightingEndpointAndB19(unittest.TestCase):
    def _manifest(self) -> list[dict]:
        return [
            {"sample": "B14", "donor": "D11", "tma": 3, "group": "IPF", "tiles_kept": 800, "zero_total_tiles": 2},
            {"sample": "B19", "donor": "D17", "tma": 4, "group": "IPF", "tiles_kept": 200, "zero_total_tiles": 0},
            {"sample": "B20", "donor": "D17", "tma": 4, "group": "IPF", "tiles_kept": 100, "zero_total_tiles": 0},
            {"sample": "B13", "donor": "D00", "tma": 3, "group": "Control", "tiles_kept": 300, "zero_total_tiles": 1},
            {"sample": "B09", "donor": "D06", "tma": 2, "group": "Control", "tiles_kept": 50, "zero_total_tiles": 0},
        ]

    def test_hierarchical_weighting_invariant_to_duplication(self) -> None:
        base = self._manifest()
        dup = [dict(r) for r in base]
        dup[0]["tiles_kept"] *= 4
        w1 = ds.compute_sample_weights(base, "equal_group_donor_sample")
        w2 = ds.compute_sample_weights(dup, "equal_group_donor_sample")
        self.assertEqual(w1, w2)
        self.assertAlmostEqual(sum(w1.values()), 1.0, places=12)
        self.assertAlmostEqual(ds.aggregate_donor_shares(base, w1)["D17"], 0.25, places=12)

    def test_b19_exclusion_preserves_donor_counts_and_shifts_weights(self) -> None:
        res = ds.evaluate_b19_impact(self._manifest())
        self.assertTrue(res["split_counts_unchanged"])
        ret = res["retain_b19_protocol_v2"]["weights"]
        exc = res["exclude_b19"]["weights"]
        self.assertAlmostEqual(ret["equal_group_donor_sample"]["D17_donor"], exc["equal_group_donor_sample"]["D17_donor"], places=12)
        self.assertGreater(exc["equal_tile"]["B14"], ret["equal_tile"]["B14"])

    def test_patient_level_pcc_endpoint_and_zero_total_tiles(self) -> None:
        # 2 samples on 2 donors, 3 genes:
        # gene 0: perfect correlation (+1.0)
        # gene 1: constant truth (excluded)
        # gene 2: variable truth, constant pred (0.0)
        y_true = {
            "S1": [[0.0, 0.0, 0.0], [1.0, 0.0, 2.0], [2.0, 0.0, 4.0]],
            "S2": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],  # all zero-total -> None PCC
        }
        y_pred = {
            "S1": [[0.0, 1.0, 5.0], [1.0, 2.0, 5.0], [2.0, 3.0, 5.0]],
            "S2": [[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
        }
        out = ds.patient_level_pcc_endpoint(y_true, y_pred, {"S1": "D1", "S2": "D2"})
        self.assertAlmostEqual(out["sample_results"]["S1"]["pcc"], 0.5, places=12)
        self.assertIsNone(out["sample_results"]["S2"]["pcc"])
        self.assertEqual(out["eligible_donors"], 1)
        self.assertEqual(out["excluded_donors"], 1)
        self.assertEqual(out["degeneracy"]["const_truth_excluded"], 4)
        self.assertEqual(out["degeneracy"]["const_pred_zeroed"], 1)
        self.assertEqual(out["degeneracy"]["zero_total_tiles"], 3)

    def test_kish_n_eff_and_sealed_pair_limits(self) -> None:
        self.assertAlmostEqual(ds.kish_effective_n([1, 1, 1, 1]), 4.0, places=12)
        self.assertLess(ds.kish_effective_n([2, 1, 1, 1]), 4.0)
        lim = ds.analyze_sealed_pair_limitations()
        self.assertEqual(lim["n_sealed_donors"], 2)
        self.assertFalse(lim["ci_available"])
        self.assertAlmostEqual(lim["min_two_sided_sign_test_p"], 0.5, places=12)


if __name__ == "__main__":
    unittest.main()
