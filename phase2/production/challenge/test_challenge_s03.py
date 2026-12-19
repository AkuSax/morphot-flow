"""Executable unit tests for the challenge-s03 18-vector adversarial review suite."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from phase2.production.challenge.adversarial import (
    CHALLENGE_TIERS,
    attack_01_premature_sealed_access,
    attack_02_repeated_sealed_after_restart,
    attack_03_freeze_incomplete_development,
    attack_04_training_budget_violation_preprocessing,
    attack_05_eval_rna_leakage_transforms,
    attack_06_hidden_fifth_donor_exposure,
    attack_07_atlas_donor_id_collisions,
    attack_08_duplicate_matched_draws,
    attack_09_non_nested_4v8,
    attack_10_weighting_under_duplicated_tiles,
    attack_11_silent_gene_reordering,
    attack_12_invalid_normalization,
    attack_13_inconsistent_pca_rank,
    attack_14_early_stopping_or_tuning_leakage,
    attack_15_slide_only_shortcut,
    attack_16_density_only_shortcut,
    attack_17_unsupported_confirmatory_conclusions,
    attack_18_misleading_uncertainty_statements,
    run_all_adversarial_attacks,
)


class TestChallengeS03Adversarial(unittest.TestCase):
    def _assert_valid_tier(self, res: dict) -> None:
        self.assertIn(res["tier"], CHALLENGE_TIERS)
        self.assertIn("vector_id", res)
        self.assertIn("evidence", res)

    def test_v01_premature_sealed_access(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_01_premature_sealed_access(Path(td))
            self._assert_valid_tier(res)
            self.assertTrue(res["evidence"]["loader_training_blocked"])
            self.assertTrue(res["evidence"]["forged_token_blocked"])
            self.assertTrue(res["evidence"]["premature_s4_blocked"])
            self.assertTrue(res["evidence"]["boundary_train_blocked"])
            self.assertTrue(res["evidence"]["boundary_unflagged_blocked"])
            self.assertTrue(res["evidence"]["boundary_none_token_blocked"])
            self.assertTrue(res["evidence"]["boundary_blank_token_blocked"])
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v02_repeated_sealed_after_restart(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_02_repeated_sealed_after_restart(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v03_freeze_incomplete_development(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_03_freeze_incomplete_development(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v04_training_budget_violation_preprocessing(self) -> None:
        res = attack_04_training_budget_violation_preprocessing()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v05_eval_rna_leakage_transforms(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_05_eval_rna_leakage_transforms(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v06_hidden_fifth_donor_exposure(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_06_hidden_fifth_donor_exposure(Path(td))
            self._assert_valid_tier(res)
            self.assertTrue(res["evidence"]["multi_step_5th_donor_blocked"])
            self.assertTrue(res["evidence"]["stage4_b4_events_recorded"])
            self.assertTrue(res["evidence"]["stage4_b8_events_recorded"])
            self.assertEqual(res["evidence"]["stage4_b8_train_donor_count"], 8)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v07_atlas_donor_id_collisions(self) -> None:
        res = attack_07_atlas_donor_id_collisions()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v08_duplicate_matched_draws(self) -> None:
        res = attack_08_duplicate_matched_draws()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v09_non_nested_4v8(self) -> None:
        res = attack_09_non_nested_4v8()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v10_weighting_under_duplicated_tiles(self) -> None:
        res = attack_10_weighting_under_duplicated_tiles()
        self._assert_valid_tier(res)
        self.assertLess(res["evidence"]["max_donor_weight_abs_diff"], 1e-12)
        self.assertLess(res["evidence"]["max_pca_component_abs_diff"], 1e-12)
        self.assertLess(res["evidence"]["eval_pcc_abs_diff"], 1e-12)
        self.assertLess(res["evidence"]["direct_ridge_pred_max_abs_diff"], 1e-10)
        self.assertLess(res["evidence"]["direct_mlp_pred_max_abs_diff"], 1e-10)
        self.assertLess(res["evidence"]["pca_ridge_pred_max_abs_diff"], 1e-10)
        self.assertLess(res["evidence"]["knn5_pred_max_abs_diff"], 1e-10)
        self.assertEqual(res["evidence"]["collapsed_x_max_abs_diff"], 0.0)
        self.assertEqual(res["evidence"]["collapsed_weight_max_abs_diff"], 0.0)
        self.assertLess(res["evidence"]["collapsed_scores_max_abs_diff"], 1e-12)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v11_silent_gene_reordering(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_11_silent_gene_reordering(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v12_invalid_normalization(self) -> None:
        res = attack_12_invalid_normalization()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v13_inconsistent_pca_rank(self) -> None:
        res = attack_13_inconsistent_pca_rank()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v14_early_stopping_or_tuning_leakage(self) -> None:
        res = attack_14_early_stopping_or_tuning_leakage()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v15_slide_only_shortcut(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_15_slide_only_shortcut(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v16_density_only_shortcut(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = attack_16_density_only_shortcut(Path(td))
            self._assert_valid_tier(res)
            self.assertFalse(res["defect_confirmed"])
            self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v17_unsupported_confirmatory_conclusions(self) -> None:
        res = attack_17_unsupported_confirmatory_conclusions()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Rejected with evidence")

    def test_v18_misleading_uncertainty_statements(self) -> None:
        res = attack_18_misleading_uncertainty_statements()
        self._assert_valid_tier(res)
        self.assertFalse(res["defect_confirmed"])
        self.assertEqual(res["tier"], "Documented scientific limitation")

    def test_all_18_vectors_summary(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            summary = run_all_adversarial_attacks(Path(td))
            self.assertEqual(summary["n_vectors"], 18)
            self.assertEqual(summary["tier_counts"]["Blocking before real modelling"], 0)
            self.assertEqual(summary["tier_counts"]["Blocking before interpretation"], 0)
            self.assertEqual(summary["confirmed_defect_vectors"], [])
            self.assertEqual(summary["tier_counts"]["Rejected with evidence"], 17)
            self.assertEqual(summary["tier_counts"]["Documented scientific limitation"], 1)


if __name__ == "__main__":
    unittest.main()
