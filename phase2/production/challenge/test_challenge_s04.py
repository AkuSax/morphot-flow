"""Executable unit tests for the challenge-s04 23-vector adversarial qualification suite."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from phase2.production.challenge.adversarial_s04 import (
    CHALLENGE_S04_CLASSES,
    challenge_01_max_draws_1_with_5_declared,
    challenge_02_max_folds_below_declared,
    challenge_03_missing_method_outputs,
    challenge_04_unavailable_methods_counted_successful,
    challenge_05_missing_predictions_counted_matching_hashes,
    challenge_06_required_controls_silently_skipped,
    challenge_07_invalid_scientific_claims_missing_evidence,
    challenge_08_placeholder_execution_provenance,
    challenge_09_incorrect_executing_git_revision,
    challenge_10_reopen_sealed_evaluation_after_restart,
    challenge_11_replace_expected_experiment_manifest,
    challenge_12_eval_rna_entering_training_transforms,
    challenge_13_fifth_donor_exposure_in_4_donor_run,
    challenge_14_inconsistent_gene_orders,
    challenge_15_incompatible_encoder_features,
    challenge_16_incorrect_atlas_mixture_size,
    challenge_17_unintended_paired_vs_atlas_architecture_diff,
    challenge_18_synthetic_results_misclassified_as_real,
    challenge_19_duplicate_or_misaligned_real_adapter_rows,
    challenge_20_failure_to_preserve_original_sealed_evidence,
    challenge_21_real_preflight_accidentally_reading_outcomes,
    challenge_22_graphical_annotation_coordinate_conversion_errors,
    challenge_23_unsupported_confirmatory_or_generalization_claims,
    verify_full_qualification_artifacts,
)


class TestChallengeS04Adversarial(unittest.TestCase):
    def _assert_rejected(self, res: dict) -> None:
        self.assertIn(res["tier"], CHALLENGE_S04_CLASSES)
        self.assertFalse(res["defect_confirmed"], msg=f"{res['vector_id']} failed: {res['evidence']}")
        self.assertEqual(res["tier"], "Rejected with evidence", msg=f"{res['vector_id']}: {res['evidence']}")

    def test_c01_max_draws_1_with_5_declared(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_01_max_draws_1_with_5_declared(Path(td)))

    def test_c02_max_folds_below_declared(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_02_max_folds_below_declared(Path(td)))

    def test_c03_missing_method_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_03_missing_method_outputs(Path(td)))

    def test_c04_unavailable_methods_counted_successful(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_04_unavailable_methods_counted_successful(Path(td)))

    def test_c05_missing_predictions_counted_matching_hashes(self) -> None:
        self._assert_rejected(challenge_05_missing_predictions_counted_matching_hashes())

    def test_c06_required_controls_silently_skipped(self) -> None:
        self._assert_rejected(challenge_06_required_controls_silently_skipped())

    def test_c07_invalid_scientific_claims_missing_evidence(self) -> None:
        self._assert_rejected(challenge_07_invalid_scientific_claims_missing_evidence())

    def test_c08_placeholder_execution_provenance(self) -> None:
        self._assert_rejected(challenge_08_placeholder_execution_provenance())

    def test_c09_incorrect_executing_git_revision(self) -> None:
        self._assert_rejected(challenge_09_incorrect_executing_git_revision())

    def test_c10_reopen_sealed_evaluation_after_restart(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_10_reopen_sealed_evaluation_after_restart(Path(td)))

    def test_c11_replace_expected_experiment_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_11_replace_expected_experiment_manifest(Path(td)))

    def test_c12_eval_rna_entering_training_transforms(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_12_eval_rna_entering_training_transforms(Path(td)))

    def test_c13_fifth_donor_exposure_in_4_donor_run(self) -> None:
        self._assert_rejected(challenge_13_fifth_donor_exposure_in_4_donor_run())

    def test_c14_inconsistent_gene_orders(self) -> None:
        self._assert_rejected(challenge_14_inconsistent_gene_orders())

    def test_c15_incompatible_encoder_features(self) -> None:
        self._assert_rejected(challenge_15_incompatible_encoder_features())

    def test_c16_incorrect_atlas_mixture_size(self) -> None:
        self._assert_rejected(challenge_16_incorrect_atlas_mixture_size())

    def test_c17_unintended_paired_vs_atlas_architecture_diff(self) -> None:
        self._assert_rejected(challenge_17_unintended_paired_vs_atlas_architecture_diff())

    def test_c18_synthetic_results_misclassified_as_real(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_18_synthetic_results_misclassified_as_real(Path(td)))

    def test_c19_duplicate_or_misaligned_real_adapter_rows(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_19_duplicate_or_misaligned_real_adapter_rows(Path(td)))

    def test_c20_failure_to_preserve_original_sealed_evidence(self) -> None:
        self._assert_rejected(challenge_20_failure_to_preserve_original_sealed_evidence())

    def test_c21_real_preflight_accidentally_reading_outcomes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_21_real_preflight_accidentally_reading_outcomes(Path(td)))

    def test_c22_graphical_annotation_coordinate_conversion_errors(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = challenge_22_graphical_annotation_coordinate_conversion_errors(Path(td))
            self._assert_rejected(res)
            self.assertLess(res["evidence"]["max_roundtrip_error_um"], 0.15)

    def test_c23_unsupported_confirmatory_or_generalization_claims(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self._assert_rejected(challenge_23_unsupported_confirmatory_or_generalization_claims(Path(td)))

    def test_independent_full_qualification_artifacts(self) -> None:
        audit = verify_full_qualification_artifacts()
        self.assertTrue(audit["all_verified"], msg=str(audit))


if __name__ == "__main__":
    unittest.main()
