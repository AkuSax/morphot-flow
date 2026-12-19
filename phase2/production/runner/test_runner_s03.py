"""End-to-end integration tests for MorphOT Phase 2 s03 production runner and 15 scenarios."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from phase2.production.runner import (
    SCENARIO_DEFINITIONS,
    SCIENTIFIC_CLAIMS_SCHEMA,
    run_all_15_synthetic_scenarios,
    run_integrated_synthetic_experiment,
)
from phase2.production.schedule import EvaluationIntegrityError, PersistentEvaluationController
from phase2.production.types import (
    ExperimentConfig,
    SEALED_EVALUATION_CLASSIFICATION,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


class TestIntegratedRunnerS03(unittest.TestCase):
    def test_option_a_full_lifecycle_double_run_reproducibility_and_stage4_lock(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=303, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_a",
            sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
            budgets=(4, 8),
            draws_per_fold=5,
            pca_rank=6,
            atlas_cells_per_mixture=30,
            atlas_mixtures_per_group=10,
            methods=(
                "training_mean",
                "low_level_image_density",
                "image_cell_composition",
                "frozen_embedding_ridge",
                "knn5_cosine",
                "paired_pca",
                "atlas_pca",
                "gene_shuffled_atlas_pca",
                "within_slide_permutation",
                "spatial_registration_sensitivity",
            ),
            hyperparameters={
                "ridge_alpha": 1.0,
                "mlp_hidden_layer_sizes": [16],
                "mlp_activation": "tanh",
                "mlp_alpha": 1e-4,
                "mlp_max_iter": 250,
                "knn_k": 5,
                "pca_predictor": "ridge",
                "tuning_mode": "fixed",
            },
        )
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run1 = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=root / "run1",
                run_sealed_final_check=True,
            )
            run2 = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=root / "run2",
                run_sealed_final_check=True,
            )

            # Bit-for-bit reproducibility across two independent executions
            self.assertEqual(run1["reproducibility_digest"], run2["reproducibility_digest"])
            self.assertEqual(run1["prediction_digests"], run2["prediction_digests"])
            self.assertEqual(
                run1["serialized_transform_digests"], run2["serialized_transform_digests"]
            )
            self.assertTrue(run1["aggregated"]["equal_donor_weights_verified"])
            self.assertEqual(len(run1["claims"]), len(SCIENTIFIC_CLAIMS_SCHEMA))

            # Verify sealed donors never entered development exposure
            dev_exposed = set(run1["exposure_summary"]["dev_wide_paired_donors"])
            self.assertFalse(any(d.endswith("syn_ipf_d00") or d.endswith("syn_ctrl_d00") for d in dev_exposed))

            # Verify Stage 4 descriptive classification and permanent consumption across restart
            s4_prov = run1["stage4_execution_provenance"]
            self.assertIsNotNone(s4_prov)
            assert s4_prov is not None
            self.assertEqual(s4_prov["classification"], SEALED_EVALUATION_CLASSIFICATION)
            self.assertFalse(s4_prov["statistical_confirmation"])
            self.assertFalse(s4_prov["ci_available"])

            reloaded_ctrl = PersistentEvaluationController(root / "run1" / "controller_state")
            self.assertTrue(reloaded_ctrl.sealed_consumed)
            with self.assertRaises(EvaluationIntegrityError):
                reloaded_ctrl.execute_sealed_final_check(
                    None,  # type: ignore[arg-type]
                    lambda c, y: {},
                    config=cfg,
                )

    def test_option_b_and_b19_exclusion_support(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=404, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_b",
            protocol_rule="v1_exclude_b19",
            budgets=(4, 8),
            draws_per_fold=5,
            pca_rank=6,
            atlas_cells_per_mixture=25,
            atlas_mixtures_per_group=8,
            methods=("training_mean", "paired_pca", "atlas_pca", "gene_shuffled_atlas_pca"),
            hyperparameters={
                "ridge_alpha": 1.0,
                "mlp_hidden_layer_sizes": [16],
                "mlp_activation": "tanh",
                "mlp_alpha": 1e-4,
                "mlp_max_iter": 200,
                "knn_k": 5,
                "pca_predictor": "ridge",
                "tuning_mode": "fixed",
            },
        )
        with tempfile.TemporaryDirectory() as td:
            res = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=Path(td) / "opt_b",
            )
            self.assertTrue(res["aggregated"]["equal_donor_weights_verified"])
            self.assertEqual(len(res["aggregated"]["donor_test_weight_sums"]), 13)
            self.assertIsNone(res["stage4_metrics"])
            self.assertIsNotNone(res["option_b_execution"])

    def test_all_15_prespecified_synthetic_scenarios_pass(self) -> None:
        self.assertEqual(len(SCENARIO_DEFINITIONS), 15)
        summary = run_all_15_synthetic_scenarios()
        for item in summary["scenarios"]:
            self.assertTrue(
                item["passed"],
                msg=f"Scenario {item['scenario_id']} failed: {item['metrics']}",
            )
        self.assertEqual(summary["n_passed"], 15)
        self.assertTrue(summary["all_passed"])


if __name__ == "__main__":
    unittest.main()
