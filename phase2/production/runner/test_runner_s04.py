"""Wave 2 s04 integration regression tests for runner, accounting, claims, provenance, and S16-S18."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from phase2.production.evidence import ProvenanceValidationError, is_valid_sha256_hex
from phase2.production.runner import (
    SCENARIO_DEFINITIONS_S04,
    run_integrated_synthetic_experiment,
    run_single_scenario,
)
from phase2.production.schedule import EvaluationIntegrityError, PersistentEvaluationController
from phase2.production.types import (
    ExperimentConfig,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


class TestIntegratedRunnerS04(unittest.TestCase):
    def test_finding_a_shortened_max_draws_blocked_from_freeze_and_stage4(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=411, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_a",
            sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
            budgets=(4, 8),
            draws_per_fold=5,
            pca_rank=4,
            atlas_cells_per_mixture=30,
            atlas_mixtures_per_group=10,
            methods=("training_mean", "paired_pca"),
            hyperparameters={
                "ridge_alpha": 1.0,
                "pca_predictor": "ridge",
                "knn_k": 5,
                "tuning_mode": "fixed",
            },
        )
        for max_d in (1, 2, 3, 4):
            with tempfile.TemporaryDirectory() as td:
                root = Path(td)
                res = run_integrated_synthetic_experiment(
                    paired=paired,
                    atlas=atlas,
                    config=cfg,
                    output_dir=root / f"d{max_d}",
                    max_draws=max_d,
                    run_sealed_final_check=True,
                )
                self.assertTrue(res["is_shortened"])
                self.assertEqual(res["execution_mode"], "shortened")
                self.assertFalse(res["final_evaluation_unlocked"])
                self.assertIsNone(res["stage4_metrics"])
                self.assertIsNone(res["stage4_execution_provenance"])
                self.assertEqual(res["prediction_accounting"]["requested_runs"], 6 * max_d * 2 * 2)

                # Even reloading controller from disk must reject freeze & Stage 4!
                ctrl = PersistentEvaluationController(root / f"d{max_d}" / "controller_state")
                self.assertEqual(len(ctrl.get_remaining_run_keys()), 120 - 6 * max_d * 2 * 2)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.freeze_configuration(cfg)

    def test_finding_b_prediction_digests_strictly_exclude_status_strings(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=412, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=1,
            pca_rank=4,
            atlas_cells_per_mixture=30,
            atlas_mixtures_per_group=10,
            methods=("training_mean", "image_cell_composition", "paired_pca"),
            hyperparameters={"ridge_alpha": 1.0, "pca_predictor": "ridge", "knn_k": 5, "tuning_mode": "fixed"},
        )
        with tempfile.TemporaryDirectory() as td:
            res = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=Path(td),
                max_folds=2,
                max_draws=1,
                composition_source=None,
            )
            acc = res["prediction_accounting"]
            self.assertEqual(acc["requested_runs"], 6)
            self.assertEqual(acc["successful_predictions"], 4)
            self.assertEqual(acc["valid_prediction_hashes"], 4)
            self.assertEqual(acc["missing_dependencies"], 2)
            self.assertEqual(acc["skipped_optional"], 2)
            self.assertEqual(acc["skipped_required"], 0)
            self.assertEqual(len(res["prediction_digests"]), 4)
            for v in res["prediction_digests"].values():
                self.assertTrue(is_valid_sha256_hex(v), msg=f"non-hex digest leaked: {v!r}")

    def test_finding_d_real_mode_rejects_placeholder_provenance(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=413, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=1,
            methods=("training_mean", "paired_pca"),
            code_commit="64d9a2c",
            data_manifest_sha256="synthetic-manifest-v1",
            encoder_digest="synthetic-mock-sha256-v1",
        )
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(ProvenanceValidationError):
                run_integrated_synthetic_experiment(
                    paired=paired,
                    atlas=atlas,
                    config=cfg,
                    output_dir=Path(td),
                    execution_context="real",
                    max_folds=1,
                    max_draws=1,
                )

    def test_parallel_workers_bitwise_match_sequential(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=414, n_genes_small=22))
        cfg = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=2,
            pca_rank=4,
            atlas_cells_per_mixture=30,
            atlas_mixtures_per_group=10,
            methods=("training_mean", "paired_pca", "atlas_pca"),
            hyperparameters={"ridge_alpha": 1.0, "pca_predictor": "ridge", "knn_k": 5, "tuning_mode": "fixed"},
        )
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            seq = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=root / "seq",
                max_folds=2,
                max_draws=2,
                n_workers=1,
            )
            par = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=root / "par",
                max_folds=2,
                max_draws=2,
                n_workers=2,
            )
            self.assertEqual(seq["reproducibility_digest"], par["reproducibility_digest"])
            self.assertEqual(seq["prediction_digests"], par["prediction_digests"])
            self.assertEqual(seq["exposure_ledger_digest"], par["exposure_ledger_digest"])

    def test_s16_s17_s18_protocol_extension_scenarios_pass(self) -> None:
        self.assertEqual(len(SCENARIO_DEFINITIONS_S04), 18)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            for sid in (
                "S16_dual_gene_shuffle_distinction",
                "S17_lineage_stratified_vs_myeloid_skewed_atlas",
                "S18_full_protocol_343_336_rank16_mlp",
            ):
                res = run_single_scenario(sid, root)
                self.assertTrue(res["passed"], msg=f"{sid} failed: {res['metrics']}")


if __name__ == "__main__":
    unittest.main()
