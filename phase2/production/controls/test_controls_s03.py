"""Deterministic unit tests for competitive baselines and scientific controls (controls-s03)."""
from __future__ import annotations

import unittest

import numpy as np

from phase2.design import score
from phase2.models import fit_predict
from phase2.production.controls import (
    COMPOSITION_SOURCE_VERIFIED,
    METHOD_IDS,
    PCA_METHODS,
    SCIENTIFIC_CONTROL_SPECS,
    MethodRunResult,
    permute_within_sample_rows,
    predict_frozen_embedding_mlp,
    predict_frozen_embedding_ridge,
    predict_knn5_cosine,
    predict_training_mean,
    run_comparison_matrix,
    shift_spatial_registration_rows,
    validate_composition_source,
)
from phase2.production.types import (
    PairedCohortData,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


def _small_fixture():
    spec = SyntheticFixtureSpec(
        seed=20261218,
        n_ipf_donors=4,
        n_ctrl_donors=4,
        embed_dim=12,
        n_genes_small=24,
        include_zero_total_tiles=True,
        n_atlas_ipf_donors=3,
        n_atlas_ctrl_donors=3,
        cells_per_atlas_donor=120,
    )
    return build_base_synthetic_fixture(spec)


class TestControlsS03(unittest.TestCase):
    def setUp(self) -> None:
        self.paired, self.atlas = _small_fixture()
        self.train_donors = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
        self.eval_donors = ("syn_ipf_d02", "syn_ctrl_d02")

    def test_control_specs_cover_all_12_methods_with_required_fields(self) -> None:
        self.assertEqual(len(METHOD_IDS), 12)
        self.assertEqual(len(SCIENTIFIC_CONTROL_SPECS), 12)
        self.assertEqual(tuple(SCIENTIFIC_CONTROL_SPECS.keys()), METHOD_IDS)
        required = (
            "method_id",
            "alternative_explanation_tested",
            "weakens_morphology_claim_if",
            "weakens_atlas_claim_if",
            "unsupported_interpretation",
        )
        for mid in METHOD_IDS:
            spec = SCIENTIFIC_CONTROL_SPECS[mid]
            data = spec.to_dict()
            self.assertEqual(data["method_id"], mid)
            for field in required:
                self.assertIsInstance(data[field], str)
                self.assertTrue(data[field].strip(), f"empty field {field} for {mid}")

    def test_full_12_method_matrix_with_unresolved_composition_default(self) -> None:
        paired_no_comp = PairedCohortData(
            row_id=self.paired.row_id,
            sample=self.paired.sample,
            donor=self.paired.donor,
            source=self.paired.source,
            slide=self.paired.slide,
            disease_group=self.paired.disease_group,
            genes=self.paired.genes,
            X=self.paired.X,
            Y_counts=self.paired.Y_counts,
            tile_coords_um=self.paired.tile_coords_um,
            low_level_density=self.paired.low_level_density,
            image_composition=None,
            zero_retained_genes=self.paired.zero_retained_genes,
        )
        results = run_comparison_matrix(
            paired=paired_no_comp,
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            atlas=self.atlas,
            atlas_mixtures_per_group=16,
            atlas_cells_per_mixture=60,
            pca_rank=16,
            model_seed=17,
            atlas_mixture_seed=29,
            control_shuffle_seed=43,
        )
        self.assertEqual(tuple(results.keys()), METHOD_IDS)
        for mid, res in results.items():
            self.assertIsInstance(res, MethodRunResult)
            if mid == "image_cell_composition":
                self.assertEqual(res.status, "unresolved_dependency_missing_image_only_estimator")
                self.assertIsNone(res.predictions)
                self.assertIsNone(res.mean_pcc)
            else:
                self.assertEqual(res.status, "completed", f"{mid} failed: {res.reason}")
                self.assertIsNotNone(res.predictions)
                self.assertTrue(np.isfinite(res.predictions).all())
                self.assertGreaterEqual(res.n_zero_total_train_excluded, 1)

        # Exact same common rank, predictor capacity, and seed across all 4 PCA arms.
        pca_ranks = {results[m].effective_rank for m in PCA_METHODS}
        self.assertEqual(len(pca_ranks), 1)
        common_rank = next(iter(pca_ranks))
        self.assertIsNotNone(common_rank)
        self.assertLessEqual(common_rank, 16)
        self.assertGreater(common_rank, 0)
        for m in PCA_METHODS:
            self.assertEqual(results[m].provenance["reconstruction_mean"], "mu_paired")
            self.assertEqual(results[m].hyperparameters["hidden_layer_sizes"], [16])
            self.assertEqual(results[m].hyperparameters["model_seed"], 17)
            self.assertEqual(results[m].hyperparameters["effective_rank"], common_rank)

    def test_verified_image_composition_succeeds_and_rna_derived_rejected(self) -> None:
        # Verified image-only composition runs cleanly.
        ok = run_comparison_matrix(
            paired=self.paired,
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            methods=("image_cell_composition",),
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            composition_provenance={"source_modality": "he_segmentation", "uses_rna": False},
        )
        self.assertEqual(ok["image_cell_composition"].status, "completed")
        self.assertIsNotNone(ok["image_cell_composition"].predictions)

        # Hard-reject RNA-derived or unverified sources.
        for bad_source in (None, "", "rna_deconvolution", "scRNA_reference", "unverified", "ground_truth"):
            with self.assertRaises(ValueError):
                run_comparison_matrix(
                    paired=self.paired,
                    train_donors=self.train_donors,
                    eval_donors=self.eval_donors,
                    methods=("image_cell_composition",),
                    composition_source=bad_source,
                )

        # Hard-reject RNA provenance flag even if composition_source claims verified.
        with self.assertRaises(ValueError):
            validate_composition_source(
                COMPOSITION_SOURCE_VERIFIED,
                has_composition_array=True,
                composition_provenance={"uses_eval_rna": True},
            )
        with self.assertRaises(ValueError):
            validate_composition_source(
                "rna_derived",
                has_composition_array=False,
            )

    def test_gene_shuffled_abundance_stratified_and_held_fixed_modes(self) -> None:
        low_det = tuple(self.atlas.genes[:3].tolist())
        res_strat = run_comparison_matrix(
            paired=self.paired,
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            atlas=self.atlas,
            methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca"),
            atlas_mixtures_per_group=16,
            atlas_cells_per_mixture=60,
            fixed_low_detection_genes=low_det,
            hyperparameters={
                "gene_shuffle_mode": "abundance_stratified",
                "gene_shuffle_n_strata": 3,
                "gene_shuffle_low_detection_mode": "held_fixed",
            },
        )
        ctrl = res_strat["gene_shuffled_atlas_pca"]
        self.assertEqual(ctrl.status, "completed")
        self.assertEqual(ctrl.provenance["control_type"], "abundance_stratified_gene_shuffle")
        self.assertEqual(ctrl.provenance["low_detection_mode"], "held_fixed")
        self.assertEqual(ctrl.provenance["fixed_point_count"], len(low_det))
        self.assertEqual(
            res_strat["paired_pca"].effective_rank,
            ctrl.effective_rank,
        )

    def test_knn5_cosine_zero_norm_and_tie_breaking(self) -> None:
        X_tr = np.array(
            [
                [1.0, 0.0],
                [1.0, 0.0],
                [0.0, 1.0],
                [0.0, 0.0],
            ],
            dtype=np.float64,
        )
        Y_tr = np.array(
            [
                [10.0, 0.0],
                [20.0, 0.0],
                [0.0, 30.0],
                [5.0, 5.0],
            ],
            dtype=np.float64,
        )
        # Zero-variance / zero-norm safe check using identical rows.
        X_const = np.zeros((4, 2), dtype=np.float64)
        pred_const, k_eff = predict_knn5_cosine(X_const, Y_tr, np.zeros((2, 2)), k=5)
        self.assertEqual(k_eff, 4)
        self.assertTrue(np.isfinite(pred_const).all())
        np.testing.assert_allclose(pred_const[0], Y_tr.mean(axis=0))

        # Exact k=2 retrieval and deterministic tie-breaking on identical vectors.
        X_raw = np.array([[2.0, 0.0], [2.0, 0.0], [-2.0, 0.0], [-2.0, 0.0]], dtype=np.float64)
        pred_tie, k_eff2 = predict_knn5_cosine(X_raw, Y_tr, np.array([[2.0, 0.0]]), k=2)
        self.assertEqual(k_eff2, 2)
        np.testing.assert_allclose(pred_tie[0], np.array([15.0, 0.0]))

        # Non-degenerate check on X_tr
        pred_ok, _ = predict_knn5_cosine(X_tr, Y_tr, np.array([[1.0, 0.0]]), k=5)
        self.assertTrue(np.isfinite(pred_ok).all())

    def test_within_slide_permutation_preserves_marginals_and_destroys_pairing(self) -> None:
        Y = np.arange(20, dtype=np.float64).reshape(10, 2)
        samples = np.array(["s1"] * 5 + ["s2"] * 5)
        Y_perm, perm = permute_within_sample_rows(Y, samples, seed=43)
        self.assertTrue(np.all(perm != np.arange(10)))
        np.testing.assert_allclose(Y[:5].sum(axis=0), Y_perm[:5].sum(axis=0))
        np.testing.assert_allclose(Y[5:].sum(axis=0), Y_perm[5:].sum(axis=0))
        # Different order inside each sample.
        self.assertFalse(np.array_equal(Y[:5], Y_perm[:5]))
        self.assertFalse(np.array_equal(Y[5:], Y_perm[5:]))

    def test_spatial_registration_sensitivity_boundary_flux(self) -> None:
        Y = np.array([[0.0, 10.0], [10.0, 20.0], [20.0, 30.0]], dtype=np.float64)
        samples = np.array(["s1", "s1", "s1"])
        coords = np.array([[0.0, 0.0], [54.4, 0.0], [108.8, 0.0]], dtype=np.float64)

        Y_zero, m0 = shift_spatial_registration_rows(Y, samples, tile_coords_um=coords, shift_um=0.0)
        np.testing.assert_allclose(Y_zero, Y)
        self.assertEqual(m0["flux_alpha"], 0.0)

        Y_2, m2 = shift_spatial_registration_rows(Y, samples, tile_coords_um=coords, shift_um=2.0)
        self.assertAlmostEqual(m2["flux_alpha"], 2.0 / 54.4, places=12)
        self.assertFalse(m2["uses_eval_rna"])
        np.testing.assert_allclose(Y_2[0], (1.0 - 2.0 / 54.4) * Y[0] + (2.0 / 54.4) * Y[1])

        Y_4neg, m4 = shift_spatial_registration_rows(Y, samples, tile_coords_um=coords, shift_um=-4.0)
        self.assertAlmostEqual(m4["flux_alpha"], 4.0 / 54.4, places=12)
        np.testing.assert_allclose(Y_4neg[1], (1.0 - 4.0 / 54.4) * Y[1] + (4.0 / 54.4) * Y[0])

        Y_full, mfull = shift_spatial_registration_rows(Y, samples, tile_coords_um=coords, shift_um=54.4)
        self.assertEqual(mfull["flux_alpha"], 1.0)
        np.testing.assert_allclose(Y_full[0], Y[1])

    def test_determinism_and_eval_rna_perturbation_invariance(self) -> None:
        kwargs = dict(
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            atlas=self.atlas,
            atlas_mixtures_per_group=12,
            atlas_cells_per_mixture=60,
            pca_rank=8,
            model_seed=17,
            atlas_mixture_seed=29,
            control_shuffle_seed=43,
            composition_source=COMPOSITION_SOURCE_VERIFIED,
        )
        run1 = run_comparison_matrix(paired=self.paired, **kwargs)
        run2 = run_comparison_matrix(paired=self.paired, **kwargs)

        # Build perturbed cohort where ONLY eval donors' Y_counts are massively altered.
        Y_pert = self.paired.Y_counts.copy()
        ev_mask = np.isin(self.paired.donor, list(self.eval_donors))
        Y_pert[ev_mask] = Y_pert[ev_mask] * 17.0 + 99.0
        paired_pert = PairedCohortData(
            row_id=self.paired.row_id,
            sample=self.paired.sample,
            donor=self.paired.donor,
            source=self.paired.source,
            slide=self.paired.slide,
            disease_group=self.paired.disease_group,
            genes=self.paired.genes,
            X=self.paired.X,
            Y_counts=Y_pert,
            tile_coords_um=self.paired.tile_coords_um,
            low_level_density=self.paired.low_level_density,
            image_composition=self.paired.image_composition,
            zero_retained_genes=self.paired.zero_retained_genes,
        )
        run_pert = run_comparison_matrix(paired=paired_pert, **kwargs)

        for mid in METHOD_IDS:
            self.assertEqual(run1[mid].status, "completed")
            np.testing.assert_array_equal(run1[mid].predictions, run2[mid].predictions)
            self.assertEqual(run1[mid].mean_pcc, run2[mid].mean_pcc)
            # Predictions must be bitwise invariant to evaluation RNA perturbation.
            np.testing.assert_array_equal(run1[mid].predictions, run_pert[mid].predictions)

    def test_constant_truth_and_constant_pred_scoring_semantics(self) -> None:
        # Constant prediction (training_mean) gives 0.0 PCC on variable genes.
        res = run_comparison_matrix(
            paired=self.paired,
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            methods=("training_mean",),
        )["training_mean"]
        self.assertEqual(res.mean_pcc, 0.0)
        self.assertGreater(res.n_degenerate_total, 0)

        # Direct verification of constant truth exclusion matches phase2.design.score.
        donors = np.array(["d1"] * 4)
        samples = np.array(["s1"] * 4)
        truth = np.array([[5.0, 1.0], [5.0, 2.0], [5.0, 3.0], [5.0, 4.0]])
        pred = np.array([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [4.0, 4.0]])
        sc = score(donors, samples, truth, pred)
        self.assertAlmostEqual(sc["d1"]["pcc"], 1.0, places=12)
        self.assertEqual(sc["d1"]["n_degenerate"], 1)

    def test_unweighted_baselines_match_phase2_models_fit_predict(self) -> None:
        rng = np.random.default_rng(7)
        X_tr = rng.normal(size=(20, 6))
        Y_tr = rng.normal(size=(20, 4))
        X_ev = rng.normal(size=(8, 6))

        np.testing.assert_array_equal(
            predict_training_mean(X_tr, Y_tr, X_ev, seed=17),
            fit_predict("mean", X_tr, Y_tr, X_ev, seed=17),
        )
        np.testing.assert_array_equal(
            predict_frozen_embedding_ridge(X_tr, Y_tr, X_ev, alpha=1.0, seed=17),
            fit_predict("ridge", X_tr, Y_tr, X_ev, seed=17),
        )
        np.testing.assert_array_equal(
            predict_frozen_embedding_mlp(X_tr, Y_tr, X_ev, seed=17),
            fit_predict("mlp", X_tr, Y_tr, X_ev, seed=17),
        )

    def test_donor_overlap_rejected_and_missing_optional_inputs_handled(self) -> None:
        with self.assertRaises(ValueError):
            run_comparison_matrix(
                paired=self.paired,
                train_donors=self.train_donors,
                eval_donors=("syn_ipf_d00",),
                methods=("training_mean",),
            )

        paired_sparse = PairedCohortData(
            row_id=self.paired.row_id,
            sample=self.paired.sample,
            donor=self.paired.donor,
            source=self.paired.source,
            slide=self.paired.slide,
            disease_group=self.paired.disease_group,
            genes=self.paired.genes,
            X=self.paired.X,
            Y_counts=self.paired.Y_counts,
            low_level_density=None,
            image_composition=None,
        )
        res = run_comparison_matrix(
            paired=paired_sparse,
            train_donors=self.train_donors,
            eval_donors=self.eval_donors,
            atlas=None,
            methods=("low_level_image_density", "atlas_pca", "gene_shuffled_atlas_pca", "lineage_stratified_atlas_pca"),
        )
        self.assertEqual(res["low_level_image_density"].status, "unresolved_dependency_missing_low_level_density")
        self.assertEqual(res["atlas_pca"].status, "unresolved_dependency_missing_atlas")
        self.assertEqual(res["gene_shuffled_atlas_pca"].status, "unresolved_dependency_missing_atlas")
        self.assertEqual(res["lineage_stratified_atlas_pca"].status, "unresolved_dependency_missing_atlas")


if __name__ == "__main__":
    unittest.main()
