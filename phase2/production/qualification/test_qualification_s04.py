"""Comprehensive unit tests for s04 13-method controls and protocol-equivalent qualification."""
from __future__ import annotations

import copy
import unittest

import numpy as np

from phase2.production.controls import (
    COMPOSITION_SOURCE_VERIFIED,
    EXTENDED_CONTROL_SPECS,
    METHOD_IDS,
    METHOD_IDS_S04,
    PCA_METHODS_S04,
    run_comparison_matrix,
)
from phase2.production.qualification import (
    PROTOCOL_MLP_HYPERPARAMETERS,
    SCENARIO_EXTENSIONS_S16_S18,
    build_job_spec,
    build_protocol_equivalent_synthetic_fixture,
    build_protocol_qualification_config,
    compare_qualification_runs,
    project_full_protocol_runtimes,
)
from phase2.production.types import (
    EXACT_SHARED_LEN,
    LOCKED_PANEL_LEN,
    LOCKED_PANEL_SHA256,
    panel_sha256,
)


class TestQualificationS04(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.fixture = build_protocol_equivalent_synthetic_fixture(seed=20261220, embed_dim=32)
        cls.train_4 = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
        cls.eval_2 = ("syn_ipf_d04", "syn_ctrl_d04")

    def test_protocol_equivalent_fixture_invariants(self) -> None:
        f = self.fixture
        self.assertEqual(len(f.spatial_343), LOCKED_PANEL_LEN)
        self.assertEqual(panel_sha256(f.spatial_343), LOCKED_PANEL_SHA256)
        self.assertEqual(len(f.shared_336), EXACT_SHARED_LEN)
        self.assertEqual(len(f.low_detection_54), 54)
        self.assertTrue(set(f.low_detection_54).issubset(set(f.shared_336)))

        strata = f.paired.donor_strata()
        self.assertEqual(sum(1 for g in strata.values() if g == "IPF"), 7)
        self.assertEqual(sum(1 for g in strata.values() if g == "Control"), 6)
        self.assertEqual(len(set(f.paired.sample.tolist())), 15)
        self.assertEqual(len(set(f.paired.slide.tolist())), 4)

        # Unequal tile counts across samples.
        tile_counts = [int(np.sum(f.paired.sample == s)) for s in sorted(set(f.paired.sample.tolist()))]
        self.assertGreater(max(tile_counts), min(tile_counts))

        # Explicit zero-total tiles in both IPF and Control.
        row_sums = np.sum(f.paired.Y_counts, axis=1)
        zero_ipf = int(np.sum((row_sums == 0) & (f.paired.disease_group == "IPF")))
        zero_ctrl = int(np.sum((row_sums == 0) & (f.paired.disease_group == "Control")))
        self.assertGreaterEqual(zero_ipf, 1)
        self.assertGreaterEqual(zero_ctrl, 1)

        # syn_sB19 has zero-retained VPREB3 column.
        self.assertIn("syn_sB19", f.paired.zero_retained_genes)
        self.assertIn("VPREB3", f.paired.zero_retained_genes["syn_sB19"])
        b19_mask = f.paired.sample == "syn_sB19"
        vpreb_col = f.spatial_343.index("VPREB3")
        self.assertEqual(float(np.sum(f.paired.Y_counts[b19_mask, vpreb_col])), 0.0)

        # Atlas has 6 IPF + 6 Control donors, >= 200 cells/donor, 4 lineages.
        atl_ipf = sorted(set(f.atlas.donor[f.atlas.disease_group == "IPF"].tolist()))
        atl_ctrl = sorted(set(f.atlas.donor[f.atlas.disease_group == "Control"].tolist()))
        self.assertEqual(len(atl_ipf), 6)
        self.assertEqual(len(atl_ctrl), 6)
        for d in atl_ipf + atl_ctrl:
            self.assertGreaterEqual(int(np.sum(f.atlas.donor == d)), 200)
        self.assertEqual(
            set(f.atlas.lineage.tolist()),
            {"Myeloid", "Epithelial", "Stromal", "Lymphoid"},
        )
        # Myeloid skew ~ 0.70.
        myeloid_frac = float(np.mean(f.atlas.lineage == "Myeloid"))
        self.assertGreater(myeloid_frac, 0.60)
        self.assertLess(myeloid_frac, 0.80)

    def test_13_method_matrix_dual_shuffle_and_architecture_identity(self) -> None:
        self.assertEqual(len(METHOD_IDS), 12)
        self.assertEqual(len(METHOD_IDS_S04), 13)
        self.assertEqual(len(EXTENDED_CONTROL_SPECS), 14)
        self.assertEqual(len(PCA_METHODS_S04), 5)

        kwargs = dict(
            paired=self.fixture.paired,
            train_donors=self.train_4,
            eval_donors=self.eval_2,
            atlas=self.fixture.atlas,
            target_genes=self.fixture.shared_336,
            methods=METHOD_IDS_S04,
            weighting_scheme="equal_group_donor_sample_tile",
            pca_rank=16,
            atlas_cells_per_mixture=100,
            atlas_mixtures_per_group=40,
            atlas_sampling_with_replacement=False,
            fixed_low_detection_genes=self.fixture.low_detection_54,
            model_seed=17,
            atlas_mixture_seed=29,
            control_shuffle_seed=43,
            hyperparameters=PROTOCOL_MLP_HYPERPARAMETERS,
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            composition_provenance={
                "estimator": "synthetic_image_only_v1",
                "is_synthetic": True,
                "uses_rna": False,
            },
            budget=4,
            split_fold_draw_id="qual_fold00_b4_d0",
        )
        run1 = run_comparison_matrix(**kwargs)
        run2 = run_comparison_matrix(**kwargs)

        self.assertEqual(tuple(run1.keys()), METHOD_IDS_S04)
        for mid in METHOD_IDS_S04:
            res = run1[mid]
            self.assertEqual(res.status, "completed", f"{mid} failed: {res.reason}")
            self.assertIsNotNone(res.predictions)
            self.assertTrue(np.isfinite(res.predictions).all())
            self.assertEqual(len(res.provenance["prediction_sha256"]), 64)
            # Bitwise reproducible predictions across identical runs.
            self.assertEqual(
                res.provenance["prediction_sha256"],
                run2[mid].provenance["prediction_sha256"],
            )

        # Synthetic composition provenance recorded explicitly.
        comp_prov = run1["image_cell_composition"].provenance
        self.assertTrue(comp_prov["is_synthetic"])
        self.assertEqual(comp_prov["composition_provenance"]["estimator"], "synthetic_image_only_v1")

        # All 5 PCA arms share exact common rank, architecture signature, and record basis digest.
        ranks = {run1[m].effective_rank for m in PCA_METHODS_S04}
        self.assertEqual(len(ranks), 1)
        arch_sigs = {run1[m].provenance["architecture_signature_sha256"] for m in PCA_METHODS_S04}
        self.assertEqual(len(arch_sigs), 1)
        for m in PCA_METHODS_S04:
            self.assertEqual(len(run1[m].provenance["pca_basis_sha256"]), 64)
            self.assertEqual(
                run1[m].provenance["pca_basis_sha256"],
                run2[m].provenance["pca_basis_sha256"],
            )
            self.assertEqual(run1[m].provenance["architecture_signature"]["predictor"], "mlp")
            self.assertEqual(run1[m].provenance["architecture_signature"]["hidden_layer_sizes"], [16])

        # Dual gene-shuffle distinction: identical mixture membership digest, distinct shuffle mode & perm digest.
        g_ctrl = run1["gene_shuffled_atlas_pca_global"]
        a_ctrl = run1["gene_shuffled_atlas_pca_abundance_stratified"]
        base_atlas = run1["atlas_pca"]

        self.assertEqual(g_ctrl.provenance["shuffle_mode"], "global")
        self.assertEqual(a_ctrl.provenance["shuffle_mode"], "abundance_stratified")
        self.assertEqual(a_ctrl.provenance["fixed_low_detection_count"], 54)
        self.assertEqual(
            base_atlas.provenance["atlas_mixture_sha256"],
            g_ctrl.provenance["atlas_mixture_sha256"],
        )
        self.assertEqual(
            base_atlas.provenance["atlas_mixture_sha256"],
            a_ctrl.provenance["atlas_mixture_sha256"],
        )
        self.assertNotEqual(
            g_ctrl.provenance["gene_permutation_sha256"],
            a_ctrl.provenance["gene_permutation_sha256"],
        )
        self.assertNotEqual(
            g_ctrl.provenance["pca_basis_sha256"],
            a_ctrl.provenance["pca_basis_sha256"],
        )

    def test_protocol_qualification_config_option_a_and_b(self) -> None:
        common = dict(
            code_commit="abcdef123456",
            data_manifest_sha256=self.fixture.data_manifest_sha256,
            gene_panel_sha256=self.fixture.manifest["shared_336_sha256"],
            encoder_digest="deadbeef" * 8,
        )
        with self.assertRaises(ValueError):
            build_protocol_qualification_config("option_a", **common)

        cfg_a = build_protocol_qualification_config(
            "option_a", sealed_donors=("syn_ipf_d06", "syn_ctrl_d05"), **common
        )
        cfg_b = build_protocol_qualification_config("option_b", **common)

        for cfg in (cfg_a, cfg_b):
            self.assertEqual(cfg.methods, METHOD_IDS_S04)
            self.assertEqual(cfg.pca_rank, 16)
            self.assertEqual(cfg.atlas_cells_per_mixture, 100)
            self.assertEqual(cfg.atlas_mixtures_per_group, 40)
            self.assertEqual(cfg.draws_per_fold, 5)
            self.assertEqual(cfg.budgets, (4, 8))
            self.assertEqual(cfg.weighting_scheme, "equal_group_donor_sample_tile")
            self.assertEqual(cfg.hyperparameters["pca_predictor"], "mlp")

        self.assertEqual(len(SCENARIO_EXTENSIONS_S16_S18), 3)

    def test_comparator_exact_and_tolerance_modes_and_mismatch_detection(self) -> None:
        base = {
            "prediction_digests": {"k1": "a" * 64},
            "serialized_transform_digests": {"f0": "b" * 64},
            "pca_basis_digests": {"k1": "c" * 64},
            "fitted_transform_parameters": {"k1": {"rank": 16}},
            "atlas_mixture_digests": {"k1": "d" * 64},
            "split_manifest_digest": "e" * 64,
            "exposure_ledger_digest": "f" * 64,
            "aggregated": {
                "methods_by_budget": {
                    "4": {
                        "paired_pca": {"status": "completed", "donor_weighted_pcc": 0.25},
                        "image_cell_composition": {"status": "unresolved_dependency_missing_image_only_estimator"},
                    }
                }
            },
            "claims": {
                "C1": {"synthetic_supported": True, "status_detail": None},
            },
        }
        exact_ok = compare_qualification_runs(base, copy.deepcopy(base), rtol=0.0, atol=0.0)
        self.assertTrue(exact_ok["all_match"])
        self.assertEqual(exact_ok["mode"], "bitwise_exact")
        self.assertEqual(exact_ok["method_counts_run1"]["completed"], 1)
        self.assertEqual(exact_ok["method_counts_run1"]["missing_or_unresolved"], 1)

        # Tiny float perturbation fails exact mode, passes tolerance mode.
        perturbed = copy.deepcopy(base)
        perturbed["aggregated"]["methods_by_budget"]["4"]["paired_pca"]["donor_weighted_pcc"] = 0.25 + 1e-12
        self.assertFalse(compare_qualification_runs(base, perturbed, rtol=0.0, atol=0.0)["all_match"])
        tol_ok = compare_qualification_runs(base, perturbed, rtol=1e-9, atol=1e-10)
        self.assertTrue(tol_ok["all_match"])
        self.assertEqual(tol_ok["mode"], "numerical_tolerance")

        # Digest mismatch always fails even with loose tolerance.
        bad_mix = copy.deepcopy(base)
        bad_mix["atlas_mixture_digests"]["k1"] = "0" * 64
        bad_cmp = compare_qualification_runs(base, bad_mix, rtol=1.0, atol=1.0)
        self.assertFalse(bad_cmp["all_match"])
        self.assertFalse(bad_cmp["checks"]["mixture_identities_match"])

    def test_runtime_projection_and_job_spec(self) -> None:
        proj = project_full_protocol_runtimes(5.0, n_cpus=16)
        self.assertIn("option_a_double_run", proj)
        self.assertIn("option_b_double_run", proj)
        self.assertIn("CPU-only", proj["gpu_acceleration_note"])
        self.assertEqual(proj["option_a_double_run"]["fold_draws_two_runs"], 60)
        self.assertEqual(proj["option_b_double_run"]["fold_draws_two_runs"], 70)
        spec = build_job_spec(
            data_manifest_sha256=self.fixture.data_manifest_sha256,
            gene_panel_sha256=self.fixture.manifest["shared_336_sha256"],
            projection=proj,
        )
        self.assertEqual(spec["n_methods"], 13)
        self.assertFalse(spec["real_scientific_claim_eligible"])


if __name__ == "__main__":
    unittest.main()
