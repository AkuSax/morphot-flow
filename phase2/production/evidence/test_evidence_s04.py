"""Unit tests for Phase 2 s04 prediction accounting, scientific claims, and provenance."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.evidence import (
    ALL_PROTOCOL_METHODS_13,
    MethodRequirementPolicy,
    PLACEHOLDER_TOKENS,
    ProvenanceValidationError,
    audit_saved_experiment_dir,
    capture_execution_provenance,
    compare_two_runs_accounting,
    default_protocol_policy,
    evaluate_scientific_claims_s04,
    is_valid_sha256_hex,
    summarize_run_accounting,
    validate_config_provenance,
    validate_execution_provenance,
)
from phase2.production.types import ExperimentConfig, sha256_hex

REPO_ROOT = Path(__file__).resolve().parents[3]


def _make_config(**overrides) -> ExperimentConfig:
    defaults = dict(
        split_scheme="option_b",
        budgets=(4, 8),
        methods=ALL_PROTOCOL_METHODS_13,
        acceptable_loss_margin_pcc=0.05,
        atlas_independence_status="documented_disjoint",
    )
    defaults.update(overrides)
    return ExperimentConfig(**defaults)


def _make_complete_accounting(methods=ALL_PROTOCOL_METHODS_13, include_composition: bool = True):
    records = []
    for m in methods:
        if m == "image_cell_composition" and not include_composition:
            records.append(
                {
                    "run_key": f"fold_00|b4|d0|{m}|s17",
                    "method_id": m,
                    "status": "unresolved_dependency_missing_image_only_estimator",
                    "reason": "missing estimator",
                    "prediction_sha256": None,
                    "per_donor": {},
                    "mean_pcc": None,
                }
            )
        else:
            records.append(
                {
                    "run_key": f"fold_00|b4|d0|{m}|s17",
                    "method_id": m,
                    "status": "completed",
                    "prediction_sha256": sha256_hex(f"pred-{m}"),
                    "per_donor": {"syn_d0": {"pcc": 0.5, "mse": 0.1}},
                    "mean_pcc": 0.5,
                    "mean_mse": 0.1,
                }
            )
    return summarize_run_accounting(records, policy=default_protocol_policy(methods))


def _make_full_aggregated(
    *,
    paired4: float = 0.40,
    paired8: float = 0.46,
    density4: float = 0.20,
    perm4: float = 0.05,
    comp4: float = 0.22,
    atlas4: float = 0.48,
    shuf_global4: float = 0.35,
    shuf_abund4: float = 0.37,
    lineage4: float = 0.44,
    ridge4: float = 0.38,
    mlp4: float = 0.39,
    knn4: float = 0.30,
    ci95_low_4v8: float = -0.02,
    n_donors: int = 10,
    comp_status: str = "completed",
    perm_status: str = "completed",
    perm_pcc: float | None = 0.05,
    external_cohort: dict | None = None,
) -> dict:
    b4 = {
        "paired_pca": {"status": "completed", "donor_weighted_pcc": paired4, "n_eligible_donors": n_donors},
        "atlas_pca": {"status": "completed", "donor_weighted_pcc": atlas4, "n_eligible_donors": n_donors},
        "low_level_image_density": {"status": "completed", "donor_weighted_pcc": density4, "n_eligible_donors": n_donors},
        "within_slide_permutation": {"status": perm_status, "donor_weighted_pcc": perm_pcc, "n_eligible_donors": n_donors},
        "image_cell_composition": {"status": comp_status, "donor_weighted_pcc": comp4 if comp_status == "completed" else None, "n_eligible_donors": n_donors if comp_status == "completed" else 0},
        "gene_shuffled_atlas_pca_global": {"status": "completed", "donor_weighted_pcc": shuf_global4, "n_eligible_donors": n_donors},
        "gene_shuffled_atlas_pca_abundance_stratified": {"status": "completed", "donor_weighted_pcc": shuf_abund4, "n_eligible_donors": n_donors},
        "lineage_stratified_atlas_pca": {"status": "completed", "donor_weighted_pcc": lineage4, "n_eligible_donors": n_donors},
        "frozen_embedding_ridge": {"status": "completed", "donor_weighted_pcc": ridge4, "n_eligible_donors": n_donors},
        "frozen_embedding_mlp": {"status": "completed", "donor_weighted_pcc": mlp4, "n_eligible_donors": n_donors},
        "knn5_cosine": {"status": "completed", "donor_weighted_pcc": knn4, "n_eligible_donors": n_donors},
        "training_mean": {"status": "completed", "donor_weighted_pcc": 0.0, "n_eligible_donors": n_donors},
        "spatial_registration_sensitivity": {"status": "completed", "donor_weighted_pcc": 0.25, "n_eligible_donors": n_donors},
    }
    b8 = {
        "paired_pca": {"status": "completed", "donor_weighted_pcc": paired8, "n_eligible_donors": n_donors},
        "atlas_pca": {"status": "completed", "donor_weighted_pcc": atlas4 + 0.04, "n_eligible_donors": n_donors},
    }
    contrasts = {
        "paired4_minus_density4": {"available": True, "mean": paired4 - density4},
        "paired4_minus_within_slide_perm4": {
            "available": perm_pcc is not None,
            "mean": None if perm_pcc is None else paired4 - perm_pcc,
        },
        "paired4_minus_composition4": {
            "available": comp_status == "completed",
            "mean": None if comp_status != "completed" else paired4 - comp4,
        },
        "atlas4_minus_paired4": {"available": True, "mean": atlas4 - paired4},
        "atlas4_minus_shuffled_global4": {"available": True, "mean": atlas4 - shuf_global4},
        "atlas4_minus_shuffled_abundance4": {"available": True, "mean": atlas4 - shuf_abund4},
        "atlas4_minus_paired8": {"available": True, "mean": atlas4 - paired8, "ci95_low": ci95_low_4v8},
        "paired8_minus_paired4": {"available": True, "mean": paired8 - paired4},
    }
    agg = {
        "methods_by_budget": {"4": b4, "8": b8},
        "contrasts": contrasts,
    }
    if external_cohort is not None:
        agg["external_cohort"] = external_cohort
    return agg


class TestAccountingS04(unittest.TestCase):
    def test_valid_sha256_hex_rejects_status_and_uppercase(self) -> None:
        good = sha256_hex("ok")
        self.assertTrue(is_valid_sha256_hex(good))
        self.assertFalse(is_valid_sha256_hex(good.upper()))
        self.assertFalse(is_valid_sha256_hex("status:unresolved_dependency_missing_image_only_estimator"))
        self.assertFalse(is_valid_sha256_hex("abc123"))
        self.assertFalse(is_valid_sha256_hex(None))

    def test_policy_rejects_overlap(self) -> None:
        with self.assertRaises(ValueError):
            MethodRequirementPolicy(
                required_methods=frozenset({"paired_pca"}),
                optional_methods=frozenset({"paired_pca"}),
            )

    def test_separates_prediction_digests_from_status_strings(self) -> None:
        arr = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64)
        records = [
            {
                "run_key": "fold_00|b4|d0|paired_pca|s17",
                "method_id": "paired_pca",
                "status": "completed",
                "predictions": arr,
                "per_donor": {"d0": {"pcc": 0.4, "mse": 0.1}},
            },
            {
                "run_key": "fold_00|b4|d0|atlas_pca|s17",
                "method_id": "atlas_pca",
                "status": "completed",
                "prediction_sha256": "status:fake_non_hex",
                "per_donor": {},
            },
            {
                "run_key": "fold_00|b4|d0|image_cell_composition|s17",
                "method_id": "image_cell_composition",
                "status": "unresolved_dependency_missing_image_only_estimator",
                "reason": "no verified estimator",
                "prediction_sha256": None,
                "per_donor": {},
            },
        ]
        summary = summarize_run_accounting(records, policy=default_protocol_policy())
        self.assertEqual(summary.requested_runs, 3)
        self.assertEqual(summary.valid_prediction_hashes, 1)
        self.assertEqual(summary.successful_predictions, 1)
        self.assertEqual(summary.completed_scoring_records, 1)
        self.assertEqual(summary.missing_dependencies, 1)
        self.assertEqual(summary.failed_runs, 1)  # malformed completed record lacking valid hash
        self.assertEqual(summary.skipped_optional, 1)
        self.assertEqual(summary.skipped_required, 1)
        self.assertEqual(list(summary.prediction_digests.keys()), ["fold_00|b4|d0|paired_pca|s17"])
        for val in summary.prediction_digests.values():
            self.assertTrue(is_valid_sha256_hex(val))

    def test_compare_two_runs_separates_reproducibility_and_completeness(self) -> None:
        def build_run(val_offset: float):
            recs = []
            for i in range(5):
                recs.append(
                    {
                        "run_key": f"fold_00|b4|d{i}|paired_pca|s17",
                        "method_id": "paired_pca",
                        "status": "completed",
                        "prediction_sha256": sha256_hex(f"p-{i}-{val_offset}"),
                        "per_donor": {"d0": {"pcc": 0.4, "mse": 0.1}},
                    }
                )
            recs.append(
                {
                    "run_key": "fold_00|b4|d0|image_cell_composition|s17",
                    "method_id": "image_cell_composition",
                    "status": "unresolved_dependency_missing_image_only_estimator",
                    "prediction_sha256": None,
                    "per_donor": {},
                }
            )
            return summarize_run_accounting(recs, policy=default_protocol_policy())

        r1 = build_run(0.0)
        r2 = build_run(0.0)
        cmp = compare_two_runs_accounting(r1, r2)
        repro = cmp["reproducibility"]
        comp = cmp["experimental_completeness"]

        # Only the 5 valid prediction hashes count as matching predictions; the 1 missing status does NOT!
        self.assertEqual(repro["matching_valid_prediction_hashes"], 5)
        self.assertEqual(repro["total_valid_prediction_hashes_union"], 5)
        self.assertEqual(repro["prediction_hash_match_rate"], 1.0)
        self.assertEqual(repro["status_parity_matches"], 6)
        self.assertEqual(repro["status_parity_total"], 6)
        self.assertEqual(repro["status_only_entries_excluded_from_prediction_match"], 1)
        self.assertTrue(comp["both_complete_required"])
        self.assertFalse(comp["both_fully_complete"])
        self.assertAlmostEqual(comp["run1"]["overall_completion_rate"], 5 / 6)

    def test_audit_saved_experiment_dir_synthetic_540_plus_60_fixture(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            arts = root / "artifacts"
            arts.mkdir()
            reported_digests = {}
            for i in range(540):
                rk = f"fold_00|b4|d{i}|paired_pca|s17"
                h = sha256_hex(f"art-{i}")
                reported_digests[rk] = h
                (arts / f"a_{i:04d}.json").write_text(
                    json.dumps(
                        {
                            "run_key": rk,
                            "method_id": "paired_pca",
                            "status": "completed",
                            "prediction_sha256": h,
                            "per_donor": {"d0": {"pcc": 0.4, "mse": 0.1}},
                            "mean_pcc": 0.4,
                        }
                    ),
                    encoding="utf-8",
                )
            for i in range(60):
                rk = f"fold_00|b4|d{i}|image_cell_composition|s17"
                st = "unresolved_dependency_missing_image_only_estimator"
                reported_digests[rk] = f"status:{st}"
                (arts / f"m_{i:04d}.json").write_text(
                    json.dumps(
                        {
                            "run_key": rk,
                            "method_id": "image_cell_composition",
                            "status": st,
                            "reason": "missing image-only estimator",
                            "prediction_sha256": None,
                            "per_donor": {},
                            "mean_pcc": None,
                        }
                    ),
                    encoding="utf-8",
                )
            (root / "experiment_result.json").write_text(
                json.dumps(
                    {
                        "reproducibility_digest": sha256_hex("repro"),
                        "config_digest": sha256_hex("cfg"),
                        "config": {"methods": ["paired_pca", "image_cell_composition"]},
                        "prediction_digests": reported_digests,
                    }
                ),
                encoding="utf-8",
            )
            audit = audit_saved_experiment_dir(root)
            self.assertEqual(audit["requested_method_runs"], 600)
            self.assertEqual(audit["successful_predictions"], 540)
            self.assertEqual(audit["valid_prediction_hashes"], 540)
            self.assertEqual(audit["missing_dependencies"], 60)
            self.assertEqual(audit["failed_runs"], 0)
            self.assertEqual(audit["skipped_optional"], 60)
            self.assertEqual(audit["skipped_required"], 0)
            self.assertEqual(audit["completed_scoring_records"], 540)
            rec = audit["reported_prediction_digests_reconciliation"]
            self.assertEqual(rec["reported_total_entries"], 600)
            self.assertEqual(rec["valid_64hex_prediction_hashes"], 540)
            self.assertEqual(rec["non_hash_status_strings_total"], 60)
            self.assertTrue(rec["matches_artifact_valid_hashes"])

    def test_audit_live_s03_integration_if_present(self) -> None:
        r1 = REPO_ROOT / "local" / "phase2" / "s03-integration" / "run1"
        r2 = REPO_ROOT / "local" / "phase2" / "s03-integration" / "run2"
        if not (r1.is_dir() and r2.is_dir()):
            self.skipTest("historical s03-integration dirs not present")
        a1 = audit_saved_experiment_dir(r1)
        a2 = audit_saved_experiment_dir(r2)
        for a in (a1, a2):
            self.assertEqual(a["requested_method_runs"], 600)
            self.assertEqual(a["successful_predictions"], 540)
            self.assertEqual(a["valid_prediction_hashes"], 540)
            self.assertEqual(a["missing_dependencies"], 60)
            self.assertEqual(a["failed_runs"], 0)
            self.assertEqual(a["skipped_optional"], 60)
            self.assertEqual(a["skipped_required"], 0)
            self.assertEqual(a["completed_scoring_records"], 540)


class TestClaimsS04(unittest.TestCase):
    def test_synthetic_context_never_eligible_for_real_claims(self) -> None:
        cfg = _make_config()
        agg = _make_full_aggregated()
        acc = _make_complete_accounting()
        claims = evaluate_scientific_claims_s04(
            agg,
            acc,
            cfg,
            execution_context="synthetic",
            composition_provenance={"composition_source": "image_only_verified", "estimator": "image_only_v1"},
            external_cohort_evaluated=True,
        )
        for cid, entry in claims.items():
            self.assertFalse(entry["real_scientific_claim_eligible"], msg=cid)
            self.assertEqual(entry["real_claim_block_reason"], "synthetic_evidence_not_biological_claim")

    def test_c1_blocks_when_perm_is_none_or_density_missing(self) -> None:
        cfg = _make_config()
        acc = _make_complete_accounting()
        agg_perm_none = _make_full_aggregated(perm_pcc=None, perm_status="missing")
        c1 = evaluate_scientific_claims_s04(agg_perm_none, acc, cfg, execution_context="real")["C1_morphology_beyond_density"]
        self.assertFalse(c1["real_scientific_claim_eligible"])
        self.assertIn("within_slide_permutation", c1["missing_required_controls"])

        agg_ok = _make_full_aggregated()
        c1_ok = evaluate_scientific_claims_s04(agg_ok, acc, cfg, execution_context="real")["C1_morphology_beyond_density"]
        self.assertTrue(c1_ok["real_scientific_claim_eligible"])

    def test_c2_rejects_missing_synthetic_and_rna_composition_in_real_mode(self) -> None:
        cfg = _make_config()
        agg = _make_full_aggregated()
        acc = _make_complete_accounting()

        # Synthetic flag rejected
        c2_syn = evaluate_scientific_claims_s04(
            agg, acc, cfg, execution_context="real",
            composition_provenance={"composition_source": "image_only_verified", "is_synthetic": True},
        )["C2_morphology_beyond_composition"]
        self.assertFalse(c2_syn["real_scientific_claim_eligible"])

        # RNA-derived rejected
        c2_rna = evaluate_scientific_claims_s04(
            agg, acc, cfg, execution_context="real",
            composition_provenance={"composition_source": "image_only_verified", "uses_rna": True},
        )["C2_morphology_beyond_composition"]
        self.assertFalse(c2_rna["real_scientific_claim_eligible"])

        # Synthetic estimator name rejected
        c2_name = evaluate_scientific_claims_s04(
            agg, acc, cfg, execution_context="real",
            composition_provenance={"composition_source": "image_only_verified", "estimator": "synthetic_image_only_v1"},
        )["C2_morphology_beyond_composition"]
        self.assertFalse(c2_name["real_scientific_claim_eligible"])

        # Missing estimator blocked
        agg_miss = _make_full_aggregated(comp_status="unresolved_dependency_missing_image_only_estimator")
        c2_miss = evaluate_scientific_claims_s04(
            agg_miss, _make_complete_accounting(include_composition=False), cfg, execution_context="real",
            composition_provenance={"composition_source": "image_only_verified", "estimator": "verified_he_cellseg"},
        )["C2_morphology_beyond_composition"]
        self.assertFalse(c2_miss["real_scientific_claim_eligible"])
        self.assertIn("image_cell_composition", c2_miss["missing_required_controls"])

        # Verified image-only passes
        c2_ok = evaluate_scientific_claims_s04(
            agg, acc, cfg, execution_context="real",
            composition_provenance={"composition_source": "image_only_verified", "estimator": "verified_he_cellseg", "uses_rna": False, "is_synthetic": False},
        )["C2_morphology_beyond_composition"]
        self.assertTrue(c2_ok["real_scientific_claim_eligible"])

    def test_c3_requires_shuffles_and_beats_best_direct_baseline(self) -> None:
        cfg = _make_config()
        acc = _make_complete_accounting()

        # Losing to MLP direct baseline blocks C3
        agg_lose_mlp = _make_full_aggregated(atlas4=0.45, mlp4=0.46)
        c3_lose = evaluate_scientific_claims_s04(agg_lose_mlp, acc, cfg, execution_context="real")["C3_atlas_improves_fixed_budget"]
        self.assertFalse(c3_lose["real_scientific_claim_eligible"])
        self.assertEqual(c3_lose["best_direct_baseline"], "frozen_embedding_mlp")

        # Missing abundance-stratified shuffle blocks C3
        agg_no_shuf = _make_full_aggregated()
        del agg_no_shuf["methods_by_budget"]["4"]["gene_shuffled_atlas_pca_abundance_stratified"]
        c3_no_shuf = evaluate_scientific_claims_s04(agg_no_shuf, acc, cfg, execution_context="real")["C3_atlas_improves_fixed_budget"]
        self.assertFalse(c3_no_shuf["real_scientific_claim_eligible"])
        self.assertIn("gene_shuffled_atlas_pca_abundance_stratified", c3_no_shuf["missing_required_controls"])

        # Full winning case passes
        agg_ok = _make_full_aggregated()
        c3_ok = evaluate_scientific_claims_s04(agg_ok, acc, cfg, execution_context="real")["C3_atlas_improves_fixed_budget"]
        self.assertTrue(c3_ok["real_scientific_claim_eligible"])
        self.assertTrue(c3_ok["lineage_stratified_sensitivity_available"])

    def test_c4_and_c5_guards(self) -> None:
        acc = _make_complete_accounting()
        agg = _make_full_aggregated()

        # Missing margin blocks C4
        c4_nomargin = evaluate_scientific_claims_s04(
            agg, acc, _make_config(acceptable_loss_margin_pcc=None), execution_context="real"
        )["C4_four_atlas_approaches_eight_paired"]
        self.assertFalse(c4_nomargin["real_scientific_claim_eligible"])

        # Flat slope blocks C4
        c4_flat = evaluate_scientific_claims_s04(
            _make_full_aggregated(paired4=0.40, paired8=0.40), acc, _make_config(), execution_context="real"
        )["C4_four_atlas_approaches_eight_paired"]
        self.assertFalse(c4_flat["real_scientific_claim_eligible"])

        # Passing C4, but C5 requires >= 3 budgets
        claims_2b = evaluate_scientific_claims_s04(agg, acc, _make_config(budgets=(4, 8)), execution_context="real")
        self.assertTrue(claims_2b["C4_four_atlas_approaches_eight_paired"]["real_scientific_claim_eligible"])
        self.assertFalse(claims_2b["C5_atlas_reduces_label_requirements"]["real_scientific_claim_eligible"])
        self.assertTrue(claims_2b["C5_atlas_reduces_label_requirements"]["exploratory_only_in_b1"])

        # With 3 monotonic budgets, C5 meets criteria (still exploratory_only_in_b1=True)
        agg_3b = _make_full_aggregated()
        agg_3b["methods_by_budget"]["2"] = {"paired_pca": {"status": "completed", "donor_weighted_pcc": 0.30, "n_eligible_donors": 10}}
        claims_3b = evaluate_scientific_claims_s04(agg_3b, acc, _make_config(budgets=(2, 4, 8)), execution_context="real")
        self.assertTrue(claims_3b["C5_atlas_reduces_label_requirements"]["real_scientific_claim_eligible"])
        self.assertTrue(claims_3b["C5_atlas_reduces_label_requirements"]["exploratory_only_in_b1"])

    def test_c6_never_passes_on_label_alone_and_c7_needs_evidence(self) -> None:
        cfg = _make_config(atlas_independence_status="documented_disjoint")
        acc = _make_complete_accounting()

        # Label alone with negative/zero held-out PCC fails C6
        agg_bad_pred = _make_full_aggregated(atlas4=-0.05)
        c6_bad = evaluate_scientific_claims_s04(agg_bad_pred, acc, cfg, execution_context="real")["C6_generalizes_to_independent_donors"]
        self.assertFalse(c6_bad["real_scientific_claim_eligible"])

        # Bare external_cohort_evaluated=True without predictive block fails C7
        c7_bare = evaluate_scientific_claims_s04(
            _make_full_aggregated(), acc, cfg, execution_context="real", external_cohort_evaluated=True
        )["C7_generalizes_to_independent_cohort"]
        self.assertFalse(c7_bare["real_scientific_claim_eligible"])

        # With positive external evidence, C7 passes
        c7_ok = evaluate_scientific_claims_s04(
            _make_full_aggregated(external_cohort={"n_eligible_donors": 5, "atlas_pca_pcc": 0.35, "delta_pcc": 0.05}),
            acc, cfg, execution_context="real", external_cohort_evaluated=True,
        )["C7_generalizes_to_independent_cohort"]
        self.assertTrue(c7_ok["real_scientific_claim_eligible"])


class TestProvenanceS04(unittest.TestCase):
    def _live_real_prov(self) -> dict:
        cfg_d = sha256_hex("cfg-v1")
        return capture_execution_provenance(
            REPO_ROOT,
            execution_context="real",
            data_manifest_sha256=sha256_hex("manifest-v1"),
            gene_panel_sha256=sha256_hex("panel-v1"),
            encoder_name="midnight-12k-frozen",
            encoder_digest=sha256_hex("encoder-v1"),
            config_digest=cfg_d,
            fitted_transform_digests={"fold_00": sha256_hex("tf-0")},
        )

    def test_capture_and_validate_live_provenance(self) -> None:
        prov = self._live_real_prov()
        self.assertEqual(len(prov["git_commit"]), 40)
        self.assertTrue(is_valid_sha256_hex(prov["production_source_sha256"]))
        self.assertIn("python", prov["dependency_versions"])
        self.assertIn("platform", prov["environment"])
        res = validate_execution_provenance(
            prov,
            repo_root=REPO_ROOT,
            execution_context="real",
            expected_config_digest=prov["config_digest"],
        )
        self.assertTrue(res["valid"])

    def test_rejects_placeholder_tokens_stale_commit_and_bad_digest(self) -> None:
        prov = self._live_real_prov()

        for tok in ("64d9a2c", "synthetic-manifest-v1", "synthetic-mock-sha256-v1", "placeholder", "mock", "dummy", "tbd", "unknown"):
            self.assertIn(tok, PLACEHOLDER_TOKENS)

        bad_manifest = dict(prov, data_manifest_sha256="synthetic-manifest-v1")
        with self.assertRaises(ProvenanceValidationError):
            validate_execution_provenance(bad_manifest, execution_context="real")

        bad_encoder = dict(prov, encoder_digest="synthetic-mock-sha256-v1")
        with self.assertRaises(ProvenanceValidationError):
            validate_execution_provenance(bad_encoder, execution_context="real")

        stale_commit = dict(prov, git_commit="0" * 40)
        with self.assertRaises(ProvenanceValidationError):
            validate_execution_provenance(stale_commit, repo_root=REPO_ROOT, execution_context="real")

        bad_cfg_digest = dict(prov, config_digest=sha256_hex("other"))
        with self.assertRaises(ProvenanceValidationError):
            validate_execution_provenance(
                bad_cfg_digest,
                execution_context="real",
                expected_config_digest=prov["config_digest"],
            )

        incomplete = {"execution_context": "real"}
        res_inc = validate_execution_provenance(incomplete, execution_context="real", strict=False)
        self.assertFalse(res_inc["valid"])
        self.assertGreater(len(res_inc["errors"]), 0)

    def test_validate_config_provenance_rejects_defaults_in_real_mode(self) -> None:
        cfg_default = ExperimentConfig(split_scheme="option_b")
        with self.assertRaises(ProvenanceValidationError):
            validate_config_provenance(cfg_default, repo_root=REPO_ROOT, execution_context="real")

        prov = self._live_real_prov()
        cfg_real = ExperimentConfig(
            split_scheme="option_b",
            code_commit=prov["git_commit"],
            data_manifest_sha256=prov["data_manifest_sha256"],
            gene_panel_sha256=prov["gene_panel_sha256"],
            encoder_name="midnight-12k-frozen",
            encoder_digest=prov["encoder_digest"],
        )
        res = validate_config_provenance(cfg_real, repo_root=REPO_ROOT, execution_context="real")
        self.assertTrue(res["valid"])


if __name__ == "__main__":
    unittest.main()
