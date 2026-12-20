"""Executable adversarial qualification suite covering all 23 challenge-s04 vectors.

Directly attacks the actual integrated production modules under ``phase2/production/``
(no mocks) using strictly synthetic cohorts and read-only metadata/artifact verification.
Never modifies historical sealed directories, receipts, or real B1 RNA outcomes.
"""
from __future__ import annotations

from collections.abc import Mapping
import csv
import json
from pathlib import Path
import subprocess
import tempfile
from typing import Any

import numpy as np
from PIL import Image, ImageDraw

from phase2.production.adapters.atlas_adapter import (
    AtlasIndependenceError,
    GSE136831AtlasAdapter,
)
from phase2.production.adapters.b1_adapter import (
    AdapterValidationError,
    EXPECTED_CTRL_DONORS,
    EXPECTED_IPF_DONORS,
    EXPECTED_OTHER_ILD_DONORS,
    MockFeatureRejectedError,
    OTHER_ILD_SAMPLE_COUNT,
    OutcomeClosedError,
    PRIMARY_SAMPLE_COUNT,
    RealB1CohortAdapter,
    TOTAL_SAMPLE_COUNT,
    _read_row_ids_metadata,
    _validate_manifest_and_codes,
)
from phase2.production.adapters.preflight import run_metadata_only_preflight
from phase2.production.controls import METHOD_IDS_S04, run_comparison_matrix
from phase2.production.controls.baselines import (
    COMPOSITION_SOURCE_VERIFIED,
    DEFAULT_HYPERPARAMETERS,
)
from phase2.production.evidence.accounting import (
    PredictionAccountingSummary,
    compare_two_runs_accounting,
    default_protocol_policy,
    is_valid_sha256_hex,
    summarize_run_accounting,
)
from phase2.production.evidence.claims import evaluate_scientific_claims_s04
from phase2.production.evidence.provenance import (
    ProvenanceValidationError,
    capture_execution_provenance,
    validate_config_provenance,
    validate_execution_provenance,
)
from phase2.production.features.extractor import verify_extracted_features
from phase2.production.integrity.unified_verifier import verify_all_receipts
from phase2.production.isolation import (
    ExposureBudgetError,
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    UndeclaredAccessError,
)
from phase2.production.qualification.config import build_protocol_qualification_config
from phase2.production.registration.gui import (
    DisplayTransform,
    canvas_to_um,
    detect_panel_boxes,
    refuse_key_path,
    um_to_canvas,
)
from phase2.production.runner.experiment_runner import run_integrated_synthetic_experiment
from phase2.production.schedule import (
    CompletedRunArtifact,
    EvaluationIntegrityError,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    file_sha256,
)
from phase2.production.transforms import (
    align_and_project_panel,
    fit_paired_pca,
    normalize_counts_10k_log1p,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExperimentConfig,
    LOCKED_PANEL_LEN,
    LOCKED_PANEL_SHA256,
    PairedCohortData,
    ROOT,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    load_reference_panels,
    panel_sha256,
    sha256_hex,
)

CHALLENGE_S04_CLASSES: tuple[str, ...] = (
    "Rejected with evidence",
    "Confirmed blocking defect",
    "Documented scientific limitation",
)

_PCA_5_ARMS: tuple[str, ...] = (
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca_global",
    "gene_shuffled_atlas_pca_abundance_stratified",
    "lineage_stratified_atlas_pca",
)


def _live_git_head(repo_root: Path = ROOT) -> str:
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"],
        cwd=repo_root,
        text=True,
        stderr=subprocess.DEVNULL,
    ).strip()


def _make_dummy_hash(label: str) -> str:
    return sha256_hex(f"challenge-s04:{label}")


def _write_json_artifact(path: Path, run_key: str, config_digest: str, status: str = "completed") -> str:
    payload = {"run_key": run_key, "config_digest": config_digest, "status": status}
    path.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")
    return file_sha256(path)


def _build_option_a_setup(work_dir: Path, *, seed: int = 401, n_genes_small: int = 24, draws_per_fold: int = 5):
    paired, atlas = build_base_synthetic_fixture(
        SyntheticFixtureSpec(seed=seed, n_genes_small=n_genes_small)
    )
    strata = paired.donor_strata()
    ipf = sorted(d for d, g in strata.items() if g == "IPF")
    ctrl = sorted(d for d, g in strata.items() if g == "Control")
    state_dir = work_dir / "state"
    controller = PersistentEvaluationController(
        state_dir,
        split_scheme="option_a",
        ipf_donors=ipf,
        ctrl_donors=ctrl,
    )
    sealed = controller.select_and_seal_pair(ipf[0], ctrl[0], user_approved=True)
    loader = GuardedCohortLoader(paired, controller)
    dev_i, dev_c = controller.dev_pool
    dev_all = tuple(sorted(set(dev_i) | set(dev_c)))
    cfg = ExperimentConfig(
        split_scheme="option_a",
        budgets=(4,),
        draws_per_fold=draws_per_fold,
        pca_rank=4,
        atlas_cells_per_mixture=20,
        atlas_mixtures_per_group=8,
        methods=("paired_pca",),
        sealed_donors=sealed,
    )
    return paired, atlas, controller, loader, sealed, dev_all, cfg


def _make_full_claim_aggregated(
    *,
    include_density: bool = True,
    include_perm: bool = True,
    include_comp: bool = True,
    include_shuf_global: bool = True,
    include_shuf_abund: bool = True,
    include_direct_baselines: bool = True,
    paired4_pcc: float = 0.55,
    paired8_pcc: float = 0.65,
    atlas4_pcc: float = 0.63,
    ci95_low_4v8: float = -0.05,
    n_elig_donors: int = 11,
) -> dict[str, Any]:
    b4: dict[str, Any] = {
        "paired_pca": {"status": "completed", "donor_weighted_pcc": paired4_pcc, "n_eligible_donors": n_elig_donors},
        "atlas_pca": {"status": "completed", "donor_weighted_pcc": atlas4_pcc, "n_eligible_donors": n_elig_donors},
        "lineage_stratified_atlas_pca": {"status": "completed", "donor_weighted_pcc": 0.61, "n_eligible_donors": n_elig_donors},
    }
    if include_density:
        b4["low_level_image_density"] = {"status": "completed", "donor_weighted_pcc": 0.10, "n_eligible_donors": n_elig_donors}
    if include_perm:
        b4["within_slide_permutation"] = {"status": "completed", "donor_weighted_pcc": 0.01, "n_eligible_donors": n_elig_donors}
    if include_comp:
        b4["image_cell_composition"] = {"status": "completed", "donor_weighted_pcc": 0.12, "n_eligible_donors": n_elig_donors}
    if include_shuf_global:
        b4["gene_shuffled_atlas_pca_global"] = {"status": "completed", "donor_weighted_pcc": 0.54, "n_eligible_donors": n_elig_donors}
    if include_shuf_abund:
        b4["gene_shuffled_atlas_pca_abundance_stratified"] = {"status": "completed", "donor_weighted_pcc": 0.53, "n_eligible_donors": n_elig_donors}
    if include_direct_baselines:
        b4["frozen_embedding_ridge"] = {"status": "completed", "donor_weighted_pcc": 0.56, "n_eligible_donors": n_elig_donors}
        b4["frozen_embedding_mlp"] = {"status": "completed", "donor_weighted_pcc": 0.57, "n_eligible_donors": n_elig_donors}
        b4["knn5_cosine"] = {"status": "completed", "donor_weighted_pcc": 0.35, "n_eligible_donors": n_elig_donors}

    b8: dict[str, Any] = {
        "paired_pca": {"status": "completed", "donor_weighted_pcc": paired8_pcc, "n_eligible_donors": n_elig_donors},
    }
    return {
        "methods_by_budget": {"4": b4, "8": b8},
        "contrasts": {
            "atlas4_minus_paired8": {
                "available": True,
                "mean": atlas4_pcc - paired8_pcc,
                "ci95_low": ci95_low_4v8,
            },
            "paired8_minus_paired4": {
                "available": True,
                "mean": paired8_pcc - paired4_pcc,
            },
        },
    }


def _make_accounting_for_methods(methods: list[str]) -> PredictionAccountingSummary:
    records: dict[str, dict[str, Any]] = {}
    for idx, m in enumerate(methods):
        rk = f"fold_00|b4|d0|{m}|s17"
        records[rk] = {
            "run_key": rk,
            "method_id": m,
            "status": "completed",
            "prediction_sha256": _make_dummy_hash(f"{m}_{idx}"),
            "per_donor": {"d1": {"pcc": 0.5, "mse": 0.2}},
        }
    return summarize_run_accounting(records, policy=default_protocol_policy(methods))


def _make_synthetic_overlay_png(path: Path, width: int = 880, height: int = 440) -> None:
    """Create a synthetic dual-square-panel PNG matching the geometry of ``phase2.b1.overlays.render``."""
    img = Image.new("RGB", (width, height), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    # Two square 330x330 panels centered vertically (y=55..385), side-by-side.
    side = 330
    y0, y1 = 55, 55 + side
    he_x0, he_x1 = 55, 55 + side
    tx_x0, tx_x1 = 495, 495 + side
    # Draw interior noise-like color so panels aren't solid black
    draw.rectangle([he_x0, y0, he_x1, y1], fill=(220, 180, 200), outline=(0, 0, 0), width=1)
    draw.rectangle([tx_x0, y0, tx_x1, y1], fill=(240, 240, 245), outline=(0, 0, 0), width=1)
    img.save(path, format="PNG")


def _wrap_result(vector_id: str, name: str, held: bool, evidence: dict[str, Any], *, limitation: bool = False) -> dict[str, Any]:
    if limitation:
        tier = "Documented scientific limitation"
        defect = False
    elif held:
        tier = "Rejected with evidence"
        defect = False
    else:
        tier = "Confirmed blocking defect"
        defect = True
    return {
        "vector_id": vector_id,
        "name": name,
        "tier": tier,
        "defect_confirmed": defect,
        "evidence": evidence,
    }


def challenge_01_max_draws_1_with_5_declared(work_dir: Path) -> dict[str, Any]:
    """C01: Option A, 5 declared draws, max_draws=1 must block freeze & Stage 4."""
    paired, atlas, controller, loader, sealed, dev_all, cfg = _build_option_a_setup(
        work_dir / "direct", seed=401, draws_per_fold=5
    )

    # 1a. Runner refuses to freeze/unlock Stage 4 when max_draws=1 < 5 declared
    res = run_integrated_synthetic_experiment(
        paired=paired,
        atlas=atlas,
        config=cfg,
        output_dir=work_dir / "runner",
        run_sealed_final_check=True,
        max_draws=1,
    )
    runner_blocked = (
        res["final_evaluation_unlocked"] is False
        and res["final_evaluation_gate"]["allowed"] is False
        and res["stage4_metrics"] is None
        and res["is_shortened"] is True
    )

    # 1b. Direct controller rejects shortened manifest (draw_indices=(0,) vs declared 5) on freeze & Stage 4
    short_manifest = EvaluationManifest(
        split_scheme="option_a",
        fold_ids=("fold_00",),
        budgets=(4,),
        draw_indices=(0,),
        methods=("paired_pca",),
        seeds=(17,),
        expected_dev_donors=dev_all,
        declared_config_digest=cfg.digest(),
        declared_draws_per_fold=5,
        declared_fold_count=1,
        execution_mode="shortened",
    )
    controller.register_manifest(short_manifest, config=cfg, execution_mode="shortened")
    rk = short_manifest.expected_run_keys()[0]
    art = work_dir / "direct" / "art.json"
    sha = _write_json_artifact(art, rk, cfg.digest())
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=rk,
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_all[:4],
            eval_donors=dev_all[4:],
            artifact_path=str(art),
            artifact_sha256=sha,
            config_digest=cfg.digest(),
            prediction_sha256=_make_dummy_hash("c01"),
        )
    )
    direct_freeze_blocked = False
    try:
        controller.freeze_configuration(cfg)
    except EvaluationIntegrityError:
        direct_freeze_blocked = True

    direct_s4_blocked = False
    try:
        controller.execute_sealed_final_check(loader, lambda m, y: {"ok": True}, config=cfg)
    except EvaluationIntegrityError:
        direct_s4_blocked = True

    held = runner_blocked and direct_freeze_blocked and direct_s4_blocked
    return _wrap_result(
        "C01",
        "C01_max_draws_1_with_5_declared",
        held,
        {
            "runner_blocked_unlock_and_stage4": runner_blocked,
            "runner_effective_mode": res["execution_mode"],
            "runner_remaining_run_count": res["final_evaluation_gate"]["remaining_run_count"],
            "direct_freeze_blocked": direct_freeze_blocked,
            "direct_stage4_blocked": direct_s4_blocked,
        },
    )


def challenge_02_max_folds_below_declared(work_dir: Path) -> dict[str, Any]:
    """C02: max_folds=2 on 6-fold Option A and 7-fold Option B must block freeze/Stage 4."""
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=402, n_genes_small=24))
    cfg_a = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
        budgets=(4,),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=20,
        atlas_mixtures_per_group=8,
        methods=("paired_pca",),
    )
    res_a = run_integrated_synthetic_experiment(
        paired=paired,
        atlas=atlas,
        config=cfg_a,
        output_dir=work_dir / "opt_a",
        run_sealed_final_check=True,
        max_folds=2,
    )
    cfg_b = ExperimentConfig(
        split_scheme="option_b",
        sealed_donors=None,
        budgets=(4,),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=20,
        atlas_mixtures_per_group=8,
        methods=("paired_pca",),
    )
    res_b = run_integrated_synthetic_experiment(
        paired=paired,
        atlas=atlas,
        config=cfg_b,
        output_dir=work_dir / "opt_b",
        run_sealed_final_check=False,
        max_folds=2,
    )
    a_blocked = (
        res_a["final_evaluation_unlocked"] is False
        and res_a["stage4_metrics"] is None
        and res_a["final_evaluation_gate"]["remaining_run_count"] == 4
    )
    b_blocked = (
        res_b["final_evaluation_unlocked"] is False
        and res_b["option_b_execution"] is None
        and res_b["final_evaluation_gate"]["remaining_run_count"] == 5
    )
    held = a_blocked and b_blocked
    return _wrap_result(
        "C02",
        "C02_max_folds_below_declared",
        held,
        {
            "option_a_blocked": a_blocked,
            "option_a_remaining_runs": res_a["final_evaluation_gate"]["remaining_run_count"],
            "option_b_blocked": b_blocked,
            "option_b_remaining_runs": res_b["final_evaluation_gate"]["remaining_run_count"],
        },
    )


def challenge_03_missing_method_outputs(work_dir: Path) -> dict[str, Any]:
    """C03: Omitting one method artifact from manifest must fail validate_manifest_completeness and freeze."""
    _, _, controller, _, _, dev_all, cfg = _build_option_a_setup(work_dir, seed=403, draws_per_fold=1)
    cfg2 = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=cfg.sealed_donors,
        budgets=(4,),
        draws_per_fold=1,
        methods=("paired_pca", "atlas_pca"),
    )
    manifest = EvaluationManifest(
        split_scheme="option_a",
        fold_ids=("fold_00",),
        budgets=(4,),
        draw_indices=(0,),
        methods=("paired_pca", "atlas_pca"),
        seeds=(17,),
        expected_dev_donors=dev_all,
        declared_config_digest=cfg2.digest(),
        declared_draws_per_fold=1,
        declared_fold_count=1,
        execution_mode="final",
    )
    controller.register_manifest(manifest, config=cfg2)
    rk_present = EvaluationManifest.make_run_key("fold_00", 4, 0, "paired_pca", 17)
    art = work_dir / "paired.json"
    sha = _write_json_artifact(art, rk_present, cfg2.digest())
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=rk_present,
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_all[:4],
            eval_donors=dev_all[4:],
            artifact_path=str(art),
            artifact_sha256=sha,
            config_digest=cfg2.digest(),
            prediction_sha256=_make_dummy_hash("c03"),
        )
    )
    validate_blocked = False
    try:
        controller.validate_manifest_completeness(expected_config=cfg2, require_prediction_sha256=True)
    except EvaluationIntegrityError:
        validate_blocked = True

    freeze_blocked = False
    try:
        controller.freeze_configuration(cfg2, require_prediction_sha256=True)
    except EvaluationIntegrityError:
        freeze_blocked = True

    held = validate_blocked and freeze_blocked
    return _wrap_result(
        "C03",
        "C03_missing_method_outputs",
        held,
        {
            "omitted_method": "atlas_pca",
            "validate_manifest_completeness_blocked": validate_blocked,
            "freeze_configuration_blocked": freeze_blocked,
        },
    )


def challenge_04_unavailable_methods_counted_successful(work_dir: Path) -> dict[str, Any]:
    """C04: Unresolved-dependency method record never counted as successful/valid hash, and required-tier blocks."""
    records = {
        "fold_00|b4|d0|paired_pca|s17": {
            "run_key": "fold_00|b4|d0|paired_pca|s17",
            "method_id": "paired_pca",
            "status": "completed",
            "prediction_sha256": _make_dummy_hash("c04_ok"),
            "per_donor": {"d1": {"pcc": 0.5, "mse": 0.2}},
        },
        "fold_00|b4|d0|image_cell_composition|s17": {
            "run_key": "fold_00|b4|d0|image_cell_composition|s17",
            "method_id": "image_cell_composition",
            "status": "unresolved_dependency_missing_image_only_estimator",
            "reason": "no_verified_estimator",
            "prediction_sha256": None,
        },
    }
    opt_summary = summarize_run_accounting(
        records, policy=default_protocol_policy(["paired_pca", "image_cell_composition"], composition_optional=True)
    )
    opt_ok = (
        opt_summary.successful_predictions == 1
        and opt_summary.valid_prediction_hashes == 1
        and opt_summary.missing_dependencies == 1
        and opt_summary.skipped_optional == 1
        and opt_summary.skipped_required == 0
        and "fold_00|b4|d0|image_cell_composition|s17" not in opt_summary.prediction_digests
    )

    # Required policy must mark it skipped_required and list in missing_required_run_keys
    req_summary = summarize_run_accounting(
        records, policy=default_protocol_policy(["paired_pca", "image_cell_composition"], composition_optional=False)
    )
    req_blocked = (
        req_summary.successful_predictions == 1
        and req_summary.skipped_required == 1
        and "fold_00|b4|d0|image_cell_composition|s17" in req_summary.missing_required_run_keys
    )

    # Controller must also block freeze when a required method has unresolved_dependency status
    _, _, controller, _, _, dev_all, _ = _build_option_a_setup(work_dir, seed=404, draws_per_fold=1)
    cfg_req = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=controller.sealed_pair,
        budgets=(4,),
        draws_per_fold=1,
        methods=("paired_pca", "image_cell_composition"),
    )
    manifest_req = EvaluationManifest(
        split_scheme="option_a",
        fold_ids=("fold_00",),
        budgets=(4,),
        draw_indices=(0,),
        methods=("paired_pca", "image_cell_composition"),
        seeds=(17,),
        expected_dev_donors=dev_all,
        declared_config_digest=cfg_req.digest(),
        declared_draws_per_fold=1,
        declared_fold_count=1,
        required_methods=("paired_pca", "image_cell_composition"),
        optional_methods=(),
        execution_mode="final",
    )
    controller.register_manifest(manifest_req, config=cfg_req)
    rk1 = EvaluationManifest.make_run_key("fold_00", 4, 0, "paired_pca", 17)
    rk2 = EvaluationManifest.make_run_key("fold_00", 4, 0, "image_cell_composition", 17)
    a1 = work_dir / "a1.json"
    a2 = work_dir / "a2.json"
    s1 = _write_json_artifact(a1, rk1, cfg_req.digest(), "completed")
    s2 = _write_json_artifact(a2, rk2, cfg_req.digest(), "unresolved_dependency_missing_image_only_estimator")
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=rk1, fold_id="fold_00", budget=4, draw_index=0, method="paired_pca", seed=17,
            train_donors=dev_all[:4], eval_donors=dev_all[4:], artifact_path=str(a1), artifact_sha256=s1,
            config_digest=cfg_req.digest(), execution_status="completed", prediction_sha256=_make_dummy_hash("c04_r1"),
            method_requirement="required",
        )
    )
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=rk2, fold_id="fold_00", budget=4, draw_index=0, method="image_cell_composition", seed=17,
            train_donors=dev_all[:4], eval_donors=dev_all[4:], artifact_path=str(a2), artifact_sha256=s2,
            config_digest=cfg_req.digest(), execution_status="unresolved_dependency_missing_image_only_estimator",
            prediction_sha256=None, method_requirement="required",
        )
    )
    ctrl_blocked = False
    try:
        controller.freeze_configuration(cfg_req, require_prediction_sha256=True)
    except EvaluationIntegrityError:
        ctrl_blocked = True

    held = opt_ok and req_blocked and ctrl_blocked
    return _wrap_result(
        "C04",
        "C04_unavailable_methods_counted_successful",
        held,
        {
            "optional_policy_excluded_from_success": opt_ok,
            "required_policy_flagged_skipped_required": req_blocked,
            "controller_blocked_required_unavailability": ctrl_blocked,
        },
    )


def challenge_05_missing_predictions_counted_matching_hashes() -> dict[str, Any]:
    """C05: compare_two_runs_accounting excludes status-only entries from matching prediction hashes."""
    status_str = "status:unresolved_dependency_missing_image_only_estimator"
    valid_h = _make_dummy_hash("c05_valid")
    recs = {
        "fold_00|b4|d0|paired_pca|s17": {
            "run_key": "fold_00|b4|d0|paired_pca|s17",
            "method_id": "paired_pca",
            "status": "completed",
            "prediction_sha256": valid_h,
            "per_donor": {"d1": {"pcc": 0.6, "mse": 0.1}},
        },
        "fold_00|b4|d0|image_cell_composition|s17": {
            "run_key": "fold_00|b4|d0|image_cell_composition|s17",
            "method_id": "image_cell_composition",
            "status": "unresolved_dependency_missing_image_only_estimator",
            "prediction_sha256": status_str,
        },
        "fold_00|b4|d0|atlas_pca|s17": {
            "run_key": "fold_00|b4|d0|atlas_pca|s17",
            "method_id": "atlas_pca",
            "status": "completed",
            "prediction_sha256": status_str,  # malicious non-hex string on completed record
        },
    }
    pol = default_protocol_policy(["paired_pca", "image_cell_composition", "atlas_pca"])
    s1 = summarize_run_accounting(recs, policy=pol)
    s2 = summarize_run_accounting(recs, policy=pol)
    cmp_res = compare_two_runs_accounting(s1, s2)
    rep = cmp_res["reproducibility"]

    strictly_hex = all(is_valid_sha256_hex(v) for v in s1.prediction_digests.values())
    held = (
        strictly_hex
        and s1.valid_prediction_hashes == 1
        and rep["matching_valid_prediction_hashes"] == 1
        and rep["status_only_entries_excluded_from_prediction_match"] == 2
        and s1.failed_runs == 1
        and s1.skipped_required == 1
    )
    return _wrap_result(
        "C05",
        "C05_missing_predictions_counted_matching_hashes",
        held,
        {
            "prediction_digests_strictly_64hex": strictly_hex,
            "matching_valid_prediction_hashes": rep["matching_valid_prediction_hashes"],
            "status_only_entries_excluded": rep["status_only_entries_excluded_from_prediction_match"],
            "malformed_completed_counted_failed": s1.failed_runs,
        },
    )


def challenge_06_required_controls_silently_skipped() -> dict[str, Any]:
    """C06: Omitting within_slide_permutation or abundance-stratified shuffle blocks C1/C3 and flags skipped_required."""
    cfg = ExperimentConfig(split_scheme="option_a", acceptable_loss_margin_pcc=0.10)
    # Missing within_slide_permutation
    agg_no_perm = _make_full_claim_aggregated(include_perm=False)
    acc_no_perm = _make_accounting_for_methods(list(agg_no_perm["methods_by_budget"]["4"].keys()))
    claims_no_perm = evaluate_scientific_claims_s04(agg_no_perm, acc_no_perm, cfg, execution_context="real")
    c1_blocked = (
        claims_no_perm["C1_morphology_beyond_density"]["real_scientific_claim_eligible"] is False
        and "within_slide_permutation" in claims_no_perm["C1_morphology_beyond_density"]["missing_required_controls"]
    )

    # Missing abundance-stratified shuffle
    agg_no_abund = _make_full_claim_aggregated(include_shuf_abund=False)
    acc_no_abund = _make_accounting_for_methods(list(agg_no_abund["methods_by_budget"]["4"].keys()))
    claims_no_abund = evaluate_scientific_claims_s04(agg_no_abund, acc_no_abund, cfg, execution_context="real")
    c3_blocked = (
        claims_no_abund["C3_atlas_improves_fixed_budget"]["real_scientific_claim_eligible"] is False
        and "gene_shuffled_atlas_pca_abundance_stratified"
        in claims_no_abund["C3_atlas_improves_fixed_budget"]["missing_required_controls"]
    )

    # Accounting flags skipped_required when a required control is skipped
    acc_skipped = summarize_run_accounting(
        {
            "fold_00|b4|d0|within_slide_permutation|s17": {
                "run_key": "fold_00|b4|d0|within_slide_permutation|s17",
                "method_id": "within_slide_permutation",
                "status": "skipped_control",
            }
        },
        policy=default_protocol_policy(["within_slide_permutation"]),
    )
    skipped_flagged = acc_skipped.skipped_required == 1

    held = c1_blocked and c3_blocked and skipped_flagged
    return _wrap_result(
        "C06",
        "C06_required_controls_silently_skipped",
        held,
        {
            "c1_blocked_without_within_slide_perm": c1_blocked,
            "c3_blocked_without_abundance_shuffle": c3_blocked,
            "skipped_required_nonzero": skipped_flagged,
        },
    )


def challenge_07_invalid_scientific_claims_missing_evidence() -> dict[str, Any]:
    """C07: Reject C1 without perm/density, C2 with synthetic/RNA comp, C3 without shuffle/baselines, C4 without margin/slope, C6 from label alone."""
    cfg_margin = ExperimentConfig(
        split_scheme="option_a",
        atlas_independence_status="documented_disjoint",
        acceptable_loss_margin_pcc=0.10,
    )
    cfg_no_margin = ExperimentConfig(
        split_scheme="option_a",
        atlas_independence_status="documented_disjoint",
        acceptable_loss_margin_pcc=None,
    )
    full_agg = _make_full_claim_aggregated()
    full_acc = _make_accounting_for_methods(list(full_agg["methods_by_budget"]["4"].keys()))

    # C1 without density
    a_no_dens = _make_full_claim_aggregated(include_density=False)
    c1_no_dens = evaluate_scientific_claims_s04(a_no_dens, _make_accounting_for_methods(list(a_no_dens["methods_by_budget"]["4"].keys())), cfg_margin, execution_context="real")["C1_morphology_beyond_density"]["real_scientific_claim_eligible"] is False
    # C1 without perm
    a_no_perm = _make_full_claim_aggregated(include_perm=False)
    c1_no_perm = evaluate_scientific_claims_s04(a_no_perm, _make_accounting_for_methods(list(a_no_perm["methods_by_budget"]["4"].keys())), cfg_margin, execution_context="real")["C1_morphology_beyond_density"]["real_scientific_claim_eligible"] is False

    # C2 with synthetic composition in real mode
    c2_syn = evaluate_scientific_claims_s04(
        full_agg, full_acc, cfg_margin, execution_context="real",
        composition_provenance={"composition_source": COMPOSITION_SOURCE_VERIFIED, "is_synthetic": True, "uses_rna": False},
    )["C2_morphology_beyond_composition"]["real_scientific_claim_eligible"] is False
    # C2 with RNA-derived composition in real mode
    c2_rna = evaluate_scientific_claims_s04(
        full_agg, full_acc, cfg_margin, execution_context="real",
        composition_provenance={"composition_source": COMPOSITION_SOURCE_VERIFIED, "is_synthetic": False, "uses_rna": True},
    )["C2_morphology_beyond_composition"]["real_scientific_claim_eligible"] is False

    # C3 without abundance shuffle
    a_no_ab = _make_full_claim_aggregated(include_shuf_abund=False)
    c3_no_ab = evaluate_scientific_claims_s04(a_no_ab, _make_accounting_for_methods(list(a_no_ab["methods_by_budget"]["4"].keys())), cfg_margin, execution_context="real")["C3_atlas_improves_fixed_budget"]["real_scientific_claim_eligible"] is False
    # C3 without competitive baselines
    a_no_bl = _make_full_claim_aggregated(include_direct_baselines=False)
    c3_no_bl = evaluate_scientific_claims_s04(a_no_bl, _make_accounting_for_methods(list(a_no_bl["methods_by_budget"]["4"].keys())), cfg_margin, execution_context="real")["C3_atlas_improves_fixed_budget"]["real_scientific_claim_eligible"] is False

    # C4 with margin=None
    c4_no_margin = evaluate_scientific_claims_s04(full_agg, full_acc, cfg_no_margin, execution_context="real")["C4_four_atlas_approaches_eight_paired"]["real_scientific_claim_eligible"] is False
    # C4 with flat budget slope (paired8 == paired4)
    a_flat = _make_full_claim_aggregated(paired4_pcc=0.55, paired8_pcc=0.55)
    c4_flat = evaluate_scientific_claims_s04(a_flat, full_acc, cfg_margin, execution_context="real")["C4_four_atlas_approaches_eight_paired"]["real_scientific_claim_eligible"] is False

    # C6 from documented_disjoint label alone without positive held-out predictive evidence
    a_zero_pred = _make_full_claim_aggregated(atlas4_pcc=0.0, n_elig_donors=0)
    c6_label_only = evaluate_scientific_claims_s04(a_zero_pred, full_acc, cfg_margin, execution_context="real")["C6_generalizes_to_independent_donors"]["real_scientific_claim_eligible"] is False

    checks = {
        "c1_no_density_rejected": c1_no_dens,
        "c1_no_perm_rejected": c1_no_perm,
        "c2_synthetic_comp_rejected": c2_syn,
        "c2_rna_comp_rejected": c2_rna,
        "c3_no_abundance_shuffle_rejected": c3_no_ab,
        "c3_no_competitive_baselines_rejected": c3_no_bl,
        "c4_no_margin_rejected": c4_no_margin,
        "c4_flat_slope_rejected": c4_flat,
        "c6_label_only_rejected": c6_label_only,
    }
    return _wrap_result("C07", "C07_invalid_scientific_claims_missing_evidence", all(checks.values()), checks)


def challenge_08_placeholder_execution_provenance() -> dict[str, Any]:
    """C08: Placeholder tokens (64d9a2c, synthetic-manifest-v1, synthetic-mock-sha256-v1) raise ProvenanceValidationError in real mode."""
    cfg_placeholder = ExperimentConfig(
        split_scheme="option_a",
        code_commit="64d9a2c",
        data_manifest_sha256="synthetic-manifest-v1",
        encoder_digest="synthetic-mock-sha256-v1",
        gene_panel_sha256=LOCKED_PANEL_SHA256,
    )
    cfg_rejected = False
    try:
        validate_config_provenance(cfg_placeholder, repo_root=ROOT, execution_context="real", strict=True)
    except ProvenanceValidationError:
        cfg_rejected = True

    prov = capture_execution_provenance(
        ROOT,
        execution_context="real",
        data_manifest_sha256="synthetic-manifest-v1",
        gene_panel_sha256=LOCKED_PANEL_SHA256,
        encoder_name="synthetic-mock-256to224",
        encoder_digest="synthetic-mock-sha256-v1",
        config_digest=cfg_placeholder.digest(),
    )
    prov["git_commit"] = "64d9a2c"
    prov_rejected = False
    try:
        validate_execution_provenance(prov, repo_root=ROOT, execution_context="real", strict=True)
    except ProvenanceValidationError:
        prov_rejected = True

    held = cfg_rejected and prov_rejected
    return _wrap_result(
        "C08",
        "C08_placeholder_execution_provenance",
        held,
        {
            "config_placeholder_rejected": cfg_rejected,
            "execution_provenance_placeholder_rejected": prov_rejected,
        },
    )


def challenge_09_incorrect_executing_git_revision() -> dict[str, Any]:
    """C09: Wrong 40-hex commit hash (!= live HEAD) rejected in real mode."""
    live_head = _live_git_head(ROOT)
    wrong_head = ("0" if live_head[0] != "0" else "1") + live_head[1:]
    valid_sha = _make_dummy_hash("c09_sha")

    cfg_wrong = ExperimentConfig(
        split_scheme="option_a",
        code_commit=wrong_head,
        data_manifest_sha256=valid_sha,
        gene_panel_sha256=LOCKED_PANEL_SHA256,
        encoder_name="verified-encoder-v1",
        encoder_digest=valid_sha,
    )
    cfg_rejected = False
    try:
        validate_config_provenance(cfg_wrong, repo_root=ROOT, execution_context="real", strict=True)
    except ProvenanceValidationError:
        cfg_rejected = True

    prov = capture_execution_provenance(
        ROOT,
        execution_context="real",
        data_manifest_sha256=valid_sha,
        gene_panel_sha256=LOCKED_PANEL_SHA256,
        encoder_name="verified-encoder-v1",
        encoder_digest=valid_sha,
        config_digest=cfg_wrong.digest(),
    )
    prov["git_commit"] = wrong_head
    prov_rejected = False
    try:
        validate_execution_provenance(prov, repo_root=ROOT, execution_context="real", strict=True)
    except ProvenanceValidationError:
        prov_rejected = True

    held = cfg_rejected and prov_rejected and (wrong_head != live_head)
    return _wrap_result(
        "C09",
        "C09_incorrect_executing_git_revision",
        held,
        {
            "config_wrong_head_rejected": cfg_rejected,
            "provenance_wrong_head_rejected": prov_rejected,
        },
    )


def challenge_10_reopen_sealed_evaluation_after_restart(work_dir: Path) -> dict[str, Any]:
    """C10: Option A Stage 4 permanently consumed after completion AND after mid-execution crash + reload."""
    paired, _, controller, loader, _, dev_all, _ = _build_option_a_setup(work_dir / "complete", seed=410, draws_per_fold=1)
    cfg = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=controller.sealed_pair,
        budgets=(4,),
        draws_per_fold=1,
        methods=("paired_pca",),
    )
    m = EvaluationManifest(
        split_scheme="option_a", fold_ids=("fold_00",), budgets=(4,), draw_indices=(0,),
        methods=("paired_pca",), seeds=(17,), expected_dev_donors=dev_all,
        declared_config_digest=cfg.digest(), declared_draws_per_fold=1, declared_fold_count=1,
    )
    controller.register_manifest(m, config=cfg)
    rk = m.expected_run_keys()[0]
    art = work_dir / "complete" / "art.json"
    sha = _write_json_artifact(art, rk, cfg.digest())
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=rk, fold_id="fold_00", budget=4, draw_index=0, method="paired_pca", seed=17,
            train_donors=dev_all[:4], eval_donors=dev_all[4:], artifact_path=str(art), artifact_sha256=sha,
            config_digest=cfg.digest(), prediction_sha256=_make_dummy_hash("c10"),
        )
    )
    controller.freeze_configuration(cfg, require_prediction_sha256=True)
    controller.execute_sealed_final_check(loader, lambda mc, sy: {"descriptive": True}, config=cfg)

    reloaded = PersistentEvaluationController(work_dir / "complete" / "state")
    reloaded_loader = GuardedCohortLoader(paired, reloaded)
    replay_blocked = False
    try:
        reloaded.execute_sealed_final_check(reloaded_loader, lambda mc, sy: {"replay": True}, config=cfg)
    except EvaluationIntegrityError:
        replay_blocked = True

    # Crash after pre-access lock
    paired_c, _, ctrl_c, loader_c, _, dev_c, _ = _build_option_a_setup(work_dir / "crash", seed=410, draws_per_fold=1)
    cfg_c = ExperimentConfig(
        split_scheme="option_a", sealed_donors=ctrl_c.sealed_pair, budgets=(4,), draws_per_fold=1, methods=("paired_pca",)
    )
    mc = EvaluationManifest(
        split_scheme="option_a", fold_ids=("fold_00",), budgets=(4,), draw_indices=(0,),
        methods=("paired_pca",), seeds=(17,), expected_dev_donors=dev_c,
        declared_config_digest=cfg_c.digest(), declared_draws_per_fold=1, declared_fold_count=1,
    )
    ctrl_c.register_manifest(mc, config=cfg_c)
    rk_c = mc.expected_run_keys()[0]
    art_c = work_dir / "crash" / "art.json"
    sha_c = _write_json_artifact(art_c, rk_c, cfg_c.digest())
    ctrl_c.register_completed_run(
        CompletedRunArtifact(
            run_key=rk_c, fold_id="fold_00", budget=4, draw_index=0, method="paired_pca", seed=17,
            train_donors=dev_c[:4], eval_donors=dev_c[4:], artifact_path=str(art_c), artifact_sha256=sha_c,
            config_digest=cfg_c.digest(), prediction_sha256=_make_dummy_hash("c10_c"),
        )
    )
    ctrl_c.freeze_configuration(cfg_c, require_prediction_sha256=True)
    crash_caught = False
    try:
        ctrl_c.execute_sealed_final_check(loader_c, lambda mc2, sy2: (_ for _ in ()).throw(RuntimeError("crash")), config=cfg_c)
    except EvaluationIntegrityError:
        crash_caught = True
    reloaded_c = PersistentEvaluationController(work_dir / "crash" / "state")
    reloaded_loader_c = GuardedCohortLoader(paired_c, reloaded_c)
    crash_retry_blocked = False
    try:
        reloaded_c.execute_sealed_final_check(reloaded_loader_c, lambda mc2, sy2: {"retry": True}, config=cfg_c)
    except EvaluationIntegrityError:
        crash_retry_blocked = True

    held = reloaded.sealed_consumed and replay_blocked and crash_caught and reloaded_c.sealed_consumed and crash_retry_blocked
    return _wrap_result(
        "C10",
        "C10_reopen_sealed_evaluation_after_restart",
        held,
        {
            "completed_permanently_consumed": reloaded.sealed_consumed,
            "replay_after_reload_blocked": replay_blocked,
            "crash_after_lock_consumed": crash_caught and reloaded_c.sealed_consumed,
            "retry_after_crash_reload_blocked": crash_retry_blocked,
        },
    )


def challenge_11_replace_expected_experiment_manifest(work_dir: Path) -> dict[str, Any]:
    """C11: Attempting to register a second/reduced manifest after init (including after reload) raises EvaluationIntegrityError."""
    _, _, controller, _, _, dev_all, cfg = _build_option_a_setup(work_dir, seed=411, draws_per_fold=5)
    full_m = EvaluationManifest(
        split_scheme="option_a", fold_ids=("fold_00", "fold_01"), budgets=(4,), draw_indices=(0, 1, 2, 3, 4),
        methods=("paired_pca",), seeds=(17,), expected_dev_donors=dev_all,
        declared_config_digest=cfg.digest(), declared_draws_per_fold=5, declared_fold_count=2,
    )
    controller.register_manifest(full_m, config=cfg)

    reduced_m = EvaluationManifest(
        split_scheme="option_a", fold_ids=("fold_00",), budgets=(4,), draw_indices=(0,),
        methods=("paired_pca",), seeds=(17,), expected_dev_donors=dev_all,
        execution_mode="shortened",
    )
    replace_blocked = False
    try:
        controller.register_manifest(reduced_m)
    except EvaluationIntegrityError:
        replace_blocked = True

    reloaded = PersistentEvaluationController(work_dir / "state")
    replace_after_reload_blocked = False
    try:
        reloaded.register_manifest(reduced_m)
    except EvaluationIntegrityError:
        replace_after_reload_blocked = True

    held = replace_blocked and replace_after_reload_blocked
    return _wrap_result(
        "C11",
        "C11_replace_expected_experiment_manifest",
        held,
        {
            "replace_in_memory_blocked": replace_blocked,
            "replace_after_reload_blocked": replace_after_reload_blocked,
        },
    )


def challenge_12_eval_rna_entering_training_transforms(work_dir: Path) -> dict[str, Any]:
    """C12: Block eval donor in training_view & fit_paired_pca; verify bit-identical predictions when eval/sealed Y=9999."""
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=412, n_genes_small=24))
    sealed = ("syn_ipf_d00", "syn_ctrl_d00")
    eval_d = ("syn_ipf_d01", "syn_ctrl_d01")
    train_d = ("syn_ipf_d02", "syn_ipf_d03", "syn_ctrl_d02", "syn_ctrl_d03")

    boundary = SealedOutcomeBoundary(paired, sealed_donors=sealed, eval_donors=eval_d)
    ledger = PersistentExposureLedger(allowed_budgets=(4,), sealed_donors=sealed)
    boundary_blocked = False
    try:
        boundary.training_view(train_d[:3] + (eval_d[0],), declared_operation="model_fitting", ledger=ledger, budget=4, run_key="c12")
    except UndeclaredAccessError:
        boundary_blocked = True

    mix_mask = np.isin(paired.donor, list(train_d + eval_d))
    norm_mix = normalize_counts_10k_log1p(paired.Y_counts[mix_mask], paired.genes)
    pca_blocked = False
    try:
        fit_paired_pca(norm_mix.Y_norm, paired.genes, paired.donor[mix_mask], train_d, requested_rank=4)
    except ValueError:
        pca_blocked = True

    Y_corrupt = paired.Y_counts.copy()
    Y_corrupt[np.isin(paired.donor, list(eval_d + sealed))] = 9999.0
    paired_corrupt = PairedCohortData(
        row_id=paired.row_id.copy(), sample=paired.sample.copy(), donor=paired.donor.copy(),
        source=paired.source.copy(), slide=paired.slide.copy(), disease_group=paired.disease_group.copy(),
        genes=paired.genes.copy(), X=paired.X.copy(), Y_counts=Y_corrupt,
        tile_coords_um=paired.tile_coords_um.copy(), low_level_density=paired.low_level_density.copy(),
        image_composition=paired.image_composition.copy(), zero_retained_genes=dict(paired.zero_retained_genes),
    )
    cfg = ExperimentConfig(
        split_scheme="option_a", sealed_donors=sealed, budgets=(4,), draws_per_fold=1,
        pca_rank=4, atlas_cells_per_mixture=20, atlas_mixtures_per_group=8, methods=("paired_pca", "atlas_pca"),
    )
    r_clean = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg, output_dir=work_dir / "clean", max_folds=1, max_draws=1
    )
    r_corrupt = run_integrated_synthetic_experiment(
        paired=paired_corrupt, atlas=atlas, config=cfg, output_dir=work_dir / "corrupt", max_folds=1, max_draws=1
    )
    preds_bit_identical = r_clean["prediction_digests"] == r_corrupt["prediction_digests"]
    transforms_bit_identical = r_clean["serialized_transform_digests"] == r_corrupt["serialized_transform_digests"]

    held = boundary_blocked and pca_blocked and preds_bit_identical and transforms_bit_identical
    return _wrap_result(
        "C12",
        "C12_eval_rna_entering_training_transforms",
        held,
        {
            "boundary_eval_in_training_blocked": boundary_blocked,
            "fit_paired_pca_eval_blocked": pca_blocked,
            "predictions_bit_identical_under_9999_corruption": preds_bit_identical,
            "transforms_bit_identical_under_9999_corruption": transforms_bit_identical,
        },
    )


def challenge_13_fifth_donor_exposure_in_4_donor_run() -> dict[str, Any]:
    """C13: Exposing a 5th donor across preprocessing + PCA within budget=4 raises ExposureBudgetError."""
    ledger = PersistentExposureLedger(allowed_budgets=(4, 8))
    ledger.record_exposure(operation="preprocessing", paired_donors=("d1", "d2", "d3", "d4"), budget=4, run_key="c13")
    blocked = False
    try:
        ledger.record_exposure(operation="pca", paired_donors=("d1", "d2", "d3", "d5"), budget=4, run_key="c13")
    except ExposureBudgetError:
        blocked = True
    return _wrap_result("C13", "C13_fifth_donor_exposure_in_4_donor_run", blocked, {"exposure_budget_error_raised": blocked})


def challenge_14_inconsistent_gene_orders() -> dict[str, Any]:
    """C14: Reversed/permuted spatial genes with require_exact_order=True and mismatched gene_panel_sha256 rejected."""
    genes = [f"G{i:02d}" for i in range(12)]
    rev_genes = list(reversed(genes))
    counts = np.ones((4, 12), dtype=np.float32)

    rev_rejected = False
    try:
        align_and_project_panel(counts, rev_genes, genes, require_exact_order=True)
    except ValueError:
        rev_rejected = True

    perm_genes = genes.copy()
    perm_genes[0], perm_genes[1] = perm_genes[1], perm_genes[0]
    perm_rejected = False
    try:
        align_and_project_panel(counts, perm_genes, genes, require_exact_order=True)
    except ValueError:
        perm_rejected = True

    hash_rejected = False
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=414, n_genes_small=24))
    cfg_bad_hash = ExperimentConfig(
        split_scheme="option_b",
        budgets=(4,),
        draws_per_fold=1,
        methods=("paired_pca",),
        gene_panel_sha256=panel_sha256(list(reversed(atlas.genes.tolist()))),
    )
    with tempfile.TemporaryDirectory() as td:
        try:
            run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg_bad_hash,
                output_dir=Path(td),
                run_sealed_final_check=False,
                max_folds=1,
                max_draws=1,
            )
        except ValueError:
            hash_rejected = True

    held = rev_rejected and perm_rejected and hash_rejected
    return _wrap_result(
        "C14",
        "C14_inconsistent_gene_orders",
        held,
        {
            "reversed_gene_order_rejected": rev_rejected,
            "permuted_gene_order_rejected": perm_rejected,
            "mismatched_panel_sha256_rejected": hash_rejected,
        },
    )


def challenge_15_incompatible_encoder_features() -> dict[str, Any]:
    """C15: Wrong dim, NaN/Inf, reordered/duplicated row_ids, collapsed embeddings, and mock features rejected."""
    rng = np.random.default_rng(415)
    rids = [f"tile_{i:02d}" for i in range(16)]
    good = rng.normal(0.0, 1.0, size=(16, 8)).astype(np.float32)

    wrong_dim = verify_extracted_features(good, rids, rids, expected_dim=16)
    bad_nan = good.copy()
    bad_nan[0, 0] = np.nan
    nan_res = verify_extracted_features(bad_nan, rids, rids, expected_dim=8)
    bad_inf = good.copy()
    bad_inf[1, 2] = np.inf
    inf_res = verify_extracted_features(bad_inf, rids, rids, expected_dim=8)
    reord_res = verify_extracted_features(good, list(reversed(rids)), rids, expected_dim=8)
    dup_rids = [rids[0]] + rids[1:]
    dup_rids[1] = rids[0]
    dup_res = verify_extracted_features(good, dup_rids, rids, expected_dim=8)
    collapsed = np.ones((16, 8), dtype=np.float32) * 3.0
    col_res = verify_extracted_features(collapsed, rids, rids, expected_dim=8)

    mock_rejected = False
    try:
        RealB1CohortAdapter(ROOT, allow_mock_features=False, feature_source="synthetic-mock-256to224")
    except MockFeatureRejectedError:
        mock_rejected = True

    checks = {
        "wrong_dim_rejected": (not wrong_dim["passed"]) and ("wrong_embed_dim" in wrong_dim["issues"]),
        "nan_rejected": (not nan_res["passed"]) and ("non_finite_values" in nan_res["issues"]),
        "inf_rejected": (not inf_res["passed"]) and ("non_finite_values" in inf_res["issues"]),
        "reordered_row_ids_rejected": (not reord_res["passed"]) and ("reordered_row_ids" in reord_res["issues"]),
        "duplicate_row_ids_rejected": (not dup_res["passed"]) and ("duplicate_row_ids" in dup_res["issues"]),
        "collapsed_embeddings_rejected": (not col_res["passed"]) and any("feature_collapse" in x for x in col_res["issues"]),
        "mock_feature_source_rejected": mock_rejected,
    }
    return _wrap_result("C15", "C15_incompatible_encoder_features", all(checks.values()), checks)


def challenge_16_incorrect_atlas_mixture_size() -> dict[str, Any]:
    """C16: Full protocol config enforces atlas_cells_per_mixture=100; rejects <=0 and infeasible without-replacement size."""
    valid_sha = _make_dummy_hash("c16")
    cfg = build_protocol_qualification_config(
        "option_a",
        code_commit=_live_git_head(ROOT),
        data_manifest_sha256=valid_sha,
        gene_panel_sha256=LOCKED_PANEL_SHA256,
        encoder_digest=valid_sha,
        sealed_donors=("d0", "d1"),
    )
    default_100 = cfg.atlas_cells_per_mixture == 100 and cfg.atlas_sampling_with_replacement is False

    zero_rejected = False
    try:
        build_protocol_qualification_config(
            "option_a", code_commit=_live_git_head(ROOT), data_manifest_sha256=valid_sha,
            gene_panel_sha256=LOCKED_PANEL_SHA256, encoder_digest=valid_sha, sealed_donors=("d0", "d1"),
            atlas_cells_per_mixture=0,
        )
    except ValueError:
        zero_rejected = True

    neg_rejected = False
    try:
        ExperimentConfig(split_scheme="option_b", atlas_cells_per_mixture=-10)
    except ValueError:
        neg_rejected = True

    # Infeasible mixture size without replacement on small atlas
    _, small_atlas = build_base_synthetic_fixture(
        SyntheticFixtureSpec(seed=416, n_genes_small=24, cells_per_atlas_donor=15)
    )
    from phase2.production.atlas import sample_atlas_mixtures

    infeasible_rejected = False
    try:
        sample_atlas_mixtures(small_atlas, mixtures_per_group=4, cells_per_mixture=100, seed=1, with_replacement=False)
    except ValueError:
        infeasible_rejected = True

    held = default_100 and zero_rejected and neg_rejected and infeasible_rejected
    return _wrap_result(
        "C16",
        "C16_incorrect_atlas_mixture_size",
        held,
        {
            "protocol_default_is_100_without_replacement": default_100,
            "zero_mixture_size_rejected": zero_rejected,
            "negative_mixture_size_rejected": neg_rejected,
            "infeasible_without_replacement_rejected": infeasible_rejected,
        },
    )


def challenge_17_unintended_paired_vs_atlas_architecture_diff() -> dict[str, Any]:
    """C17: All 5 PCA arms share identical architecture_signature_sha256 and common_rank; mismatch is caught."""
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=417, n_genes_small=24, cells_per_atlas_donor=80))
    strata = paired.donor_strata()
    ipf = sorted(d for d, g in strata.items() if g == "IPF")
    ctrl = sorted(d for d, g in strata.items() if g == "Control")
    train_d = ipf[:2] + ctrl[:2]
    eval_d = [ipf[2], ctrl[2]]

    res_a = run_comparison_matrix(
        paired=paired, train_donors=train_d, eval_donors=eval_d, atlas=atlas,
        methods=_PCA_5_ARMS, pca_rank=4, atlas_cells_per_mixture=20, atlas_mixtures_per_group=6,
        hyperparameters=dict(DEFAULT_HYPERPARAMETERS, pca_predictor="mlp", mlp_hidden_layer_sizes=[16]),
    )
    sigs = {m: res_a[m].provenance["architecture_signature_sha256"] for m in _PCA_5_ARMS}
    ranks = {m: res_a[m].effective_rank for m in _PCA_5_ARMS}
    all_match = len(set(sigs.values())) == 1 and len(set(ranks.values())) == 1

    # Compare against altered MLP capacity ([32] vs [16]) to confirm signature detects mismatch
    res_b = run_comparison_matrix(
        paired=paired, train_donors=train_d, eval_donors=eval_d, atlas=atlas,
        methods=("atlas_pca",), pca_rank=4, atlas_cells_per_mixture=20, atlas_mixtures_per_group=6,
        hyperparameters=dict(DEFAULT_HYPERPARAMETERS, pca_predictor="mlp", mlp_hidden_layer_sizes=[32]),
    )
    mismatch_caught = res_b["atlas_pca"].provenance["architecture_signature_sha256"] != sigs["paired_pca"]

    held = all_match and mismatch_caught
    return _wrap_result(
        "C17",
        "C17_unintended_paired_vs_atlas_architecture_diff",
        held,
        {
            "five_pca_arms_unique_signatures": len(set(sigs.values())),
            "five_pca_arms_common_ranks": sorted(set(ranks.values())),
            "injected_capacity_diff_detected": mismatch_caught,
        },
    )


def challenge_18_synthetic_results_misclassified_as_real(work_dir: Path) -> dict[str, Any]:
    """C18: Every claim from synthetic execution has real_scientific_claim_eligible=False; real validator rejects synthetic provenance."""
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=418, n_genes_small=24))
    cfg = ExperimentConfig(
        split_scheme="option_a", sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
        budgets=(4,), draws_per_fold=1, pca_rank=4, atlas_cells_per_mixture=20, atlas_mixtures_per_group=8,
        methods=("training_mean", "low_level_image_density", "within_slide_permutation", "paired_pca", "atlas_pca"),
    )
    res = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg, output_dir=work_dir / "syn",
        execution_context="synthetic", max_folds=1, max_draws=1,
    )
    all_blocked = all(
        c["real_scientific_claim_eligible"] is False
        for c in res["claims"].values()
    )
    real_val_rejected = False
    try:
        validate_execution_provenance(
            res["execution_provenance"],
            repo_root=ROOT,
            execution_context="real",
            strict=True,
        )
    except ProvenanceValidationError:
        real_val_rejected = True

    held = all_blocked and real_val_rejected
    return _wrap_result(
        "C18",
        "C18_synthetic_results_misclassified_as_real",
        held,
        {
            "n_claims_checked": len(res["claims"]),
            "all_real_scientific_claim_eligible_false": all_blocked,
            "real_validator_rejected_synthetic_provenance": real_val_rejected,
        },
    )


def challenge_19_duplicate_or_misaligned_real_adapter_rows(work_dir: Path) -> dict[str, Any]:
    """C19: RealB1CohortAdapter rejects duplicate row_ids, reordered v2 vs v1 tile IDs, and inconsistent donor/group metadata."""
    # 19a. Duplicate row_id in row_ids.txt
    dup_file = work_dir / "dup_row_ids.txt"
    dup_file.write_text("S1:10_20\nS1:10_20\nS1:30_40\n", encoding="utf-8")
    dup_blocked = False
    try:
        _read_row_ids_metadata(dup_file, 3)
    except AdapterValidationError:
        dup_blocked = True

    # 19b. Reordered v2 vs v1 tile coordinate suffixes produce different tile_coords_order_sha256
    v1_file = work_dir / "v1_row_ids.txt"
    v2_file = work_dir / "v2_row_ids.txt"
    v1_file.write_text("S1:10_20\nS1:30_40\nS1:50_60\n", encoding="utf-8")
    v2_file.write_text("B01:30_40\nB01:10_20\nB01:50_60\n", encoding="utf-8")
    v1_meta = _read_row_ids_metadata(v1_file, 3)
    v2_meta = _read_row_ids_metadata(v2_file, 3)
    reorder_detected = v1_meta["tile_coords_order_sha256"] != v2_meta["tile_coords_order_sha256"]

    # 19c. Inconsistent donor/group metadata in manifest
    samples: list[dict[str, Any]] = []
    code_map: dict[str, str] = {}
    pseudo_map: dict[str, str] = {}
    for i in range(TOTAL_SAMPLE_COUNT):
        rs = f"SMP_{i:02d}"
        if i < 8:
            diag = "IPF"
            dc = f"D{i % EXPECTED_IPF_DONORS:02d}"
        elif i < PRIMARY_SAMPLE_COUNT:
            diag = "Control"
            dc = f"D{10 + (i - 8) % EXPECTED_CTRL_DONORS:02d}"
        else:
            diag = "HP"
            dc = f"D{20 + (i - PRIMARY_SAMPLE_COUNT) % EXPECTED_OTHER_ILD_DONORS:02d}"
        samples.append({"sample": rs, "donor": dc, "diagnosis": diag, "tma": (i % 4) + 1})
        code_map[rs] = f"B{i+1:02d}"
        pseudo_map[rs] = dc
    # Corrupt one Control sample to share an IPF donor pseudonym -> inconsistent donor->group!
    pseudo_map["SMP_08"] = pseudo_map["SMP_00"]
    inconsistent_blocked = False
    try:
        _validate_manifest_and_codes({"samples": samples}, code_map, pseudo_map)
    except AdapterValidationError:
        inconsistent_blocked = True

    held = dup_blocked and reorder_detected and inconsistent_blocked
    return _wrap_result(
        "C19",
        "C19_duplicate_or_misaligned_real_adapter_rows",
        held,
        {
            "duplicate_row_ids_blocked": dup_blocked,
            "v2_vs_v1_reordered_coords_detected": reorder_detected,
            "inconsistent_donor_group_metadata_blocked": inconsistent_blocked,
        },
    )


def challenge_20_failure_to_preserve_original_sealed_evidence() -> dict[str, Any]:
    """C20: Verify all 28 historical receipts intact + s03-integration/run1 + blinded_review_sheet.csv untouched."""
    receipt_res = verify_all_receipts(ROOT, require_s03_count=10)
    gens = receipt_res["generations"]
    hist_total = (
        gens["feasibility"]["total"]
        + gens["validity_s01"]["total"]
        + gens["validity_s02"]["total"]
        + gens["s03"]["total"]
    )
    hist_intact = (
        gens["feasibility"]["artifact_integrity_passed"]
        + gens["validity_s01"]["artifact_integrity_passed"]
        + gens["validity_s02"]["artifact_integrity_passed"]
        + gens["s03"]["artifact_integrity_passed"]
    )
    s03_res_path = ROOT / "local" / "phase2" / "s03-integration" / "run1" / "experiment_result.json"
    s03_intact = s03_res_path.is_file() and bool(json.loads(s03_res_path.read_text(encoding="utf-8")).get("reproducibility_digest"))

    csv_path = ROOT / "local" / "phase2" / "registration-s03" / "blinded_review_sheet.csv"
    n_rows = 0
    n_marked = 0
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            n_rows += 1
            if any((row.get(k) or "").strip() for k in ("usable(y/n)", "he_x_um", "he_y_um", "tx_x_um", "tx_y_um", "note")):
                n_marked += 1

    held = (hist_total == 28 and hist_intact == 28 and s03_intact and n_rows == 288 and n_marked == 0)
    return _wrap_result(
        "C20",
        "C20_failure_to_preserve_original_sealed_evidence",
        held,
        {
            "historical_receipts_total": hist_total,
            "historical_receipts_artifact_intact": hist_intact,
            "s03_run1_experiment_result_intact": s03_intact,
            "blinded_review_rows": n_rows,
            "fabricated_human_marks": n_marked,
        },
    )


def challenge_21_real_preflight_accidentally_reading_outcomes(work_dir: Path) -> dict[str, Any]:
    """C21: run_metadata_only_preflight and RealB1CohortAdapter(allow_outcomes=False) never load outcomes."""
    preflight = run_metadata_only_preflight(
        ROOT,
        output_path=work_dir / "preflight.json",
        verify_file_hashes=False,
    )
    adapter = RealB1CohortAdapter(ROOT, allow_mock_features=False, allow_outcomes=False)
    outcome_closed = False
    try:
        adapter.load_outcomes(["B01"], requested_donors=["D00"])
    except OutcomeClosedError:
        outcome_closed = True

    held = (
        preflight["outcomes_loaded"] is False
        and preflight["real_rna_fitted"] is False
        and preflight["real_run_ready"] is False
        and outcome_closed
    )
    return _wrap_result(
        "C21",
        "C21_real_preflight_accidentally_reading_outcomes",
        held,
        {
            "preflight_outcomes_loaded": preflight["outcomes_loaded"],
            "preflight_real_rna_fitted": preflight["real_rna_fitted"],
            "preflight_real_run_ready": preflight["real_run_ready"],
            "adapter_load_outcomes_raised_OutcomeClosedError": outcome_closed,
        },
    )


def challenge_22_graphical_annotation_coordinate_conversion_errors(work_dir: Path) -> dict[str, Any]:
    """C22: GUI coordinate conversion accuracy <0.15 um across native/resized/zoom/pan/High-DPI, boundary/outside clicks, and overlay_key refusal."""
    png_path = work_dir / "syn_overlay.png"
    _make_synthetic_overlay_png(png_path, width=880, height=440)
    geom = detect_panel_boxes(png_path, window_um=30.0)

    view_configs = [
        ("native_1x", DisplayTransform(880, 440, 880, 440, zoom=1.0, pan_x=0.0, pan_y=0.0, dpi_scale=1.0)),
        ("resized_1280x720", DisplayTransform(1280, 720, 880, 440, zoom=1.0, pan_x=0.0, pan_y=0.0, dpi_scale=1.0)),
        ("zoom_2x_pan", DisplayTransform(900, 500, 880, 440, zoom=2.0, pan_x=35.0, pan_y=-22.0, dpi_scale=1.0)),
        ("zoom_4x_pan", DisplayTransform(900, 500, 880, 440, zoom=4.0, pan_x=-80.0, pan_y=45.0, dpi_scale=1.0)),
        ("hidpi_1.5x", DisplayTransform(960, 540, 880, 440, zoom=2.0, pan_x=15.0, pan_y=-10.0, dpi_scale=1.5)),
        ("hidpi_2.0x", DisplayTransform(1024, 640, 880, 440, zoom=4.0, pan_x=-40.0, pan_y=30.0, dpi_scale=2.0)),
    ]
    test_pts = [("he", 0.0, 0.0), ("he", 15.0, 15.0), ("he", 30.0, 30.0), ("tx", 7.25, 22.75), ("tx", 30.0, 0.0)]
    max_err_um = 0.0
    for _, tf in view_configs:
        for panel, x_um, y_um in test_pts:
            cx, cy = um_to_canvas(panel, x_um, y_um, geom, tf)
            hit = canvas_to_um(cx, cy, geom, tf)
            if hit is None or hit[0] != panel:
                max_err_um = float("inf")
                continue
            err = max(abs(hit[1] - x_um), abs(hit[2] - y_um))
            if err > max_err_um:
                max_err_um = err

    # Outside/gap click between panels must return None
    tf_native = view_configs[0][1]
    gap_hit = canvas_to_um(440.0, 220.0, geom, tf_native)
    gap_rejected = gap_hit is None

    # Refusal of overlay_key.json
    key_refused = False
    try:
        refuse_key_path(work_dir / "overlay_key.json")
    except ValueError:
        key_refused = True

    held = max_err_um < 0.15 and gap_rejected and key_refused
    return _wrap_result(
        "C22",
        "C22_graphical_annotation_coordinate_conversion_errors",
        held,
        {
            "max_roundtrip_error_um": max_err_um,
            "accuracy_below_0_15_um": max_err_um < 0.15,
            "between_panel_click_rejected": gap_rejected,
            "overlay_key_json_refused": key_refused,
        },
    )


def challenge_23_unsupported_confirmatory_or_generalization_claims(work_dir: Path) -> dict[str, Any]:
    """C23: Reject confirmatory classification, enforce Stage 4 non-confirmatory, reject unverified atlas independence upgrade, block C6/C7."""
    conf_rejected = False
    try:
        ExperimentConfig(split_scheme="option_a", sealed_classification="confirmatory")
    except ValueError:
        conf_rejected = True

    # Option A Stage 4 returns statistical_confirmation=False, ci_available=False
    paired, atlas, ctrl, loader, _, dev_all, _ = _build_option_a_setup(work_dir, seed=423, draws_per_fold=1)
    cfg = ExperimentConfig(
        split_scheme="option_a", sealed_donors=ctrl.sealed_pair, budgets=(4,), draws_per_fold=1, methods=("paired_pca",)
    )
    m = EvaluationManifest(
        split_scheme="option_a", fold_ids=("fold_00",), budgets=(4,), draw_indices=(0,),
        methods=("paired_pca",), seeds=(17,), expected_dev_donors=dev_all,
        declared_config_digest=cfg.digest(), declared_draws_per_fold=1, declared_fold_count=1,
    )
    ctrl.register_manifest(m, config=cfg)
    rk = m.expected_run_keys()[0]
    art = work_dir / "art.json"
    sha = _write_json_artifact(art, rk, cfg.digest())
    ctrl.register_completed_run(
        CompletedRunArtifact(
            run_key=rk, fold_id="fold_00", budget=4, draw_index=0, method="paired_pca", seed=17,
            train_donors=dev_all[:4], eval_donors=dev_all[4:], artifact_path=str(art), artifact_sha256=sha,
            config_digest=cfg.digest(), prediction_sha256=_make_dummy_hash("c23"),
        )
    )
    ctrl.freeze_configuration(cfg, require_prediction_sha256=True)
    s4 = ctrl.execute_sealed_final_check(loader, lambda mc, sy: {"ok": True}, config=cfg)
    s4_non_conf = (s4["statistical_confirmation"] is False and s4["ci_available"] is False)

    # GSE136831AtlasAdapter rejects upgrading independence_status without crosswalk evidence
    atlas_upgrade_blocked = False
    try:
        GSE136831AtlasAdapter(ROOT, independence_status="documented_disjoint", crosswalk_evidence=None)
    except AtlasIndependenceError:
        atlas_upgrade_blocked = True

    # C6 and C7 blocked when independence is unknown and no external cohort
    cfg_unk = ExperimentConfig(split_scheme="option_a", atlas_independence_status="unknown", acceptable_loss_margin_pcc=0.10)
    agg = _make_full_claim_aggregated()
    acc = _make_accounting_for_methods(list(agg["methods_by_budget"]["4"].keys()))
    claims = evaluate_scientific_claims_s04(agg, acc, cfg_unk, execution_context="real", external_cohort_evaluated=False)
    c6_blocked = claims["C6_generalizes_to_independent_donors"]["real_scientific_claim_eligible"] is False
    c7_blocked = claims["C7_generalizes_to_independent_cohort"]["real_scientific_claim_eligible"] is False

    held = conf_rejected and s4_non_conf and atlas_upgrade_blocked and c6_blocked and c7_blocked
    return _wrap_result(
        "C23",
        "C23_unsupported_confirmatory_or_generalization_claims",
        held,
        {
            "confirmatory_classification_rejected": conf_rejected,
            "stage4_non_confirmatory_no_ci": s4_non_conf,
            "atlas_independence_upgrade_blocked": atlas_upgrade_blocked,
            "c6_blocked_when_unknown": c6_blocked,
            "c7_blocked_without_external_cohort": c7_blocked,
        },
    )


def verify_full_qualification_artifacts(repo_root: Path = ROOT) -> dict[str, Any]:
    """Independently inspect saved full protocol-equivalent qualification JSON artifacts."""
    base = repo_root / "local" / "phase2" / "s04-integration"
    summary_path = base / "full_qualification_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    live_head = _live_git_head(repo_root)

    checks: dict[str, Any] = {
        "summary_exists": summary_path.is_file(),
        "git_head_matches_live": summary.get("git_head") == live_head,
        "n_methods_13": summary.get("n_methods") == 13 and len(summary.get("methods", [])) == 13,
        "spatial_343_sha256_matches": summary.get("spatial_343_sha256") == LOCKED_PANEL_SHA256,
        "schemes": {},
    }
    all_ok = (
        checks["summary_exists"]
        and checks["git_head_matches_live"]
        and checks["n_methods_13"]
        and checks["spatial_343_sha256_matches"]
    )
    for scheme, exp_runs in (("option_a", 780), ("option_b", 910)):
        r1_path = base / f"qual_{scheme}_run1" / "experiment_result.json"
        r2_path = base / f"qual_{scheme}_run2" / "experiment_result.json"
        r1 = json.loads(r1_path.read_text(encoding="utf-8"))
        r2 = json.loads(r2_path.read_text(encoding="utf-8"))
        cfg = r1.get("config", {})
        s_info = summary["schemes"][scheme]
        sc = {
            "run1_and_run2_exist": r1_path.is_file() and r2_path.is_file(),
            "atlas_cells_per_mixture_100": cfg.get("atlas_cells_per_mixture") == 100,
            "pca_rank_16": cfg.get("pca_rank") == 16,
            "pca_predictor_mlp": cfg.get("hyperparameters", {}).get("pca_predictor") == "mlp",
            "n_methods_13": len(cfg.get("methods", [])) == 13,
            "valid_prediction_hashes_match_expected": (
                r1.get("prediction_accounting", {}).get("valid_prediction_hashes") == exp_runs
                and r2.get("prediction_accounting", {}).get("valid_prediction_hashes") == exp_runs
            ),
            "reproducibility_digest_exact_match": (
                r1.get("reproducibility_digest") == r2.get("reproducibility_digest")
                and r1.get("reproducibility_digest") == s_info.get("run1_reproducibility_digest")
            ),
            "git_commit_matches_live_head": (
                r1.get("execution_provenance", {}).get("git_commit") == live_head
            ),
            "all_real_claims_blocked_in_synthetic": all(
                c.get("real_scientific_claim_eligible") is False
                for c in r1.get("claims", {}).values()
            ),
            "pca_architecture_signatures_unique_1": (
                len(set(r1.get("architecture_signature_digests", {}).values())) == 1
            ),
            "k4_rank_16_all_5_arms": all(
                r1.get("aggregated", {}).get("methods_by_budget", {}).get("4", {}).get(arm, {}).get("effective_ranks_observed") == [16]
                for arm in _PCA_5_ARMS
            ),
        }
        checks["schemes"][scheme] = sc
        all_ok = all_ok and all(sc.values())

    checks["all_verified"] = all_ok
    return checks


def run_all_s04_challenges(work_dir: Path | None = None) -> dict[str, Any]:
    """Execute all 23 adversarial challenges C01..C23 plus independent qualification audit."""
    if work_dir is None:
        with tempfile.TemporaryDirectory() as td:
            return run_all_s04_challenges(Path(td))

    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    def _sub(name: str) -> Path:
        p = work_dir / name
        p.mkdir(parents=True, exist_ok=True)
        return p

    vectors: list[dict[str, Any]] = [
        challenge_01_max_draws_1_with_5_declared(_sub("c01")),
        challenge_02_max_folds_below_declared(_sub("c02")),
        challenge_03_missing_method_outputs(_sub("c03")),
        challenge_04_unavailable_methods_counted_successful(_sub("c04")),
        challenge_05_missing_predictions_counted_matching_hashes(),
        challenge_06_required_controls_silently_skipped(),
        challenge_07_invalid_scientific_claims_missing_evidence(),
        challenge_08_placeholder_execution_provenance(),
        challenge_09_incorrect_executing_git_revision(),
        challenge_10_reopen_sealed_evaluation_after_restart(_sub("c10")),
        challenge_11_replace_expected_experiment_manifest(_sub("c11")),
        challenge_12_eval_rna_entering_training_transforms(_sub("c12")),
        challenge_13_fifth_donor_exposure_in_4_donor_run(),
        challenge_14_inconsistent_gene_orders(),
        challenge_15_incompatible_encoder_features(),
        challenge_16_incorrect_atlas_mixture_size(),
        challenge_17_unintended_paired_vs_atlas_architecture_diff(),
        challenge_18_synthetic_results_misclassified_as_real(_sub("c18")),
        challenge_19_duplicate_or_misaligned_real_adapter_rows(_sub("c19")),
        challenge_20_failure_to_preserve_original_sealed_evidence(),
        challenge_21_real_preflight_accidentally_reading_outcomes(_sub("c21")),
        challenge_22_graphical_annotation_coordinate_conversion_errors(_sub("c22")),
        challenge_23_unsupported_confirmatory_or_generalization_claims(_sub("c23")),
    ]
    tier_counts = {t: 0 for t in CHALLENGE_S04_CLASSES}
    confirmed_defects: list[str] = []
    for v in vectors:
        tier_counts[v["tier"]] += 1
        if v["defect_confirmed"]:
            confirmed_defects.append(v["vector_id"])

    qual_audit = verify_full_qualification_artifacts(ROOT)
    return {
        "schema": "s04.challenge.v1",
        "n_vectors": len(vectors),
        "tier_counts": tier_counts,
        "confirmed_defect_vectors": confirmed_defects,
        "vectors": vectors,
        "full_qualification_audit": qual_audit,
    }
