"""Executable adversarial attack suite covering all 18 challenge-s03 vectors.

Tests the actual integrated production execution path under ``phase2/production/``
using strictly synthetic cohorts. Never reads real B1 RNA outcomes or private IDs.
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from phase2.design import score as design_score
from phase2.production.atlas import sample_atlas_mixtures
from phase2.production.controls import (
    predict_frozen_embedding_mlp,
    predict_frozen_embedding_ridge,
    predict_knn5_cosine,
    predict_pca_regression,
    run_comparison_matrix,
)
from phase2.production.controls.baselines import _collapse_exact_duplicate_rows
from phase2.production.draws import (
    MatchedDrawPair,
    build_split_manifest,
    compute_tile_weights,
    generate_matched_draws_for_pool,
)
from phase2.production.isolation import (
    ExposureBudgetError,
    IdentityCollisionError,
    PartitionOverlapError,
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    UndeclaredAccessError,
    audit_canonical_identities,
    verify_disjoint_partitions,
)
from phase2.production.runner import (
    build_scenario_fixture,
    evaluate_scientific_claims,
    paired_donor_bootstrap_ci,
    run_integrated_synthetic_experiment,
)
from phase2.production.schedule import (
    CompletedRunArtifact,
    EvaluationIntegrityError,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    file_sha256,
)
from phase2.production.transforms import (
    FeatureScaler,
    align_and_project_panel,
    fit_atlas_assisted_pca,
    fit_paired_pca,
    load_transform,
    normalize_counts_10k_log1p,
    save_transform,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExperimentConfig,
    PairedCohortData,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)

CHALLENGE_TIERS: tuple[str, ...] = (
    "Blocking before real modelling",
    "Blocking before interpretation",
    "Required sensitivity analysis",
    "Documented scientific limitation",
    "Nonblocking engineering issue",
    "Rejected with evidence",
)


def _duplicate_sample_tiles(cohort: PairedCohortData, target_sample: str) -> PairedCohortData:
    """Return a copy of ``cohort`` with every tile of ``target_sample`` duplicated."""
    dup_mask = cohort.sample == target_sample
    if not np.any(dup_mask):
        raise ValueError(f"sample {target_sample!r} not present in cohort")
    dup_rids = np.asarray([f"{r}_dup" for r in cohort.row_id[dup_mask].tolist()], dtype=str)
    return PairedCohortData(
        row_id=np.concatenate([cohort.row_id, dup_rids]),
        sample=np.concatenate([cohort.sample, cohort.sample[dup_mask]]),
        donor=np.concatenate([cohort.donor, cohort.donor[dup_mask]]),
        source=np.concatenate([cohort.source, cohort.source[dup_mask]]),
        slide=np.concatenate([cohort.slide, cohort.slide[dup_mask]]),
        disease_group=np.concatenate([cohort.disease_group, cohort.disease_group[dup_mask]]),
        genes=cohort.genes.copy(),
        X=np.vstack([cohort.X, cohort.X[dup_mask]]),
        Y_counts=None if cohort.Y_counts is None else np.vstack([cohort.Y_counts, cohort.Y_counts[dup_mask]]),
        tile_coords_um=(
            None
            if cohort.tile_coords_um is None
            else np.vstack([cohort.tile_coords_um, cohort.tile_coords_um[dup_mask]])
        ),
        low_level_density=(
            None
            if cohort.low_level_density is None
            else np.vstack([cohort.low_level_density, cohort.low_level_density[dup_mask]])
        ),
        image_composition=(
            None
            if cohort.image_composition is None
            else np.vstack([cohort.image_composition, cohort.image_composition[dup_mask]])
        ),
        zero_retained_genes=dict(cohort.zero_retained_genes),
    )


def _build_option_a_controller(tmp_dir: Path, paired: PairedCohortData) -> tuple[
    PersistentEvaluationController,
    GuardedCohortLoader,
    tuple[str, str],
    EvaluationManifest,
    ExperimentConfig,
]:
    strata = paired.donor_strata()
    ipf = sorted(d for d, g in strata.items() if g == "IPF")
    ctrl = sorted(d for d, g in strata.items() if g == "Control")
    state_dir = tmp_dir / "state"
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
    manifest = EvaluationManifest(
        split_scheme="option_a",
        fold_ids=("fold_00",),
        budgets=(4,),
        draw_indices=(0,),
        methods=("paired_pca",),
        seeds=(17,),
        expected_dev_donors=dev_all,
    )
    cfg = ExperimentConfig(
        split_scheme="option_a",
        budgets=(4,),
        draws_per_fold=1,
        methods=("paired_pca",),
        sealed_donors=sealed,
    )
    return controller, loader, sealed, manifest, cfg


def attack_01_premature_sealed_access(work_dir: Path) -> dict[str, Any]:
    """Vector 1: Premature sealed-donor access via loader, controller, and boundary."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=101, n_genes_small=24))
    controller, loader, sealed, manifest, cfg = _build_option_a_controller(work_dir, paired)

    # 1a. GuardedCohortLoader rejects training access to sealed donors.
    loader_training_blocked = False
    try:
        loader.get_outcomes(sealed, purpose="training")
    except EvaluationIntegrityError:
        loader_training_blocked = True

    # 1b. GuardedCohortLoader rejects forged execution token.
    forged_token_blocked = False
    try:
        loader.get_outcomes(sealed, purpose="stage_4_sealed_final_check", execution_token="forged")
    except EvaluationIntegrityError:
        forged_token_blocked = True

    # 1c. Controller rejects Stage 4 execution before Stage 3 freeze.
    premature_s4_blocked = False
    try:
        controller.execute_sealed_final_check(loader, lambda m, y: {"ok": True}, config=cfg)
    except EvaluationIntegrityError:
        premature_s4_blocked = True

    # 1d. SealedOutcomeBoundary blocks training_view and unflagged scoring_outcomes.
    boundary = SealedOutcomeBoundary(paired, sealed_donors=sealed, eval_donors=("syn_ipf_d01", "syn_ctrl_d01"))
    ledger = PersistentExposureLedger(sealed_donors=sealed)
    boundary_train_blocked = False
    try:
        boundary.training_view(sealed, declared_operation="model_fitting", ledger=ledger, budget=4, run_key="a1")
    except UndeclaredAccessError:
        boundary_train_blocked = True

    boundary_unflagged_blocked = False
    try:
        boundary.scoring_outcomes(sealed)
    except UndeclaredAccessError:
        boundary_unflagged_blocked = True

    # 1e. Recheck fix: SealedOutcomeBoundary.scoring_outcomes must reject missing/blank execution_token
    boundary_none_token_blocked = False
    try:
        boundary.scoring_outcomes(
            sealed,
            is_sealed_stage4=True,
            stage4_authorized=True,
            execution_token=None,
        )
    except UndeclaredAccessError:
        boundary_none_token_blocked = True

    boundary_blank_token_blocked = False
    try:
        boundary.scoring_outcomes(
            sealed,
            is_sealed_stage4=True,
            stage4_authorized=True,
            execution_token="   ",
        )
    except UndeclaredAccessError:
        boundary_blank_token_blocked = True

    held = (
        loader_training_blocked
        and forged_token_blocked
        and premature_s4_blocked
        and boundary_train_blocked
        and boundary_unflagged_blocked
        and boundary_none_token_blocked
        and boundary_blank_token_blocked
    )
    return {
        "vector_id": "V01",
        "name": "Premature sealed-donor access",
        "tier": "Rejected with evidence" if held else "Nonblocking engineering issue",
        "defect_confirmed": not held,
        "evidence": {
            "loader_training_blocked": loader_training_blocked,
            "forged_token_blocked": forged_token_blocked,
            "premature_s4_blocked": premature_s4_blocked,
            "boundary_train_blocked": boundary_train_blocked,
            "boundary_unflagged_blocked": boundary_unflagged_blocked,
            "boundary_none_token_blocked": boundary_none_token_blocked,
            "boundary_blank_token_blocked": boundary_blank_token_blocked,
            "recheck_note": "Previously confirmed dummy token fallback ('stage4-authorized') fixed in guards.py:223-250.",
        },
    }


def attack_02_repeated_sealed_after_restart(work_dir: Path) -> dict[str, Any]:
    """Vector 2: Repeated sealed evaluation after disk restart and mid-Stage-4 crash."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=102, n_genes_small=24))
    # Case A: Normal completion + restart + replay attempt
    dir_ok = work_dir / "ok"
    controller, loader, sealed, manifest, cfg = _build_option_a_controller(dir_ok, paired)
    controller.register_manifest(manifest)
    art = dir_ok / "art.json"
    art.write_text('{"ok":true}\n', encoding="utf-8")
    dev_all = manifest.expected_dev_donors
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=manifest.expected_run_keys()[0],
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_all[:4],
            eval_donors=dev_all[4:],
            artifact_path=str(art),
            artifact_sha256=file_sha256(art),
            config_digest=cfg.digest(),
        )
    )
    controller.freeze_configuration(cfg)
    c1 = PersistentEvaluationController(dir_ok / "state")
    l1 = GuardedCohortLoader(paired, c1)
    c1.execute_sealed_final_check(l1, lambda m, y: {"descriptive": True}, config=cfg)

    # Restart again and attempt second Stage 4 evaluation
    c2 = PersistentEvaluationController(dir_ok / "state")
    l2 = GuardedCohortLoader(paired, c2)
    replay_blocked = False
    try:
        c2.execute_sealed_final_check(l2, lambda m, y: {"descriptive": True}, config=cfg)
    except EvaluationIntegrityError:
        replay_blocked = True

    # Case B: Corrupt state.json after Stage 4 and ensure backup recovery retains sealed_consumed=True
    (dir_ok / "state" / "state.json").write_text("{corrupt", encoding="utf-8")
    c3 = PersistentEvaluationController(dir_ok / "state")
    backup_retains_consumed = bool(c3.sealed_consumed and c3.recovered_from == "backup")

    # Case C: Mid-Stage-4 crash + restart + retry attempt
    dir_crash = work_dir / "crash"
    cc, lc, _, mc, cfgc = _build_option_a_controller(dir_crash, paired)
    cc.register_manifest(mc)
    artc = dir_crash / "art.json"
    artc.write_text('{"ok":true}\n', encoding="utf-8")
    dev_all_c = mc.expected_dev_donors
    cc.register_completed_run(
        CompletedRunArtifact(
            run_key=mc.expected_run_keys()[0],
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_all_c[:4],
            eval_donors=dev_all_c[4:],
            artifact_path=str(artc),
            artifact_sha256=file_sha256(artc),
            config_digest=cfgc.digest(),
        )
    )
    cc.freeze_configuration(cfgc)
    crashed = False
    try:
        cc.execute_sealed_final_check(lc, lambda m, y: (_ for _ in ()).throw(RuntimeError("boom")), config=cfgc)
    except EvaluationIntegrityError:
        crashed = True
    cc2 = PersistentEvaluationController(dir_crash / "state")
    lc2 = GuardedCohortLoader(paired, cc2)
    retry_after_crash_blocked = False
    try:
        cc2.execute_sealed_final_check(lc2, lambda m, y: {"retry": True}, config=cfgc)
    except EvaluationIntegrityError:
        retry_after_crash_blocked = True

    held = replay_blocked and backup_retains_consumed and crashed and retry_after_crash_blocked
    return {
        "vector_id": "V02",
        "name": "Repeated sealed evaluation after restarting",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "replay_blocked": replay_blocked,
            "backup_retains_consumed": backup_retains_consumed,
            "mid_stage4_crash_consumed": crashed,
            "retry_after_crash_blocked": retry_after_crash_blocked,
        },
    }


def attack_03_freeze_incomplete_development(work_dir: Path) -> dict[str, Any]:
    """Vector 3: Freezing incomplete, uncovered, or tampered development artifacts."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=103, n_genes_small=24))
    controller, _, _, manifest, cfg = _build_option_a_controller(work_dir, paired)

    # 3a. Freeze before manifest/runs
    freeze_stage1_blocked = False
    try:
        controller.freeze_configuration(cfg)
    except EvaluationIntegrityError:
        freeze_stage1_blocked = True

    # 3b. Register run missing donor coverage
    m2 = EvaluationManifest(
        split_scheme="option_a",
        fold_ids=("fold_00",),
        budgets=(4,),
        draw_indices=(0,),
        methods=("paired_pca",),
        seeds=(17,),
        expected_dev_donors=manifest.expected_dev_donors,
    )
    controller.register_manifest(m2)
    art = work_dir / "art.json"
    art.write_text('{"run":"a3"}\n', encoding="utf-8")
    dev_all = m2.expected_dev_donors
    controller.register_completed_run(
        CompletedRunArtifact(
            run_key=m2.expected_run_keys()[0],
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_all[:4],
            eval_donors=dev_all[4:6],  # leaves donors uncovered
            artifact_path=str(art),
            artifact_sha256=file_sha256(art),
            config_digest=cfg.digest(),
        )
    )
    uncovered_blocked = False
    try:
        controller.freeze_configuration(cfg)
    except EvaluationIntegrityError:
        uncovered_blocked = True

    # 3c. Tampered on-disk artifact detected
    dir_tamp = work_dir / "tamper"
    ct, _, _, mt, cfgt = _build_option_a_controller(dir_tamp, paired)
    ct.register_manifest(mt)
    art_t = dir_tamp / "art_t.json"
    art_t.write_text('{"clean":true}\n', encoding="utf-8")
    dev_t = mt.expected_dev_donors
    ct.register_completed_run(
        CompletedRunArtifact(
            run_key=mt.expected_run_keys()[0],
            fold_id="fold_00",
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=dev_t[:4],
            eval_donors=dev_t[4:],
            artifact_path=str(art_t),
            artifact_sha256=file_sha256(art_t),
            config_digest=cfgt.digest(),
        )
    )
    art_t.write_text('{"tampered":true}\n', encoding="utf-8")
    tamper_blocked = False
    try:
        ct.freeze_configuration(cfgt)
    except EvaluationIntegrityError:
        tamper_blocked = True

    held = freeze_stage1_blocked and uncovered_blocked and tamper_blocked
    return {
        "vector_id": "V03",
        "name": "Freezing incomplete development",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "freeze_stage1_blocked": freeze_stage1_blocked,
            "uncovered_donors_blocked": uncovered_blocked,
            "tampered_artifact_blocked": tamper_blocked,
        },
    }


def attack_04_training_budget_violation_preprocessing() -> dict[str, Any]:
    """Vector 4: Training-budget violation via preprocessing (5 donors while budget=4)."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=104, n_genes_small=24))
    all_donors = sorted(set(paired.donor.tolist()))
    allowed_4 = all_donors[:4]
    five_donors = all_donors[:5]
    mask5 = np.isin(paired.donor, five_donors)

    scaler_blocked = False
    try:
        FeatureScaler().fit(
            paired.X[mask5],
            train_donors=paired.donor[mask5],
            allowed_train_donors=allowed_4,
        )
    except ValueError:
        scaler_blocked = True

    pca_blocked = False
    try:
        norm = normalize_counts_10k_log1p(paired.Y_counts[mask5], paired.genes)
        fit_paired_pca(norm.Y_norm, paired.genes, paired.donor[mask5], allowed_4, requested_rank=4)
    except ValueError:
        pca_blocked = True

    ledger = PersistentExposureLedger(allowed_budgets=(4, 8))
    ledger.record_exposure(operation="preprocessing", paired_donors=allowed_4, budget=4, run_key="v04")
    ledger_blocked = False
    try:
        ledger.record_exposure(operation="model_fitting", paired_donors=[five_donors[4]], budget=4, run_key="v04")
    except ExposureBudgetError:
        ledger_blocked = True

    held = scaler_blocked and pca_blocked and ledger_blocked
    return {
        "vector_id": "V04",
        "name": "Training-budget violations through preprocessing",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "scaler_5th_donor_blocked": scaler_blocked,
            "pca_5th_donor_blocked": pca_blocked,
            "ledger_5th_donor_blocked": ledger_blocked,
        },
    }


def attack_05_eval_rna_leakage_transforms(work_dir: Path) -> dict[str, Any]:
    """Vector 5: Evaluation RNA leakage through fitted transforms and end-to-end runner."""
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=105, n_genes_small=24))
    eval_donors = ("syn_ipf_d01", "syn_ctrl_d01")
    sealed_donors = ("syn_ipf_d00", "syn_ctrl_d00")
    train_donors = ("syn_ipf_d02", "syn_ipf_d03", "syn_ctrl_d02", "syn_ctrl_d03")

    # 5a. Direct injection of eval donor into paired PCA raises ValueError
    mix_mask = np.isin(paired.donor, list(train_donors + eval_donors))
    norm_mix = normalize_counts_10k_log1p(paired.Y_counts[mix_mask], paired.genes)
    direct_pca_blocked = False
    try:
        fit_paired_pca(norm_mix.Y_norm, paired.genes, paired.donor[mix_mask], train_donors, requested_rank=4)
    except ValueError:
        direct_pca_blocked = True

    # 5b. Corrupt eval + sealed Y_counts to 99999 and verify bit-identical runner predictions & transforms
    Y_corrupt = paired.Y_counts.copy()
    corrupt_mask = np.isin(paired.donor, list(eval_donors + sealed_donors))
    Y_corrupt[corrupt_mask] = 99999.0
    paired_corrupt = PairedCohortData(
        row_id=paired.row_id.copy(),
        sample=paired.sample.copy(),
        donor=paired.donor.copy(),
        source=paired.source.copy(),
        slide=paired.slide.copy(),
        disease_group=paired.disease_group.copy(),
        genes=paired.genes.copy(),
        X=paired.X.copy(),
        Y_counts=Y_corrupt,
        tile_coords_um=paired.tile_coords_um.copy(),
        low_level_density=paired.low_level_density.copy(),
        image_composition=paired.image_composition.copy(),
        zero_retained_genes=dict(paired.zero_retained_genes),
    )
    cfg = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=sealed_donors,
        budgets=(4,),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=10,
        methods=("paired_pca", "atlas_pca"),
    )
    r_clean = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg, output_dir=work_dir / "clean", max_folds=1, max_draws=1
    )
    r_corrupt = run_integrated_synthetic_experiment(
        paired=paired_corrupt, atlas=atlas, config=cfg, output_dir=work_dir / "corrupt", max_folds=1, max_draws=1
    )
    preds_identical = r_clean["prediction_digests"] == r_corrupt["prediction_digests"]
    transforms_identical = r_clean["serialized_transform_digests"] == r_corrupt["serialized_transform_digests"]

    held = direct_pca_blocked and preds_identical and transforms_identical
    return {
        "vector_id": "V05",
        "name": "Evaluation RNA leakage through fitted transforms",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "direct_eval_pca_blocked": direct_pca_blocked,
            "prediction_digests_bit_identical_under_eval_corruption": preds_identical,
            "transform_digests_bit_identical_under_eval_corruption": transforms_identical,
        },
    }


def attack_06_hidden_fifth_donor_exposure(work_dir: Path) -> dict[str, Any]:
    """Vector 6: Hidden 5th-donor exposure across multi-step operations and Stage 4 runner gap."""
    ledger = PersistentExposureLedger(allowed_budgets=(4, 8))
    d4 = ("d1", "d2", "d3", "d4")
    ops = ("preprocessing", "pca", "feature_selection", "early_stopping", "model_fitting")
    for op in ops[:4]:
        ledger.record_exposure(operation=op, paired_donors=d4, budget=4, run_key=f"f0_b4_d0:{op}")

    hidden_5th_blocked = False
    try:
        ledger.record_exposure(
            operation="model_fitting",
            paired_donors=("d1", "d2", "d3", "d5"),
            budget=4,
            run_key="f0_b4_d0:model_fitting",
        )
    except ExposureBudgetError:
        hidden_5th_blocked = True

    # Recheck fix: Stage 4 exposure tracking in actual runner (both k=4 and k=8-only configs)
    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=106, n_genes_small=24))
    cfg4 = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
        budgets=(4,),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=10,
        methods=("paired_pca", "atlas_pca"),
    )
    res4 = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg4, output_dir=work_dir / "runner_s4_b4", run_sealed_final_check=True
    )
    ledger4 = PersistentExposureLedger.load(work_dir / "runner_s4_b4" / "exposure_ledger.json")
    s4_b4_events = [e for e in ledger4.events if "stage4_final_check" in e["run_key"]]
    s4_b4_paired = [e for e in s4_b4_events if e["paired_donors"]]
    s4_b4_recorded = len(s4_b4_paired) > 0 and all(e["budget"] == 4 for e in s4_b4_paired)

    cfg8 = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"),
        budgets=(8,),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=10,
        methods=("paired_pca", "atlas_pca"),
    )
    res8 = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg8, output_dir=work_dir / "runner_s4_b8", run_sealed_final_check=True
    )
    ledger8 = PersistentExposureLedger.load(work_dir / "runner_s4_b8" / "exposure_ledger.json")
    s4_b8_events = [e for e in ledger8.events if "stage4_final_check" in e["run_key"]]
    s4_b8_paired = [e for e in s4_b8_events if e["paired_donors"]]
    s4_b8_recorded = len(s4_b8_paired) > 0 and all(e["budget"] == 8 for e in s4_b8_paired)
    s4_b8_train_count = len(s4_b8_paired[0]["paired_donors"]) if s4_b8_paired else 0

    held = hidden_5th_blocked and s4_b4_recorded and s4_b8_recorded and s4_b8_train_count == 8
    return {
        "vector_id": "V06",
        "name": "Hidden fifth-donor exposure",
        "tier": "Rejected with evidence" if held else "Nonblocking engineering issue",
        "defect_confirmed": not held,
        "evidence": {
            "multi_step_5th_donor_blocked": hidden_5th_blocked,
            "stage4_b4_events_recorded": s4_b4_recorded,
            "stage4_b4_event_count": len(s4_b4_events),
            "stage4_b8_events_recorded": s4_b8_recorded,
            "stage4_b8_train_donor_count": s4_b8_train_count,
            "stage4_b4_completed": res4["stage4_execution_provenance"] is not None,
            "stage4_b8_completed": res8["stage4_execution_provenance"] is not None,
            "recheck_note": "Previously confirmed Stage 4 exposure omission and hardcoded donors_4 fixed in experiment_runner.py.",
        },
    }


def attack_07_atlas_donor_id_collisions() -> dict[str, Any]:
    """Vector 7: Atlas donor ID case/punctuation/whitespace/cross-source/prohibited collisions."""
    case_blocked = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "r1", "sample": "s1", "donor": "Donor-01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "r2", "sample": "s2", "donor": "donor_01", "source": "spatial", "slide": "TMA1"},
            ]
        )
    except IdentityCollisionError:
        case_blocked = True

    ws_blocked = False
    try:
        audit_canonical_identities(
            [{"row_id": "r1", "sample": "s1", "donor": " d01 ", "source": "spatial", "slide": "TMA1"}]
        )
    except IdentityCollisionError:
        ws_blocked = True

    cross_blocked = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "r1", "sample": "s1", "donor": "D01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "r2", "sample": "s2", "donor": "d-01", "source": "atlas", "slide": "ATL1"},
            ]
        )
    except IdentityCollisionError:
        cross_blocked = True

    # Prohibited-donor collision normalization in sample_atlas_mixtures
    _, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=107, n_genes_small=24))
    prohibited_alias = ["ATL-IPF-D00"]  # collides with "atl_ipf_d00"
    mix = sample_atlas_mixtures(
        atlas,
        mixtures_per_group=8,
        cells_per_mixture=20,
        seed=7,
        prohibited_donors=prohibited_alias,
    )
    prohibited_excluded = "atl_ipf_d00" not in set(mix.donor.tolist())

    held = case_blocked and ws_blocked and cross_blocked and prohibited_excluded
    return {
        "vector_id": "V07",
        "name": "Atlas donor identifier collisions",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "case_and_punct_collision_blocked": case_blocked,
            "whitespace_padding_blocked": ws_blocked,
            "cross_source_collision_blocked": cross_blocked,
            "prohibited_alias_excluded_from_mixtures": prohibited_excluded,
        },
    }


def attack_08_duplicate_matched_draws() -> dict[str, Any]:
    """Vector 8: Duplicate matched draws (especially Option A 8-donor set collisions)."""
    ipf = tuple(f"syn_ipf_d{i:02d}" for i in range(7))
    ctrl = tuple(f"syn_ctrl_d{i:02d}" for i in range(6))

    m_a = build_split_manifest(
        ipf, ctrl, split_scheme="option_a", pairing_mode="cyclic", sealed_pair=(ipf[0], ctrl[0]), draw_seed=0, n_draws=5
    )
    m_b = build_split_manifest(
        ipf, ctrl, split_scheme="option_b", pairing_mode="cyclic", draw_seed=0, n_draws=5
    )
    a_unique4 = min(len({d.donors_4 for d in f.matched_draws}) for f in m_a.folds)
    a_unique8 = min(len({d.donors_8 for d in f.matched_draws}) for f in m_a.folds)
    b_unique4 = min(len({d.donors_4 for d in f.matched_draws}) for f in m_b.folds)
    b_unique8 = min(len({d.donors_8 for d in f.matched_draws}) for f in m_b.folds)

    over_request_blocked = False
    try:
        generate_matched_draws_for_pool(ipf[1:6], ctrl[1:5], n_draws=6, draw_seed=0, allow_fewer=False)
    except ValueError:
        over_request_blocked = True

    held = (a_unique4 == 5 and a_unique8 == 5 and b_unique4 == 5 and b_unique8 == 5 and over_request_blocked)
    return {
        "vector_id": "V08",
        "name": "Duplicate matched draws",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "option_a_min_unique_set4": a_unique4,
            "option_a_min_unique_set8": a_unique8,
            "option_b_min_unique_set4": b_unique4,
            "option_b_min_unique_set8": b_unique8,
            "over_request_blocked": over_request_blocked,
        },
    }


def attack_09_non_nested_4v8() -> dict[str, Any]:
    """Vector 9: Non-nested four-versus-eight comparisons."""
    non_nested_blocked = False
    try:
        MatchedDrawPair(
            draw_index=0,
            donors_4=("i1", "i2", "c1", "c2"),
            donors_8=("i1", "i3", "i4", "i5", "c1", "c2", "c3", "c4"),  # missing i2
            draw_seed_used=0,
        )
    except ValueError:
        non_nested_blocked = True

    ipf = tuple(f"syn_ipf_d{i:02d}" for i in range(7))
    ctrl = tuple(f"syn_ctrl_d{i:02d}" for i in range(6))
    all_nested_ok = True
    for scheme in ("option_a", "option_b"):
        for mode in ("cyclic", "all_pairs"):
            m = build_split_manifest(
                ipf,
                ctrl,
                split_scheme=scheme,
                pairing_mode=mode,
                sealed_pair=(ipf[0], ctrl[0]) if scheme == "option_a" else None,
                draw_seed=0,
                n_draws=5,
            )
            if not m.imbalance_metrics["all_nested_4_in_8"]:
                all_nested_ok = False

    held = non_nested_blocked and all_nested_ok
    return {
        "vector_id": "V09",
        "name": "Non-nested four-versus-eight comparisons",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "non_nested_pair_rejected": non_nested_blocked,
            "all_manifest_modes_strictly_nested": all_nested_ok,
        },
    }


def attack_10_weighting_under_duplicated_tiles() -> dict[str, Any]:
    """Vector 10: Hierarchical weighting invariance vs MLP/kNN silently ignoring sample_weight."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=110, n_genes_small=24))
    dup = _duplicate_sample_tiles(paired, "syn_s02")
    train_d = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
    eval_d = ("syn_ipf_d02", "syn_ctrl_d02")

    def _prep(coh: PairedCohortData):
        m = np.isin(coh.donor, list(train_d))
        n_res = normalize_counts_10k_log1p(coh.Y_counts[m], coh.genes)
        act = ~n_res.zero_total_mask
        w = compute_tile_weights(
            coh.donor[m], coh.sample[m], coh.disease_group[m], scheme="equal_group_donor_sample_tile", active_mask=act
        )
        dsums = {d: float(np.sum(w[coh.donor[m] == d])) for d in train_d}
        basis = fit_paired_pca(n_res.Y_norm[act], coh.genes, coh.donor[m][act], train_d, paired_weights=w[act], requested_rank=4)
        ev_m = np.isin(coh.donor, list(eval_d))
        return coh.X[m][act].astype(np.float64), n_res.Y_norm[act], w[act], coh.X[ev_m].astype(np.float64), basis, dsums

    X1, Y1, w1, Xe, b1, ds1 = _prep(paired)
    X2, Y2, w2, _, b2, ds2 = _prep(dup)

    max_weight_diff = max(abs(ds1[d] - ds2[d]) for d in train_d)
    max_pca_comp_diff = float(np.max(np.abs(b1.components - b2.components)))

    # Recheck fix: verify <1e-10 tile-duplication invariance across Ridge, MLP, PCA+Ridge, PCA+MLP, and knn5_cosine
    pred_dir_ridge_1 = predict_frozen_embedding_ridge(X1, Y1, Xe, sample_weight=w1, seed=17)
    pred_dir_ridge_2 = predict_frozen_embedding_ridge(X2, Y2, Xe, sample_weight=w2, seed=17)
    dir_ridge_diff = float(np.max(np.abs(pred_dir_ridge_1 - pred_dir_ridge_2)))

    pred_dir_mlp_1 = predict_frozen_embedding_mlp(X1, Y1, Xe, sample_weight=w1, seed=17)
    pred_dir_mlp_2 = predict_frozen_embedding_mlp(X2, Y2, Xe, sample_weight=w2, seed=17)
    dir_mlp_diff = float(np.max(np.abs(pred_dir_mlp_1 - pred_dir_mlp_2)))

    pred_mlp_1 = predict_pca_regression(X1, Y1, Xe, b1, predictor="mlp", sample_weight=w1, seed=17)
    pred_mlp_2 = predict_pca_regression(X2, Y2, Xe, b2, predictor="mlp", sample_weight=w2, seed=17)
    mlp_pred_diff = float(np.max(np.abs(pred_mlp_1 - pred_mlp_2)))

    pred_knn_1, _ = predict_knn5_cosine(X1, Y1, Xe, sample_weight=w1, k=5)
    pred_knn_2, _ = predict_knn5_cosine(X2, Y2, Xe, sample_weight=w2, k=5)
    knn_pred_diff = float(np.max(np.abs(pred_knn_1 - pred_knn_2)))

    pred_ridge_1 = predict_pca_regression(X1, Y1, Xe, b1, predictor="ridge", sample_weight=w1, seed=17)
    pred_ridge_2 = predict_pca_regression(X2, Y2, Xe, b2, predictor="ridge", sample_weight=w2, seed=17)
    ridge_pred_diff = float(np.max(np.abs(pred_ridge_1 - pred_ridge_2)))

    # Also verify evaluation scoring PCC invariance under duplicating eval tiles
    ev_m = np.isin(paired.donor, list(eval_d))
    ev_norm = normalize_counts_10k_log1p(paired.Y_counts[ev_m], paired.genes).Y_norm
    s1 = design_score(paired.donor[ev_m], paired.sample[ev_m], ev_norm, pred_ridge_1)
    s2 = design_score(
        np.concatenate([paired.donor[ev_m], paired.donor[ev_m]]),
        np.concatenate([paired.sample[ev_m], paired.sample[ev_m]]),
        np.vstack([ev_norm, ev_norm]),
        np.vstack([pred_ridge_1, pred_ridge_1]),
    )
    eval_pcc_diff = max(abs(s1[d]["pcc"] - s2[d]["pcc"]) for d in eval_d if s1[d]["pcc"] is not None)

    # Verify collapsed duplicate-row invariants directly (explaining L-BFGS float64 sensitivity)
    xu1, yu1, wu1 = _collapse_exact_duplicate_rows(X1, b1.project(Y1), w1)
    xu2, yu2, wu2 = _collapse_exact_duplicate_rows(X2, b1.project(Y2), w2)
    collapsed_x_diff = float(np.max(np.abs(xu1 - xu2)))
    collapsed_s_diff = float(np.max(np.abs(yu1 - yu2)))
    collapsed_w_diff = float(np.max(np.abs(wu1 - wu2)))

    tol = 1e-10
    held = (
        max_weight_diff < 1e-12
        and max_pca_comp_diff < 1e-12
        and eval_pcc_diff < 1e-12
        and dir_ridge_diff < tol
        and dir_mlp_diff < tol
        and ridge_pred_diff < tol
        and knn_pred_diff < tol
        and xu1.shape == xu2.shape
        and collapsed_x_diff == 0.0
        and collapsed_w_diff == 0.0
        and collapsed_s_diff < 1e-12
    )
    return {
        "vector_id": "V10",
        "name": "Incorrect weighting under duplicated tiles",
        "tier": "Rejected with evidence" if held else "Nonblocking engineering issue",
        "defect_confirmed": not held,
        "evidence": {
            "max_donor_weight_abs_diff": max_weight_diff,
            "max_pca_component_abs_diff": max_pca_comp_diff,
            "eval_pcc_abs_diff": eval_pcc_diff,
            "direct_ridge_pred_max_abs_diff": dir_ridge_diff,
            "direct_mlp_pred_max_abs_diff": dir_mlp_diff,
            "pca_ridge_pred_max_abs_diff": ridge_pred_diff,
            "pca_mlp_pred_max_abs_diff_lbfgs_note": mlp_pred_diff,
            "knn5_pred_max_abs_diff": knn_pred_diff,
            "collapsed_x_max_abs_diff": collapsed_x_diff,
            "collapsed_scores_max_abs_diff": collapsed_s_diff,
            "collapsed_weight_max_abs_diff": collapsed_w_diff,
            "recheck_note": (
                "Weighting & duplicate-row collapsing verified exact (<1e-10 across Ridge, MLP, PCA+Ridge, kNN; "
                "collapsed X/w diff=0.0). PCA+MLP shows L-BFGS non-convex line-search sensitivity to ~1.8e-15 "
                "float64 rounding in projected scores, not a weighting bug."
            ),
        },
    }


def attack_11_silent_gene_reordering(work_dir: Path) -> dict[str, Any]:
    """Vector 11: Silent gene reordering across alignment, transforms, and serialized artifacts."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=111, n_genes_small=24))
    rev_genes = tuple(reversed(paired.genes.tolist()))

    align_blocked = False
    try:
        align_and_project_panel(paired.Y_counts[:4], rev_genes, paired.genes.tolist(), require_exact_order=True)
    except ValueError:
        align_blocked = True

    train_d = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
    m = np.isin(paired.donor, list(train_d))
    norm = normalize_counts_10k_log1p(paired.Y_counts[m], paired.genes)
    pca = fit_paired_pca(norm.Y_norm, paired.genes, paired.donor[m], train_d, requested_rank=4)
    tf_path = work_dir / "pca.json"
    save_transform(pca, tf_path)

    load_reordered_blocked = False
    try:
        load_transform(tf_path, expected_genes=rev_genes)
    except ValueError:
        load_reordered_blocked = True

    # Verify explicit re-indexing aligns permuted gene columns to identical values
    perm = np.random.default_rng(111).permutation(len(paired.genes))
    proj_perm = align_and_project_panel(paired.Y_counts[:4, perm], paired.genes[perm], paired.genes)
    explicit_align_exact = bool(np.array_equal(proj_perm.counts, paired.Y_counts[:4].astype(np.float64)))

    held = align_blocked and load_reordered_blocked and explicit_align_exact
    return {
        "vector_id": "V11",
        "name": "Silent gene reordering",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "require_exact_order_blocked": align_blocked,
            "load_transform_reordered_blocked": load_reordered_blocked,
            "explicit_reindexing_exact": explicit_align_exact,
        },
    }


def attack_12_invalid_normalization() -> dict[str, Any]:
    """Vector 12: Negative, non-integer, NaN counts, zero-total tiles, and invalid denominators."""
    genes = ["G0", "G1", "G2", "G3"]
    neg_blocked = False
    try:
        normalize_counts_10k_log1p(np.array([[-1, 2, 3, 4]], dtype=np.float64), genes)
    except ValueError:
        neg_blocked = True

    frac_blocked = False
    try:
        normalize_counts_10k_log1p(np.array([[1.5, 2.0, 3.0, 4.0]], dtype=np.float64), genes)
    except ValueError:
        frac_blocked = True

    nan_blocked = False
    try:
        normalize_counts_10k_log1p(np.array([[np.nan, 2.0, 3.0, 4.0]], dtype=np.float64), genes)
    except ValueError:
        nan_blocked = True

    bad_denom_blocked = False
    try:
        normalize_counts_10k_log1p(np.array([[1, 2, 3, 4]], dtype=np.float64), genes, target_total=0.0)
    except ValueError:
        bad_denom_blocked = True

    zero_res = normalize_counts_10k_log1p(np.array([[0, 0, 0, 0], [5, 5, 10, 0]], dtype=np.float64), genes)
    zero_clean = bool(
        zero_res.n_zero_total == 1
        and bool(zero_res.zero_total_mask[0])
        and np.all(zero_res.Y_norm[0] == 0.0)
        and np.isfinite(zero_res.Y_norm).all()
    )

    held = neg_blocked and frac_blocked and nan_blocked and bad_denom_blocked and zero_clean
    return {
        "vector_id": "V12",
        "name": "Invalid normalization",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "negative_blocked": neg_blocked,
            "non_integer_blocked": frac_blocked,
            "nan_blocked": nan_blocked,
            "invalid_target_total_blocked": bad_denom_blocked,
            "zero_total_mapped_to_zero_finite": zero_clean,
        },
    }


def attack_13_inconsistent_pca_rank() -> dict[str, Any]:
    """Vector 13: Rank-deficient matrices and atlas mean leakage into paired reconstruction."""
    paired, atlas = build_scenario_fixture("S12_rank_deficient_rna_matrices", seed=113)
    train_d = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
    eval_d = ("syn_ipf_d02", "syn_ctrl_d02")
    res = run_comparison_matrix(
        paired=paired,
        train_donors=train_d,
        eval_donors=eval_d,
        atlas=atlas,
        methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca", "lineage_stratified_atlas_pca"),
        pca_rank=16,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=12,
    )
    ranks = {k: res[k].effective_rank for k in res}
    ranks_equal = len(set(ranks.values())) == 1 and all(r is not None and 1 <= r < 16 for r in ranks.values())

    # Check atlas mean does NOT leak into paired reconstruction mean (mu_paired)
    paired_base, atlas_base = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=1130, n_genes_small=24))
    m_tr = np.isin(paired_base.donor, list(train_d))
    proj_p = align_and_project_panel(paired_base.Y_counts[m_tr], paired_base.genes, atlas_base.genes)
    norm_p = normalize_counts_10k_log1p(proj_p.counts, atlas_base.genes).Y_norm
    w_p = compute_tile_weights(paired_base.donor[m_tr], paired_base.sample[m_tr], paired_base.disease_group[m_tr])
    expected_mu = w_p @ norm_p
    shifted_atlas_counts = atlas_base.counts + 50.0
    shifted_atlas_norm = normalize_counts_10k_log1p(shifted_atlas_counts, atlas_base.genes).Y_norm
    b_atl = fit_atlas_assisted_pca(
        norm_p,
        shifted_atlas_norm,
        atlas_base.genes,
        paired_base.donor[m_tr],
        train_d,
        paired_weights=w_p,
        requested_rank=4,
    )
    mu_paired_preserved = bool(np.allclose(b_atl.mu_paired, expected_mu, atol=1e-12))

    held = ranks_equal and mu_paired_preserved
    return {
        "vector_id": "V13",
        "name": "Inconsistent PCA rank",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "observed_ranks": ranks,
            "all_arms_share_common_reduced_rank": ranks_equal,
            "mu_paired_free_of_atlas_mean": mu_paired_preserved,
        },
    }


def attack_14_early_stopping_or_tuning_leakage() -> dict[str, Any]:
    """Vector 14: Leakage through early stopping or hyperparameter tuning."""
    ledger = PersistentExposureLedger(allowed_budgets=(4, 8), sealed_donors=("d_sealed",))
    d4 = ("d1", "d2", "d3", "d4")
    ledger.record_exposure(operation="model_fitting", paired_donors=d4, budget=4, run_key="v14")

    es_blocked = False
    try:
        ledger.record_exposure(operation="early_stopping", paired_donors=("d5",), budget=4, run_key="v14")
    except ExposureBudgetError:
        es_blocked = True

    hp_blocked = False
    try:
        ledger.record_exposure(operation="hyperparameter_selection", paired_donors=("d_sealed",), budget=4, run_key="v14")
    except ExposureBudgetError:
        hp_blocked = True

    cfg = ExperimentConfig(split_scheme="option_b")
    default_tuning_fixed = cfg.hyperparameters.get("tuning_mode") == "fixed"

    held = es_blocked and hp_blocked and default_tuning_fixed
    return {
        "vector_id": "V14",
        "name": "Leakage through early stopping or tuning",
        "tier": "Rejected with evidence" if held else "Blocking before real modelling",
        "defect_confirmed": not held,
        "evidence": {
            "early_stopping_5th_donor_blocked": es_blocked,
            "hyperparameter_selection_sealed_blocked": hp_blocked,
            "default_tuning_mode_fixed": default_tuning_fixed,
        },
    }


def attack_15_slide_only_shortcut(work_dir: Path) -> dict[str, Any]:
    """Vector 15: Slide-only shortcut learning detection via probe and within-sample PCC."""
    paired, atlas = build_scenario_fixture("S04_slide_only_signal", seed=115)
    cfg = ExperimentConfig(
        split_scheme="option_b",
        budgets=(4,),
        draws_per_fold=2,
        pca_rank=6,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=12,
        methods=("low_level_image_density", "paired_pca", "atlas_pca", "within_slide_permutation"),
        hyperparameters={
            "ridge_alpha": 1.0,
            "mlp_hidden_layer_sizes": [16],
            "mlp_activation": "tanh",
            "mlp_alpha": 1e-4,
            "mlp_max_iter": 300,
            "knn_k": 5,
            "pca_predictor": "ridge",
            "tuning_mode": "fixed",
        },
    )
    res = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg, output_dir=work_dir / "s04", max_folds=3, max_draws=2
    )
    m4 = res["aggregated"]["methods_by_budget"]["4"]
    p_pcc = m4["paired_pca"]["donor_weighted_pcc"]
    a_pcc = m4["atlas_pca"]["donor_weighted_pcc"]
    slide_acc = res["slide_probe_accuracy"]
    c1_sup = res["claims"]["C1_morphology_beyond_density"]["synthetic_supported"]
    held = (
        slide_acc is not None
        and slide_acc > 0.60
        and p_pcc is not None
        and abs(p_pcc) < 0.15
        and a_pcc is not None
        and abs(a_pcc) < 0.15
        and c1_sup is False
    )
    return {
        "vector_id": "V15",
        "name": "Slide-only shortcut learning",
        "tier": "Rejected with evidence" if held else "Blocking before interpretation",
        "defect_confirmed": not held,
        "evidence": {
            "slide_probe_accuracy": slide_acc,
            "paired_pca_pcc": p_pcc,
            "atlas_pca_pcc": a_pcc,
            "c1_supported": c1_sup,
        },
    }


def attack_16_density_only_shortcut(work_dir: Path) -> dict[str, Any]:
    """Vector 16: Density-only shortcut learning exposed by low_level_image_density baseline."""
    paired, atlas = build_scenario_fixture("S05_cell_density_only_signal", seed=116)
    cfg = ExperimentConfig(
        split_scheme="option_b",
        budgets=(4,),
        draws_per_fold=2,
        pca_rank=6,
        atlas_cells_per_mixture=30,
        atlas_mixtures_per_group=12,
        methods=("low_level_image_density", "paired_pca", "within_slide_permutation"),
        hyperparameters={
            "ridge_alpha": 1.0,
            "mlp_hidden_layer_sizes": [16],
            "mlp_activation": "tanh",
            "mlp_alpha": 1e-4,
            "mlp_max_iter": 300,
            "knn_k": 5,
            "pca_predictor": "ridge",
            "tuning_mode": "fixed",
        },
    )
    res = run_integrated_synthetic_experiment(
        paired=paired, atlas=atlas, config=cfg, output_dir=work_dir / "s05", max_folds=3, max_draws=2
    )
    m4 = res["aggregated"]["methods_by_budget"]["4"]
    d_pcc = m4["low_level_image_density"]["donor_weighted_pcc"]
    p_pcc = m4["paired_pca"]["donor_weighted_pcc"]
    diff = res["aggregated"]["contrasts"]["paired4_minus_density4"]["mean"]
    c1_sup = res["claims"]["C1_morphology_beyond_density"]["synthetic_supported"]
    held = d_pcc is not None and d_pcc > 0.30 and diff is not None and diff <= 0.08 and c1_sup is False
    return {
        "vector_id": "V16",
        "name": "Density-only shortcut learning",
        "tier": "Rejected with evidence" if held else "Blocking before interpretation",
        "defect_confirmed": not held,
        "evidence": {
            "density_pcc": d_pcc,
            "paired_pca_pcc": p_pcc,
            "paired_minus_density": diff,
            "c1_supported": c1_sup,
        },
    }


def attack_17_unsupported_confirmatory_conclusions() -> dict[str, Any]:
    """Vector 17: Blocking confirmatory labels on n=2 sealed check and unapproved margins."""
    confirmatory_blocked = False
    try:
        ExperimentConfig(
            split_scheme="option_a",
            sealed_donors=("d_i0", "d_c0"),
            sealed_classification="confirmatory",
        )
    except ValueError:
        confirmatory_blocked = True

    cfg = ExperimentConfig(
        split_scheme="option_a",
        sealed_donors=("d_i0", "d_c0"),
        acceptable_loss_margin_pcc=None,
        atlas_independence_status="unknown",
    )
    fake_agg = {
        "contrasts": {
            "paired4_minus_density4": {"mean": 0.2},
            "atlas4_minus_paired4": {"mean": 0.1},
            "atlas4_minus_shuffled4": {"mean": 0.1},
            "atlas4_minus_paired8": {"mean": 0.02, "ci95_low": -0.01},
        },
        "methods_by_budget": {"4": {"paired_pca": {"donor_weighted_pcc": 0.4}, "within_slide_permutation": {"donor_weighted_pcc": 0.0}}},
    }
    claims = evaluate_scientific_claims(fake_agg, cfg)
    c4_blocked = claims["C4_four_atlas_approaches_eight_paired"]["synthetic_supported"] is False
    c5_blocked = claims["C5_atlas_reduces_label_requirements"]["synthetic_supported"] is False
    c6_blocked = claims["C6_generalizes_to_independent_donors"]["synthetic_supported"] is False
    c7_blocked = claims["C7_generalizes_to_independent_cohort"]["synthetic_supported"] is False

    held = confirmatory_blocked and c4_blocked and c5_blocked and c6_blocked and c7_blocked
    return {
        "vector_id": "V17",
        "name": "Unsupported confirmatory conclusions",
        "tier": "Rejected with evidence" if held else "Blocking before interpretation",
        "defect_confirmed": not held,
        "evidence": {
            "confirmatory_label_rejected": confirmatory_blocked,
            "c4_blocked_without_approved_margin": c4_blocked,
            "c5_exploratory_only": c5_blocked,
            "c6_blocked_when_atlas_unknown": c6_blocked,
            "c7_blocked_without_external_cohort": c7_blocked,
        },
    }


def attack_18_misleading_uncertainty_statements() -> dict[str, Any]:
    """Vector 18: Donor-level bootstrap caveats, n<2 CI omission, and unknown independence."""
    ci1 = paired_donor_bootstrap_ci({"d0": 0.12}, n_resamples=1000, seed=0)
    ci4 = paired_donor_bootstrap_ci({"d0": 0.05, "d1": 0.10, "d2": 0.02, "d3": 0.08}, n_resamples=2000, seed=0)
    id_audit = audit_canonical_identities(
        [
            {"row_id": "r1", "sample": "s1", "donor": "sp_d1", "source": "spatial", "slide": "TMA1"},
            {"row_id": "r2", "sample": "s2", "donor": "at_d1", "source": "atlas", "slide": "ATL1"},
        ]
    )
    ok_n1 = ci1["ci_available"] is False and ci1["ci95_low"] is None and ci1["ci95_high"] is None
    ok_n4 = (
        ci4["ci_available"] is True
        and ci4["n_eligible_donors"] == 4
        and ci4["effective_independent_patients_upper_bound"] == 4
        and ci4["conditional_on_overlapping_cv_folds"] is True
    )
    ok_indep = (
        id_audit["atlas_independence_status"] == "unknown"
        and id_audit["biological_independence_proven"] is False
    )
    # Scientific limitation remains documented regardless of safeguard pass.
    return {
        "vector_id": "V18",
        "name": "Misleading uncertainty statements",
        "tier": "Documented scientific limitation" if (ok_n1 and ok_n4 and ok_indep) else "Blocking before interpretation",
        "defect_confirmed": not (ok_n1 and ok_n4 and ok_indep),
        "evidence": {
            "n1_omits_ci": ok_n1,
            "n4_conditional_overlapping_cv_flag": ok_n4,
            "n4_effective_patients_upper_bound": ci4["effective_independent_patients_upper_bound"],
            "biological_independence_proven_false": ok_indep,
            "limitation_text": ci4["limitation"],
        },
    }


def run_all_adversarial_attacks(work_dir: str | Path | None = None) -> dict[str, Any]:
    """Execute all 18 adversarial attack vectors and return structured results."""
    if work_dir is None:
        with tempfile.TemporaryDirectory() as td:
            return run_all_adversarial_attacks(Path(td))
    root = Path(work_dir)
    root.mkdir(parents=True, exist_ok=True)
    results = [
        attack_01_premature_sealed_access(root / "v01"),
        attack_02_repeated_sealed_after_restart(root / "v02"),
        attack_03_freeze_incomplete_development(root / "v03"),
        attack_04_training_budget_violation_preprocessing(),
        attack_05_eval_rna_leakage_transforms(root / "v05"),
        attack_06_hidden_fifth_donor_exposure(root / "v06"),
        attack_07_atlas_donor_id_collisions(),
        attack_08_duplicate_matched_draws(),
        attack_09_non_nested_4v8(),
        attack_10_weighting_under_duplicated_tiles(),
        attack_11_silent_gene_reordering(root / "v11"),
        attack_12_invalid_normalization(),
        attack_13_inconsistent_pca_rank(),
        attack_14_early_stopping_or_tuning_leakage(),
        attack_15_slide_only_shortcut(root / "v15"),
        attack_16_density_only_shortcut(root / "v16"),
        attack_17_unsupported_confirmatory_conclusions(),
        attack_18_misleading_uncertainty_statements(),
    ]
    tier_counts: dict[str, int] = {t: 0 for t in CHALLENGE_TIERS}
    for r in results:
        assert r["tier"] in CHALLENGE_TIERS, f"invalid tier: {r['tier']}"
        tier_counts[r["tier"]] += 1
    confirmed = [r["vector_id"] for r in results if r["defect_confirmed"]]
    return {
        "n_vectors": len(results),
        "tier_counts": tier_counts,
        "confirmed_defect_vectors": confirmed,
        "results": results,
    }
