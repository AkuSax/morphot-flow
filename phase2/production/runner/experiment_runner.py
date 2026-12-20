"""End-to-end MorphOT Phase 2 production experiment runner (s03/s04).

Composes all reusable production workstreams (``types``, ``schedule``, ``draws``, ``transforms``,
``atlas``, ``isolation``, ``controls``, ``evidence``, ``features``) and ``phase2.design.score``
without ever opening real B1 RNA outcomes unless explicitly authorized through real-mode gates.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from phase2.design import score as design_score
from phase2.production.controls import (
    COMPOSITION_SOURCE_VERIFIED,
    METHOD_IDS_S04,
    MethodRunResult,
    run_comparison_matrix,
)
from phase2.production.draws import build_split_manifest, compute_tile_weights
from phase2.production.evidence import (
    MethodRequirementPolicy,
    capture_execution_provenance,
    default_protocol_policy,
    evaluate_scientific_claims_s04,
    is_valid_sha256_hex,
    summarize_run_accounting,
    validate_config_provenance,
    validate_execution_provenance,
)
from phase2.production.features import run_donor_disjoint_slide_probe
from phase2.production.isolation import (
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    audit_canonical_identities,
    verify_disjoint_partitions,
)
from phase2.production.schedule import (
    CompletedRunArtifact,
    EXECUTION_MODES,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    build_declared_manifest,
    can_unlock_final_evaluation,
    file_sha256,
    is_partial_or_shortened,
)
from phase2.production.transforms import (
    align_and_project_panel,
    fit_paired_pca,
    load_transform,
    normalize_counts_10k_log1p,
    save_transform,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExperimentConfig,
    PairedCohortData,
    ROOT,
    SEALED_EVALUATION_CLASSIFICATION,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    canonical_json,
    load_reference_panels,
    panel_sha256,
    sha256_hex,
    sha256_json,
    validate_experiment_config,
)

SCIENTIFIC_CLAIMS_SCHEMA: tuple[dict[str, str], ...] = (
    {
        "claim_id": "C1_morphology_beyond_density",
        "statement": "Morphology predicts within-sample RNA variation beyond trivial image-density information.",
        "required_comparator": "paired_pca vs low_level_image_density (and training_mean)",
        "required_evidence": "Positive donor-weighted ΔPCC (paired_pca - low_level_image_density > 0) surviving within_slide_permutation and spatial_registration_sensitivity.",
        "required_negative_controls": "within_slide_permutation, low_level_image_density, spatial_registration_sensitivity",
        "required_uncertainty_statement": "Conditional 10,000-resample paired donor bootstrap CI over unique evaluated donors (<=11 Option A, <=13 Option B); overlapping outer CV folds are dependent.",
        "failure_criterion": "ΔPCC(paired_pca - low_level_image_density) <= 0 or indistinguishable from within_slide_permutation, or missing required control.",
        "remaining_limitation": "Cannot rule out higher-level cell-type composition shortcuts without a verified image-only composition estimator.",
    },
    {
        "claim_id": "C2_morphology_beyond_composition",
        "statement": "Morphology predicts within-sample RNA variation beyond image-derived cell composition.",
        "required_comparator": "paired_pca vs image_cell_composition (strictly image-only verified estimator)",
        "required_evidence": "Positive donor-weighted ΔPCC (paired_pca - image_cell_composition > 0) using an independent non-synthetic, RNA-free image-only cell-fraction estimator.",
        "required_negative_controls": "image_cell_composition (RNA-free), low_level_image_density, within_slide_permutation",
        "required_uncertainty_statement": "Conditional donor-level bootstrap CI bounded by small primary donor count.",
        "failure_criterion": "Unavailable verified image-only composition estimator (unresolved dependency), synthetic/RNA-derived provenance in real mode, or ΔPCC <= 0.",
        "remaining_limitation": "Currently blocked on real B1 data until a validated lung image-only cell-composition estimator is supplied.",
    },
    {
        "claim_id": "C3_atlas_improves_fixed_budget",
        "statement": "Atlas supervision improves within-sample RNA prediction at a fixed paired-donor budget (k=4).",
        "required_comparator": "atlas_pca(k=4) vs paired_pca(k=4) on identical matched 4-donor draws, rank, and MLP capacity",
        "required_evidence": "Positive donor-weighted ΔPCC (atlas_pca(k=4) - paired_pca(k=4) > 0), positive gain over BOTH global and abundance-stratified gene-shuffled atlas controls, and positive gain over competitive direct baselines (ridge, mlp, knn5_cosine).",
        "required_negative_controls": "gene_shuffled_atlas_pca_global, gene_shuffled_atlas_pca_abundance_stratified, lineage_stratified_atlas_pca, competitive direct baselines (ridge, mlp, knn5_cosine)",
        "required_uncertainty_statement": "Conditional paired donor bootstrap CI across unique donors plus draw-to-draw variability; CV training folds overlap.",
        "failure_criterion": "atlas_pca(k=4) <= paired_pca(k=4), missing required control, or gain disappears relative to either shuffled control or competitive direct baselines.",
        "remaining_limitation": "A gain at k=4 alone cannot establish paired-label savings or donor-independent generalization while GSE136831 donor independence is unknown.",
    },
    {
        "claim_id": "C4_four_atlas_approaches_eight_paired",
        "statement": "Four atlas-assisted donors approach eight paired-only donors on matched nested draws (D4 ⊂ D8).",
        "required_comparator": "atlas_pca(k=4) vs paired_pca(k=8) on strictly nested matched draws (D4 ⊂ D8) with user-approved acceptable_loss_margin_pcc",
        "required_evidence": "Lower confidence bound of ΔPCC(atlas_pca(k=4) - paired_pca(k=8)) > -acceptable_loss_margin_pcc (prespecified before opening real outcomes) AND paired_pca(k=8) > paired_pca(k=4) (positive budget slope).",
        "required_negative_controls": "gene_shuffled_atlas_pca (global + abundance-stratified), paired_pca(k=4) vs paired_pca(k=8) positive budget-sensitivity check",
        "required_uncertainty_statement": "Dependent outer-fold donor bootstrap CI over <=11 or <=13 donors; underpowered for tight noninferiority margins.",
        "failure_criterion": "acceptable_loss_margin_pcc unapproved (None), flat/negative paired budget slope (k=8 <= k=4), or CI lower bound <= -margin.",
        "remaining_limitation": "Requires user approval of acceptable_loss_margin_pcc prior to real outcome access; exploratory precision only.",
    },
    {
        "claim_id": "C5_atlas_reduces_label_requirements",
        "statement": "Atlas supervision reduces paired spatial RNA donor requirements to reach a target accuracy.",
        "required_comparator": "Full multi-budget curve (k in {2, 4, 8, all}) comparing smallest k reaching target PCC for atlas_pca vs paired_pca",
        "required_evidence": "Claims C3 and C4 both satisfied plus monotonic multi-budget curve (>=3 budgets) with prespecified margin.",
        "required_negative_controls": "All C3/C4 controls across every evaluated budget k",
        "required_uncertainty_statement": "Discrete even budgets (2, 4, 8) and N<=13 primary donors yield coarse step-function estimates only.",
        "failure_criterion": "C3 or C4 fails, fewer than 3 budgets evaluated, or budget curve lacks monotonic paired scaling.",
        "remaining_limitation": "Exploratory hypothesis generation only in B1; formal label-efficiency confirmation requires a larger independent cohort.",
    },
    {
        "claim_id": "C6_generalizes_to_independent_donors",
        "statement": "The atlas-assisted method generalizes to biologically independent donors.",
        "required_comparator": "Held-out spatial donors verified biologically disjoint from both spatial training donors AND all single-cell atlas donors",
        "required_evidence": "Verified biological donor disjointness (atlas_independence_status in {'documented_disjoint', 'documented_overlap_excluded'}) AND positive held-out donor predictive evidence (n>=2 eligible donors, atlas_pca PCC > 0, and C3 satisfied).",
        "required_negative_controls": "Canonical cross-source donor crosswalk audit + dual gene-shuffled atlas controls",
        "required_uncertainty_statement": "Option A Stage 4 has n=2 donors (minimum two-sided sign-test p=0.50; descriptive sanity check only, no CI).",
        "failure_criterion": "atlas_independence_status == 'unknown', missing held-out predictive evidence, or reliance on label alone / n=2 Stage 4 as statistical confirmation.",
        "remaining_limitation": "GSE136831 vs GSE250346 biological donor independence is currently 'unknown'; independent-donor atlas generalization cannot be claimed.",
    },
    {
        "claim_id": "C7_generalizes_to_independent_cohort",
        "statement": "The locked method generalizes without refitting or recalibration to an independent external spatial cohort.",
        "required_comparator": "Locked B1-trained models scored zero-shot on an external IPF+Control spatial cohort (e.g. S-BSST1410 / E-MTAB-14121)",
        "required_evidence": "External cohort donor/site disjointness verified and positive out-of-cohort ΔPCC without refitting.",
        "required_negative_controls": "Locked gene-shuffled and paired-only comparators evaluated identically on external cohort",
        "required_uncertainty_statement": "External patient-level bootstrap/permutation interval reported separately from B1.",
        "failure_criterion": "No verified external spatial cohort evaluated.",
        "remaining_limitation": "Pending external cohort acquisition and harmonization; unsupported by B1 alone.",
    },
)

_CLAIMS_SCHEMA_MAP: Mapping[str, dict[str, str]] = {s["claim_id"]: s for s in SCIENTIFIC_CLAIMS_SCHEMA}


def paired_donor_bootstrap_ci(
    donor_values: Mapping[str, float],
    *,
    n_resamples: int = 10_000,
    seed: int = 0,
) -> dict[str, Any]:
    """Compute conditional 10,000-resample paired donor bootstrap mean & 95% interval."""
    if n_resamples <= 0:
        raise ValueError("n_resamples must be positive")
    ordered_donors = sorted(donor_values.keys())
    vals = np.asarray([float(donor_values[d]) for d in ordered_donors], dtype=np.float64)
    n = int(vals.size)
    if n == 0:
        return {
            "n_eligible_donors": 0,
            "mean": None,
            "ci95_low": None,
            "ci95_high": None,
            "ci_available": False,
            "n_resamples": n_resamples,
            "seed": seed,
            "conditional_on_overlapping_cv_folds": True,
            "limitation": "No eligible donors with defined PCC in both comparators.",
        }
    mean_val = float(np.mean(vals))
    if n < 2:
        return {
            "n_eligible_donors": n,
            "mean": mean_val,
            "ci95_low": None,
            "ci95_high": None,
            "ci_available": False,
            "n_resamples": n_resamples,
            "seed": seed,
            "conditional_on_overlapping_cv_folds": True,
            "limitation": "Fewer than 2 eligible donors; bootstrap interval omitted per PLAN.md.",
        }
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_resamples, n))
    boot_means = np.mean(vals[idx], axis=1)
    low, high = np.percentile(boot_means, [2.5, 97.5])
    return {
        "n_eligible_donors": n,
        "mean": mean_val,
        "std_across_donors": float(np.std(vals, ddof=1)),
        "ci95_low": float(low),
        "ci95_high": float(high),
        "ci_available": True,
        "n_resamples": n_resamples,
        "seed": seed,
        "conditional_on_overlapping_cv_folds": True,
        "effective_independent_patients_upper_bound": n,
        "limitation": (
            f"Conditional on fitted models and overlapping CV training pools; "
            f"repeated draws/folds do not increase independent sample size above n={n} donors."
        ),
    }


def _filter_protocol_cohort(paired: PairedCohortData, protocol_rule: str) -> PairedCohortData:
    """Apply protocol_rule ('v2_retain_b19' vs 'v1_exclude_b19') cleanly on sample metadata."""
    if protocol_rule == "v2_retain_b19":
        return paired
    if protocol_rule != "v1_exclude_b19":
        raise ValueError(f"unsupported protocol_rule: {protocol_rule!r}")
    keep = ~np.isin(paired.sample, ["B19", "syn_sB19"])
    if not np.any(keep):
        raise ValueError("protocol filtering removed all cohort rows")
    zr = {k: v for k, v in paired.zero_retained_genes.items() if k not in ("B19", "syn_sB19")}
    return PairedCohortData(
        row_id=paired.row_id[keep],
        sample=paired.sample[keep],
        donor=paired.donor[keep],
        source=paired.source[keep],
        slide=paired.slide[keep],
        disease_group=paired.disease_group[keep],
        genes=paired.genes,
        X=paired.X[keep],
        Y_counts=None if paired.Y_counts is None else paired.Y_counts[keep],
        tile_coords_um=None if paired.tile_coords_um is None else paired.tile_coords_um[keep],
        low_level_density=None if paired.low_level_density is None else paired.low_level_density[keep],
        image_composition=None if paired.image_composition is None else paired.image_composition[keep],
        zero_retained_genes=zr,
    )


def _build_outcome_isolated_fold_cohort(
    *,
    boundary: SealedOutcomeBoundary,
    ledger: PersistentExposureLedger,
    train_donors: Sequence[str],
    eval_donors: Sequence[str],
    genes: np.ndarray,
    zero_retained_genes: Mapping[str, tuple[str, ...]],
    full_cohort_no_y: PairedCohortData,
    budget: int,
    cell_key: str,
    include_image_composition: bool = False,
) -> tuple[PairedCohortData, np.ndarray]:
    """Assemble a fold/draw cohort containing ONLY authorized training Y_counts and zeroed query Y_counts."""
    X_tr, Y_tr, tr_meta = boundary.training_view(
        train_donors,
        declared_operation="model_fitting",
        ledger=ledger,
        budget=budget,
        run_key=cell_key,
    )
    q_view = boundary.query_view(eval_donors)
    assert q_view.Y_counts is None

    rid_to_idx = {str(r): i for i, r in enumerate(full_cohort_no_y.row_id.tolist())}
    tr_idx = np.asarray([rid_to_idx[str(r)] for r in tr_meta["row_id"].tolist()], dtype=int)
    ev_idx = np.asarray([rid_to_idx[str(r)] for r in q_view.row_id.tolist()], dtype=int)
    all_idx = np.concatenate([tr_idx, ev_idx])

    dummy_eval_y = np.zeros((len(ev_idx), len(genes)), dtype=np.float32)
    Y_isolated = np.vstack([Y_tr.astype(np.float32, copy=False), dummy_eval_y])

    isolated = PairedCohortData(
        row_id=np.concatenate([tr_meta["row_id"], q_view.row_id]),
        sample=np.concatenate([tr_meta["sample"], q_view.sample]),
        donor=np.concatenate([tr_meta["donor"], q_view.donor]),
        source=np.concatenate([tr_meta["source"], q_view.source]),
        slide=np.concatenate([tr_meta["slide"], q_view.slide]),
        disease_group=np.concatenate([tr_meta["disease_group"], q_view.disease_group]),
        genes=genes.copy(),
        X=np.vstack([X_tr.astype(np.float32, copy=False), q_view.X.astype(np.float32, copy=False)]),
        Y_counts=Y_isolated,
        tile_coords_um=(
            None
            if full_cohort_no_y.tile_coords_um is None
            else full_cohort_no_y.tile_coords_um[all_idx].copy()
        ),
        low_level_density=(
            None
            if full_cohort_no_y.low_level_density is None
            else full_cohort_no_y.low_level_density[all_idx].copy()
        ),
        image_composition=(
            None
            if (not include_image_composition or full_cohort_no_y.image_composition is None)
            else full_cohort_no_y.image_composition[all_idx].copy()
        ),
        zero_retained_genes=zero_retained_genes,
    )
    return isolated, q_view.row_id.copy()


def _score_isolated_predictions(
    *,
    pred: np.ndarray,
    query_row_ids: np.ndarray,
    eval_counts: np.ndarray,
    eval_meta: Mapping[str, np.ndarray],
    source_genes: np.ndarray,
    target_genes: Sequence[str],
    alias_map: Mapping[str, str],
    norm_target_total: float,
) -> dict[str, Any]:
    """Score pre-computed predictions against held-back evaluation RNA accessed strictly post-prediction."""
    meta_idx = {str(r): i for i, r in enumerate(eval_meta["row_id"].tolist())}
    perm = np.asarray([meta_idx[str(r)] for r in query_row_ids.tolist()], dtype=int)
    aligned_counts = eval_counts[perm]
    aligned_donors = eval_meta["donor"][perm]
    aligned_samples = eval_meta["sample"][perm]

    proj = align_and_project_panel(
        aligned_counts,
        source_genes,
        target_genes,
        alias_map=alias_map,
    )
    norm_res = normalize_counts_10k_log1p(
        proj.counts,
        target_genes,
        target_total=norm_target_total,
    )
    valid = ~norm_res.zero_total_mask
    n_zero_eval = int(norm_res.n_zero_total)
    if not np.any(valid):
        return {
            "per_donor": {},
            "mean_pcc": None,
            "mean_mse": None,
            "n_degenerate_total": 0,
            "n_zero_total_eval_excluded": n_zero_eval,
        }
    per_donor = design_score(
        aligned_donors[valid],
        aligned_samples[valid],
        norm_res.Y_norm[valid],
        pred[valid],
    )
    pccs = [float(v["pcc"]) for v in per_donor.values() if v["pcc"] is not None]
    mses = [float(v["mse"]) for v in per_donor.values()]
    n_deg = int(sum(int(v["n_degenerate"]) for v in per_donor.values()))
    return {
        "per_donor": per_donor,
        "mean_pcc": float(np.mean(pccs)) if pccs else None,
        "mean_mse": float(np.mean(mses)) if mses else None,
        "n_degenerate_total": n_deg,
        "n_zero_total_eval_excluded": n_zero_eval,
    }


def evaluate_scientific_claims(
    aggregated: Mapping[str, Any],
    config: ExperimentConfig,
    *,
    accounting: Any = None,
    execution_context: str = "synthetic",
    composition_provenance: Mapping[str, Any] | None = None,
    external_cohort_evaluated: bool = False,
) -> dict[str, dict[str, Any]]:
    """Evaluate all 7 distinct scientific claims via strict s04 claim-eligibility rules."""
    evaluated = evaluate_scientific_claims_s04(
        aggregated,
        accounting,
        config,
        execution_context=execution_context,
        composition_provenance=composition_provenance,
        external_cohort_evaluated=external_cohort_evaluated,
    )
    merged: dict[str, dict[str, Any]] = {}
    for cid, entry in evaluated.items():
        schema_fields = dict(_CLAIMS_SCHEMA_MAP.get(cid, {}))
        schema_fields.update(entry)
        merged[cid] = schema_fields
    return merged


def _execute_cell_worker(payload: dict[str, Any]) -> dict[str, Any]:
    """Top-level picklable worker executing one outcome-isolated (fold, draw, budget) cell."""
    isolated_cohort: PairedCohortData = payload["isolated_cohort"]
    query_rids: np.ndarray = payload["query_rids"]
    train_donors: tuple[str, ...] = payload["train_donors"]
    eval_donors: tuple[str, ...] = payload["eval_donors"]
    sealed_pair: tuple[str, str] | None = payload["sealed_pair"]
    atlas: AtlasReferenceData = payload["atlas"]
    target_genes: tuple[str, ...] = payload["target_genes"]
    bound_config: ExperimentConfig = payload["bound_config"]
    fixed_low_det: tuple[str, ...] = payload["fixed_low_det"]
    draw_index: int = payload["draw_index"]
    budget: int = payload["budget"]
    cell_key: str = payload["cell_key"]
    composition_source: str | None = payload["composition_source"]
    composition_provenance: dict[str, Any] | None = payload["composition_provenance"]
    eval_counts: np.ndarray = payload["eval_counts"]
    eval_meta: dict[str, np.ndarray] = payload["eval_meta"]
    source_genes: np.ndarray = payload["source_genes"]

    # Local exposure recorder replayed deterministically into main ledger in canonical order.
    local_exposure_events: list[dict[str, Any]] = []

    class _LocalExposureCollector:
        def record_exposure(
            self,
            *,
            operation: str,
            paired_donors: Sequence[str],
            budget: int | None = None,
            atlas_donors: Sequence[str] = (),
            run_key: str = "",
        ) -> Mapping[str, Any]:
            ev = {
                "operation": str(operation),
                "paired_donors": tuple(str(d) for d in paired_donors),
                "budget": budget,
                "atlas_donors": tuple(str(d) for d in atlas_donors),
                "run_key": str(run_key),
            }
            local_exposure_events.append(ev)
            return ev

    dummy_eval_norm = np.zeros((len(query_rids), len(target_genes)), dtype=np.float64)
    matrix_out: dict[str, MethodRunResult] = run_comparison_matrix(
        paired=isolated_cohort,
        train_donors=train_donors,
        eval_donors=eval_donors,
        atlas=atlas,
        target_genes=target_genes,
        alias_map=bound_config.alias_map,
        methods=bound_config.methods,
        weighting_scheme=bound_config.weighting_scheme,
        norm_target_total=bound_config.norm_target_total,
        pca_rank=bound_config.pca_rank,
        atlas_cells_per_mixture=bound_config.atlas_cells_per_mixture,
        atlas_mixtures_per_group=bound_config.atlas_mixtures_per_group,
        atlas_sampling_with_replacement=bound_config.atlas_sampling_with_replacement,
        atlas_prohibited_donors=tuple(eval_donors) + (sealed_pair or ()),
        fixed_low_detection_genes=fixed_low_det,
        model_seed=bound_config.model_seed,
        atlas_mixture_seed=bound_config.atlas_mixture_seed + draw_index,
        control_shuffle_seed=bound_config.control_shuffle_seed + draw_index,
        hyperparameters=bound_config.hyperparameters,
        composition_source=composition_source,
        composition_provenance=composition_provenance,
        eval_Y_norm_override=dummy_eval_norm,
        exposure_tracker=_LocalExposureCollector(),
        budget=budget,
        split_fold_draw_id=cell_key,
    )

    method_outputs: dict[str, dict[str, Any]] = {}
    for method_id in bound_config.methods:
        m_res = matrix_out[method_id]
        if m_res.status == "completed" and m_res.predictions is not None:
            c_pred = np.ascontiguousarray(m_res.predictions, dtype=np.float64)
            pred_sha = sha256_hex(c_pred.tobytes())
            scored = _score_isolated_predictions(
                pred=c_pred,
                query_row_ids=query_rids,
                eval_counts=eval_counts,
                eval_meta=eval_meta,
                source_genes=source_genes,
                target_genes=target_genes,
                alias_map=bound_config.alias_map,
                norm_target_total=bound_config.norm_target_total,
            )
            method_outputs[method_id] = {
                "status": "completed",
                "reason": "",
                "prediction_sha256": pred_sha,
                "effective_rank": m_res.effective_rank,
                "n_zero_total_train_excluded": m_res.n_zero_total_train_excluded,
                "provenance": dict(m_res.provenance),
                "hyperparameters": dict(m_res.hyperparameters),
                **scored,
            }
        else:
            method_outputs[method_id] = {
                "status": m_res.status,
                "reason": m_res.reason,
                "prediction_sha256": None,
                "effective_rank": None,
                "n_zero_total_train_excluded": m_res.n_zero_total_train_excluded,
                "n_zero_total_eval_excluded": m_res.n_zero_total_eval_excluded,
                "provenance": dict(m_res.provenance),
                "hyperparameters": dict(m_res.hyperparameters),
                "per_donor": {},
                "mean_pcc": None,
                "mean_mse": None,
                "n_degenerate_total": 0,
            }

    return {
        "cell_key": cell_key,
        "method_outputs": method_outputs,
        "exposure_events": local_exposure_events,
    }


def _default_composition_provenance(
    composition_source: str | None,
    composition_provenance: Mapping[str, Any] | None,
    execution_context: str,
) -> dict[str, Any] | None:
    if composition_provenance is not None:
        prov = dict(composition_provenance)
        if composition_source is not None and "composition_source" not in prov:
            prov["composition_source"] = composition_source
        return prov
    if composition_source == COMPOSITION_SOURCE_VERIFIED:
        return {
            "composition_source": COMPOSITION_SOURCE_VERIFIED,
            "estimator": "synthetic_image_only_v1",
            "is_synthetic": execution_context == "synthetic",
            "uses_rna": False,
        }
    return None


def run_integrated_synthetic_experiment(
    *,
    paired: PairedCohortData,
    atlas: AtlasReferenceData,
    config: ExperimentConfig,
    output_dir: str | Path,
    run_sealed_final_check: bool = True,
    composition_source: str | None = None,
    composition_provenance: Mapping[str, Any] | None = None,
    max_folds: int | None = None,
    max_draws: int | None = None,
    execution_mode: str = "final",
    execution_context: str = "synthetic",
    policy: MethodRequirementPolicy | None = None,
    resume: bool = False,
    n_workers: int = 1,
    repo_root: str | Path = ROOT,
) -> dict[str, Any]:
    """Execute the end-to-end production pipeline with full s04 integrity, accounting, and provenance."""
    validate_experiment_config(config)
    if execution_mode not in EXECUTION_MODES:
        raise ValueError(f"execution_mode must be one of {EXECUTION_MODES}, got {execution_mode!r}")
    if execution_context not in ("synthetic", "real"):
        raise ValueError(f"execution_context must be 'synthetic' or 'real', got {execution_context!r}")
    if n_workers < 1 or isinstance(n_workers, bool):
        raise ValueError("n_workers must be a positive integer")
    if paired.Y_counts is None:
        raise ValueError("paired cohort must include Y_counts for the runner")

    out_root = Path(output_dir)
    out_root.mkdir(parents=True, exist_ok=True)
    state_dir = out_root / "controller_state"
    artifacts_dir = out_root / "artifacts"
    transforms_dir = out_root / "transforms"
    artifacts_dir.mkdir(parents=True, exist_ok=True)
    transforms_dir.mkdir(parents=True, exist_ok=True)

    # 1. Protocol rule & canonical identity validation across paired + atlas records
    active_paired = _filter_protocol_cohort(paired, config.protocol_rule)
    assert active_paired.Y_counts is not None

    identity_records: list[dict[str, str]] = []
    for r, s, d, src, sl in zip(
        active_paired.row_id.tolist(),
        active_paired.sample.tolist(),
        active_paired.donor.tolist(),
        active_paired.source.tolist(),
        active_paired.slide.tolist(),
    ):
        identity_records.append(
            {"row_id": str(r), "sample": str(s), "donor": str(d), "source": str(src), "slide": str(sl)}
        )
    for cid, ad, asrc in zip(
        atlas.cell_id.tolist(),
        atlas.donor.tolist(),
        atlas.source.tolist(),
    ):
        identity_records.append(
            {
                "row_id": f"atl_{cid}",
                "sample": f"atl_smp_{ad}",
                "donor": str(ad),
                "source": str(asrc),
                "slide": "ATLAS_REF",
            }
        )
    identity_audit = audit_canonical_identities(identity_records)

    # Determine target shared panel
    if config.panel_mode == "shared_336" or config.panel_mode == "shared_alias_custom":
        target_genes = tuple(atlas.genes.tolist())
    else:
        target_genes = tuple(active_paired.genes.tolist())
    target_panel_hash = panel_sha256(target_genes)
    if config.gene_panel_sha256 and config.gene_panel_sha256 != target_panel_hash:
        raise ValueError("config.gene_panel_sha256 does not match target panel SHA-256")

    # Resolve 54 low-detection genes automatically when operating on the 336-gene shared panel
    fixed_low_det: tuple[str, ...] = ()
    try:
        ref_panels = load_reference_panels(Path(repo_root))
        if set(ref_panels.low_detection_54).issubset(set(target_genes)):
            fixed_low_det = ref_panels.low_detection_54
    except (OSError, ValueError):
        fixed_low_det = ()

    # Bind gene_panel_sha256 into ExperimentConfig if left blank
    bound_cfg_dict = config.to_dict()
    if not bound_cfg_dict["gene_panel_sha256"]:
        bound_cfg_dict["gene_panel_sha256"] = target_panel_hash
    bound_config = ExperimentConfig(
        split_scheme=bound_cfg_dict["split_scheme"],
        pairing_mode=bound_cfg_dict["pairing_mode"],
        protocol_rule=bound_cfg_dict["protocol_rule"],
        panel_mode=bound_cfg_dict["panel_mode"],
        alias_map=dict(bound_cfg_dict["alias_map"]),
        weighting_scheme=bound_cfg_dict["weighting_scheme"],
        budgets=tuple(bound_cfg_dict["budgets"]),
        draws_per_fold=int(bound_cfg_dict["draws_per_fold"]),
        draw_seed=int(bound_cfg_dict["draw_seed"]),
        model_seed=int(bound_cfg_dict["model_seed"]),
        atlas_mixture_seed=int(bound_cfg_dict["atlas_mixture_seed"]),
        control_shuffle_seed=int(bound_cfg_dict["control_shuffle_seed"]),
        norm_target_total=float(bound_cfg_dict["norm_target_total"]),
        pca_rank=int(bound_cfg_dict["pca_rank"]),
        atlas_cells_per_mixture=int(bound_cfg_dict["atlas_cells_per_mixture"]),
        atlas_mixtures_per_group=int(bound_cfg_dict["atlas_mixtures_per_group"]),
        atlas_sampling_with_replacement=bool(bound_cfg_dict["atlas_sampling_with_replacement"]),
        atlas_lineage_stratified=bool(bound_cfg_dict["atlas_lineage_stratified"]),
        atlas_independence_status=str(bound_cfg_dict["atlas_independence_status"]),
        encoder_name=str(bound_cfg_dict["encoder_name"]),
        encoder_digest=str(bound_cfg_dict["encoder_digest"]),
        hyperparameters=dict(bound_cfg_dict["hyperparameters"]),
        methods=tuple(bound_cfg_dict["methods"]),
        code_commit=str(bound_cfg_dict["code_commit"]),
        data_manifest_sha256=str(bound_cfg_dict["data_manifest_sha256"]),
        gene_panel_sha256=str(bound_cfg_dict["gene_panel_sha256"]),
        sealed_donors=tuple(bound_cfg_dict["sealed_donors"]) if bound_cfg_dict["sealed_donors"] else None,
        sealed_classification=str(bound_cfg_dict["sealed_classification"]),
        acceptable_loss_margin_pcc=bound_cfg_dict["acceptable_loss_margin_pcc"],
    )

    # Strict provenance validation BEFORE any real-mode execution
    if execution_context == "real":
        validate_config_provenance(
            bound_config,
            repo_root=repo_root,
            execution_context="real",
            strict=True,
        )

    eff_comp_prov = _default_composition_provenance(
        composition_source, composition_provenance, execution_context
    )
    active_policy = (
        policy
        if policy is not None
        else default_protocol_policy(
            bound_config.methods,
            composition_optional=(composition_source is None),
        )
    )
    req_methods = tuple(sorted(m for m in bound_config.methods if active_policy.requirement_tier(m) == "required"))
    opt_methods = tuple(sorted(m for m in bound_config.methods if active_policy.requirement_tier(m) == "optional"))

    strata = active_paired.donor_strata()
    ipf_donors = sorted(d for d, g in strata.items() if g == "IPF")
    ctrl_donors = sorted(d for d, g in strata.items() if g == "Control")

    # 2. PersistentEvaluationController & Stage 1 (Option A)
    controller = PersistentEvaluationController(
        state_dir,
        split_scheme=bound_config.split_scheme,
        ipf_donors=ipf_donors,
        ctrl_donors=ctrl_donors,
    )
    sealed_pair: tuple[str, str] | None = None
    if bound_config.split_scheme == "option_a":
        if bound_config.sealed_donors is None:
            raise ValueError("option_a requires sealed_donors=(ipf_donor, ctrl_donor) in ExperimentConfig")
        if controller.sealed_pair is None:
            sealed_pair = controller.select_and_seal_pair(
                bound_config.sealed_donors[0],
                bound_config.sealed_donors[1],
                user_approved=True,
            )
        else:
            if controller.sealed_pair != bound_config.sealed_donors:
                raise ValueError("persisted controller sealed_pair does not match config.sealed_donors")
            sealed_pair = controller.sealed_pair

    loader = GuardedCohortLoader(active_paired, controller)
    full_no_y = loader.cohort_without_outcomes()

    # 3. Build COMPLETE deterministic SplitManifest & COMPLETE declared EvaluationManifest FIRST
    donor_to_tma = {
        str(d): str(sl)
        for d, sl in zip(active_paired.donor.tolist(), active_paired.slide.tolist())
    }
    split_manifest = build_split_manifest(
        ipf_donors,
        ctrl_donors,
        split_scheme=bound_config.split_scheme,
        pairing_mode=bound_config.pairing_mode,
        sealed_pair=sealed_pair,
        draw_seed=bound_config.draw_seed,
        model_seed=bound_config.model_seed,
        donor_to_tma=donor_to_tma,
        protocol_rule=bound_config.protocol_rule,
        n_draws=bound_config.draws_per_fold,
    )

    declared_folds = len(split_manifest.folds)
    declared_draws = bound_config.draws_per_fold
    shortened = is_partial_or_shortened(
        max_folds=max_folds,
        max_draws=max_draws,
        declared_folds=declared_folds,
        declared_draws=declared_draws,
        execution_mode=execution_mode,
    )
    effective_mode = "shortened" if (shortened and execution_mode not in ("smoke", "shortened")) else execution_mode

    dev_i, dev_c = controller.dev_pool
    full_dev_donors = tuple(sorted(set(dev_i) | set(dev_c)))

    # Construct the COMPLETE expected manifest from declared config BEFORE applying any limits!
    eval_manifest = build_declared_manifest(
        bound_config,
        split_manifest,
        expected_dev_donors=full_dev_donors,
        seeds=(bound_config.model_seed,),
        required_methods=req_methods,
        optional_methods=opt_methods,
        execution_mode=effective_mode,
    )

    if controller.manifest is None:
        controller.register_manifest(
            eval_manifest,
            config=bound_config,
            execution_mode=effective_mode,
        )
    elif not resume:
        raise ValueError(
            "controller already has a registered manifest; pass resume=True to resume or use a fresh output_dir"
        )

    # Apply execution limits ONLY AFTER establishing and registering the full manifest!
    active_folds = split_manifest.folds[:max_folds] if max_folds is not None else split_manifest.folds
    n_draws_active = (
        min(max_draws, bound_config.draws_per_fold)
        if max_draws is not None
        else bound_config.draws_per_fold
    )

    # 4. Exposure ledger
    spatial_src = str(active_paired.source[0])
    atlas_src = str(atlas.source[0])
    ledger_path = out_root / "exposure_ledger.json"
    if resume and ledger_path.is_file():
        ledger = PersistentExposureLedger.load(ledger_path)
    else:
        ledger = PersistentExposureLedger(
            ledger_id=f"s04-{bound_config.split_scheme}-{bound_config.protocol_rule}",
            allowed_budgets=bound_config.budgets,
            sealed_donors=sealed_pair or (),
            source=spatial_src,
            atlas_source=atlas_src,
            atlas_independence_status=bound_config.atlas_independence_status,
        )

    completed_keys_existing = controller.get_completed_run_keys() if resume else frozenset()

    # Build deterministic list of (fold, draw, budget) tasks
    cell_specs: list[dict[str, Any]] = []
    for fold in active_folds:
        fold_id = f"fold_{fold.fold_index:02d}"
        eval_donors = fold.test_donors
        boundary = SealedOutcomeBoundary(
            active_paired,
            sealed_donors=sealed_pair or (),
            eval_donors=eval_donors,
            source=spatial_src,
        )
        for draw in fold.matched_draws[:n_draws_active]:
            for budget in bound_config.budgets:
                if budget == 4:
                    train_donors = draw.donors_4
                elif budget == 8:
                    train_donors = draw.donors_8
                else:
                    raise ValueError(f"unsupported budget in runner: {budget}")

                partitions: dict[str, Sequence[str]] = {
                    "train": train_donors,
                    "eval": eval_donors,
                }
                if sealed_pair is not None:
                    partitions["sealed"] = sealed_pair
                verify_disjoint_partitions(partitions, source=spatial_src)

                loader.authorize_outcome_access(
                    purpose="training",
                    requested_donors=train_donors,
                )

                cell_key = f"{fold_id}_b{budget}_d{draw.draw_index}"
                expected_cell_run_keys = [
                    EvaluationManifest.make_run_key(
                        fold_id, budget, draw.draw_index, mid, bound_config.model_seed
                    )
                    for mid in bound_config.methods
                ]
                all_cell_resumed = resume and all(rk in completed_keys_existing for rk in expected_cell_run_keys)

                if all_cell_resumed:
                    cell_specs.append(
                        {
                            "resumed": True,
                            "fold": fold,
                            "fold_id": fold_id,
                            "draw": draw,
                            "budget": budget,
                            "train_donors": train_donors,
                            "eval_donors": eval_donors,
                            "cell_key": cell_key,
                        }
                    )
                    continue

                isolated_cohort, query_rids = _build_outcome_isolated_fold_cohort(
                    boundary=boundary,
                    ledger=ledger,
                    train_donors=train_donors,
                    eval_donors=eval_donors,
                    genes=active_paired.genes,
                    zero_retained_genes=active_paired.zero_retained_genes,
                    full_cohort_no_y=full_no_y,
                    budget=budget,
                    cell_key=cell_key,
                    include_image_composition=(composition_source is not None),
                )

                # Retrieve held-back eval outcomes separately for post-prediction scoring ONLY
                loader.authorize_outcome_access(purpose="evaluation", requested_donors=eval_donors)
                eval_counts, eval_meta = boundary.scoring_outcomes(eval_donors)

                cell_specs.append(
                    {
                        "resumed": False,
                        "fold": fold,
                        "fold_id": fold_id,
                        "draw": draw,
                        "budget": budget,
                        "train_donors": train_donors,
                        "eval_donors": eval_donors,
                        "cell_key": cell_key,
                        "boundary": boundary,
                        "worker_payload": {
                            "isolated_cohort": isolated_cohort,
                            "query_rids": query_rids,
                            "train_donors": tuple(train_donors),
                            "eval_donors": tuple(eval_donors),
                            "sealed_pair": sealed_pair,
                            "atlas": atlas,
                            "target_genes": target_genes,
                            "bound_config": bound_config,
                            "fixed_low_det": fixed_low_det,
                            "draw_index": draw.draw_index,
                            "budget": budget,
                            "cell_key": cell_key,
                            "composition_source": composition_source,
                            "composition_provenance": eff_comp_prov,
                            "eval_counts": eval_counts,
                            "eval_meta": dict(eval_meta),
                            "source_genes": active_paired.genes,
                        },
                    }
                )

    # Execute non-resumed cells (sequentially when n_workers == 1, or in parallel pool)
    to_compute_indices = [idx for idx, sp in enumerate(cell_specs) if not sp["resumed"]]
    computed_by_index: dict[int, dict[str, Any]] = {}
    if to_compute_indices:
        payloads = [cell_specs[idx]["worker_payload"] for idx in to_compute_indices]
        if n_workers == 1 or len(payloads) == 1:
            results_list = [_execute_cell_worker(p) for p in payloads]
        else:
            max_w = min(n_workers, len(payloads))
            with ProcessPoolExecutor(max_workers=max_w) as ex:
                results_list = list(ex.map(_execute_cell_worker, payloads))
        for idx, res in zip(to_compute_indices, results_list):
            computed_by_index[idx] = res

    # Collect results in STRICT deterministic order, serialize transforms, register artifacts
    cell_scores: dict[tuple[int, int, int, str], dict[str, Any]] = {}
    cell_records_by_key: dict[str, dict[str, Any]] = {}
    serialized_transform_digests: dict[str, str] = {}
    pca_basis_digests: dict[str, str] = {}
    atlas_mixture_digests: dict[str, str] = {}
    architecture_signature_digests: dict[str, str] = {}
    gene_permutation_digests: dict[str, str] = {}
    fitted_transform_parameters: dict[str, dict[str, Any]] = {}

    for idx, spec in enumerate(cell_specs):
        fold = spec["fold"]
        fold_id = spec["fold_id"]
        draw = spec["draw"]
        budget = spec["budget"]
        train_donors = spec["train_donors"]
        eval_donors = spec["eval_donors"]
        cell_key = spec["cell_key"]

        if spec["resumed"]:
            for method_id in bound_config.methods:
                run_key = EvaluationManifest.make_run_key(
                    fold_id, budget, draw.draw_index, method_id, bound_config.model_seed
                )
                safe_fname = run_key.replace("|", "__") + ".json"
                art_path = artifacts_dir / safe_fname
                scored_record = json.loads(art_path.read_text(encoding="utf-8"))
                cell_scores[(fold.fold_index, budget, draw.draw_index, method_id)] = scored_record
                cell_records_by_key[run_key] = scored_record
            continue

        worker_res = computed_by_index[idx]
        method_outputs = worker_res["method_outputs"]

        # Replay exposure events deterministically into main ledger
        for ev in worker_res["exposure_events"]:
            ledger.record_exposure(
                operation=ev["operation"],
                paired_donors=ev["paired_donors"],
                budget=ev["budget"],
                atlas_donors=ev["atlas_donors"],
                run_key=ev["run_key"],
            )

        # Exercise transform serialization & roundtrip verification on first draw of fold 0
        if fold.fold_index == active_folds[0].fold_index and draw.draw_index == 0:
            isolated_cohort = spec["worker_payload"]["isolated_cohort"]
            boundary = spec["boundary"]
            tr_mask_iso = np.isin(isolated_cohort.donor, list(train_donors))
            assert isolated_cohort.Y_counts is not None
            tr_proj = align_and_project_panel(
                isolated_cohort.Y_counts[tr_mask_iso],
                isolated_cohort.genes,
                target_genes,
                alias_map=bound_config.alias_map,
            )
            tr_norm = normalize_counts_10k_log1p(
                tr_proj.counts,
                target_genes,
                target_total=bound_config.norm_target_total,
            )
            elig = ~tr_norm.zero_total_mask
            w_tr = compute_tile_weights(
                isolated_cohort.donor[tr_mask_iso],
                isolated_cohort.sample[tr_mask_iso],
                isolated_cohort.disease_group[tr_mask_iso],
                scheme=bound_config.weighting_scheme,
                active_mask=elig,
            )[elig]
            eff_rank = (
                method_outputs["paired_pca"]["effective_rank"]
                if "paired_pca" in method_outputs and method_outputs["paired_pca"]["effective_rank"] is not None
                else min(bound_config.pca_rank, int(np.sum(elig)) - 1, len(target_genes))
            )
            pca_obj = fit_paired_pca(
                tr_norm.Y_norm[elig],
                target_genes,
                isolated_cohort.donor[tr_mask_iso][elig],
                train_donors,
                paired_weights=w_tr,
                requested_rank=bound_config.pca_rank,
                effective_rank=max(1, eff_rank),
                weighting_scheme=bound_config.weighting_scheme,
                split_fold_draw_id=cell_key,
                access_guard=boundary,
                exposure_tracker=ledger,
                budget=budget,
                run_key=cell_key,
            )
            tf_path = transforms_dir / f"{cell_key}_paired_pca.json"
            save_transform(pca_obj, tf_path)
            reloaded = load_transform(
                tf_path,
                expected_genes=target_genes,
                expected_panel_sha256=target_panel_hash,
            )
            assert np.allclose(reloaded.components, pca_obj.components, atol=1e-12)
            serialized_transform_digests[cell_key] = file_sha256(tf_path)
            fitted_transform_parameters[cell_key] = {
                "effective_rank": int(pca_obj.effective_rank),
                "requested_rank": int(pca_obj.requested_rank),
                "n_genes": len(pca_obj.genes),
                "components_sha256": sha256_hex(np.ascontiguousarray(pca_obj.components, dtype=np.float64).tobytes()),
                "mu_paired_sha256": sha256_hex(np.ascontiguousarray(pca_obj.mu_paired, dtype=np.float64).tobytes()),
            }

        for method_id in bound_config.methods:
            m_out = method_outputs[method_id]
            run_key = EvaluationManifest.make_run_key(
                fold_id, budget, draw.draw_index, method_id, bound_config.model_seed
            )
            prov = m_out.get("provenance", {})
            if isinstance(prov, Mapping):
                if isinstance(prov.get("pca_basis_sha256"), str):
                    pca_basis_digests[run_key] = prov["pca_basis_sha256"]
                if isinstance(prov.get("atlas_mixture_sha256"), str):
                    atlas_mixture_digests[run_key] = prov["atlas_mixture_sha256"]
                if isinstance(prov.get("architecture_signature_sha256"), str):
                    architecture_signature_digests[run_key] = prov["architecture_signature_sha256"]
                if isinstance(prov.get("gene_permutation_sha256"), str):
                    gene_permutation_digests[run_key] = prov["gene_permutation_sha256"]

            scored_record = {
                "run_key": run_key,
                "method_id": method_id,
                "config_digest": bound_config.digest(),
                "status": m_out["status"],
                "reason": m_out.get("reason", ""),
                "prediction_sha256": m_out["prediction_sha256"],
                "effective_rank": m_out["effective_rank"],
                "n_zero_total_train_excluded": m_out["n_zero_total_train_excluded"],
                "n_zero_total_eval_excluded": m_out["n_zero_total_eval_excluded"],
                "per_donor": m_out["per_donor"],
                "mean_pcc": m_out["mean_pcc"],
                "mean_mse": m_out["mean_mse"],
                "n_degenerate_total": m_out["n_degenerate_total"],
                "provenance": dict(prov) if isinstance(prov, Mapping) else {},
            }

            cell_scores[(fold.fold_index, budget, draw.draw_index, method_id)] = scored_record
            cell_records_by_key[run_key] = scored_record

            safe_fname = run_key.replace("|", "__") + ".json"
            art_path = artifacts_dir / safe_fname
            art_path.write_text(canonical_json(scored_record) + "\n", encoding="utf-8")

            controller.register_completed_run(
                CompletedRunArtifact(
                    run_key=run_key,
                    fold_id=fold_id,
                    budget=budget,
                    draw_index=draw.draw_index,
                    method=method_id,
                    seed=bound_config.model_seed,
                    train_donors=train_donors,
                    eval_donors=eval_donors,
                    artifact_path=str(art_path),
                    artifact_sha256=file_sha256(art_path),
                    config_digest=bound_config.digest(),
                    execution_status=m_out["status"],
                    prediction_sha256=m_out["prediction_sha256"],
                    method_requirement=eval_manifest.method_requirement_for(method_id),
                ),
                allow_resume_idempotent=resume,
            )

    # 5. Strict prediction accounting (separating valid 64-hex digests from method statuses!)
    accounting_summary = summarize_run_accounting(
        cell_records_by_key,
        policy=active_policy,
        artifact_registration_count=len(cell_records_by_key),
    )
    # Strictly valid 64-hex prediction digests ONLY (NEVER "status:..." strings!)
    prediction_digests = dict(sorted(accounting_summary.prediction_digests.items()))
    method_status_records = {
        rk: rec.to_dict() for rk, rec in sorted(accounting_summary.method_status_records.items())
    }

    # 6. Persist and verify exposure ledger
    ledger.save(ledger_path)
    reloaded_ledger = PersistentExposureLedger.load(ledger_path)

    # 7. Gate freezing & Stage 4 / Option B execution strictly on FULL manifest completeness
    remaining_keys = controller.get_remaining_run_keys()
    manifest_complete = len(remaining_keys) == 0
    config_digest_matches = controller.declared_config_digest == bound_config.digest()
    final_evaluation_unlocked = can_unlock_final_evaluation(
        max_folds=max_folds,
        max_draws=max_draws,
        declared_folds=declared_folds,
        declared_draws=declared_draws,
        execution_mode=effective_mode,
        manifest_complete=manifest_complete,
        config_digest_matches=config_digest_matches,
    )
    unlock_check = {
        "allowed": final_evaluation_unlocked,
        "execution_mode": effective_mode,
        "is_shortened": bool(shortened),
        "manifest_complete": manifest_complete,
        "remaining_run_count": len(remaining_keys),
        "config_digest_matches": config_digest_matches,
    }
    stage4_summary: dict[str, Any] | None = None
    option_b_exec_summary: dict[str, Any] | None = None

    if final_evaluation_unlocked:
        if controller.stage_name != "stage_3_spec_frozen":
            frozen_digest = controller.freeze_configuration(
                bound_config, require_prediction_sha256=True
            )
            assert frozen_digest == bound_config.digest()

        # Reload controller from disk to verify persistence across process restarts!
        restarted_ctrl = PersistentEvaluationController(state_dir)
        restarted_loader = GuardedCohortLoader(active_paired, restarted_ctrl)

        if bound_config.split_scheme == "option_a" and run_sealed_final_check:
            assert sealed_pair is not None
            dev_draw = active_folds[0].matched_draws[0]
            s4_budget = 4 if 4 in bound_config.budgets else bound_config.budgets[0]
            s4_train = dev_draw.donors_4 if s4_budget == 4 else dev_draw.donors_8

            def _stage4_executor(masked_cohort: PairedCohortData, sealed_y: np.ndarray) -> Mapping[str, Any]:
                assert masked_cohort.Y_counts is None
                tr_y = restarted_loader.get_outcomes(s4_train, purpose="training")
                ledger.record_exposure(
                    operation="model_fitting",
                    paired_donors=s4_train,
                    budget=s4_budget,
                    run_key="stage4_final_check",
                )
                tr_mask = np.isin(masked_cohort.donor, list(s4_train))
                ev_mask = np.isin(masked_cohort.donor, list(sealed_pair))
                s4_isolated = PairedCohortData(
                    row_id=np.concatenate([masked_cohort.row_id[tr_mask], masked_cohort.row_id[ev_mask]]),
                    sample=np.concatenate([masked_cohort.sample[tr_mask], masked_cohort.sample[ev_mask]]),
                    donor=np.concatenate([masked_cohort.donor[tr_mask], masked_cohort.donor[ev_mask]]),
                    source=np.concatenate([masked_cohort.source[tr_mask], masked_cohort.source[ev_mask]]),
                    slide=np.concatenate([masked_cohort.slide[tr_mask], masked_cohort.slide[ev_mask]]),
                    disease_group=np.concatenate(
                        [masked_cohort.disease_group[tr_mask], masked_cohort.disease_group[ev_mask]]
                    ),
                    genes=masked_cohort.genes.copy(),
                    X=np.vstack([masked_cohort.X[tr_mask], masked_cohort.X[ev_mask]]),
                    Y_counts=np.vstack(
                        [
                            tr_y.astype(np.float32),
                            np.zeros((int(np.sum(ev_mask)), len(masked_cohort.genes)), dtype=np.float32),
                        ]
                    ),
                    tile_coords_um=(
                        None
                        if masked_cohort.tile_coords_um is None
                        else np.vstack([masked_cohort.tile_coords_um[tr_mask], masked_cohort.tile_coords_um[ev_mask]])
                    ),
                    low_level_density=(
                        None
                        if masked_cohort.low_level_density is None
                        else np.vstack([masked_cohort.low_level_density[tr_mask], masked_cohort.low_level_density[ev_mask]])
                    ),
                    image_composition=(
                        None
                        if (composition_source is None or masked_cohort.image_composition is None)
                        else np.vstack([masked_cohort.image_composition[tr_mask], masked_cohort.image_composition[ev_mask]])
                    ),
                    zero_retained_genes=masked_cohort.zero_retained_genes,
                )
                s4_methods = [m for m in ("paired_pca", "atlas_pca") if m in bound_config.methods] or [
                    bound_config.methods[0]
                ]
                s4_res = run_comparison_matrix(
                    paired=s4_isolated,
                    train_donors=s4_train,
                    eval_donors=sealed_pair,
                    atlas=atlas,
                    target_genes=target_genes,
                    alias_map=bound_config.alias_map,
                    methods=s4_methods,
                    weighting_scheme=bound_config.weighting_scheme,
                    norm_target_total=bound_config.norm_target_total,
                    pca_rank=bound_config.pca_rank,
                    atlas_cells_per_mixture=bound_config.atlas_cells_per_mixture,
                    atlas_mixtures_per_group=bound_config.atlas_mixtures_per_group,
                    atlas_sampling_with_replacement=bound_config.atlas_sampling_with_replacement,
                    atlas_prohibited_donors=sealed_pair,
                    fixed_low_detection_genes=fixed_low_det,
                    model_seed=bound_config.model_seed,
                    atlas_mixture_seed=bound_config.atlas_mixture_seed,
                    control_shuffle_seed=bound_config.control_shuffle_seed,
                    hyperparameters=bound_config.hyperparameters,
                    composition_source=composition_source,
                    composition_provenance=eff_comp_prov,
                    eval_Y_norm_override=np.zeros((int(np.sum(ev_mask)), len(target_genes)), dtype=np.float64),
                    exposure_tracker=ledger,
                    budget=s4_budget,
                    split_fold_draw_id="stage4_final_check",
                )
                ev_meta = {
                    "row_id": masked_cohort.row_id[ev_mask],
                    "donor": masked_cohort.donor[ev_mask],
                    "sample": masked_cohort.sample[ev_mask],
                }
                s4_scored: dict[str, Any] = {}
                for mid in s4_methods:
                    mr = s4_res[mid]
                    if mr.predictions is not None:
                        s4_scored[mid] = _score_isolated_predictions(
                            pred=mr.predictions,
                            query_row_ids=masked_cohort.row_id[ev_mask],
                            eval_counts=sealed_y,
                            eval_meta=ev_meta,
                            source_genes=masked_cohort.genes,
                            target_genes=target_genes,
                            alias_map=bound_config.alias_map,
                            norm_target_total=bound_config.norm_target_total,
                        )
                return {
                    "classification": SEALED_EVALUATION_CLASSIFICATION,
                    "statistical_confirmation": False,
                    "ci_available": False,
                    "train_donors_used": list(s4_train),
                    "sealed_donors": list(sealed_pair),
                    "methods": s4_scored,
                }

            stage4_summary = restarted_ctrl.execute_sealed_final_check(
                restarted_loader,
                _stage4_executor,
                config=bound_config,
                frozen_artifact_paths=[ledger_path],
                require_prediction_sha256=True,
            )
            restarted_ctrl.verify_audit_log()
            ledger.save(ledger_path)
            reloaded_ledger = PersistentExposureLedger.load(ledger_path)
        elif bound_config.split_scheme == "option_b":
            option_b_exec_summary = restarted_ctrl.record_option_b_execution(
                config=bound_config,
                artifact_path=ledger_path,
            )
            restarted_ctrl.verify_audit_log()

    # 8. Donor-level aggregation with equal donor weights across outer folds
    fold_weight_map = {f.fold_index: f.test_donor_weights for f in active_folds}
    active_donor_weight_sums: dict[str, float] = {}
    for f in active_folds:
        for d, w in f.test_donor_weights.items():
            active_donor_weight_sums[d] = active_donor_weight_sums.get(d, 0.0) + float(w)

    methods_by_budget: dict[str, dict[str, Any]] = {}
    for budget in bound_config.budgets:
        methods_by_budget[str(budget)] = {}
        for method_id in bound_config.methods:
            donor_weighted_num: dict[str, float] = {}
            donor_weighted_den: dict[str, float] = {}
            donor_mse_num: dict[str, float] = {}
            donor_mse_den: dict[str, float] = {}
            draw_stds: list[float] = []
            statuses: set[str] = set()
            total_deg = 0
            total_z_tr = 0
            total_z_ev = 0
            eff_ranks: set[int] = set()

            for f in active_folds:
                w_map = fold_weight_map[f.fold_index]
                for d in f.test_donors:
                    w_fd = float(w_map[d])
                    draw_pccs: list[float] = []
                    draw_mses: list[float] = []
                    for dr_idx in range(n_draws_active):
                        rec = cell_scores[(f.fold_index, budget, dr_idx, method_id)]
                        statuses.add(rec["status"])
                        if d == f.test_donors[0]:
                            total_deg += int(rec["n_degenerate_total"])
                            total_z_tr += int(rec["n_zero_total_train_excluded"])
                            total_z_ev += int(rec["n_zero_total_eval_excluded"])
                            if rec["effective_rank"] is not None:
                                eff_ranks.add(int(rec["effective_rank"]))
                        d_metrics = rec["per_donor"].get(d)
                        if d_metrics is not None:
                            if d_metrics["pcc"] is not None:
                                draw_pccs.append(float(d_metrics["pcc"]))
                            draw_mses.append(float(d_metrics["mse"]))
                    if draw_pccs:
                        fold_donor_pcc = float(np.mean(draw_pccs))
                        if len(draw_pccs) > 1:
                            draw_stds.append(float(np.std(draw_pccs, ddof=1)))
                        donor_weighted_num[d] = donor_weighted_num.get(d, 0.0) + w_fd * fold_donor_pcc
                        donor_weighted_den[d] = donor_weighted_den.get(d, 0.0) + w_fd
                    if draw_mses:
                        fold_donor_mse = float(np.mean(draw_mses))
                        donor_mse_num[d] = donor_mse_num.get(d, 0.0) + w_fd * fold_donor_mse
                        donor_mse_den[d] = donor_mse_den.get(d, 0.0) + w_fd

            per_donor_pcc = {
                d: donor_weighted_num[d] / donor_weighted_den[d]
                for d in sorted(donor_weighted_num)
                if donor_weighted_den[d] > 0
            }
            per_donor_mse = {
                d: donor_mse_num[d] / donor_mse_den[d]
                for d in sorted(donor_mse_num)
                if donor_mse_den[d] > 0
            }
            status_str = next(iter(statuses)) if len(statuses) == 1 else "mixed"
            methods_by_budget[str(budget)][method_id] = {
                "status": status_str,
                "n_eligible_donors": len(per_donor_pcc),
                "donor_weighted_pcc": float(np.mean(list(per_donor_pcc.values()))) if per_donor_pcc else None,
                "donor_weighted_mse": float(np.mean(list(per_donor_mse.values()))) if per_donor_mse else None,
                "mean_within_donor_draw_std": float(np.mean(draw_stds)) if draw_stds else 0.0,
                "per_donor_pcc": per_donor_pcc,
                "per_donor_mse": per_donor_mse,
                "effective_ranks_observed": sorted(eff_ranks),
                "n_degenerate_total": total_deg,
                "n_zero_total_train_excluded_sum": total_z_tr,
                "n_zero_total_eval_excluded_sum": total_z_ev,
            }

    # Matched-draw donor-level contrasts
    def _compute_matched_contrast(
        m_a: str,
        b_a: int,
        m_b: str,
        b_b: int,
    ) -> dict[str, Any]:
        if (
            m_a not in bound_config.methods
            or m_b not in bound_config.methods
            or b_a not in bound_config.budgets
            or b_b not in bound_config.budgets
        ):
            return {"available": False}
        d_num: dict[str, float] = {}
        d_den: dict[str, float] = {}
        for f in active_folds:
            w_map = fold_weight_map[f.fold_index]
            for d in f.test_donors:
                w_fd = float(w_map[d])
                diffs: list[float] = []
                for dr_idx in range(n_draws_active):
                    ra = cell_scores[(f.fold_index, b_a, dr_idx, m_a)]["per_donor"].get(d)
                    rb = cell_scores[(f.fold_index, b_b, dr_idx, m_b)]["per_donor"].get(d)
                    if ra is not None and rb is not None and ra["pcc"] is not None and rb["pcc"] is not None:
                        diffs.append(float(ra["pcc"]) - float(rb["pcc"]))
                if diffs:
                    d_num[d] = d_num.get(d, 0.0) + w_fd * float(np.mean(diffs))
                    d_den[d] = d_den.get(d, 0.0) + w_fd
        per_donor_diff = {d: d_num[d] / d_den[d] for d in sorted(d_num) if d_den[d] > 0}
        boot = paired_donor_bootstrap_ci(per_donor_diff, n_resamples=10_000, seed=0)
        return {
            "available": True,
            "comparator": f"{m_a}(k={b_a}) - {m_b}(k={b_b})",
            "per_donor_diff": per_donor_diff,
            **boot,
        }

    b_ref = 4 if 4 in bound_config.budgets else bound_config.budgets[0]
    shuf_global_key = (
        "gene_shuffled_atlas_pca_global"
        if "gene_shuffled_atlas_pca_global" in bound_config.methods
        else "gene_shuffled_atlas_pca"
    )
    contrasts = {
        "atlas4_minus_paired4": _compute_matched_contrast("atlas_pca", b_ref, "paired_pca", b_ref),
        "atlas4_minus_shuffled4": _compute_matched_contrast("atlas_pca", b_ref, shuf_global_key, b_ref),
        "atlas4_minus_shuffled_global4": _compute_matched_contrast(
            "atlas_pca", b_ref, "gene_shuffled_atlas_pca_global", b_ref
        ),
        "atlas4_minus_shuffled_abundance4": _compute_matched_contrast(
            "atlas_pca", b_ref, "gene_shuffled_atlas_pca_abundance_stratified", b_ref
        ),
        "atlas4_minus_lineage4": _compute_matched_contrast(
            "atlas_pca", b_ref, "lineage_stratified_atlas_pca", b_ref
        ),
        "atlas4_minus_paired8": _compute_matched_contrast("atlas_pca", 4, "paired_pca", 8),
        "paired8_minus_paired4": _compute_matched_contrast("paired_pca", 8, "paired_pca", 4),
        "paired4_minus_density4": _compute_matched_contrast(
            "paired_pca", b_ref, "low_level_image_density", b_ref
        ),
        "paired4_minus_composition4": _compute_matched_contrast(
            "paired_pca", b_ref, "image_cell_composition", b_ref
        ),
        "paired4_minus_within_slide_perm4": _compute_matched_contrast(
            "paired_pca", b_ref, "within_slide_permutation", b_ref
        ),
        "paired4_minus_reg_shift4": _compute_matched_contrast(
            "paired_pca", b_ref, "spatial_registration_sensitivity", b_ref
        ),
    }

    # 9. Donor-disjoint slide classification probe on outcome-free dev embeddings
    dev_mask = np.isin(full_no_y.donor, list(full_dev_donors))
    slide_probe = run_donor_disjoint_slide_probe(
        full_no_y.X[dev_mask],
        full_no_y.slide[dev_mask],
        full_no_y.donor[dev_mask],
        seed=bound_config.model_seed,
    )

    aggregated = {
        "methods_by_budget": methods_by_budget,
        "contrasts": contrasts,
        "donor_test_weight_sums": active_donor_weight_sums,
        "equal_donor_weights_verified": (
            all(abs(v - 1.0) < 1e-12 for v in active_donor_weight_sums.values())
            if max_folds is None
            else None
        ),
    }
    claims = evaluate_scientific_claims(
        aggregated,
        bound_config,
        accounting=accounting_summary,
        execution_context=execution_context,
        composition_provenance=eff_comp_prov,
        external_cohort_evaluated=False,
    )

    exposure_dict = reloaded_ledger.to_dict()
    exposure_summary = exposure_dict["summary"]
    exposure_ledger_digest = sha256_json(exposure_summary)

    # Capture live execution provenance (kept outside deterministic_core timestamps/paths)
    fitted_digests_valid = {
        k: v for k, v in sorted(serialized_transform_digests.items()) if is_valid_sha256_hex(v)
    }
    execution_provenance = capture_execution_provenance(
        repo_root,
        execution_context=execution_context,
        data_manifest_sha256=bound_config.data_manifest_sha256,
        gene_panel_sha256=bound_config.gene_panel_sha256,
        encoder_name=bound_config.encoder_name,
        encoder_digest=bound_config.encoder_digest,
        config_digest=bound_config.digest(),
        fitted_transform_digests=fitted_digests_valid,
    )
    if execution_context == "real":
        validate_execution_provenance(
            execution_provenance,
            repo_root=repo_root,
            execution_context="real",
            expected_config_digest=bound_config.digest(),
            strict=True,
        )

    # Deterministic payload for bitwise reproducibility digest
    deterministic_core = {
        "execution_context": execution_context,
        "execution_mode": effective_mode,
        "is_shortened": bool(shortened),
        "final_evaluation_unlocked": final_evaluation_unlocked,
        "config": bound_config.to_dict(),
        "config_digest": bound_config.digest(),
        "declared_manifest_digest": eval_manifest.digest(),
        "split_manifest_digest": split_manifest.digest(),
        "target_panel_sha256": target_panel_hash,
        "identity_audit": {
            "n_records": identity_audit["n_records"],
            "biological_independence_proven": identity_audit["biological_independence_proven"],
        },
        "prediction_digests": prediction_digests,
        "method_status_records": method_status_records,
        "prediction_accounting": accounting_summary.to_dict(),
        "serialized_transform_digests": dict(sorted(serialized_transform_digests.items())),
        "pca_basis_digests": dict(sorted(pca_basis_digests.items())),
        "atlas_mixture_digests": dict(sorted(atlas_mixture_digests.items())),
        "architecture_signature_digests": dict(sorted(architecture_signature_digests.items())),
        "gene_permutation_digests": dict(sorted(gene_permutation_digests.items())),
        "fitted_transform_parameters": dict(sorted(fitted_transform_parameters.items())),
        "exposure_summary": exposure_summary,
        "exposure_ledger_digest": exposure_ledger_digest,
        "aggregated": aggregated,
        "slide_probe_accuracy": slide_probe["donor_balanced_accuracy"],
        "claims": claims,
        "stage4_metrics": stage4_summary["metrics"] if stage4_summary is not None else None,
    }
    reproducibility_digest = sha256_json(deterministic_core)

    full_report = {
        "reproducibility_digest": reproducibility_digest,
        **deterministic_core,
        "final_evaluation_gate": unlock_check,
        "execution_provenance": execution_provenance,
        "stage4_execution_provenance": (
            stage4_summary["execution_provenance"] if stage4_summary is not None else None
        ),
        "option_b_execution": option_b_exec_summary,
        "slide_probe": slide_probe,
    }
    (out_root / "experiment_result.json").write_text(
        canonical_json(full_report) + "\n", encoding="utf-8"
    )
    return full_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split-scheme", choices=("option_a", "option_b"), default="option_a")
    parser.add_argument("--out-dir", type=str, default="")
    parser.add_argument("--n-workers", type=int, default=1)
    args = parser.parse_args()

    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=20261218, n_genes_small=24))
    sealed = ("syn_ipf_d00", "syn_ctrl_d00") if args.split_scheme == "option_a" else None
    cfg = ExperimentConfig(
        split_scheme=args.split_scheme,
        sealed_donors=sealed,
        methods=METHOD_IDS_S04,
    )
    if args.out_dir:
        res = run_integrated_synthetic_experiment(
            paired=paired,
            atlas=atlas,
            config=cfg,
            output_dir=Path(args.out_dir),
            n_workers=args.n_workers,
        )
    else:
        with tempfile.TemporaryDirectory() as td:
            res = run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=Path(td),
                n_workers=args.n_workers,
            )
    print(
        json.dumps(
            {
                "split_scheme": args.split_scheme,
                "reproducibility_digest": res["reproducibility_digest"],
                "valid_prediction_hashes": res["prediction_accounting"]["valid_prediction_hashes"],
                "requested_runs": res["prediction_accounting"]["requested_runs"],
                "equal_donor_weights_verified": res["aggregated"]["equal_donor_weights_verified"],
                "paired_pca_k4_pcc": res["aggregated"]["methods_by_budget"]["4"]["paired_pca"]["donor_weighted_pcc"],
                "atlas_pca_k4_pcc": res["aggregated"]["methods_by_budget"]["4"]["atlas_pca"]["donor_weighted_pcc"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
