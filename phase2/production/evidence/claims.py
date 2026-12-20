"""Strict scientific claim eligibility evaluator (s04).

Separates synthetic scenario expectations from real biological claim eligibility and enforces
required negative controls, verified composition provenance, competitive direct baselines,
prespecified margins, and held-out donor predictive evidence.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from phase2.production.evidence.accounting import PredictionAccountingSummary
from phase2.production.types import ExperimentConfig

CLAIM_IDS: tuple[str, ...] = (
    "C1_morphology_beyond_density",
    "C2_morphology_beyond_composition",
    "C3_atlas_improves_fixed_budget",
    "C4_four_atlas_approaches_eight_paired",
    "C5_atlas_reduces_label_requirements",
    "C6_generalizes_to_independent_donors",
    "C7_generalizes_to_independent_cohort",
)

COMPETITIVE_DIRECT_BASELINES: tuple[str, ...] = (
    "frozen_embedding_ridge",
    "frozen_embedding_mlp",
    "knn5_cosine",
)

_VERIFIED_COMPOSITION_SOURCE = "image_only_verified"
_SYNTHETIC_REAL_BLOCK_REASON = "synthetic_evidence_not_biological_claim"


def _method_has_completed_predictions(
    method_id: str,
    budget_key: str,
    methods_by_budget: Mapping[str, Mapping[str, Any]],
    accounting: PredictionAccountingSummary | None,
) -> bool:
    info = methods_by_budget.get(budget_key, {}).get(method_id)
    if not isinstance(info, Mapping):
        return False
    if info.get("status") != "completed":
        return False
    pcc = info.get("donor_weighted_pcc")
    if pcc is None:
        return False
    if accounting is not None:
        # Verify at least one valid prediction hash exists for this method in accounting.
        has_valid = any(
            rec.method_id == method_id and rec.has_valid_prediction_hash
            for rec in accounting.method_status_records.values()
        )
        if not has_valid:
            return False
    return True


def _get_contrast_mean(
    contrasts: Mapping[str, Any],
    contrast_key: str,
    fallback_pair: tuple[float | None, float | None] = (None, None),
) -> float | None:
    c = contrasts.get(contrast_key)
    if isinstance(c, Mapping) and c.get("available", True) and c.get("mean") is not None:
        return float(c["mean"])
    a, b = fallback_pair
    if a is not None and b is not None:
        return float(a - b)
    return None


def _base_claim_entry(
    claim_id: str,
    *,
    execution_context: str,
    criterion_met: bool,
    status_detail: str,
    missing_controls: list[str] | None = None,
) -> dict[str, Any]:
    if execution_context == "synthetic":
        real_eligible = False
        real_block_reason: str | None = _SYNTHETIC_REAL_BLOCK_REASON
    else:
        real_eligible = bool(criterion_met)
        real_block_reason = None if criterion_met else status_detail

    return {
        "claim_id": claim_id,
        "execution_context": execution_context,
        "synthetic_scenario_expectation": bool(criterion_met) if execution_context == "synthetic" else None,
        "synthetic_criterion_met": bool(criterion_met) if execution_context == "synthetic" else None,
        "synthetic_supported": bool(criterion_met) if execution_context == "synthetic" else False,
        "real_scientific_claim_eligible": real_eligible,
        "real_claim_block_reason": real_block_reason,
        "missing_required_controls": list(missing_controls or ()),
        "status_detail": status_detail,
    }


def _check_composition_provenance(
    composition_provenance: Mapping[str, Any] | None,
    *,
    execution_context: str,
) -> tuple[bool, str | None]:
    if not isinstance(composition_provenance, Mapping):
        return False, "missing_composition_provenance"
    src = composition_provenance.get("composition_source") or composition_provenance.get("source")
    if src != _VERIFIED_COMPOSITION_SOURCE:
        return False, f"unverified_composition_source:{src!r}"
    if execution_context == "real":
        if composition_provenance.get("is_synthetic") is True:
            return False, "rejected_synthetic_composition_provenance_in_real_mode"
        if composition_provenance.get("uses_rna") is True:
            return False, "rejected_rna_derived_composition_provenance_in_real_mode"
        estimator = str(composition_provenance.get("estimator") or "")
        if "synthetic" in estimator.casefold():
            return False, f"rejected_synthetic_estimator_name_in_real_mode:{estimator!r}"
    return True, None


def evaluate_scientific_claims_s04(
    aggregated: Mapping[str, Any],
    accounting: PredictionAccountingSummary | None,
    config: ExperimentConfig,
    *,
    execution_context: str = "synthetic",
    composition_provenance: Mapping[str, Any] | None = None,
    external_cohort_evaluated: bool = False,
) -> dict[str, dict[str, Any]]:
    """Evaluate all 7 Phase 2 scientific claims with strict s04 control and provenance guards."""
    if execution_context not in ("synthetic", "real"):
        raise ValueError(f"execution_context must be 'synthetic' or 'real', got {execution_context!r}")

    contrasts = aggregated.get("contrasts", {})
    methods_by_budget = aggregated.get("methods_by_budget", {})
    b4 = methods_by_budget.get("4", {})
    b8 = methods_by_budget.get("8", {})

    out: dict[str, dict[str, Any]] = {}

    # ------------------------------------------------------------------
    # C1: Morphology beyond low-level image density
    # ------------------------------------------------------------------
    c1_missing: list[str] = []
    for req_m in ("paired_pca", "low_level_image_density", "within_slide_permutation"):
        if not _method_has_completed_predictions(req_m, "4", methods_by_budget, accounting):
            c1_missing.append(req_m)

    paired4 = b4.get("paired_pca", {}).get("donor_weighted_pcc")
    density4 = b4.get("low_level_image_density", {}).get("donor_weighted_pcc")
    perm4 = b4.get("within_slide_permutation", {}).get("donor_weighted_pcc")

    d_dens = _get_contrast_mean(contrasts, "paired4_minus_density4", (paired4, density4))
    d_perm = _get_contrast_mean(contrasts, "paired4_minus_within_slide_perm4", (paired4, perm4))

    if c1_missing:
        c1_met = False
        c1_detail = f"missing_required_controls:{','.join(c1_missing)}"
    elif d_dens is None or d_perm is None:
        c1_met = False
        c1_detail = "missing_required_contrast_values"
    else:
        c1_met = (d_dens > 0.08) and (d_perm > 0.10)
        c1_detail = "supported" if c1_met else "insufficient_improvement_over_density_or_permutation"

    c1_entry = _base_claim_entry(
        "C1_morphology_beyond_density",
        execution_context=execution_context,
        criterion_met=c1_met,
        status_detail=c1_detail,
        missing_controls=c1_missing,
    )
    c1_entry["measured_delta_vs_density"] = d_dens
    c1_entry["measured_delta_vs_permutation"] = d_perm
    out["C1_morphology_beyond_density"] = c1_entry

    # ------------------------------------------------------------------
    # C2: Morphology beyond image-derived cell composition
    # ------------------------------------------------------------------
    c2_missing: list[str] = []
    prov_ok, prov_reason = _check_composition_provenance(
        composition_provenance, execution_context=execution_context
    )
    if not _method_has_completed_predictions("paired_pca", "4", methods_by_budget, accounting):
        c2_missing.append("paired_pca")
    if not _method_has_completed_predictions("image_cell_composition", "4", methods_by_budget, accounting):
        c2_missing.append("image_cell_composition")

    comp4 = b4.get("image_cell_composition", {}).get("donor_weighted_pcc")
    d_comp = _get_contrast_mean(contrasts, "paired4_minus_composition4", (paired4, comp4))

    if not prov_ok:
        c2_met = False
        c2_detail = prov_reason or "invalid_composition_provenance"
    elif c2_missing:
        c2_met = False
        c2_detail = f"missing_required_controls:{','.join(c2_missing)}"
    elif d_comp is None:
        c2_met = False
        c2_detail = "missing_composition_contrast"
    else:
        c2_met = d_comp > 0.08
        c2_detail = "supported" if c2_met else "insufficient_improvement_over_composition"

    c2_entry = _base_claim_entry(
        "C2_morphology_beyond_composition",
        execution_context=execution_context,
        criterion_met=c2_met,
        status_detail=c2_detail,
        missing_controls=c2_missing,
    )
    c2_entry["measured_delta_pcc"] = d_comp
    c2_entry["composition_provenance_verified"] = prov_ok
    out["C2_morphology_beyond_composition"] = c2_entry

    # ------------------------------------------------------------------
    # C3: Atlas improves fixed budget (k=4)
    # ------------------------------------------------------------------
    c3_missing: list[str] = []
    for req_m in (
        "paired_pca",
        "atlas_pca",
        "gene_shuffled_atlas_pca_global",
        "gene_shuffled_atlas_pca_abundance_stratified",
    ):
        if not _method_has_completed_predictions(req_m, "4", methods_by_budget, accounting):
            c3_missing.append(req_m)

    lineage_available = _method_has_completed_predictions(
        "lineage_stratified_atlas_pca", "4", methods_by_budget, accounting
    )
    missing_direct = [
        m
        for m in COMPETITIVE_DIRECT_BASELINES
        if not _method_has_completed_predictions(m, "4", methods_by_budget, accounting)
    ]
    c3_missing.extend(missing_direct)

    atlas4 = b4.get("atlas_pca", {}).get("donor_weighted_pcc")
    shuf_g4 = b4.get("gene_shuffled_atlas_pca_global", {}).get("donor_weighted_pcc")
    shuf_a4 = b4.get("gene_shuffled_atlas_pca_abundance_stratified", {}).get("donor_weighted_pcc")

    d_ap = _get_contrast_mean(contrasts, "atlas4_minus_paired4", (atlas4, paired4))
    d_sg = _get_contrast_mean(contrasts, "atlas4_minus_shuffled_global4", (atlas4, shuf_g4))
    d_sa = _get_contrast_mean(contrasts, "atlas4_minus_shuffled_abundance4", (atlas4, shuf_a4))

    direct_scores: dict[str, float] = {}
    for m in COMPETITIVE_DIRECT_BASELINES:
        val = b4.get(m, {}).get("donor_weighted_pcc")
        if val is not None and _method_has_completed_predictions(m, "4", methods_by_budget, accounting):
            direct_scores[m] = float(val)

    best_direct_name: str | None = None
    best_direct_pcc: float | None = None
    d_best_direct: float | None = None
    if direct_scores:
        best_direct_name = max(direct_scores, key=lambda k: direct_scores[k])
        best_direct_pcc = direct_scores[best_direct_name]
        if atlas4 is not None:
            d_best_direct = float(atlas4 - best_direct_pcc)

    if c3_missing:
        c3_met = False
        c3_detail = f"missing_required_controls:{','.join(c3_missing)}"
    elif d_ap is None or d_sg is None or d_sa is None or d_best_direct is None:
        c3_met = False
        c3_detail = "missing_required_contrast_values"
    else:
        c3_met = (d_ap > 0.0) and (d_sg > 0.0) and (d_sa > 0.0) and (d_best_direct > 0.0)
        c3_detail = (
            "supported"
            if c3_met
            else "failed_positive_gain_over_paired_shuffles_or_best_direct_baseline"
        )

    c3_entry = _base_claim_entry(
        "C3_atlas_improves_fixed_budget",
        execution_context=execution_context,
        criterion_met=c3_met,
        status_detail=c3_detail,
        missing_controls=c3_missing,
    )
    c3_entry["measured_delta_pcc"] = d_ap
    c3_entry["measured_delta_vs_shuffled_global"] = d_sg
    c3_entry["measured_delta_vs_shuffled_abundance"] = d_sa
    c3_entry["lineage_stratified_sensitivity_available"] = lineage_available
    c3_entry["best_direct_baseline"] = best_direct_name
    c3_entry["best_direct_baseline_pcc"] = best_direct_pcc
    c3_entry["atlas4_minus_best_direct_pcc"] = d_best_direct
    out["C3_atlas_improves_fixed_budget"] = c3_entry

    # ------------------------------------------------------------------
    # C4: Four atlas-assisted donors approach eight paired donors
    # ------------------------------------------------------------------
    c4_missing: list[str] = []
    if not _method_has_completed_predictions("atlas_pca", "4", methods_by_budget, accounting):
        c4_missing.append("atlas_pca(k=4)")
    if not _method_has_completed_predictions("paired_pca", "8", methods_by_budget, accounting):
        c4_missing.append("paired_pca(k=8)")
    if not _method_has_completed_predictions("paired_pca", "4", methods_by_budget, accounting):
        c4_missing.append("paired_pca(k=4)")

    paired8 = b8.get("paired_pca", {}).get("donor_weighted_pcc")
    c_4v8 = contrasts.get("atlas4_minus_paired8", {})
    c_slope = _get_contrast_mean(contrasts, "paired8_minus_paired4", (paired8, paired4))
    ci_low = c_4v8.get("ci95_low") if isinstance(c_4v8, Mapping) else None

    if config.acceptable_loss_margin_pcc is None:
        c4_met = False
        c4_detail = "requires_prespecified_acceptable_loss_margin_pcc"
    elif c4_missing:
        c4_met = False
        c4_detail = f"missing_required_controls:{','.join(c4_missing)}"
    elif c_slope is None or c_slope <= 0.0:
        c4_met = False
        c4_detail = "non_positive_paired_budget_slope"
    elif ci_low is None:
        c4_met = False
        c4_detail = "missing_ci95_low_for_atlas4_minus_paired8"
    else:
        c4_met = float(ci_low) > -float(config.acceptable_loss_margin_pcc)
        c4_detail = "supported" if c4_met else "ci95_low_below_negative_margin"

    c4_entry = _base_claim_entry(
        "C4_four_atlas_approaches_eight_paired",
        execution_context=execution_context,
        criterion_met=c4_met,
        status_detail=c4_detail,
        missing_controls=c4_missing,
    )
    c4_entry["measured_delta_pcc"] = c_4v8.get("mean") if isinstance(c_4v8, Mapping) else None
    c4_entry["ci95_low"] = ci_low
    c4_entry["paired_budget_slope_8_minus_4"] = c_slope
    c4_entry["acceptable_loss_margin_pcc"] = config.acceptable_loss_margin_pcc
    out["C4_four_atlas_approaches_eight_paired"] = c4_entry

    # ------------------------------------------------------------------
    # C5: Atlas reduces paired label requirements (multi-budget)
    # ------------------------------------------------------------------
    sorted_budgets = sorted(config.budgets)
    budget_pccs = [
        methods_by_budget.get(str(b), {}).get("paired_pca", {}).get("donor_weighted_pcc")
        for b in sorted_budgets
    ]
    has_multi_budget = len(sorted_budgets) >= 3 and all(v is not None for v in budget_pccs)
    monotonic_scaling = (
        has_multi_budget
        and all(
            float(budget_pccs[i + 1]) > float(budget_pccs[i])  # type: ignore[arg-type]
            for i in range(len(budget_pccs) - 1)
        )
    )
    c5_met = (
        c3_met
        and c4_met
        and (config.acceptable_loss_margin_pcc is not None)
        and has_multi_budget
        and monotonic_scaling
    )
    if not c3_met or not c4_met:
        c5_detail = "requires_c3_and_c4_satisfied"
    elif config.acceptable_loss_margin_pcc is None:
        c5_detail = "requires_prespecified_acceptable_loss_margin_pcc"
    elif not has_multi_budget:
        c5_detail = "requires_multi_budget_evidence_at_least_3_budgets"
    elif not monotonic_scaling:
        c5_detail = "non_monotonic_paired_budget_scaling"
    else:
        c5_detail = "supported_exploratory_only_in_b1"

    c5_entry = _base_claim_entry(
        "C5_atlas_reduces_label_requirements",
        execution_context=execution_context,
        criterion_met=c5_met,
        status_detail=c5_detail,
    )
    c5_entry["exploratory_only_in_b1"] = True
    c5_entry["evaluated_budgets"] = sorted_budgets
    c5_entry["monotonic_paired_scaling"] = monotonic_scaling
    out["C5_atlas_reduces_label_requirements"] = c5_entry

    # ------------------------------------------------------------------
    # C6: Generalizes to biologically independent donors
    # ------------------------------------------------------------------
    donor_sep_ok = config.atlas_independence_status in (
        "documented_disjoint",
        "documented_overlap_excluded",
    )
    atlas_info = b4.get("atlas_pca", {})
    n_elig_donors = int(atlas_info.get("n_eligible_donors") or 0)
    atlas_pcc = atlas_info.get("donor_weighted_pcc")
    has_heldout_pred = (
        n_elig_donors >= 2
        and atlas_pcc is not None
        and float(atlas_pcc) > 0.0
        and c3_met
    )
    c6_met = donor_sep_ok and has_heldout_pred
    if not donor_sep_ok:
        c6_detail = f"atlas_independence_not_documented:{config.atlas_independence_status}"
    elif n_elig_donors < 2 or atlas_pcc is None or float(atlas_pcc) <= 0.0:
        c6_detail = "missing_positive_heldout_donor_predictive_evidence"
    elif not c3_met:
        c6_detail = "requires_c3_satisfied_for_independent_donor_atlas_claim"
    else:
        c6_detail = "supported"

    c6_entry = _base_claim_entry(
        "C6_generalizes_to_independent_donors",
        execution_context=execution_context,
        criterion_met=c6_met,
        status_detail=c6_detail,
    )
    c6_entry["atlas_independence_status"] = config.atlas_independence_status
    c6_entry["n_eligible_donors"] = n_elig_donors
    c6_entry["heldout_atlas_pcc"] = atlas_pcc
    out["C6_generalizes_to_independent_donors"] = c6_entry

    # ------------------------------------------------------------------
    # C7: Generalizes to independent external cohort
    # ------------------------------------------------------------------
    ext_block = aggregated.get("external_cohort")
    ext_has_evidence = False
    if external_cohort_evaluated and isinstance(ext_block, Mapping):
        ext_n = int(ext_block.get("n_eligible_donors") or 0)
        ext_pcc = ext_block.get("atlas_pca_pcc")
        if ext_pcc is None:
            ext_pcc = ext_block.get("donor_weighted_pcc")
        ext_delta = ext_block.get("delta_pcc")
        ext_has_evidence = (
            ext_n >= 2
            and ext_pcc is not None
            and float(ext_pcc) > 0.0
            and (ext_delta is None or float(ext_delta) > 0.0)
        )

    if not external_cohort_evaluated:
        c7_met = False
        c7_detail = "pending_external_cohort"
    elif not ext_has_evidence:
        c7_met = False
        c7_detail = "external_cohort_missing_positive_predictive_evidence"
    else:
        c7_met = True
        c7_detail = "supported"

    c7_entry = _base_claim_entry(
        "C7_generalizes_to_independent_cohort",
        execution_context=execution_context,
        criterion_met=c7_met,
        status_detail=c7_detail,
    )
    c7_entry["external_cohort_evaluated"] = bool(external_cohort_evaluated)
    out["C7_generalizes_to_independent_cohort"] = c7_entry

    return out
