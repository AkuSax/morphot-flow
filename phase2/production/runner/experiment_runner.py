"""End-to-end MorphOT Phase 2 s03 production synthetic experiment runner.

Composes all reusable production workstreams (``types``, ``schedule``, ``draws``, ``transforms``,
``atlas``, ``isolation``, ``controls``, ``features``) and ``phase2.design.score`` without ever
opening real B1 RNA outcomes.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
import json
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from phase2.design import score as design_score
from phase2.production.controls import (
    COMPOSITION_SOURCE_VERIFIED,
    MethodRunResult,
    run_comparison_matrix,
)
from phase2.production.draws import build_split_manifest, compute_tile_weights
from phase2.production.features import run_donor_disjoint_slide_probe
from phase2.production.isolation import (
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    audit_canonical_identities,
    verify_disjoint_partitions,
)
from phase2.production.schedule import (
    CompletedRunArtifact,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    file_sha256,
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
    SEALED_EVALUATION_CLASSIFICATION,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    canonical_json,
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
        "failure_criterion": "ΔPCC(paired_pca - low_level_image_density) <= 0 or indistinguishable from within_slide_permutation.",
        "remaining_limitation": "Cannot rule out higher-level cell-type composition shortcuts without a verified image-only composition estimator.",
    },
    {
        "claim_id": "C2_morphology_beyond_composition",
        "statement": "Morphology predicts within-sample RNA variation beyond image-derived cell composition.",
        "required_comparator": "paired_pca vs image_cell_composition (strictly image-only verified estimator)",
        "required_evidence": "Positive donor-weighted ΔPCC (paired_pca - image_cell_composition > 0) using an independent image-only cell-fraction estimator.",
        "required_negative_controls": "image_cell_composition (RNA-free), low_level_image_density, within_slide_permutation",
        "required_uncertainty_statement": "Conditional donor-level bootstrap CI bounded by small primary donor count.",
        "failure_criterion": "Unavailable verified image-only composition estimator (unresolved dependency) or ΔPCC <= 0.",
        "remaining_limitation": "Currently blocked on real B1 data until a verified RNA-free image cell-composition estimator is supplied.",
    },
    {
        "claim_id": "C3_atlas_improves_fixed_budget",
        "statement": "Atlas supervision improves within-sample RNA prediction at a fixed paired-donor budget (k=4).",
        "required_comparator": "atlas_pca(k=4) vs paired_pca(k=4) on identical matched 4-donor draws, rank, and MLP/Ridge capacity",
        "required_evidence": "Positive donor-weighted ΔPCC (atlas_pca(k=4) - paired_pca(k=4) > 0) AND positive gain over both global and abundance-stratified gene_shuffled_atlas_pca(k=4), surviving lineage_stratified_atlas_pca sensitivity.",
        "required_negative_controls": "gene_shuffled_atlas_pca (global + abundance-stratified), lineage_stratified_atlas_pca, competitive direct baselines (ridge, mlp, knn5_cosine)",
        "required_uncertainty_statement": "Conditional paired donor bootstrap CI across unique donors plus draw-to-draw variability; CV training folds overlap.",
        "failure_criterion": "atlas_pca(k=4) <= paired_pca(k=4), or gain disappears relative to gene_shuffled_atlas_pca or competitive tuned/direct paired baselines.",
        "remaining_limitation": "A gain at k=4 alone cannot establish paired-label savings or donor-independent generalization while GSE136831 donor independence is unknown.",
    },
    {
        "claim_id": "C4_four_atlas_approaches_eight_paired",
        "statement": "Four atlas-assisted donors approach eight paired-only donors on matched nested draws (D4 ⊂ D8).",
        "required_comparator": "atlas_pca(k=4) vs paired_pca(k=8) on strictly nested matched draws (D4 ⊂ D8) with user-approved acceptable_loss_margin_pcc",
        "required_evidence": "Lower confidence bound of ΔPCC(atlas_pca(k=4) - paired_pca(k=8)) > -acceptable_loss_margin_pcc (prespecified before opening real outcomes) AND paired_pca(k=8) > paired_pca(k=4) (positive budget slope).",
        "required_negative_controls": "gene_shuffled_atlas_pca(k=4), paired_pca(k=4) vs paired_pca(k=8) positive budget-sensitivity check",
        "required_uncertainty_statement": "Dependent outer-fold donor bootstrap CI over <=11 or <=13 donors; underpowered for tight noninferiority margins.",
        "failure_criterion": "acceptable_loss_margin_pcc unapproved (None), flat paired budget curve (k=8 <= k=4), or CI lower bound <= -margin.",
        "remaining_limitation": "Requires user approval of acceptable_loss_margin_pcc prior to real outcome access; exploratory precision only.",
    },
    {
        "claim_id": "C5_atlas_reduces_label_requirements",
        "statement": "Atlas supervision reduces paired spatial RNA donor requirements to reach a target accuracy.",
        "required_comparator": "Full multi-budget curve (k in {2, 4, 8, all}) comparing smallest k reaching target PCC for atlas_pca vs paired_pca",
        "required_evidence": "Claims C3 and C4 both satisfied plus multi-budget interpolation on independent confirmation.",
        "required_negative_controls": "All C3/C4 controls across every evaluated budget k",
        "required_uncertainty_statement": "Discrete even budgets (2, 4, 8) and N<=13 primary donors yield coarse step-function estimates only.",
        "failure_criterion": "C3 or C4 fails, or budget curve lacks monotonic paired scaling.",
        "remaining_limitation": "Exploratory hypothesis generation only in B1; formal label-efficiency confirmation requires a larger independent cohort.",
    },
    {
        "claim_id": "C6_generalizes_to_independent_donors",
        "statement": "The atlas-assisted method generalizes to biologically independent donors.",
        "required_comparator": "Held-out spatial donors verified biologically disjoint from both spatial training donors AND all single-cell atlas donors",
        "required_evidence": "Verified biological donor disjointness (atlas_independence_status == 'documented_disjoint' or 'documented_overlap_excluded') plus out-of-sample evaluation.",
        "required_negative_controls": "Canonical cross-source donor crosswalk audit + gene-shuffled atlas controls",
        "required_uncertainty_statement": "Option A Stage 4 has n=2 donors (minimum two-sided sign-test p=0.50; descriptive sanity check only, no CI).",
        "failure_criterion": "atlas_independence_status == 'unknown' or reliance on n=2 Stage 4 as statistical confirmation.",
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


def paired_donor_bootstrap_ci(
    donor_values: Mapping[str, float],
    *,
    n_resamples: int = 10_000,
    seed: int = 0,
) -> dict[str, Any]:
    """Compute conditional 10,000-resample paired donor bootstrap mean & 95% interval.

    Follows ``phase2/design/PLAN.md`` lines 71-80: resamples unique eligible donors
    (never tiles, draws, or repeated fold rows) and omits the interval when ``n < 2``.
    """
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
    """Assemble a fold/draw cohort containing ONLY authorized training Y_counts and zeroed query Y_counts.

    Unselected training donors and sealed donors have 0 rows in the returned object, and
    evaluation donor rows contain all-zero placeholder counts so evaluation RNA never enters memory
    inside any transform, baseline, or control fit.
    """
    X_tr, Y_tr, tr_meta = boundary.training_view(
        train_donors,
        declared_operation="model_fitting",
        ledger=ledger,
        budget=budget,
        run_key=cell_key,
    )
    q_view = boundary.query_view(eval_donors)
    assert q_view.Y_counts is None

    # Map row_ids back to optional auxiliary features from outcome-stripped cohort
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
    # Align eval_counts row order to query_row_ids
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
) -> dict[str, dict[str, Any]]:
    """Evaluate all 7 distinct scientific claims against measured synthetic contrasts and guards."""
    contrasts = aggregated["contrasts"]
    methods_b4 = aggregated["methods_by_budget"].get("4", {})
    out: dict[str, dict[str, Any]] = {}
    for spec in SCIENTIFIC_CLAIMS_SCHEMA:
        cid = spec["claim_id"]
        entry = dict(spec)
        if cid == "C1_morphology_beyond_density":
            c_dens = contrasts.get("paired4_minus_density4", {})
            perm_pcc = methods_b4.get("within_slide_permutation", {}).get("donor_weighted_pcc")
            paired_pcc = methods_b4.get("paired_pca", {}).get("donor_weighted_pcc")
            mean_diff = c_dens.get("mean")
            supported = (
                mean_diff is not None
                and mean_diff > 0.08
                and paired_pcc is not None
                and (perm_pcc is None or (paired_pcc - perm_pcc) > 0.10)
            )
            entry["synthetic_supported"] = bool(supported)
            entry["measured_delta_pcc"] = mean_diff
        elif cid == "C2_morphology_beyond_composition":
            comp_info = methods_b4.get("image_cell_composition", {})
            if comp_info.get("status") != "completed":
                entry["synthetic_supported"] = False
                entry["status_detail"] = comp_info.get(
                    "status", "unresolved_dependency_missing_image_only_estimator"
                )
                entry["measured_delta_pcc"] = None
            else:
                c_comp = contrasts.get("paired4_minus_composition4", {})
                mean_diff = c_comp.get("mean")
                entry["synthetic_supported"] = bool(mean_diff is not None and mean_diff > 0.08)
                entry["measured_delta_pcc"] = mean_diff
        elif cid == "C3_atlas_improves_fixed_budget":
            c_ap = contrasts.get("atlas4_minus_paired4", {})
            c_as = contrasts.get("atlas4_minus_shuffled4", {})
            entry["measured_delta_pcc"] = c_ap.get("mean")
            entry["measured_delta_vs_shuffled"] = c_as.get("mean")
            entry["synthetic_supported"] = bool(
                c_ap.get("mean") is not None
                and c_ap["mean"] > 0.01
                and c_as.get("mean") is not None
                and c_as["mean"] > 0.01
            )
        elif cid == "C4_four_atlas_approaches_eight_paired":
            c_4v8 = contrasts.get("atlas4_minus_paired8", {})
            entry["measured_delta_pcc"] = c_4v8.get("mean")
            if config.acceptable_loss_margin_pcc is None:
                entry["synthetic_supported"] = False
                entry["status_detail"] = "requires_user_approved_acceptable_loss_margin_pcc"
            else:
                ci_low = c_4v8.get("ci95_low")
                entry["synthetic_supported"] = bool(
                    ci_low is not None and ci_low > -float(config.acceptable_loss_margin_pcc)
                )
        elif cid == "C5_atlas_reduces_label_requirements":
            entry["synthetic_supported"] = False
            entry["status_detail"] = "exploratory_only_requires_multi_budget_and_approved_margin"
        elif cid == "C6_generalizes_to_independent_donors":
            entry["synthetic_supported"] = bool(
                config.atlas_independence_status in ("documented_disjoint", "documented_overlap_excluded")
            )
            entry["status_detail"] = f"atlas_independence_status={config.atlas_independence_status}"
        elif cid == "C7_generalizes_to_independent_cohort":
            entry["synthetic_supported"] = False
            entry["status_detail"] = "pending_external_cohort"
        out[cid] = entry
    return out


def run_integrated_synthetic_experiment(
    *,
    paired: PairedCohortData,
    atlas: AtlasReferenceData,
    config: ExperimentConfig,
    output_dir: str | Path,
    run_sealed_final_check: bool = True,
    composition_source: str | None = None,
    max_folds: int | None = None,
    max_draws: int | None = None,
) -> dict[str, Any]:
    """Execute the full end-to-end production pipeline on synthetic fixtures."""
    validate_experiment_config(config)
    if paired.Y_counts is None:
        raise ValueError("paired cohort must include synthetic Y_counts for the runner")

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
        sealed_pair = controller.select_and_seal_pair(
            bound_config.sealed_donors[0],
            bound_config.sealed_donors[1],
            user_approved=True,
        )

    loader = GuardedCohortLoader(active_paired, controller)
    full_no_y = loader.cohort_without_outcomes()

    # 3. Build deterministic SplitManifest across outer folds and matched 4⊂8 draws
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

    active_folds = split_manifest.folds[:max_folds] if max_folds is not None else split_manifest.folds
    n_draws_active = (
        min(max_draws, bound_config.draws_per_fold)
        if max_draws is not None
        else bound_config.draws_per_fold
    )

    # Determine covered dev donors across active_folds for EvaluationManifest registration
    dev_i, dev_c = controller.dev_pool
    if max_folds is None:
        expected_dev_donors = tuple(sorted(set(dev_i) | set(dev_c)))
    else:
        covered: set[str] = set()
        for f in active_folds:
            covered.update(f.test_donors)
            for md in f.matched_draws[:n_draws_active]:
                covered.update(md.donors_8 if 8 in bound_config.budgets else md.donors_4)
        expected_dev_donors = tuple(sorted(covered))

    fold_ids = tuple(f"fold_{f.fold_index:02d}" for f in active_folds)
    eval_manifest = EvaluationManifest(
        split_scheme=bound_config.split_scheme,
        fold_ids=fold_ids,
        budgets=bound_config.budgets,
        draw_indices=tuple(range(n_draws_active)),
        methods=bound_config.methods,
        seeds=(bound_config.model_seed,),
        expected_dev_donors=expected_dev_donors,
    )

    # Note: controller enforcesexpected_dev_donors == dev_pool; when max_folds is None this is exact.
    use_controller_manifest = set(expected_dev_donors) == (set(dev_i) | set(dev_c))
    if use_controller_manifest:
        controller.register_manifest(eval_manifest)

    # 4. Exposure ledger
    spatial_src = str(active_paired.source[0])
    atlas_src = str(atlas.source[0])
    ledger = PersistentExposureLedger(
        ledger_id=f"s03-{bound_config.split_scheme}-{bound_config.protocol_rule}",
        allowed_budgets=bound_config.budgets,
        sealed_donors=sealed_pair or (),
        source=spatial_src,
        atlas_source=atlas_src,
        atlas_independence_status=bound_config.atlas_independence_status,
    )

    # Storage for deterministic aggregation
    # cell_scores[(fold_idx, budget, draw_idx, method_id)] = scored dict
    cell_scores: dict[tuple[int, int, int, str], dict[str, Any]] = {}
    prediction_digests: dict[str, str] = {}
    serialized_transform_digests: dict[str, str] = {}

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
                    model_seed=bound_config.model_seed,
                    atlas_mixture_seed=bound_config.atlas_mixture_seed + draw.draw_index,
                    control_shuffle_seed=bound_config.control_shuffle_seed + draw.draw_index,
                    hyperparameters=bound_config.hyperparameters,
                    composition_source=composition_source,
                    composition_provenance=(
                        {"estimator": "synthetic_image_only_v1", "uses_rna": False}
                        if composition_source == COMPOSITION_SOURCE_VERIFIED
                        else None
                    ),
                    eval_Y_norm_override=dummy_eval_norm,
                    access_guard=boundary,
                    exposure_tracker=ledger,
                    budget=budget,
                    split_fold_draw_id=cell_key,
                )

                # Exercise transform serialization & roundtrip verification on first draw of fold 0
                if fold.fold_index == active_folds[0].fold_index and draw.draw_index == 0:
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
                        matrix_out["paired_pca"].effective_rank
                        if "paired_pca" in matrix_out and matrix_out["paired_pca"].effective_rank is not None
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

                # Post-prediction scoring: retrieve held-back eval RNA strictly AFTER prediction
                loader.authorize_outcome_access(purpose="evaluation", requested_donors=eval_donors)
                eval_counts, eval_meta = boundary.scoring_outcomes(eval_donors)

                for method_id in bound_config.methods:
                    m_res = matrix_out[method_id]
                    run_key = EvaluationManifest.make_run_key(
                        fold_id, budget, draw.draw_index, method_id, bound_config.model_seed
                    )
                    if m_res.status == "completed" and m_res.predictions is not None:
                        c_pred = np.ascontiguousarray(m_res.predictions, dtype=np.float64)
                        pred_sha = sha256_hex(c_pred.tobytes())
                        prediction_digests[run_key] = pred_sha
                        scored = _score_isolated_predictions(
                            pred=c_pred,
                            query_row_ids=query_rids,
                            eval_counts=eval_counts,
                            eval_meta=eval_meta,
                            source_genes=active_paired.genes,
                            target_genes=target_genes,
                            alias_map=bound_config.alias_map,
                            norm_target_total=bound_config.norm_target_total,
                        )
                        scored_record = {
                            "run_key": run_key,
                            "method_id": method_id,
                            "status": "completed",
                            "prediction_sha256": pred_sha,
                            "effective_rank": m_res.effective_rank,
                            "n_zero_total_train_excluded": m_res.n_zero_total_train_excluded,
                            **scored,
                        }
                    else:
                        prediction_digests[run_key] = f"status:{m_res.status}"
                        scored_record = {
                            "run_key": run_key,
                            "method_id": method_id,
                            "status": m_res.status,
                            "reason": m_res.reason,
                            "prediction_sha256": None,
                            "effective_rank": None,
                            "n_zero_total_train_excluded": m_res.n_zero_total_train_excluded,
                            "n_zero_total_eval_excluded": m_res.n_zero_total_eval_excluded,
                            "per_donor": {},
                            "mean_pcc": None,
                            "mean_mse": None,
                            "n_degenerate_total": 0,
                        }

                    cell_scores[(fold.fold_index, budget, draw.draw_index, method_id)] = scored_record
                    safe_fname = run_key.replace("|", "__") + ".json"
                    art_path = artifacts_dir / safe_fname
                    art_path.write_text(canonical_json(scored_record) + "\n", encoding="utf-8")
                    if use_controller_manifest:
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
                            )
                        )

    # 5. Persist and verify exposure ledger
    ledger_path = out_root / "exposure_ledger.json"
    ledger.save(ledger_path)
    reloaded_ledger = PersistentExposureLedger.load(ledger_path)

    # 6. Freeze configuration and simulate process restart before Stage 4 / Option B execution
    stage4_summary: dict[str, Any] | None = None
    option_b_exec_summary: dict[str, Any] | None = None
    if use_controller_manifest:
        frozen_digest = controller.freeze_configuration(bound_config)
        assert frozen_digest == bound_config.digest()

        # Reload controller from disk to verify persistence across process restarts!
        restarted_ctrl = PersistentEvaluationController(state_dir)
        restarted_loader = GuardedCohortLoader(active_paired, restarted_ctrl)

        if bound_config.split_scheme == "option_a" and run_sealed_final_check:
            assert sealed_pair is not None
            # Deterministic Stage 4 executor fitting strictly on dev pool (first fold's draw 0)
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
                        [tr_y.astype(np.float32), np.zeros((int(np.sum(ev_mask)), len(masked_cohort.genes)), dtype=np.float32)]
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
                    model_seed=bound_config.model_seed,
                    atlas_mixture_seed=bound_config.atlas_mixture_seed,
                    control_shuffle_seed=bound_config.control_shuffle_seed,
                    hyperparameters=bound_config.hyperparameters,
                    composition_source=composition_source,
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
            )
            restarted_ctrl.verify_audit_log()
            # Persist updated exposure ledger including Stage 4 training-donor & atlas records
            ledger.save(ledger_path)
            reloaded_ledger = PersistentExposureLedger.load(ledger_path)
        elif bound_config.split_scheme == "option_b":
            option_b_exec_summary = restarted_ctrl.record_option_b_execution(
                config=bound_config,
                artifact_path=ledger_path,
            )
            restarted_ctrl.verify_audit_log()

    # 7. Donor-level aggregation with equal donor weights across outer folds
    fold_weight_map = {f.fold_index: f.test_donor_weights for f in active_folds}
    # Verify donor test weight sums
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
    contrasts = {
        "atlas4_minus_paired4": _compute_matched_contrast("atlas_pca", b_ref, "paired_pca", b_ref),
        "atlas4_minus_shuffled4": _compute_matched_contrast(
            "atlas_pca", b_ref, "gene_shuffled_atlas_pca", b_ref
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

    # 8. Donor-disjoint slide classification probe on outcome-free dev embeddings
    dev_mask = np.isin(full_no_y.donor, list(expected_dev_donors))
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
    claims = evaluate_scientific_claims(aggregated, bound_config)

    # Deterministic payload (excluding wall timestamps / temp file paths) for reproducibility digest!
    deterministic_core = {
        "config": bound_config.to_dict(),
        "config_digest": bound_config.digest(),
        "split_manifest_digest": split_manifest.digest(),
        "target_panel_sha256": target_panel_hash,
        "identity_audit": {
            "n_records": identity_audit["n_records"],
            "biological_independence_proven": identity_audit["biological_independence_proven"],
        },
        "prediction_digests": dict(sorted(prediction_digests.items())),
        "serialized_transform_digests": dict(sorted(serialized_transform_digests.items())),
        "exposure_summary": reloaded_ledger.to_dict()["summary"],
        "aggregated": aggregated,
        "slide_probe_accuracy": slide_probe["donor_balanced_accuracy"],
        "claims": claims,
        "stage4_metrics": stage4_summary["metrics"] if stage4_summary is not None else None,
    }
    reproducibility_digest = sha256_json(deterministic_core)

    full_report = {
        "reproducibility_digest": reproducibility_digest,
        **deterministic_core,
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
    args = parser.parse_args()

    paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=20261218, n_genes_small=24))
    sealed = ("syn_ipf_d00", "syn_ctrl_d00") if args.split_scheme == "option_a" else None
    cfg = ExperimentConfig(
        split_scheme=args.split_scheme,
        sealed_donors=sealed,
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
    )
    if args.out_dir:
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=Path(args.out_dir)
        )
    else:
        with tempfile.TemporaryDirectory() as td:
            res = run_integrated_synthetic_experiment(
                paired=paired, atlas=atlas, config=cfg, output_dir=Path(td)
            )
    print(
        json.dumps(
            {
                "split_scheme": args.split_scheme,
                "reproducibility_digest": res["reproducibility_digest"],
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
