"""12-method comparison and negative-control matrix runner (Phase 2 s03)."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from phase2.design import score
from phase2.production.atlas import (
    MixtureBatch,
    make_abundance_stratified_gene_shuffle_control,
    make_global_gene_shuffle_control,
    sample_atlas_mixtures,
)
from phase2.production.controls.baselines import (
    COMPOSITION_SOURCE_VERIFIED,
    EXTENDED_CONTROL_SPECS,
    METHOD_IDS,
    METHOD_IDS_S04,
    SCIENTIFIC_CONTROL_SPECS,
    _merge_hyperparameters,
    _validate_seed,
    permute_within_sample_rows,
    predict_frozen_embedding_mlp,
    predict_frozen_embedding_ridge,
    predict_image_cell_composition,
    predict_knn5_cosine,
    predict_low_level_density,
    predict_pca_regression,
    predict_training_mean,
    shift_spatial_registration_rows,
    validate_composition_source,
)
from phase2.production.transforms import (
    FittedPCABasis,
    align_and_project_panel,
    compute_hierarchical_tile_weights,
    determine_common_feasible_rank,
    fit_atlas_assisted_pca,
    fit_paired_pca,
    normalize_counts_10k_log1p,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExposureTrackerProtocol,
    OutcomeAccessGuardProtocol,
    PairedCohortData,
    normalize_weighting_scheme,
    sha256_hex,
    sha256_json,
    validate_1d_id_array,
    validate_2d_float_array,
)

PCA_METHODS: tuple[str, ...] = (
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca",
    "lineage_stratified_atlas_pca",
)

PCA_METHODS_S04: tuple[str, ...] = (
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca_global",
    "gene_shuffled_atlas_pca_abundance_stratified",
    "lineage_stratified_atlas_pca",
)

_ALL_PCA_METHOD_IDS: frozenset[str] = frozenset(PCA_METHODS) | frozenset(PCA_METHODS_S04)
_BASE_ATLAS_METHOD_IDS: frozenset[str] = frozenset(
    {
        "atlas_pca",
        "gene_shuffled_atlas_pca",
        "gene_shuffled_atlas_pca_global",
        "gene_shuffled_atlas_pca_abundance_stratified",
    }
)


def _pca_basis_sha256(basis: FittedPCABasis) -> str:
    """Compute a deterministic SHA-256 digest over fitted PCA basis parameters."""
    import hashlib

    h = hashlib.sha256()
    h.update(str(basis.transform_kind).encode("utf-8"))
    h.update(b"|")
    h.update(str(basis.panel_sha256).encode("utf-8"))
    h.update(b"|")
    h.update(str(int(basis.effective_rank)).encode("utf-8"))
    h.update(b"|")
    h.update(np.ascontiguousarray(basis.mu_paired, dtype=np.float64).tobytes())
    h.update(b"|")
    h.update(np.ascontiguousarray(basis.components, dtype=np.float64).tobytes())
    h.update(b"|")
    h.update(np.ascontiguousarray(basis.explained_variance, dtype=np.float64).tobytes())
    if basis.mu_atlas is not None:
        h.update(b"|atlas|")
        h.update(np.ascontiguousarray(basis.mu_atlas, dtype=np.float64).tobytes())
    return h.hexdigest()


def _atlas_mixture_sha256(batch: MixtureBatch) -> str:
    """Compute a deterministic SHA-256 digest over atlas mixture memberships and identities."""
    payload = {
        "mixture_id": [str(x) for x in batch.mixture_id.tolist()],
        "donor": [str(x) for x in batch.donor.tolist()],
        "disease_group": [str(x) for x in batch.disease_group.tolist()],
        "genes": [str(x) for x in batch.genes.tolist()],
        "membership_cell_ids": [
            [str(cid) for cid in row] for row in batch.membership_cell_ids.tolist()
        ],
        "cells_per_mixture": int(batch.cells_per_mixture),
        "sampling_seed": int(batch.sampling_seed),
        "sampling_mode": str(batch.sampling_mode),
        "with_replacement": bool(batch.with_replacement),
    }
    return sha256_json(payload)


def _permutation_sha256(perm: np.ndarray) -> str:
    """Compute a deterministic SHA-256 digest over a gene permutation index vector."""
    return sha256_hex(np.ascontiguousarray(perm, dtype=np.int64).tobytes())


def _build_pca_architecture_signature(
    hp: Mapping[str, Any],
    pca_pred_kind: str,
    model_seed: int,
) -> dict[str, Any]:
    """Build canonical fixed-architecture signature shared across all PCA arms."""
    if pca_pred_kind == "mlp":
        return {
            "predictor": "mlp",
            "hidden_layer_sizes": [int(h) for h in hp["mlp_hidden_layer_sizes"]],
            "activation": str(hp["mlp_activation"]),
            "alpha": float(hp["mlp_alpha"]),
            "max_iter": int(hp["mlp_max_iter"]),
            "tol": float(hp["mlp_tol"]),
            "seed": int(model_seed),
        }
    return {
        "predictor": str(pca_pred_kind),
        "alpha": float(hp["ridge_alpha"]),
        "seed": int(model_seed),
    }


@dataclass(frozen=True)
class MethodRunResult:
    """Structured result for a single method/control entry in the comparison matrix."""

    method_id: str
    status: str
    predictions: np.ndarray | None
    per_donor: dict[str, dict[str, Any]]
    mean_pcc: float | None
    mean_mse: float | None
    n_degenerate_total: int
    n_zero_total_train_excluded: int
    n_zero_total_eval_excluded: int
    effective_rank: int | None
    hyperparameters: dict[str, Any] = field(default_factory=dict)
    provenance: dict[str, Any] = field(default_factory=dict)
    reason: str = ""

    def to_dict(self, *, include_predictions: bool = False) -> dict[str, Any]:
        out: dict[str, Any] = {
            "method_id": self.method_id,
            "status": self.status,
            "per_donor": self.per_donor,
            "mean_pcc": self.mean_pcc,
            "mean_mse": self.mean_mse,
            "n_degenerate_total": self.n_degenerate_total,
            "n_zero_total_train_excluded": self.n_zero_total_train_excluded,
            "n_zero_total_eval_excluded": self.n_zero_total_eval_excluded,
            "effective_rank": self.effective_rank,
            "hyperparameters": self.hyperparameters,
            "provenance": self.provenance,
            "reason": self.reason,
        }
        if include_predictions and self.predictions is not None:
            out["predictions"] = self.predictions.tolist()
        return out


def _score_predictions(
    *,
    eval_donors: np.ndarray,
    eval_samples: np.ndarray,
    Y_eval_norm: np.ndarray | None,
    eval_zero_mask: np.ndarray | None,
    pred: np.ndarray,
) -> tuple[dict[str, dict[str, Any]], float | None, float | None, int, int]:
    """Score predictions via ``phase2.design.score`` excluding zero-total evaluation tiles."""
    if Y_eval_norm is None:
        return {}, None, None, 0, 0

    if eval_zero_mask is None:
        valid = np.ones(len(eval_donors), dtype=bool)
        n_zero_eval = 0
    else:
        valid = ~np.asarray(eval_zero_mask, dtype=bool)
        n_zero_eval = int(np.sum(~valid))

    if not np.any(valid):
        return {}, None, None, 0, n_zero_eval

    per_donor = score(
        eval_donors[valid],
        eval_samples[valid],
        Y_eval_norm[valid],
        pred[valid],
    )
    pccs = [v["pcc"] for v in per_donor.values() if v["pcc"] is not None]
    mses = [float(v["mse"]) for v in per_donor.values()]
    n_deg = int(sum(int(v["n_degenerate"]) for v in per_donor.values()))
    mean_pcc = float(np.mean(pccs)) if pccs else None
    mean_mse = float(np.mean(mses)) if mses else None
    return per_donor, mean_pcc, mean_mse, n_deg, n_zero_eval


def _default_lineage_weights(atlas: AtlasReferenceData) -> dict[str, float]:
    """Construct equal lineage weights across all lineages present in ``atlas``."""
    lineages = sorted(set(atlas.lineage.tolist()))
    return {lin: 1.0 for lin in lineages}


def _normalize_mixture_batch(
    batch: MixtureBatch,
    target_genes: Sequence[str],
    norm_target_total: float,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Project (if needed) and normalize a ``MixtureBatch`` with 10k+log1p."""
    if tuple(batch.genes.tolist()) != tuple(target_genes):
        proj = align_and_project_panel(batch.raw_sum_counts, batch.genes, target_genes)
        counts = proj.counts
    else:
        counts = batch.raw_sum_counts
    norm_res = normalize_counts_10k_log1p(counts, target_genes, target_total=norm_target_total)
    return norm_res.Y_norm, norm_res.zero_total_mask, norm_res.n_zero_total


def run_comparison_matrix(
    *,
    paired: PairedCohortData,
    train_donors: Sequence[str],
    eval_donors: Sequence[str],
    atlas: AtlasReferenceData | None = None,
    atlas_mixtures: MixtureBatch | None = None,
    target_genes: Sequence[str] | None = None,
    alias_map: Mapping[str, str] | None = None,
    methods: Sequence[str] | None = None,
    weighting_scheme: str = "equal_group_donor_sample_tile",
    norm_target_total: float = 10_000.0,
    pca_rank: int = 16,
    atlas_cells_per_mixture: int = 100,
    atlas_mixtures_per_group: int = 40,
    atlas_sampling_with_replacement: bool = False,
    atlas_prohibited_donors: Sequence[str] = (),
    atlas_lineage_weights: Mapping[str, float] | None = None,
    atlas_lineage_with_replacement: bool = True,
    fixed_low_detection_genes: Sequence[str] = (),
    model_seed: int = 17,
    atlas_mixture_seed: int = 29,
    control_shuffle_seed: int = 43,
    hyperparameters: Mapping[str, Any] | None = None,
    composition_source: str | None = None,
    composition_provenance: Mapping[str, Any] | None = None,
    eval_Y_norm_override: np.ndarray | None = None,
    eval_zero_mask_override: np.ndarray | None = None,
    access_guard: OutcomeAccessGuardProtocol | None = None,
    exposure_tracker: ExposureTrackerProtocol | None = None,
    budget: int | None = None,
    split_fold_draw_id: str = "",
) -> dict[str, MethodRunResult]:
    """Execute the 12-method comparison and negative-control matrix on matched splits.

    Enforces:
    - Strict donor disjointness between ``train_donors`` and ``eval_donors``.
    - Identical eligible non-zero-total training rows across every method.
    - Exact common feasible PCA rank ``K <= pca_rank`` across all PCA arms.
    - Hard rejection of RNA-derived or unverified ``image_cell_composition`` inputs.
    - Zero evaluation-RNA leakage into preprocessing, PCA, fitting, or offset selection.
    - ``phase2.design.score`` within-sample gene PCC scoring endpoint.
    """
    m_seed = _validate_seed(model_seed, "model_seed")
    a_seed = _validate_seed(atlas_mixture_seed, "atlas_mixture_seed")
    c_seed = _validate_seed(control_shuffle_seed, "control_shuffle_seed")
    hp = _merge_hyperparameters(hyperparameters)
    canon_weight = normalize_weighting_scheme(weighting_scheme)

    if methods is None:
        requested_methods = METHOD_IDS
    else:
        requested_methods = tuple(methods)
        if not requested_methods:
            raise ValueError("methods must not be empty")
        unknown = [m for m in requested_methods if m not in EXTENDED_CONTROL_SPECS]
        if unknown:
            raise ValueError(f"unknown method_id(s): {unknown}")

    train_set = set(validate_1d_id_array(train_donors, "train_donors").tolist())
    eval_set = set(validate_1d_id_array(eval_donors, "eval_donors").tolist())
    overlap = sorted(train_set & eval_set)
    if overlap:
        raise ValueError(f"train_donors and eval_donors overlap: {overlap}")
    allowed_train_sorted = tuple(sorted(train_set))

    train_mask = np.isin(paired.donor, list(train_set))
    eval_mask = np.isin(paired.donor, list(eval_set))
    if not np.any(train_mask):
        raise ValueError("no rows matched train_donors")
    if not np.any(eval_mask):
        raise ValueError("no rows matched eval_donors")

    # Determine shared target panel.
    if target_genes is not None:
        panel_genes = tuple(target_genes)
    elif atlas is not None:
        panel_genes = tuple(atlas.genes.tolist())
    elif atlas_mixtures is not None:
        panel_genes = tuple(atlas_mixtures.genes.tolist())
    else:
        panel_genes = tuple(paired.genes.tolist())

    # Validate composition source early so invalid/RNA-derived inputs fail loudly.
    if "image_cell_composition" in requested_methods:
        validate_composition_source(
            composition_source,
            has_composition_array=paired.image_composition is not None,
            composition_provenance=composition_provenance,
        )

    # Extract training RNA strictly from training rows (never touching eval Y_counts).
    if paired.Y_counts is None:
        raise ValueError("paired.Y_counts is required for training rows")

    train_proj = align_and_project_panel(
        paired.Y_counts[train_mask],
        paired.genes,
        panel_genes,
        alias_map=alias_map,
    )
    train_norm_res = normalize_counts_10k_log1p(
        train_proj.counts,
        panel_genes,
        target_total=norm_target_total,
    )
    train_zero_mask = train_norm_res.zero_total_mask
    n_zero_train = int(train_norm_res.n_zero_total)
    elig_local = ~train_zero_mask
    if not np.any(elig_local):
        raise ValueError("all training tiles have zero total counts on the target panel")

    # Subset training arrays to eligible non-zero-total rows identically across all methods.
    X_tr_all = paired.X[train_mask].astype(np.float64, copy=False)
    X_tr = X_tr_all[elig_local]
    Y_tr = train_norm_res.Y_norm[elig_local]
    tr_donors = paired.donor[train_mask][elig_local]
    tr_samples = paired.sample[train_mask][elig_local]
    tr_slides = paired.slide[train_mask][elig_local]
    tr_groups = paired.disease_group[train_mask][elig_local]
    tr_coords = (
        paired.tile_coords_um[train_mask][elig_local]
        if paired.tile_coords_um is not None
        else None
    )
    tr_dens = (
        paired.low_level_density[train_mask][elig_local].astype(np.float64, copy=False)
        if paired.low_level_density is not None
        else None
    )
    tr_comp = (
        paired.image_composition[train_mask][elig_local].astype(np.float64, copy=False)
        if paired.image_composition is not None
        else None
    )

    w_tr = compute_hierarchical_tile_weights(
        tr_donors,
        tr_samples,
        tr_groups,
        weighting_scheme=canon_weight,
    )

    # Prepare evaluation features (outcome-free).
    X_ev = paired.X[eval_mask].astype(np.float64, copy=False)
    ev_donors = paired.donor[eval_mask]
    ev_samples = paired.sample[eval_mask]
    ev_dens = (
        paired.low_level_density[eval_mask].astype(np.float64, copy=False)
        if paired.low_level_density is not None
        else None
    )
    ev_comp = (
        paired.image_composition[eval_mask].astype(np.float64, copy=False)
        if paired.image_composition is not None
        else None
    )

    # Prepare evaluation RNA strictly for scoring (never passed to fit/PCA/shift/scaler).
    if eval_Y_norm_override is not None:
        Y_ev_norm = validate_2d_float_array(
            eval_Y_norm_override,
            "eval_Y_norm_override",
            n_rows=X_ev.shape[0],
            n_cols=len(panel_genes),
            dtype=np.float64,
        )
        ev_zero_mask = (
            np.asarray(eval_zero_mask_override, dtype=bool)
            if eval_zero_mask_override is not None
            else np.zeros(X_ev.shape[0], dtype=bool)
        )
    elif paired.Y_counts is not None:
        ev_proj = align_and_project_panel(
            paired.Y_counts[eval_mask],
            paired.genes,
            panel_genes,
            alias_map=alias_map,
        )
        ev_norm_res = normalize_counts_10k_log1p(
            ev_proj.counts,
            panel_genes,
            target_total=norm_target_total,
        )
        Y_ev_norm = ev_norm_res.Y_norm
        ev_zero_mask = ev_norm_res.zero_total_mask
    else:
        Y_ev_norm = None
        ev_zero_mask = None

    n_zero_eval_global = int(np.sum(ev_zero_mask)) if ev_zero_mask is not None else 0

    # Pre-sample atlas mixtures and determine common feasible PCA rank across active PCA arms.
    base_mixtures: MixtureBatch | None = atlas_mixtures
    base_atlas_norm: np.ndarray | None = None
    base_atlas_zero: np.ndarray | None = None
    base_mixture_digest: str | None = None
    shuffled_ctrl = None
    shuffled_atlas_norm: np.ndarray | None = None
    shuffled_atlas_zero: np.ndarray | None = None
    shuffled_global_ctrl = None
    shuffled_global_norm: np.ndarray | None = None
    shuffled_global_zero: np.ndarray | None = None
    shuffled_abund_ctrl = None
    shuffled_abund_norm: np.ndarray | None = None
    shuffled_abund_zero: np.ndarray | None = None
    lineage_mixtures: MixtureBatch | None = None
    lineage_atlas_norm: np.ndarray | None = None
    lineage_atlas_zero: np.ndarray | None = None
    lineage_mixture_digest: str | None = None

    need_base_atlas = any(m in requested_methods for m in _BASE_ATLAS_METHOD_IDS)
    if need_base_atlas and base_mixtures is None and atlas is not None:
        base_mixtures = sample_atlas_mixtures(
            atlas,
            mixtures_per_group=atlas_mixtures_per_group,
            cells_per_mixture=atlas_cells_per_mixture,
            seed=a_seed,
            with_replacement=atlas_sampling_with_replacement,
            prohibited_donors=atlas_prohibited_donors,
            exposure_tracker=exposure_tracker,
            run_key=f"{split_fold_draw_id}:atlas_base" if split_fold_draw_id else "atlas_base",
        )

    if need_base_atlas and base_mixtures is not None:
        base_atlas_norm, base_atlas_zero, _ = _normalize_mixture_batch(
            base_mixtures, panel_genes, norm_target_total
        )
        base_mixture_digest = _atlas_mixture_sha256(base_mixtures)

    if "gene_shuffled_atlas_pca" in requested_methods and base_mixtures is not None:
        shuffle_mode = str(hp["gene_shuffle_mode"])
        if shuffle_mode == "global":
            shuffled_ctrl = make_global_gene_shuffle_control(base_mixtures, seed=c_seed)
        elif shuffle_mode == "abundance_stratified":
            shuffled_ctrl = make_abundance_stratified_gene_shuffle_control(
                base_mixtures,
                seed=c_seed,
                n_strata=int(hp["gene_shuffle_n_strata"]),
                fixed_low_detection_genes=fixed_low_detection_genes,
                low_detection_mode=str(hp["gene_shuffle_low_detection_mode"]),
            )
        else:
            raise ValueError(f"unsupported gene_shuffle_mode: {shuffle_mode!r}")
        shuffled_atlas_norm, shuffled_atlas_zero, _ = _normalize_mixture_batch(
            shuffled_ctrl.mixtures, panel_genes, norm_target_total
        )

    if "gene_shuffled_atlas_pca_global" in requested_methods and base_mixtures is not None:
        shuffled_global_ctrl = make_global_gene_shuffle_control(base_mixtures, seed=c_seed)
        shuffled_global_norm, shuffled_global_zero, _ = _normalize_mixture_batch(
            shuffled_global_ctrl.mixtures, panel_genes, norm_target_total
        )

    if "gene_shuffled_atlas_pca_abundance_stratified" in requested_methods and base_mixtures is not None:
        shuffled_abund_ctrl = make_abundance_stratified_gene_shuffle_control(
            base_mixtures,
            seed=c_seed,
            n_strata=int(hp["gene_shuffle_n_strata"]),
            fixed_low_detection_genes=fixed_low_detection_genes,
            low_detection_mode=str(hp["gene_shuffle_low_detection_mode"]),
        )
        shuffled_abund_norm, shuffled_abund_zero, _ = _normalize_mixture_batch(
            shuffled_abund_ctrl.mixtures, panel_genes, norm_target_total
        )

    if "lineage_stratified_atlas_pca" in requested_methods and atlas is not None:
        lin_w = (
            dict(atlas_lineage_weights)
            if atlas_lineage_weights is not None
            else _default_lineage_weights(atlas)
        )
        lineage_mixtures = sample_atlas_mixtures(
            atlas,
            mixtures_per_group=atlas_mixtures_per_group,
            cells_per_mixture=atlas_cells_per_mixture,
            seed=a_seed,
            with_replacement=atlas_lineage_with_replacement,
            lineage_weights=lin_w,
            prohibited_donors=atlas_prohibited_donors,
            exposure_tracker=exposure_tracker,
            run_key=f"{split_fold_draw_id}:atlas_lineage" if split_fold_draw_id else "atlas_lineage",
        )
        lineage_atlas_norm, lineage_atlas_zero, _ = _normalize_mixture_batch(
            lineage_mixtures, panel_genes, norm_target_total
        )
        lineage_mixture_digest = _atlas_mixture_sha256(lineage_mixtures)

    # Compute exact common feasible PCA rank across paired + all available atlas arms.
    common_rank: int | None = None
    if any(m in _ALL_PCA_METHOD_IDS for m in requested_methods):
        mu_p = w_tr @ Y_tr
        Yp_c = Y_tr - mu_p
        ranks = [determine_common_feasible_rank(Yp_c, w_tr, max_rank=int(pca_rank))]
        for ya, ya_zero in (
            (base_atlas_norm, base_atlas_zero),
            (shuffled_atlas_norm, shuffled_atlas_zero),
            (shuffled_global_norm, shuffled_global_zero),
            (shuffled_abund_norm, shuffled_abund_zero),
            (lineage_atlas_norm, lineage_atlas_zero),
        ):
            if ya is not None:
                valid_a = ~ya_zero if ya_zero is not None else np.ones(ya.shape[0], dtype=bool)
                if np.any(valid_a):
                    ya_inc = ya[valid_a]
                    wa = np.full(ya_inc.shape[0], 1.0 / ya_inc.shape[0], dtype=np.float64)
                    mu_a = wa @ ya_inc
                    ranks.append(
                        determine_common_feasible_rank(
                            Yp_c,
                            w_tr,
                            ya_inc - mu_a,
                            wa,
                            max_rank=int(pca_rank),
                            atlas_mixture_weight=0.5,
                        )
                    )
        common_rank = int(min(ranks))

    pca_pred_kind = str(hp["pca_predictor"])
    pca_arch_sig = _build_pca_architecture_signature(hp, pca_pred_kind, m_seed)
    pca_arch_sig_sha = sha256_json(pca_arch_sig)
    pca_hp = {
        "effective_rank": common_rank,
        "requested_rank": int(pca_rank),
        "pca_predictor": pca_pred_kind,
        "hidden_layer_sizes": list(hp["mlp_hidden_layer_sizes"]),
        "activation": str(hp["mlp_activation"]),
        "alpha": float(hp["mlp_alpha"] if pca_pred_kind == "mlp" else hp["ridge_alpha"]),
        "max_iter": int(hp["mlp_max_iter"]),
        "tol": float(hp["mlp_tol"]),
        "model_seed": m_seed,
        "tuning_mode": str(hp["tuning_mode"]),
    }

    def _finalize(
        method_id: str,
        pred: np.ndarray,
        *,
        effective_rank: int | None = None,
        method_hp: dict[str, Any] | None = None,
        provenance: dict[str, Any] | None = None,
    ) -> MethodRunResult:
        per_donor, mean_pcc, mean_mse, n_deg, n_z_eval = _score_predictions(
            eval_donors=ev_donors,
            eval_samples=ev_samples,
            Y_eval_norm=Y_ev_norm,
            eval_zero_mask=ev_zero_mask,
            pred=pred,
        )
        pred_sha = sha256_hex(np.ascontiguousarray(pred, dtype=np.float64).tobytes())
        return MethodRunResult(
            method_id=method_id,
            status="completed",
            predictions=pred,
            per_donor=per_donor,
            mean_pcc=mean_pcc,
            mean_mse=mean_mse,
            n_degenerate_total=n_deg,
            n_zero_total_train_excluded=n_zero_train,
            n_zero_total_eval_excluded=n_z_eval,
            effective_rank=effective_rank,
            hyperparameters=method_hp or {},
            provenance={
                "weighting_scheme": canon_weight,
                "n_train_rows": int(X_tr.shape[0]),
                "n_eval_rows": int(X_ev.shape[0]),
                "n_train_donors": len(allowed_train_sorted),
                "n_eval_donors": len(eval_set),
                "split_fold_draw_id": str(split_fold_draw_id),
                "uses_eval_rna_for_fit": False,
                "prediction_sha256": pred_sha,
                **(provenance or {}),
            },
        )

    def _unresolved(method_id: str, status: str, reason: str) -> MethodRunResult:
        return MethodRunResult(
            method_id=method_id,
            status=status,
            predictions=None,
            per_donor={},
            mean_pcc=None,
            mean_mse=None,
            n_degenerate_total=0,
            n_zero_total_train_excluded=n_zero_train,
            n_zero_total_eval_excluded=n_zero_eval_global,
            effective_rank=None,
            hyperparameters={},
            provenance={
                "weighting_scheme": canon_weight,
                "n_train_rows": int(X_tr.shape[0]),
                "n_eval_rows": int(X_ev.shape[0]),
                "split_fold_draw_id": str(split_fold_draw_id),
                "uses_eval_rna_for_fit": False,
            },
            reason=reason,
        )

    results: dict[str, MethodRunResult] = {}

    for method_id in requested_methods:
        if method_id == "training_mean":
            pred = predict_training_mean(X_tr, Y_tr, X_ev, sample_weight=w_tr, seed=m_seed)
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={"model_seed": m_seed, "weighting_scheme": canon_weight},
                provenance={"implementation": "phase2.models.fit_predict/weighted_mean"},
            )

        elif method_id == "low_level_image_density":
            if tr_dens is None or ev_dens is None:
                results[method_id] = _unresolved(
                    method_id,
                    "unresolved_dependency_missing_low_level_density",
                    "PairedCohortData.low_level_density is None",
                )
            else:
                dens_kind = str(hp["density_predictor"])
                pred = predict_low_level_density(
                    tr_dens,
                    Y_tr,
                    ev_dens,
                    predictor=dens_kind,
                    alpha=float(hp["ridge_alpha"]),
                    hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
                    activation=str(hp["mlp_activation"]),
                    mlp_alpha=float(hp["mlp_alpha"]),
                    max_iter=int(hp["mlp_max_iter"]),
                    tol=float(hp["mlp_tol"]),
                    sample_weight=w_tr,
                    seed=m_seed,
                )
                results[method_id] = _finalize(
                    method_id,
                    pred,
                    method_hp={
                        "density_predictor": dens_kind,
                        "alpha": float(hp["ridge_alpha"] if dens_kind == "ridge" else hp["mlp_alpha"]),
                        "model_seed": m_seed,
                        "tuning_mode": str(hp["tuning_mode"]),
                    },
                    provenance={"feature_source": "low_level_image_only"},
                )

        elif method_id == "image_cell_composition":
            if tr_comp is None or ev_comp is None:
                results[method_id] = _unresolved(
                    method_id,
                    "unresolved_dependency_missing_image_only_estimator",
                    "No verified image-only cell-composition estimator supplied; refusing to substitute density or RNA.",
                )
            else:
                comp_kind = str(hp["composition_predictor"])
                pred = predict_image_cell_composition(
                    tr_comp,
                    Y_tr,
                    ev_comp,
                    composition_source=composition_source or "",
                    composition_provenance=composition_provenance,
                    predictor=comp_kind,
                    alpha=float(hp["ridge_alpha"]),
                    hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
                    activation=str(hp["mlp_activation"]),
                    mlp_alpha=float(hp["mlp_alpha"]),
                    max_iter=int(hp["mlp_max_iter"]),
                    tol=float(hp["mlp_tol"]),
                    sample_weight=w_tr,
                    seed=m_seed,
                )
                comp_prov: dict[str, Any] = {
                    "composition_source": COMPOSITION_SOURCE_VERIFIED,
                    "is_synthetic": bool((composition_provenance or {}).get("is_synthetic", False)),
                }
                if composition_provenance is not None:
                    comp_prov["composition_provenance"] = dict(composition_provenance)
                results[method_id] = _finalize(
                    method_id,
                    pred,
                    method_hp={
                        "composition_predictor": comp_kind,
                        "alpha": float(hp["ridge_alpha"] if comp_kind == "ridge" else hp["mlp_alpha"]),
                        "model_seed": m_seed,
                        "tuning_mode": str(hp["tuning_mode"]),
                    },
                    provenance=comp_prov,
                )

        elif method_id == "frozen_embedding_ridge":
            pred = predict_frozen_embedding_ridge(
                X_tr,
                Y_tr,
                X_ev,
                alpha=float(hp["ridge_alpha"]),
                sample_weight=w_tr,
                seed=m_seed,
            )
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={
                    "alpha": float(hp["ridge_alpha"]),
                    "model_seed": m_seed,
                    "tuning_mode": str(hp["tuning_mode"]),
                },
                provenance={"implementation": "sklearn_ridge_weighted_or_phase2_models"},
            )

        elif method_id == "frozen_embedding_mlp":
            pred = predict_frozen_embedding_mlp(
                X_tr,
                Y_tr,
                X_ev,
                hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
                activation=str(hp["mlp_activation"]),
                alpha=float(hp["mlp_alpha"]),
                max_iter=int(hp["mlp_max_iter"]),
                tol=float(hp["mlp_tol"]),
                sample_weight=w_tr,
                seed=m_seed,
            )
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={
                    "hidden_layer_sizes": list(hp["mlp_hidden_layer_sizes"]),
                    "activation": str(hp["mlp_activation"]),
                    "alpha": float(hp["mlp_alpha"]),
                    "max_iter": int(hp["mlp_max_iter"]),
                    "model_seed": m_seed,
                    "tuning_mode": str(hp["tuning_mode"]),
                },
                provenance={"implementation": "phase2.models.fit_predict"},
            )

        elif method_id == "knn5_cosine":
            pred, k_eff = predict_knn5_cosine(
                X_tr,
                Y_tr,
                X_ev,
                train_donors=tr_donors,
                allowed_train_donors=allowed_train_sorted,
                sample_weight=w_tr,
                k=int(hp["knn_k"]),
            )
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={"knn_k_requested": int(hp["knn_k"]), "knn_k_effective": k_eff},
                provenance={"metric": "cosine_standardized", "tie_break": "stable_train_row_order"},
            )

        elif method_id == "paired_pca":
            assert common_rank is not None
            basis = fit_paired_pca(
                Y_tr,
                panel_genes,
                tr_donors,
                allowed_train_sorted,
                paired_weights=w_tr,
                requested_rank=int(pca_rank),
                effective_rank=common_rank,
                weighting_scheme=canon_weight,
                split_fold_draw_id=split_fold_draw_id,
                access_guard=access_guard,
                exposure_tracker=exposure_tracker,
                budget=budget,
                run_key=f"{split_fold_draw_id}:paired_pca" if split_fold_draw_id else "paired_pca",
            )
            pred = predict_pca_regression(
                X_tr,
                Y_tr,
                X_ev,
                basis,
                predictor=pca_pred_kind,
                hyperparameters=hp,
                sample_weight=w_tr,
                seed=m_seed,
            )
            results[method_id] = _finalize(
                method_id,
                pred,
                effective_rank=basis.effective_rank,
                method_hp=dict(pca_hp),
                provenance={
                    "transform_kind": basis.transform_kind,
                    "assay_weights": list(basis.assay_weights),
                    "reconstruction_mean": "mu_paired",
                    "pca_basis_sha256": _pca_basis_sha256(basis),
                    "architecture_signature": dict(pca_arch_sig),
                    "architecture_signature_sha256": pca_arch_sig_sha,
                },
            )

        elif method_id == "atlas_pca":
            if base_mixtures is None or base_atlas_norm is None:
                results[method_id] = _unresolved(
                    method_id,
                    "unresolved_dependency_missing_atlas",
                    "Neither atlas nor atlas_mixtures was supplied.",
                )
            else:
                assert common_rank is not None
                basis = fit_atlas_assisted_pca(
                    Y_tr,
                    base_atlas_norm,
                    panel_genes,
                    tr_donors,
                    allowed_train_sorted,
                    atlas_donors=base_mixtures.donor.tolist(),
                    paired_weights=w_tr,
                    atlas_zero_total_mask=base_atlas_zero,
                    requested_rank=int(pca_rank),
                    effective_rank=common_rank,
                    weighting_scheme=canon_weight,
                    atlas_mixture_weight=0.5,
                    split_fold_draw_id=split_fold_draw_id,
                    access_guard=access_guard,
                    exposure_tracker=exposure_tracker,
                    budget=budget,
                    run_key=f"{split_fold_draw_id}:atlas_pca" if split_fold_draw_id else "atlas_pca",
                )
                pred = predict_pca_regression(
                    X_tr,
                    Y_tr,
                    X_ev,
                    basis,
                    predictor=pca_pred_kind,
                    hyperparameters=hp,
                    sample_weight=w_tr,
                    seed=m_seed,
                )
                results[method_id] = _finalize(
                    method_id,
                    pred,
                    effective_rank=basis.effective_rank,
                    method_hp=dict(pca_hp),
                    provenance={
                        "transform_kind": basis.transform_kind,
                        "assay_weights": list(basis.assay_weights),
                        "reconstruction_mean": "mu_paired",
                        "atlas_mixture_seed": a_seed,
                        "atlas_independence_status": base_mixtures.independence_status,
                        "atlas_sampling_mode": base_mixtures.sampling_mode,
                        "atlas_mixture_sha256": base_mixture_digest,
                        "pca_basis_sha256": _pca_basis_sha256(basis),
                        "architecture_signature": dict(pca_arch_sig),
                        "architecture_signature_sha256": pca_arch_sig_sha,
                    },
                )

        elif method_id in (
            "gene_shuffled_atlas_pca",
            "gene_shuffled_atlas_pca_global",
            "gene_shuffled_atlas_pca_abundance_stratified",
        ):
            if method_id == "gene_shuffled_atlas_pca":
                active_ctrl = shuffled_ctrl
                active_norm = shuffled_atlas_norm
                active_zero = shuffled_atlas_zero
                active_mode = str(hp["gene_shuffle_mode"])
            elif method_id == "gene_shuffled_atlas_pca_global":
                active_ctrl = shuffled_global_ctrl
                active_norm = shuffled_global_norm
                active_zero = shuffled_global_zero
                active_mode = "global"
            else:
                active_ctrl = shuffled_abund_ctrl
                active_norm = shuffled_abund_norm
                active_zero = shuffled_abund_zero
                active_mode = "abundance_stratified"

            if active_ctrl is None or active_norm is None:
                results[method_id] = _unresolved(
                    method_id,
                    "unresolved_dependency_missing_atlas",
                    f"Neither atlas nor atlas_mixtures was supplied for {method_id}.",
                )
            else:
                assert common_rank is not None
                basis = fit_atlas_assisted_pca(
                    Y_tr,
                    active_norm,
                    panel_genes,
                    tr_donors,
                    allowed_train_sorted,
                    atlas_donors=active_ctrl.mixtures.donor.tolist(),
                    paired_weights=w_tr,
                    atlas_zero_total_mask=active_zero,
                    requested_rank=int(pca_rank),
                    effective_rank=common_rank,
                    weighting_scheme=canon_weight,
                    atlas_mixture_weight=0.5,
                    split_fold_draw_id=split_fold_draw_id,
                    access_guard=access_guard,
                    exposure_tracker=exposure_tracker,
                    budget=budget,
                    run_key=f"{split_fold_draw_id}:{method_id}" if split_fold_draw_id else method_id,
                )
                pred = predict_pca_regression(
                    X_tr,
                    Y_tr,
                    X_ev,
                    basis,
                    predictor=pca_pred_kind,
                    hyperparameters=hp,
                    sample_weight=w_tr,
                    seed=m_seed,
                )
                results[method_id] = _finalize(
                    method_id,
                    pred,
                    effective_rank=basis.effective_rank,
                    method_hp=dict(pca_hp),
                    provenance={
                        "transform_kind": basis.transform_kind,
                        "assay_weights": list(basis.assay_weights),
                        "reconstruction_mean": "mu_paired",
                        "control_type": active_ctrl.control_type,
                        "shuffle_mode": active_mode,
                        "control_shuffle_seed": c_seed,
                        "fixed_point_count": active_ctrl.fixed_point_count,
                        "fixed_gene_fraction": active_ctrl.fixed_gene_fraction,
                        "low_detection_mode": active_ctrl.low_detection_mode,
                        "n_strata": active_ctrl.n_strata,
                        "fixed_low_detection_count": len(active_ctrl.fixed_low_detection_genes),
                        "gene_permutation_sha256": _permutation_sha256(active_ctrl.gene_permutation),
                        "atlas_mixture_seed": a_seed,
                        "atlas_mixture_sha256": base_mixture_digest,
                        "pca_basis_sha256": _pca_basis_sha256(basis),
                        "architecture_signature": dict(pca_arch_sig),
                        "architecture_signature_sha256": pca_arch_sig_sha,
                    },
                )

        elif method_id == "lineage_stratified_atlas_pca":
            if lineage_mixtures is None or lineage_atlas_norm is None:
                results[method_id] = _unresolved(
                    method_id,
                    "unresolved_dependency_missing_atlas",
                    "AtlasReferenceData is required for lineage_stratified_atlas_pca.",
                )
            else:
                assert common_rank is not None
                basis = fit_atlas_assisted_pca(
                    Y_tr,
                    lineage_atlas_norm,
                    panel_genes,
                    tr_donors,
                    allowed_train_sorted,
                    atlas_donors=lineage_mixtures.donor.tolist(),
                    paired_weights=w_tr,
                    atlas_zero_total_mask=lineage_atlas_zero,
                    requested_rank=int(pca_rank),
                    effective_rank=common_rank,
                    weighting_scheme=canon_weight,
                    atlas_mixture_weight=0.5,
                    split_fold_draw_id=split_fold_draw_id,
                    access_guard=access_guard,
                    exposure_tracker=exposure_tracker,
                    budget=budget,
                    run_key=(
                        f"{split_fold_draw_id}:lineage_stratified_atlas_pca"
                        if split_fold_draw_id
                        else "lineage_stratified_atlas_pca"
                    ),
                )
                pred = predict_pca_regression(
                    X_tr,
                    Y_tr,
                    X_ev,
                    basis,
                    predictor=pca_pred_kind,
                    hyperparameters=hp,
                    sample_weight=w_tr,
                    seed=m_seed,
                )
                results[method_id] = _finalize(
                    method_id,
                    pred,
                    effective_rank=basis.effective_rank,
                    method_hp=dict(pca_hp),
                    provenance={
                        "transform_kind": basis.transform_kind,
                        "assay_weights": list(basis.assay_weights),
                        "reconstruction_mean": "mu_paired",
                        "atlas_mixture_seed": a_seed,
                        "atlas_sampling_mode": lineage_mixtures.sampling_mode,
                        "replaced_mixture_count": lineage_mixtures.replaced_mixture_count,
                        "atlas_mixture_sha256": lineage_mixture_digest,
                        "pca_basis_sha256": _pca_basis_sha256(basis),
                        "architecture_signature": dict(pca_arch_sig),
                        "architecture_signature_sha256": pca_arch_sig_sha,
                        "lineage_fraction_means": {
                            k: float(np.mean(v))
                            for k, v in sorted(lineage_mixtures.lineage_fractions.items())
                        },
                    },
                )

        elif method_id == "within_slide_permutation":
            scope = str(hp["within_slide_permute_scope"])
            if scope == "sample":
                perm_groups = tr_samples
            elif scope == "slide":
                perm_groups = tr_slides
            else:
                raise ValueError(f"unsupported within_slide_permute_scope: {scope!r}")

            Y_perm, perm_idx = permute_within_sample_rows(Y_tr, perm_groups, seed=c_seed)
            pred = predict_frozen_embedding_mlp(
                X_tr,
                Y_perm,
                X_ev,
                hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
                activation=str(hp["mlp_activation"]),
                alpha=float(hp["mlp_alpha"]),
                max_iter=int(hp["mlp_max_iter"]),
                tol=float(hp["mlp_tol"]),
                seed=m_seed,
            )
            n_fixed = int(np.sum(perm_idx == np.arange(len(perm_idx), dtype=np.int64)))
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={
                    "hidden_layer_sizes": list(hp["mlp_hidden_layer_sizes"]),
                    "activation": str(hp["mlp_activation"]),
                    "alpha": float(hp["mlp_alpha"]),
                    "max_iter": int(hp["mlp_max_iter"]),
                    "model_seed": m_seed,
                    "control_shuffle_seed": c_seed,
                    "permute_scope": scope,
                },
                provenance={
                    "permute_scope": scope,
                    "control_shuffle_seed": c_seed,
                    "n_fixed_rows": n_fixed,
                    "preserves_group_marginals": True,
                },
            )

        elif method_id == "spatial_registration_sensitivity":
            Y_shifted, reg_meta = shift_spatial_registration_rows(
                Y_tr,
                tr_samples,
                tile_coords_um=tr_coords,
                shift_um=float(hp["registration_shift_um"]),
                tile_pitch_um=float(hp["registration_tile_pitch_um"]),
                shift_axis=str(hp["registration_shift_axis"]),
            )
            pred = predict_frozen_embedding_mlp(
                X_tr,
                Y_shifted,
                X_ev,
                hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
                activation=str(hp["mlp_activation"]),
                alpha=float(hp["mlp_alpha"]),
                max_iter=int(hp["mlp_max_iter"]),
                tol=float(hp["mlp_tol"]),
                seed=m_seed,
            )
            results[method_id] = _finalize(
                method_id,
                pred,
                method_hp={
                    "hidden_layer_sizes": list(hp["mlp_hidden_layer_sizes"]),
                    "activation": str(hp["mlp_activation"]),
                    "alpha": float(hp["mlp_alpha"]),
                    "max_iter": int(hp["mlp_max_iter"]),
                    "model_seed": m_seed,
                    "registration_shift_um": float(hp["registration_shift_um"]),
                    "registration_tile_pitch_um": float(hp["registration_tile_pitch_um"]),
                },
                provenance=reg_meta,
            )

    return results
