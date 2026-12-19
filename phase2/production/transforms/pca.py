"""Hierarchical-weighted paired PCA and 50/50 separately-centered atlas-assisted PCA."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from phase2.production.transforms.rna import (
    _authorize_and_record_donors,
    _normalize_row_weights,
)
from phase2.production.types import (
    ExposureTrackerProtocol,
    OutcomeAccessGuardProtocol,
    normalize_weighting_scheme,
    panel_sha256,
    sha256_json,
    validate_1d_id_array,
    validate_2d_float_array,
    validate_gene_sequence,
)


def canonicalize_svd_signs(components: np.ndarray) -> np.ndarray:
    """Flip each component row so its largest-magnitude entry is positive (deterministic)."""
    arr = np.asarray(components, dtype=np.float64).copy()
    if arr.ndim != 2:
        raise ValueError("components must be a 2D array")
    for k in range(arr.shape[0]):
        row = arr[k]
        idx = int(np.argmax(np.abs(row)))
        if row[idx] < 0.0:
            arr[k] = -row
    return arr


def compute_hierarchical_tile_weights(
    donors: Sequence[str] | np.ndarray,
    samples: Sequence[str] | np.ndarray,
    disease_groups: Sequence[str] | np.ndarray,
    *,
    weighting_scheme: str = "equal_group_donor_sample_tile",
    zero_total_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute normalized tile weights invariant to duplicating all tiles of a sample.

    For ``equal_group_donor_sample_tile`` each included tile in sample ``s`` of donor ``d``
    in disease group ``g`` receives weight proportional to
    ``1 / (|G| * |D_g| * |S_d| * |T_s|)``.
    """
    canon = normalize_weighting_scheme(weighting_scheme)
    d_arr = validate_1d_id_array(donors, "donors")
    n = len(d_arr)
    s_arr = validate_1d_id_array(samples, "samples", n_rows=n)
    g_arr = validate_1d_id_array(disease_groups, "disease_groups", n_rows=n)

    if zero_total_mask is not None:
        mask = np.asarray(zero_total_mask, dtype=bool)
        if mask.ndim != 1 or mask.shape[0] != n:
            raise ValueError("zero_total_mask must be a 1D boolean array matching n_rows")
        included = ~mask
    else:
        included = np.ones(n, dtype=bool)

    if not np.any(included):
        raise ValueError("all rows excluded by zero_total_mask")

    inc_idx = np.flatnonzero(included)
    groups: dict[str, set[str]] = {}
    donor_samples: dict[str, set[str]] = {}
    sample_tiles: dict[str, int] = {}
    all_donors: set[str] = set()
    all_samples: set[str] = set()

    for i in inc_idx.tolist():
        g = str(g_arr[i])
        d = str(d_arr[i])
        s = str(s_arr[i])
        groups.setdefault(g, set()).add(d)
        donor_samples.setdefault(d, set()).add(s)
        sample_tiles[s] = sample_tiles.get(s, 0) + 1
        all_donors.add(d)
        all_samples.add(s)

    n_groups = len(groups)
    n_donors = len(all_donors)
    n_samples = len(all_samples)
    n_tiles = len(inc_idx)

    w = np.zeros(n, dtype=np.float64)
    for i in inc_idx.tolist():
        g = str(g_arr[i])
        d = str(d_arr[i])
        s = str(s_arr[i])
        if canon == "equal_group_donor_sample_tile":
            w[i] = 1.0 / (n_groups * len(groups[g]) * len(donor_samples[d]) * sample_tiles[s])
        elif canon == "equal_donor_sample_tile":
            w[i] = 1.0 / (n_donors * len(donor_samples[d]) * sample_tiles[s])
        elif canon == "equal_sample_tile":
            w[i] = 1.0 / (n_samples * sample_tiles[s])
        elif canon == "equal_tile":
            w[i] = 1.0 / n_tiles
        else:
            raise ValueError(f"unsupported weighting_scheme: {canon!r}")

    total = float(np.sum(w))
    return w / total


def matrix_numerical_rank(
    Y_centered: Any,
    weights: Sequence[float] | np.ndarray | None = None,
    *,
    svd_tol: float = 1e-10,
) -> int:
    """Compute numerical rank of a centered matrix under optional row weights."""
    if not np.isfinite(svd_tol) or svd_tol <= 0.0:
        raise ValueError("svd_tol must be positive and finite")
    Y = validate_2d_float_array(Y_centered, "Y_centered", dtype=np.float64)
    if weights is None:
        weighted = Y
    else:
        w = _normalize_row_weights(weights, Y.shape[0], field_name="weights")
        weighted = np.sqrt(w)[:, None] * Y
    singular_values = np.linalg.svd(weighted, compute_uv=False)
    if singular_values.size == 0 or singular_values[0] == 0.0:
        return 0
    threshold = float(svd_tol) * float(singular_values[0])
    return int(np.sum(singular_values > threshold))


def determine_common_feasible_rank(
    Y_paired_centered: Any,
    w_paired: Sequence[float] | np.ndarray | None,
    Y_atlas_centered: Any | None = None,
    w_atlas: Sequence[float] | np.ndarray | None = None,
    *,
    max_rank: int = 16,
    svd_tol: float = 1e-10,
    atlas_mixture_weight: float = 0.5,
) -> int:
    """Determine the common feasible PCA rank across paired (and optional atlas) matrices."""
    if isinstance(max_rank, bool) or not isinstance(max_rank, int) or max_rank <= 0:
        raise ValueError("max_rank must be a positive integer")
    if not np.isfinite(atlas_mixture_weight) or not (0.0 < atlas_mixture_weight < 1.0):
        raise ValueError("atlas_mixture_weight must be strictly between 0 and 1")

    Yp = validate_2d_float_array(Y_paired_centered, "Y_paired_centered", dtype=np.float64)
    wp = _normalize_row_weights(w_paired, Yp.shape[0], field_name="w_paired")
    rank_paired = matrix_numerical_rank(Yp, wp, svd_tol=svd_tol)
    n_genes = Yp.shape[1]

    if Y_atlas_centered is None:
        return int(min(max_rank, rank_paired, n_genes))

    Ya = validate_2d_float_array(
        Y_atlas_centered, "Y_atlas_centered", n_cols=n_genes, dtype=np.float64
    )
    wa = _normalize_row_weights(w_atlas, Ya.shape[0], field_name="w_atlas")
    rank_atlas = matrix_numerical_rank(Ya, wa, svd_tol=svd_tol)

    paired_weight = 1.0 - float(atlas_mixture_weight)
    stacked = np.vstack(
        [
            np.sqrt(paired_weight * wp)[:, None] * Yp,
            np.sqrt(float(atlas_mixture_weight) * wa)[:, None] * Ya,
        ]
    )
    rank_joint = matrix_numerical_rank(stacked, None, svd_tol=svd_tol)
    return int(min(max_rank, rank_paired, rank_atlas, rank_joint, n_genes))


@dataclass(frozen=True)
class FittedPCABasis:
    """Deterministic fitted PCA basis with paired-mean projection and reconstruction."""

    transform_kind: str
    genes: tuple[str, ...]
    panel_sha256: str
    mu_paired: np.ndarray
    mu_atlas: np.ndarray | None
    components: np.ndarray
    explained_variance: np.ndarray
    effective_rank: int
    requested_rank: int
    weighting_scheme: str
    atlas_weighting_scheme: str | None
    assay_weights: tuple[float, float]
    fit_scope: Mapping[str, Any]
    provenance: Mapping[str, Any]

    def project(self, Y_norm: Any) -> np.ndarray:
        """Project normalized RNA ``[N, G]`` onto the fitted basis using ``mu_paired``."""
        Y = validate_2d_float_array(Y_norm, "Y_norm", n_cols=len(self.genes), dtype=np.float64)
        return (Y - self.mu_paired) @ self.components.T

    def reconstruct(self, scores: Any) -> np.ndarray:
        """Reconstruct normalized RNA ``[N, G]`` from component scores using ``mu_paired``."""
        Z = validate_2d_float_array(scores, "scores", n_cols=self.effective_rank, dtype=np.float64)
        return Z @ self.components + self.mu_paired


def fit_paired_pca(
    Y_paired_norm: Any,
    genes: Sequence[str] | np.ndarray,
    paired_donors: Sequence[str] | np.ndarray,
    allowed_train_donors: Sequence[str],
    *,
    paired_weights: Sequence[float] | np.ndarray | None = None,
    zero_total_mask: np.ndarray | None = None,
    requested_rank: int = 16,
    effective_rank: int | None = None,
    weighting_scheme: str = "equal_group_donor_sample_tile",
    split_fold_draw_id: str = "",
    svd_tol: float = 1e-10,
    access_guard: OutcomeAccessGuardProtocol | None = None,
    exposure_tracker: ExposureTrackerProtocol | None = None,
    budget: int | None = None,
    run_key: str = "",
    provenance: Mapping[str, Any] | None = None,
) -> FittedPCABasis:
    """Fit a hierarchical-weighted paired-only PCA basis strictly on allowed training donors."""
    validated_genes = validate_gene_sequence(genes, "genes")
    Yp = validate_2d_float_array(
        Y_paired_norm, "Y_paired_norm", n_cols=len(validated_genes), dtype=np.float64
    )
    if isinstance(requested_rank, bool) or not isinstance(requested_rank, int) or requested_rank <= 0:
        raise ValueError("requested_rank must be a positive integer")
    canon_scheme = normalize_weighting_scheme(weighting_scheme)

    unique_donors, allowed_sorted = _authorize_and_record_donors(
        donors=paired_donors,
        allowed_train_donors=allowed_train_donors,
        n_rows=Yp.shape[0],
        purpose="pca",
        operation="pca",
        access_guard=access_guard,
        exposure_tracker=exposure_tracker,
        budget=budget,
        run_key=run_key,
    )

    n_zero_excluded = 0
    if zero_total_mask is not None:
        mask = np.asarray(zero_total_mask, dtype=bool)
        if mask.ndim != 1 or mask.shape[0] != Yp.shape[0]:
            raise ValueError("zero_total_mask must be a 1D boolean array matching Y_paired_norm rows")
        n_zero_excluded = int(np.sum(mask))

    wp = _normalize_row_weights(
        paired_weights,
        Yp.shape[0],
        exclude_mask=zero_total_mask,
        field_name="paired_weights",
    )
    mu_paired = wp @ Yp
    Yp_c = Yp - mu_paired

    feasible_rank = determine_common_feasible_rank(
        Yp_c, wp, max_rank=requested_rank, svd_tol=svd_tol
    )
    if effective_rank is None:
        k = feasible_rank
    else:
        if isinstance(effective_rank, bool) or not isinstance(effective_rank, int) or effective_rank <= 0:
            raise ValueError("effective_rank must be a positive integer")
        if effective_rank > feasible_rank:
            raise ValueError(
                f"effective_rank {effective_rank} exceeds feasible paired rank {feasible_rank}"
            )
        k = effective_rank
    if k <= 0:
        raise ValueError("cannot fit PCA basis with zero feasible rank")

    weighted = np.sqrt(wp)[:, None] * Yp_c
    _, s, vt = np.linalg.svd(weighted, full_matrices=False)
    components = canonicalize_svd_signs(vt[:k])
    explained_variance = (s[:k] ** 2).astype(np.float64)

    fit_scope = {
        "allowed_train_donors_sha256": sha256_json(list(allowed_sorted)),
        "n_train_donors": len(unique_donors),
        "n_train_rows": int(Yp.shape[0]),
        "n_zero_total_excluded": n_zero_excluded,
        "split_fold_draw_id": str(split_fold_draw_id),
    }

    return FittedPCABasis(
        transform_kind="paired_pca",
        genes=validated_genes,
        panel_sha256=panel_sha256(validated_genes),
        mu_paired=mu_paired,
        mu_atlas=None,
        components=components,
        explained_variance=explained_variance,
        effective_rank=int(k),
        requested_rank=int(requested_rank),
        weighting_scheme=canon_scheme,
        atlas_weighting_scheme=None,
        assay_weights=(1.0, 0.0),
        fit_scope=fit_scope,
        provenance=dict(provenance) if provenance is not None else {},
    )


def fit_atlas_assisted_pca(
    Y_paired_norm: Any,
    Y_atlas_norm: Any,
    genes: Sequence[str] | np.ndarray,
    paired_donors: Sequence[str] | np.ndarray,
    allowed_train_donors: Sequence[str],
    *,
    atlas_donors: Sequence[str] = (),
    paired_weights: Sequence[float] | np.ndarray | None = None,
    atlas_weights: Sequence[float] | np.ndarray | None = None,
    zero_total_mask: np.ndarray | None = None,
    atlas_zero_total_mask: np.ndarray | None = None,
    requested_rank: int = 16,
    effective_rank: int | None = None,
    weighting_scheme: str = "equal_group_donor_sample_tile",
    atlas_weighting_scheme: str = "equal_mixture",
    atlas_mixture_weight: float = 0.5,
    split_fold_draw_id: str = "",
    svd_tol: float = 1e-10,
    access_guard: OutcomeAccessGuardProtocol | None = None,
    exposure_tracker: ExposureTrackerProtocol | None = None,
    budget: int | None = None,
    run_key: str = "",
    provenance: Mapping[str, Any] | None = None,
) -> FittedPCABasis:
    """Fit a separately-centered 50/50 assay-weighted atlas-assisted PCA basis.

    Centers paired RNA with ``mu_paired`` and atlas RNA with ``mu_atlas`` separately, forms the
    joint weighted covariance ``(1 - alpha) * C_paired + alpha * C_atlas`` (default
    ``alpha = 0.5``) via stacked SVD with deterministic sign canonicalization, and retains
    ``mu_paired`` for projection and reconstruction.
    """
    validated_genes = validate_gene_sequence(genes, "genes")
    n_genes = len(validated_genes)
    Yp = validate_2d_float_array(Y_paired_norm, "Y_paired_norm", n_cols=n_genes, dtype=np.float64)
    Ya = validate_2d_float_array(Y_atlas_norm, "Y_atlas_norm", n_cols=n_genes, dtype=np.float64)
    if isinstance(requested_rank, bool) or not isinstance(requested_rank, int) or requested_rank <= 0:
        raise ValueError("requested_rank must be a positive integer")
    if not np.isfinite(atlas_mixture_weight) or not (0.0 < atlas_mixture_weight < 1.0):
        raise ValueError("atlas_mixture_weight must be strictly between 0 and 1")
    canon_scheme = normalize_weighting_scheme(weighting_scheme)

    unique_donors, allowed_sorted = _authorize_and_record_donors(
        donors=paired_donors,
        allowed_train_donors=allowed_train_donors,
        n_rows=Yp.shape[0],
        purpose="pca",
        operation="pca",
        access_guard=access_guard,
        exposure_tracker=exposure_tracker,
        atlas_donors=atlas_donors,
        budget=budget,
        run_key=run_key,
    )
    unique_atlas_donors = (
        tuple(sorted(set(validate_1d_id_array(atlas_donors, "atlas_donors").tolist())))
        if len(atlas_donors) > 0
        else ()
    )

    n_zero_excluded = 0
    if zero_total_mask is not None:
        mask = np.asarray(zero_total_mask, dtype=bool)
        if mask.ndim != 1 or mask.shape[0] != Yp.shape[0]:
            raise ValueError("zero_total_mask must be a 1D boolean array matching Y_paired_norm rows")
        n_zero_excluded = int(np.sum(mask))

    n_atlas_zero_excluded = 0
    if atlas_zero_total_mask is not None:
        amask = np.asarray(atlas_zero_total_mask, dtype=bool)
        if amask.ndim != 1 or amask.shape[0] != Ya.shape[0]:
            raise ValueError(
                "atlas_zero_total_mask must be a 1D boolean array matching Y_atlas_norm rows"
            )
        n_atlas_zero_excluded = int(np.sum(amask))

    wp = _normalize_row_weights(
        paired_weights,
        Yp.shape[0],
        exclude_mask=zero_total_mask,
        field_name="paired_weights",
    )
    wa = _normalize_row_weights(
        atlas_weights,
        Ya.shape[0],
        exclude_mask=atlas_zero_total_mask,
        field_name="atlas_weights",
    )

    mu_paired = wp @ Yp
    Yp_c = Yp - mu_paired
    mu_atlas = wa @ Ya
    Ya_c = Ya - mu_atlas

    feasible_rank = determine_common_feasible_rank(
        Yp_c,
        wp,
        Ya_c,
        wa,
        max_rank=requested_rank,
        svd_tol=svd_tol,
        atlas_mixture_weight=atlas_mixture_weight,
    )
    if effective_rank is None:
        k = feasible_rank
    else:
        if isinstance(effective_rank, bool) or not isinstance(effective_rank, int) or effective_rank <= 0:
            raise ValueError("effective_rank must be a positive integer")
        if effective_rank > feasible_rank:
            raise ValueError(
                f"effective_rank {effective_rank} exceeds common feasible rank {feasible_rank}"
            )
        k = effective_rank
    if k <= 0:
        raise ValueError("cannot fit atlas-assisted PCA basis with zero feasible rank")

    paired_weight = 1.0 - float(atlas_mixture_weight)
    stacked = np.vstack(
        [
            np.sqrt(paired_weight * wp)[:, None] * Yp_c,
            np.sqrt(float(atlas_mixture_weight) * wa)[:, None] * Ya_c,
        ]
    )
    _, s, vt = np.linalg.svd(stacked, full_matrices=False)
    components = canonicalize_svd_signs(vt[:k])
    explained_variance = (s[:k] ** 2).astype(np.float64)

    fit_scope = {
        "allowed_train_donors_sha256": sha256_json(list(allowed_sorted)),
        "n_train_donors": len(unique_donors),
        "n_train_rows": int(Yp.shape[0]),
        "n_zero_total_excluded": n_zero_excluded,
        "n_atlas_donors": len(unique_atlas_donors),
        "n_atlas_rows": int(Ya.shape[0]),
        "n_atlas_zero_total_excluded": n_atlas_zero_excluded,
        "split_fold_draw_id": str(split_fold_draw_id),
    }

    return FittedPCABasis(
        transform_kind="atlas_assisted_pca",
        genes=validated_genes,
        panel_sha256=panel_sha256(validated_genes),
        mu_paired=mu_paired,
        mu_atlas=mu_atlas,
        components=components,
        explained_variance=explained_variance,
        effective_rank=int(k),
        requested_rank=int(requested_rank),
        weighting_scheme=canon_scheme,
        atlas_weighting_scheme=str(atlas_weighting_scheme),
        assay_weights=(paired_weight, float(atlas_mixture_weight)),
        fit_scope=fit_scope,
        provenance=dict(provenance) if provenance is not None else {},
    )
