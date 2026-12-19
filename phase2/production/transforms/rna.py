"""Deterministic RNA panel alignment, 10k+log1p normalization, and training-only scaling."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from phase2.production.types import (
    ExposureTrackerProtocol,
    OutcomeAccessGuardProtocol,
    normalize_weighting_scheme,
    panel_sha256,
    sha256_json,
    validate_1d_id_array,
    validate_2d_float_array,
    validate_count_matrix,
    validate_gene_sequence,
    validate_nonempty_token,
)


def _authorize_and_record_donors(
    *,
    donors: Sequence[str] | np.ndarray,
    allowed_train_donors: Sequence[str],
    n_rows: int,
    purpose: str,
    operation: str,
    access_guard: OutcomeAccessGuardProtocol | None = None,
    exposure_tracker: ExposureTrackerProtocol | None = None,
    atlas_donors: Sequence[str] = (),
    budget: int | None = None,
    run_key: str = "",
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Validate that all row donors belong to allowed_train_donors and notify guards/trackers."""
    row_donors = validate_1d_id_array(donors, "donors", n_rows=n_rows)
    if isinstance(allowed_train_donors, (str, bytes)) or not isinstance(
        allowed_train_donors, (Sequence, np.ndarray)
    ):
        raise ValueError("allowed_train_donors must be a sequence of donor ID strings")
    allowed_arr = validate_1d_id_array(allowed_train_donors, "allowed_train_donors")
    if len(allowed_arr) == 0:
        raise ValueError("allowed_train_donors must not be empty")
    allowed_set = set(allowed_arr.tolist())
    unique_row_donors = tuple(sorted(set(row_donors.tolist())))
    outside = sorted(set(unique_row_donors) - allowed_set)
    if outside:
        raise ValueError("non-training donor RNA prohibited in transform fit")

    unique_atlas_donors: tuple[str, ...] = ()
    if len(atlas_donors) > 0:
        atl_arr = validate_1d_id_array(atlas_donors, "atlas_donors")
        unique_atlas_donors = tuple(sorted(set(atl_arr.tolist())))

    if access_guard is not None:
        access_guard.authorize_outcome_access(
            purpose=purpose,
            requested_donors=unique_row_donors,
        )
    if exposure_tracker is not None:
        exposure_tracker.record_exposure(
            operation=operation,
            paired_donors=unique_row_donors,
            budget=budget,
            atlas_donors=unique_atlas_donors,
            run_key=run_key,
        )
    return unique_row_donors, tuple(sorted(allowed_set))


@dataclass(frozen=True)
class PanelProjection:
    """Validated projection of a source count matrix onto an ordered target gene panel."""

    counts: np.ndarray
    genes: tuple[str, ...]
    source_genes: tuple[str, ...]
    column_indices: tuple[int, ...]
    applied_aliases: Mapping[str, str]
    dropped_source_genes: tuple[str, ...]
    zero_retained_present: tuple[str, ...]
    zero_retained_all_zero: tuple[str, ...]
    reordered: bool
    source_panel_sha256: str
    target_panel_sha256: str


def _validate_alias_map(alias_map: Mapping[str, str] | None) -> dict[str, str]:
    """Validate an explicit gene alias mapping for syntax, duplicates, and target ambiguity."""
    if alias_map is None:
        return {}
    if not isinstance(alias_map, Mapping):
        raise ValueError("alias_map must be a mapping of source_gene -> target_gene")
    cleaned: dict[str, str] = {}
    folded_keys: dict[str, str] = {}
    folded_targets: dict[str, str] = {}
    for raw_k, raw_v in alias_map.items():
        k = validate_nonempty_token(raw_k, "alias_map key")
        v = validate_nonempty_token(raw_v, "alias_map value")
        kf = k.casefold()
        vf = v.casefold()
        if kf in folded_keys:
            raise ValueError(f"ambiguous alias_map key collision: {folded_keys[kf]!r} vs {k!r}")
        if vf in folded_targets:
            raise ValueError(
                f"ambiguous alias_map: multiple keys map to target {v!r} "
                f"({folded_targets[vf]!r} and {k!r})"
            )
        if kf == vf:
            raise ValueError(f"redundant self-alias in alias_map: {k!r} -> {v!r}")
        folded_keys[kf] = k
        folded_targets[vf] = k
        cleaned[k] = v
    return cleaned


def align_and_project_panel(
    source_counts: Any,
    source_genes: Sequence[str] | np.ndarray,
    target_genes: Sequence[str] | np.ndarray,
    *,
    alias_map: Mapping[str, str] | None = None,
    documented_zero_retained: Sequence[str] = (),
    require_exact_order: bool = False,
) -> PanelProjection:
    """Align ordered source counts to target_genes with explicit alias and collision checks.

    Rejects duplicate genes, case-fold collisions, ambiguous/colliding aliases, missing target
    genes, and (when ``require_exact_order=True``) silent column permutations. Preserves
    documented zero-retained genes (e.g. ``VPREB3`` on ``B19`` / ``syn_sB19``).
    """
    src_genes = validate_gene_sequence(source_genes, "source_genes")
    tgt_genes = validate_gene_sequence(target_genes, "target_genes")
    counts = validate_count_matrix(
        source_counts,
        "source_counts",
        n_cols=len(src_genes),
        dtype=np.float64,
    )
    aliases = _validate_alias_map(alias_map)

    if isinstance(documented_zero_retained, (str, bytes)):
        raise ValueError("documented_zero_retained must be a sequence of gene strings")
    doc_zero = tuple(
        validate_nonempty_token(str(g) if isinstance(g, np.str_) else g, "documented_zero_retained")
        for g in documented_zero_retained
    )

    # Resolve source genes via explicit alias_map and detect collisions.
    resolved_to_idx: dict[str, int] = {}
    resolved_folded: dict[str, str] = {}
    applied_aliases: dict[str, str] = {}
    src_set = set(src_genes)

    for idx, g in enumerate(src_genes):
        if g in aliases:
            target_name = aliases[g]
            if target_name in src_set:
                raise ValueError(
                    f"alias collision: source gene {g!r} maps to {target_name!r} "
                    f"which is already present in source_genes"
                )
            resolved = target_name
            applied_aliases[g] = target_name
        else:
            resolved = g

        rf = resolved.casefold()
        if rf in resolved_folded:
            raise ValueError(
                f"alias/gene collision after mapping: {resolved_folded[rf]!r} collides with {resolved!r}"
            )
        resolved_folded[rf] = resolved
        resolved_to_idx[resolved] = idx

    # Verify every target gene is present.
    missing = [g for g in tgt_genes if g not in resolved_to_idx]
    if missing:
        preview = ", ".join(missing[:10])
        suffix = f" (+{len(missing) - 10} more)" if len(missing) > 10 else ""
        raise ValueError(f"missing {len(missing)} target gene(s): {preview}{suffix}")

    col_indices = tuple(resolved_to_idx[g] for g in tgt_genes)
    reordered = col_indices != tuple(sorted(col_indices))
    if require_exact_order:
        if len(src_genes) == len(tgt_genes) and col_indices != tuple(range(len(tgt_genes))):
            raise ValueError("silent column reordering detected in source_genes vs target_genes")
        if reordered:
            raise ValueError("silent column reordering detected while projecting to target_genes")

    used_idx = set(col_indices)
    dropped = tuple(src_genes[i] for i in range(len(src_genes)) if i not in used_idx)
    projected = counts[:, list(col_indices)].copy()

    tgt_set = set(tgt_genes)
    zero_present = tuple(sorted(g for g in set(doc_zero) if g in tgt_set))
    zero_all_zero = tuple(
        g
        for g in zero_present
        if np.all(projected[:, tgt_genes.index(g)] == 0.0)
    )

    return PanelProjection(
        counts=projected,
        genes=tgt_genes,
        source_genes=src_genes,
        column_indices=col_indices,
        applied_aliases=applied_aliases,
        dropped_source_genes=dropped,
        zero_retained_present=zero_present,
        zero_retained_all_zero=zero_all_zero,
        reordered=reordered,
        source_panel_sha256=panel_sha256(src_genes),
        target_panel_sha256=panel_sha256(tgt_genes),
    )


@dataclass(frozen=True)
class NormalizationResult:
    """Output of per-tile 10,000-count + log1p normalization on an ordered gene panel."""

    Y_norm: np.ndarray
    genes: tuple[str, ...]
    panel_sha256: str
    target_total: float
    row_totals: np.ndarray
    zero_total_mask: np.ndarray
    n_zero_total: int


def normalize_counts_10k_log1p(
    counts: Any,
    genes: Sequence[str] | np.ndarray,
    *,
    target_total: float = 10_000.0,
) -> NormalizationResult:
    """Normalize nonnegative integer counts to ``target_total`` per row and apply ``log1p``.

    Zero-total rows are mapped deterministically to ``0.0`` and flagged in ``zero_total_mask``
    without producing ``NaN``, ``Inf``, or division-by-zero warnings.
    """
    if isinstance(target_total, bool) or not np.isfinite(target_total) or target_total <= 0.0:
        raise ValueError("target_total must be a positive finite float")
    validated_genes = validate_gene_sequence(genes, "genes")
    arr = validate_count_matrix(counts, "counts", n_cols=len(validated_genes), dtype=np.float64)

    row_totals = np.sum(arr, axis=1, dtype=np.float64)
    zero_total_mask = row_totals == 0.0
    pos_mask = ~zero_total_mask

    y_norm = np.zeros_like(arr, dtype=np.float64)
    if np.any(pos_mask):
        scale = float(target_total) / row_totals[pos_mask, None]
        y_norm[pos_mask] = np.log1p(arr[pos_mask] * scale)

    if not np.isfinite(y_norm).all():
        raise ValueError("normalization produced non-finite values")

    return NormalizationResult(
        Y_norm=y_norm,
        genes=validated_genes,
        panel_sha256=panel_sha256(validated_genes),
        target_total=float(target_total),
        row_totals=row_totals,
        zero_total_mask=zero_total_mask,
        n_zero_total=int(np.sum(zero_total_mask)),
    )


def _normalize_row_weights(
    weights: Sequence[float] | np.ndarray | None,
    n_rows: int,
    *,
    exclude_mask: np.ndarray | None = None,
    field_name: str = "sample_weight",
) -> np.ndarray:
    """Validate and normalize nonnegative row weights to sum to 1.0 over included rows."""
    if n_rows <= 0:
        raise ValueError(f"{field_name} requires at least one row")
    if exclude_mask is not None:
        mask = np.asarray(exclude_mask, dtype=bool)
        if mask.ndim != 1 or mask.shape[0] != n_rows:
            raise ValueError("exclude_mask must be a 1D boolean array matching n_rows")
        included = ~mask
    else:
        included = np.ones(n_rows, dtype=bool)

    if not np.any(included):
        raise ValueError(f"all rows excluded for {field_name}; cannot normalize weights")

    if weights is None:
        w = included.astype(np.float64)
    else:
        arr = np.asarray(weights, dtype=np.float64)
        if arr.ndim != 1 or arr.shape[0] != n_rows:
            raise ValueError(f"{field_name} must be a 1D array of length {n_rows}")
        if not np.isfinite(arr).all() or np.any(arr < 0.0):
            raise ValueError(f"{field_name} must be finite and nonnegative")
        w = np.where(included, arr, 0.0)

    total = float(np.sum(w))
    if total <= 0.0 or not np.isfinite(total):
        raise ValueError(f"{field_name} must have positive finite sum over included rows")
    return w / total


class FeatureScaler:
    """Training-only centering and unit-variance feature scaler with zero-variance protection."""

    def __init__(self) -> None:
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None
        self.zero_variance_mask_: np.ndarray | None = None
        self.n_features_: int = 0
        self.n_train_rows_: int = 0
        self.n_train_donors_: int = 0
        self.allowed_train_donors_sha256_: str = ""
        self.weighting_scheme_: str = "equal_tile"
        self.split_fold_draw_id_: str = ""
        self.provenance_: dict[str, Any] = {}

    @property
    def is_fitted(self) -> bool:
        return self.mean_ is not None and self.scale_ is not None

    def fit(
        self,
        X_train: Any,
        *,
        train_donors: Sequence[str] | np.ndarray,
        allowed_train_donors: Sequence[str],
        sample_weight: Sequence[float] | np.ndarray | None = None,
        weighting_scheme: str = "equal_tile",
        split_fold_draw_id: str = "",
        access_guard: OutcomeAccessGuardProtocol | None = None,
        exposure_tracker: ExposureTrackerProtocol | None = None,
        budget: int | None = None,
        run_key: str = "",
        provenance: Mapping[str, Any] | None = None,
    ) -> FeatureScaler:
        """Fit mean and std strictly on allowed training donors."""
        X = validate_2d_float_array(X_train, "X_train", dtype=np.float64)
        canon_scheme = normalize_weighting_scheme(weighting_scheme)
        unique_donors, allowed_sorted = _authorize_and_record_donors(
            donors=train_donors,
            allowed_train_donors=allowed_train_donors,
            n_rows=X.shape[0],
            purpose="preprocessing",
            operation="preprocessing",
            access_guard=access_guard,
            exposure_tracker=exposure_tracker,
            budget=budget,
            run_key=run_key,
        )
        w = _normalize_row_weights(sample_weight, X.shape[0], field_name="sample_weight")
        mu = w @ X
        centered = X - mu
        var = w @ (centered * centered)
        std = np.sqrt(np.maximum(var, 0.0))
        zero_var = std == 0.0
        scale = np.where(zero_var, 1.0, std)

        self.mean_ = mu
        self.scale_ = scale
        self.zero_variance_mask_ = zero_var
        self.n_features_ = int(X.shape[1])
        self.n_train_rows_ = int(X.shape[0])
        self.n_train_donors_ = len(unique_donors)
        self.allowed_train_donors_sha256_ = sha256_json(list(allowed_sorted))
        self.weighting_scheme_ = canon_scheme
        self.split_fold_draw_id_ = str(split_fold_draw_id)
        self.provenance_ = dict(provenance) if provenance is not None else {}
        return self

    def transform(self, X: Any) -> np.ndarray:
        """Apply fitted centering and scaling to a feature matrix."""
        if not self.is_fitted or self.mean_ is None or self.scale_ is None:
            raise ValueError("FeatureScaler must be fitted before transform")
        arr = validate_2d_float_array(X, "X", n_cols=self.n_features_, dtype=np.float64)
        out = (arr - self.mean_) / self.scale_
        if not np.isfinite(out).all():
            raise ValueError("FeatureScaler.transform produced non-finite values")
        return out

    def fit_transform(
        self,
        X_train: Any,
        *,
        train_donors: Sequence[str] | np.ndarray,
        allowed_train_donors: Sequence[str],
        sample_weight: Sequence[float] | np.ndarray | None = None,
        weighting_scheme: str = "equal_tile",
        split_fold_draw_id: str = "",
        access_guard: OutcomeAccessGuardProtocol | None = None,
        exposure_tracker: ExposureTrackerProtocol | None = None,
        budget: int | None = None,
        run_key: str = "",
        provenance: Mapping[str, Any] | None = None,
    ) -> np.ndarray:
        """Fit strictly on allowed training donors and return transformed X_train."""
        self.fit(
            X_train,
            train_donors=train_donors,
            allowed_train_donors=allowed_train_donors,
            sample_weight=sample_weight,
            weighting_scheme=weighting_scheme,
            split_fold_draw_id=split_fold_draw_id,
            access_guard=access_guard,
            exposure_tracker=exposure_tracker,
            budget=budget,
            run_key=run_key,
            provenance=provenance,
        )
        return self.transform(X_train)

    def inverse_transform(self, Z: Any) -> np.ndarray:
        """Map scaled features back to the original feature scale."""
        if not self.is_fitted or self.mean_ is None or self.scale_ is None:
            raise ValueError("FeatureScaler must be fitted before inverse_transform")
        arr = validate_2d_float_array(Z, "Z", n_cols=self.n_features_, dtype=np.float64)
        return arr * self.scale_ + self.mean_

    def fit_scope(self) -> dict[str, Any]:
        """Return canonical fit-scope metadata for serialization and reuse validation."""
        if not self.is_fitted:
            raise ValueError("FeatureScaler must be fitted before accessing fit_scope")
        return {
            "allowed_train_donors_sha256": self.allowed_train_donors_sha256_,
            "n_train_donors": self.n_train_donors_,
            "n_train_rows": self.n_train_rows_,
            "split_fold_draw_id": self.split_fold_draw_id_,
        }
