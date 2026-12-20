"""Shared interfaces, tier taxonomy, and claim-gating rules for image-only composition (s04).

Strictly enforces zero-RNA provenance and separates synthetic qualification adapters
from real image-only biological evidence tiers.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import hashlib
import re
from typing import Any, Protocol, runtime_checkable

import numpy as np

from phase2.production.types import (
    sha256_hex,
    sha256_json,
    validate_2d_float_array,
    validate_nonempty_token,
)

COMPOSITION_TIERS: tuple[str, ...] = (
    "tissue_fraction",
    "nuclei_density",
    "nuclear_morphology",
    "broad_predicted_cell_categories",
    "validated_cell_type_composition",
)

TIER_RANK: dict[str, int] = {tier: idx for idx, tier in enumerate(COMPOSITION_TIERS)}

_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

ALL_COMPOSITION_CLAIMS: tuple[str, ...] = (
    "synthetic_qualification_only",
    "low_level_confound_control",
    "C1_morphology_beyond_density",
    "C2_beyond_broad_nuclear_categories",
    "C2_validated_cell_type_composition",
    "C2_morphology_beyond_composition",
)


def _validate_sha256_hex(value: str, field_name: str = "provenance_sha256") -> str:
    if not isinstance(value, str) or not _HEX64_RE.fullmatch(value):
        raise ValueError(f"{field_name} must be a 64-character lowercase hex SHA-256 digest")
    return value


def _validate_rgb_batch(images: Any) -> np.ndarray:
    """Validate an ``(N, H, W, 3)`` RGB patch batch and return float64 in ``[0, 255]``."""
    arr = np.asarray(images)
    if arr.ndim != 4 or arr.shape[3] != 3:
        raise ValueError(f"images must have shape (N, H, W, 3); got {arr.shape}")
    if arr.shape[0] == 0 or arr.shape[1] == 0 or arr.shape[2] == 0:
        raise ValueError(f"images dimensions must all be positive; got {arr.shape}")
    if arr.dtype.kind not in "iuf":
        raise ValueError(f"images must have numeric dtype; got {arr.dtype}")
    out = arr.astype(np.float64, copy=False)
    if not np.isfinite(out).all():
        raise ValueError("images contain non-finite values")
    if arr.dtype.kind == "f" and float(np.max(out)) <= 1.0 and float(np.min(out)) >= 0.0:
        out = out * 255.0
    if float(np.min(out)) < 0.0 or float(np.max(out)) > 255.0:
        raise ValueError("images values must lie in [0, 255] (or float [0, 1])")
    return out


def _validate_row_ids(row_ids: Sequence[str], n_rows: int) -> tuple[str, ...]:
    if isinstance(row_ids, (str, bytes)):
        raise ValueError("row_ids must be a sequence of string IDs, not a scalar string")
    cleaned = tuple(validate_nonempty_token(r, "row_id") for r in row_ids)
    if len(cleaned) != n_rows:
        raise ValueError(f"row_ids length {len(cleaned)} != expected {n_rows}")
    if len(set(cleaned)) != len(cleaned):
        raise ValueError("row_ids must be unique")
    return cleaned


@dataclass(frozen=True)
class CompositionEstimate:
    """Validated image-only composition or tissue-proxy feature matrix."""

    features: np.ndarray
    feature_names: tuple[str, ...]
    row_ids: tuple[str, ...]
    tier: str
    estimator_id: str
    is_synthetic: bool
    uses_rna: bool = False
    license_status: str = "unspecified"
    domain_shift_notes: str = ""
    provenance_sha256: str = ""

    def __post_init__(self) -> None:
        if self.uses_rna is not False:
            raise ValueError(
                "CompositionEstimate strictly rejects uses_rna=True; "
                "composition covariates must be strictly image-only"
            )
        if not isinstance(self.is_synthetic, bool):
            raise ValueError("is_synthetic must be a boolean")
        if self.tier not in COMPOSITION_TIERS:
            raise ValueError(
                f"tier must be one of {COMPOSITION_TIERS}; got {self.tier!r}"
            )
        validate_nonempty_token(self.estimator_id, "estimator_id")
        validate_nonempty_token(self.license_status, "license_status")
        if not isinstance(self.domain_shift_notes, str):
            raise ValueError("domain_shift_notes must be a string")
        _validate_sha256_hex(self.provenance_sha256, "provenance_sha256")

        mat = validate_2d_float_array(self.features, "features", dtype=np.float64)
        n_rows, n_cols = mat.shape

        if isinstance(self.feature_names, (str, bytes)):
            raise ValueError("feature_names must be a tuple/sequence of strings")
        fnames = tuple(validate_nonempty_token(f, "feature_name") for f in self.feature_names)
        if len(fnames) != n_cols:
            raise ValueError(
                f"feature_names length {len(fnames)} != features column count {n_cols}"
            )
        if len(set(fnames)) != len(fnames):
            raise ValueError("feature_names must be unique")

        rids = _validate_row_ids(self.row_ids, n_rows)

        # Store read-only copy so validated invariants cannot be mutated in place.
        ro = mat.copy()
        ro.setflags(write=False)
        object.__setattr__(self, "features", ro)
        object.__setattr__(self, "feature_names", fnames)
        object.__setattr__(self, "row_ids", rids)

    def features_sha256(self) -> str:
        """Compute deterministic SHA-256 digest of the numeric feature matrix bytes."""
        return hashlib.sha256(np.ascontiguousarray(self.features, dtype="<f8").tobytes()).hexdigest()

    def to_metadata_dict(self) -> dict[str, Any]:
        return {
            "estimator_id": self.estimator_id,
            "tier": self.tier,
            "is_synthetic": self.is_synthetic,
            "uses_rna": self.uses_rna,
            "license_status": self.license_status,
            "domain_shift_notes": self.domain_shift_notes,
            "provenance_sha256": self.provenance_sha256,
            "n_rows": int(self.features.shape[0]),
            "n_features": int(self.features.shape[1]),
            "feature_names": list(self.feature_names),
            "features_sha256": self.features_sha256(),
        }


@runtime_checkable
class ImageOnlyCompositionEstimator(Protocol):
    """Protocol implemented by all strictly image-only composition/proxy estimators."""

    estimator_id: str
    tier: str
    is_synthetic: bool
    license_status: str

    def estimate(
        self,
        images: np.ndarray,
        row_ids: Sequence[str],
        *,
        mpp_um_per_px: float = 0.2125,
    ) -> CompositionEstimate: ...


def evaluate_composition_claim_permissions(
    tier: str,
    *,
    is_synthetic: bool = False,
    validated_on_lung_tissue: bool = False,
) -> dict[str, Any]:
    """Return exact scientific claims permitted vs blocked for a composition tier.

    Enforces two independent gates:
    1. Synthetic estimates (``is_synthetic=True``) are blocked from ALL real
       biological claims regardless of tier.
    2. Only real ``validated_cell_type_composition`` with
       ``validated_on_lung_tissue=True`` unlocks full
       ``C2_morphology_beyond_composition``.
    """
    if tier not in COMPOSITION_TIERS:
        raise ValueError(f"tier must be one of {COMPOSITION_TIERS}; got {tier!r}")
    if not isinstance(is_synthetic, bool):
        raise ValueError("is_synthetic must be a boolean")
    if not isinstance(validated_on_lung_tissue, bool):
        raise ValueError("validated_on_lung_tissue must be a boolean")

    if is_synthetic:
        permitted = ("synthetic_qualification_only",)
        blocked = tuple(c for c in ALL_COMPOSITION_CLAIMS if c not in permitted)
        return {
            "tier": tier,
            "tier_rank": TIER_RANK[tier],
            "is_synthetic": True,
            "validated_on_lung_tissue": validated_on_lung_tissue,
            "permitted_claims": list(permitted),
            "blocked_claims": list(blocked),
            "real_scientific_claim_eligible": False,
            "blocks_primary_c3_c4_experiment": False,
            "caveats": [
                "Synthetic adapter output is restricted strictly to software/pipeline qualification.",
                "Never promote synthetic composition estimates to real biological claims.",
            ],
        }

    caveats: list[str] = []
    if tier in ("tissue_fraction", "nuclei_density", "nuclear_morphology"):
        permitted = (
            "low_level_confound_control",
            "C1_morphology_beyond_density",
        )
        caveats.append(
            f"Tier {tier!r} controls stain/density/nuclear morphology proxies only; "
            "it does NOT resolve lung cell-type composition."
        )
    elif tier == "broad_predicted_cell_categories":
        permitted = (
            "low_level_confound_control",
            "C1_morphology_beyond_density",
            "C2_beyond_broad_nuclear_categories",
        )
        if not validated_on_lung_tissue:
            caveats.append(
                "Broad pan-cancer predicted categories (e.g., PanNuke 5-class) are NOT validated "
                "lung-specific cell types; C2_beyond_broad_nuclear_categories is exploratory only "
                "with explicit PanNuke->IPF domain-shift caveat."
            )
        else:
            caveats.append(
                "Even if validated on lung tissue, coarse 5-class nuclear categories do not resolve "
                "fine lung subtypes (macrophage, fibroblast, AT1, AT2, endothelial); full "
                "C2_morphology_beyond_composition remains blocked."
            )
    else:  # validated_cell_type_composition
        if validated_on_lung_tissue:
            permitted = (
                "low_level_confound_control",
                "C1_morphology_beyond_density",
                "C2_beyond_broad_nuclear_categories",
                "C2_validated_cell_type_composition",
                "C2_morphology_beyond_composition",
            )
        else:
            permitted = (
                "low_level_confound_control",
                "C1_morphology_beyond_density",
                "C2_beyond_broad_nuclear_categories",
            )
            caveats.append(
                "Estimator declares validated_cell_type_composition tier but "
                "validated_on_lung_tissue=False; full C2 claims remain blocked pending "
                "lung-tissue validation."
            )

    blocked = tuple(c for c in ALL_COMPOSITION_CLAIMS if c not in permitted)
    return {
        "tier": tier,
        "tier_rank": TIER_RANK[tier],
        "is_synthetic": False,
        "validated_on_lung_tissue": validated_on_lung_tissue,
        "permitted_claims": list(permitted),
        "blocked_claims": list(blocked),
        "real_scientific_claim_eligible": True,
        "blocks_primary_c3_c4_experiment": False,
        "caveats": caveats,
    }


class SyntheticCompositionAdapter:
    """Deterministic synthetic-only composition adapter for qualification pipelines.

    Explicitly marked ``is_synthetic=True`` so claim gating blocks any promotion to
    real biological claims. Never accepts RNA inputs.
    """

    def __init__(
        self,
        *,
        tier: str = "broad_predicted_cell_categories",
        estimator_id: str = "synthetic_composition_adapter_v1",
        feature_names: Sequence[str] | None = None,
    ) -> None:
        if tier not in COMPOSITION_TIERS:
            raise ValueError(f"tier must be one of {COMPOSITION_TIERS}; got {tier!r}")
        validate_nonempty_token(estimator_id, "estimator_id")
        self.estimator_id = estimator_id
        self.tier = tier
        self.is_synthetic = True
        self.license_status = "synthetic_internal_no_weights"
        if feature_names is None:
            self._feature_names = (
                "syn_cat_neoplastic",
                "syn_cat_inflammatory",
                "syn_cat_connective",
                "syn_cat_dead",
                "syn_cat_epithelial",
            )
        else:
            fnames = tuple(validate_nonempty_token(f, "feature_name") for f in feature_names)
            if not fnames or len(set(fnames)) != len(fnames):
                raise ValueError("feature_names must be non-empty and unique")
            self._feature_names = fnames

    def estimate(
        self,
        images: np.ndarray,
        row_ids: Sequence[str],
        *,
        mpp_um_per_px: float = 0.2125,
    ) -> CompositionEstimate:
        if not np.isfinite(mpp_um_per_px) or float(mpp_um_per_px) <= 0.0:
            raise ValueError("mpp_um_per_px must be positive and finite")
        batch = _validate_rgb_batch(images)
        rids = _validate_row_ids(row_ids, batch.shape[0])

        # Deterministic image-summary -> simplex softmax solely for synthetic wiring checks.
        n = batch.shape[0]
        k = len(self._feature_names)
        chan_means = batch.mean(axis=(1, 2)) / 255.0  # (N, 3)
        chan_stds = batch.std(axis=(1, 2)) / 255.0  # (N, 3)
        summary = np.concatenate([chan_means, chan_stds], axis=1)  # (N, 6)

        feats = np.empty((n, k), dtype=np.float64)
        for j in range(k):
            w = np.array([((j + i + 1) % 5) - 2.0 for i in range(6)], dtype=np.float64)
            feats[:, j] = summary @ w
        feats = feats - np.max(feats, axis=1, keepdims=True)
        exps = np.exp(feats)
        probs = exps / np.sum(exps, axis=1, keepdims=True)

        prov = sha256_json(
            {
                "estimator_id": self.estimator_id,
                "is_synthetic": True,
                "tier": self.tier,
                "mpp_um_per_px": float(mpp_um_per_px),
                "feature_names": list(self._feature_names),
                "row_ids": list(rids),
                "input_digest": sha256_hex(np.ascontiguousarray(batch, dtype="<f8").tobytes()),
            }
        )
        return CompositionEstimate(
            features=probs,
            feature_names=self._feature_names,
            row_ids=rids,
            tier=self.tier,
            estimator_id=self.estimator_id,
            is_synthetic=True,
            uses_rna=False,
            license_status=self.license_status,
            domain_shift_notes=(
                "Synthetic adapter output for qualification plumbing only; "
                "contains no real biological cell-type information."
            ),
            provenance_sha256=prov,
        )
