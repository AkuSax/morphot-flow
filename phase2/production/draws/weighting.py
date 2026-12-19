"""Hierarchical tile weighting utilities for MorphOT Phase 2 (s03).

Provides exact inverse-hierarchy weighting so duplicating all tiles of a sample leaves
every donor's weight, every sample's weight, and any weighted mean or covariance
mathematically invariant under ``equal_group_donor_sample_tile``.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence

import numpy as np

from phase2.production.types import normalize_weighting_scheme, validate_1d_id_array

__all__ = ["compute_tile_weights"]


def compute_tile_weights(
    donor: Sequence[str] | np.ndarray,
    sample: Sequence[str] | np.ndarray,
    disease_group: Sequence[str] | np.ndarray,
    *,
    scheme: str = "equal_group_donor_sample_tile",
    active_mask: Sequence[bool] | np.ndarray | None = None,
) -> np.ndarray:
    """Compute nonnegative normalized tile weights summing to ``1.0`` over active rows.

    Supported schemes (with aliases resolved via ``normalize_weighting_scheme``):
    - ``equal_group_donor_sample_tile``: ``1 / (|G| * |D_g| * |S_d| * |T_s|)``
    - ``equal_donor_sample_tile``: ``1 / (|D| * |S_d| * |T_s|)``
    - ``equal_sample_tile``: ``1 / (|S| * |T_s|)``
    - ``equal_tile``: ``1 / |T_active|``
    """
    canonical = normalize_weighting_scheme(scheme)
    d_arr = validate_1d_id_array(donor, "donor")
    n = len(d_arr)
    if n == 0:
        raise ValueError("input arrays must not be empty")
    s_arr = validate_1d_id_array(sample, "sample", n_rows=n)
    g_arr = validate_1d_id_array(disease_group, "disease_group", n_rows=n)

    if active_mask is None:
        mask = np.ones(n, dtype=bool)
    else:
        mask = np.asarray(active_mask)
        if mask.ndim != 1 or mask.shape[0] != n or mask.dtype != np.bool_:
            raise ValueError("active_mask must be a 1D boolean array aligned with donor/sample/disease_group")

    if not np.any(mask):
        raise ValueError("active_mask excludes all rows")

    # Enforce strict hierarchy consistency across all rows.
    sample_to_donor: dict[str, str] = {}
    donor_to_group: dict[str, str] = {}
    for d, s, g in zip(d_arr.tolist(), s_arr.tolist(), g_arr.tolist()):
        if sample_to_donor.setdefault(s, d) != d:
            raise ValueError(f"sample {s!r} belongs to multiple donors")
        if donor_to_group.setdefault(d, g) != g:
            raise ValueError(f"donor {d!r} belongs to multiple disease groups")

    active_idx = np.flatnonzero(mask)
    group_donors: dict[str, set[str]] = defaultdict(set)
    donor_samples: dict[str, set[str]] = defaultdict(set)
    sample_tiles: dict[str, int] = defaultdict(int)

    for i in active_idx.tolist():
        d = str(d_arr[i])
        s = str(s_arr[i])
        g = str(g_arr[i])
        group_donors[g].add(d)
        donor_samples[d].add(s)
        sample_tiles[s] += 1

    weights = np.zeros(n, dtype=np.float64)
    if canonical == "equal_group_donor_sample_tile":
        n_groups = len(group_donors)
        for i in active_idx.tolist():
            d = str(d_arr[i])
            s = str(s_arr[i])
            g = str(g_arr[i])
            weights[i] = 1.0 / (n_groups * len(group_donors[g]) * len(donor_samples[d]) * sample_tiles[s])
    elif canonical == "equal_donor_sample_tile":
        n_donors = len(donor_samples)
        for i in active_idx.tolist():
            d = str(d_arr[i])
            s = str(s_arr[i])
            weights[i] = 1.0 / (n_donors * len(donor_samples[d]) * sample_tiles[s])
    elif canonical == "equal_sample_tile":
        n_samples = len(sample_tiles)
        for i in active_idx.tolist():
            s = str(s_arr[i])
            weights[i] = 1.0 / (n_samples * sample_tiles[s])
    elif canonical == "equal_tile":
        n_active = len(active_idx)
        weights[active_idx] = 1.0 / n_active
    else:  # pragma: no cover - guarded by normalize_weighting_scheme
        raise ValueError(f"unsupported weighting scheme: {canonical!r}")

    return weights
