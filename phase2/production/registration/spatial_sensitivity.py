"""Spatial registration sensitivity diagnostics (±2 µm and ±4 µm grid) and RNA-selection guard.

Quantifies tile-assignment transcript shift and count perturbation across the nonzero offsets
in ``{-4, -2, 0, +2, +4}^2 \\ {(0, 0)}`` (24 offsets covering 8 directions at both ±2 µm and
±4 µm), and hard-blocks selecting or optimizing registration offsets using evaluation RNA.
"""
from __future__ import annotations

from collections.abc import Sequence
import math
from typing import Any

import numpy as np

DEFAULT_OFFSET_GRID_UM: tuple[float, ...] = (-4.0, -2.0, 0.0, 2.0, 4.0)
ALLOWED_OFFSET_SOURCES: frozenset[str] = frozenset(
    {"zero_baseline", "morphology_only", "human_landmarks"}
)
_PROHIBITED_SOURCE_SUBSTRINGS: tuple[str, ...] = (
    "rna",
    "eval",
    "evaluation",
    "outcome",
    "expression",
    "target",
    "transcript_score",
)


def guard_offset_selection_source(source: str) -> str:
    """Enforce that registration offset selection never uses evaluation RNA or outcomes."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("offset selection source must be a non-empty string")
    norm = source.strip().lower()
    if any(tok in norm for tok in _PROHIBITED_SOURCE_SUBSTRINGS):
        raise PermissionError(
            f"Optimization or selection of registration offsets from {source!r} is strictly prohibited"
        )
    if norm not in ALLOWED_OFFSET_SOURCES:
        raise ValueError(
            f"unsupported offset selection source {source!r}; allowed: {sorted(ALLOWED_OFFSET_SOURCES)}"
        )
    return norm


def select_offset_from_rna(*args: Any, **kwargs: Any) -> Any:
    """Hard guard blocking any attempt to select or optimize registration offsets using evaluation RNA."""
    raise PermissionError(
        "Optimization or selection of registration offsets using evaluation RNA is strictly prohibited."
    )


def offset_grid_points(
    offsets_um: Sequence[float] = DEFAULT_OFFSET_GRID_UM,
    *,
    include_zero: bool = False,
) -> list[tuple[float, float]]:
    """Return sorted ``(dx, dy)`` grid points from ``offsets_um x offsets_um``."""
    vals = sorted({float(v) for v in offsets_um})
    if not vals or any(not math.isfinite(v) for v in vals):
        raise ValueError("offsets_um must contain finite numeric values")
    points = [
        (dx, dy)
        for dx in vals
        for dy in vals
        if include_zero or not (dx == 0.0 and dy == 0.0)
    ]
    return points


def assign_transcripts_to_tiles(
    tx_xy_um: np.ndarray,
    tile_origins_um: np.ndarray,
    tile_size_um: float,
    *,
    shift_um: tuple[float, float] = (0.0, 0.0),
) -> np.ndarray:
    """Assign each transcript ``(x, y)`` shifted by ``(dx, dy)`` to its containing tile or ``-1``.

    Tile ``t`` covers the half-open square ``[ox, ox + tile_size_um) x [oy, oy + tile_size_um)``.
    For non-overlapping tiles, returns the unique matching tile index per transcript (or ``-1``).
    """
    if not math.isfinite(tile_size_um) or tile_size_um <= 0:
        raise ValueError("tile_size_um must be finite and positive")
    tx = np.asarray(tx_xy_um, dtype=np.float64)
    origins = np.asarray(tile_origins_um, dtype=np.float64)
    if tx.ndim != 2 or tx.shape[1] != 2:
        raise ValueError("tx_xy_um must have shape [N_tx, 2]")
    if origins.ndim != 2 or origins.shape[1] != 2 or origins.shape[0] == 0:
        raise ValueError("tile_origins_um must have shape [N_tiles, 2] with N_tiles >= 1")
    if not np.isfinite(tx).all() or not np.isfinite(origins).all():
        raise ValueError("coordinates must be finite")

    dx, dy = float(shift_um[0]), float(shift_um[1])
    sx = tx[:, 0] + dx
    sy = tx[:, 1] + dy

    n_tx = tx.shape[0]
    assigned = np.full(n_tx, -1, dtype=np.int64)
    for t_idx in range(origins.shape[0]):
        ox, oy = origins[t_idx, 0], origins[t_idx, 1]
        hit = (
            (assigned == -1)
            & (sx >= ox)
            & (sx < ox + tile_size_um)
            & (sy >= oy)
            & (sy < oy + tile_size_um)
        )
        assigned[hit] = t_idx
    return assigned


def _count_matrix_from_assignments(
    assigned: np.ndarray,
    tx_gene_idx: np.ndarray,
    n_tiles: int,
    n_genes: int,
) -> np.ndarray:
    counts = np.zeros((n_tiles, n_genes), dtype=np.float64)
    valid = assigned >= 0
    if np.any(valid):
        np.add.at(counts, (assigned[valid], tx_gene_idx[valid]), 1.0)
    return counts


def _tile_cosine_similarities(base: np.ndarray, shifted: np.ndarray) -> np.ndarray:
    sims = np.ones(base.shape[0], dtype=np.float64)
    for i in range(base.shape[0]):
        nb = float(np.linalg.norm(base[i]))
        ns = float(np.linalg.norm(shifted[i]))
        if nb == 0.0 and ns == 0.0:
            sims[i] = 1.0
        elif nb == 0.0 or ns == 0.0:
            sims[i] = 0.0
        else:
            sims[i] = float(np.dot(base[i], shifted[i]) / (nb * ns))
    return sims


def _mean_gene_pearson(base: np.ndarray, shifted: np.ndarray) -> float | None:
    if base.shape[0] < 2:
        return None
    corrs: list[float] = []
    for g in range(base.shape[1]):
        b = base[:, g]
        s = shifted[:, g]
        sb = float(np.std(b))
        ss = float(np.std(s))
        if sb > 0.0 and ss > 0.0:
            corrs.append(float(np.corrcoef(b, s)[0, 1]))
    return float(np.mean(corrs)) if corrs else None


def compute_spatial_sensitivity(
    tx_xy_um: np.ndarray,
    tx_gene_idx: np.ndarray,
    n_genes: int,
    tile_origins_um: np.ndarray,
    *,
    tile_size_um: float = 54.4,
    offsets_um: Sequence[float] = DEFAULT_OFFSET_GRID_UM,
) -> dict[str, Any]:
    """Evaluate tile-assignment transcript shift and count perturbation across ``±2/±4 µm`` shifts.

    Strictly diagnostic: never modifies tile assignments or selects an offset from RNA.
    """
    tx = np.asarray(tx_xy_um, dtype=np.float64)
    gidx = np.asarray(tx_gene_idx, dtype=np.int64)
    origins = np.asarray(tile_origins_um, dtype=np.float64)

    if tx.ndim != 2 or tx.shape[1] != 2:
        raise ValueError("tx_xy_um must have shape [N_tx, 2]")
    if gidx.ndim != 1 or gidx.shape[0] != tx.shape[0]:
        raise ValueError("tx_gene_idx must be 1D with length equal to N_tx")
    if isinstance(n_genes, bool) or not isinstance(n_genes, int) or n_genes < 1:
        raise ValueError("n_genes must be a positive integer")
    if gidx.size > 0 and (np.min(gidx) < 0 or np.max(gidx) >= n_genes):
        raise ValueError("tx_gene_idx values out of range [0, n_genes)")

    n_tiles = origins.shape[0]
    base_assigned = assign_transcripts_to_tiles(tx, origins, tile_size_um, shift_um=(0.0, 0.0))
    base_counts = _count_matrix_from_assignments(base_assigned, gidx, n_tiles, n_genes)
    base_totals = base_counts.sum(axis=1)
    n_tx = tx.shape[0]

    grid = offset_grid_points(offsets_um, include_zero=False)
    per_offset: list[dict[str, Any]] = []
    for dx, dy in grid:
        sh_assigned = assign_transcripts_to_tiles(tx, origins, tile_size_um, shift_um=(dx, dy))
        sh_counts = _count_matrix_from_assignments(sh_assigned, gidx, n_tiles, n_genes)
        reassigned = float(np.mean(sh_assigned != base_assigned)) if n_tx > 0 else 0.0
        l1_diff = np.abs(sh_counts - base_counts).sum(axis=1)
        denom = np.maximum(base_totals, 1.0)
        mean_l1_rel = float(np.mean(l1_diff / denom))
        cos_sims = _tile_cosine_similarities(base_counts, sh_counts)
        gene_r = _mean_gene_pearson(base_counts, sh_counts)

        per_offset.append(
            {
                "dx_um": dx,
                "dy_um": dy,
                "radius_um": round(math.hypot(dx, dy), 4),
                "chebyshev_um": max(abs(dx), abs(dy)),
                "reassigned_transcript_fraction": round(reassigned, 6),
                "mean_tile_l1_rel_change": round(mean_l1_rel, 6),
                "median_tile_cosine_similarity": round(float(np.median(cos_sims)), 6),
                "min_tile_cosine_similarity": round(float(np.min(cos_sims)), 6),
                "mean_gene_pearson_r": round(gene_r, 6) if gene_r is not None else None,
                "total_count_delta": int(round(float(sh_counts.sum() - base_counts.sum()))),
            }
        )

    def _ring_summary(chebyshev_val: float) -> dict[str, Any]:
        subset = [r for r in per_offset if r["chebyshev_um"] == chebyshev_val]
        if not subset:
            return {"n_offsets": 0}
        return {
            "n_offsets": len(subset),
            "max_reassigned_fraction": round(max(r["reassigned_transcript_fraction"] for r in subset), 6),
            "mean_reassigned_fraction": round(
                float(np.mean([r["reassigned_transcript_fraction"] for r in subset])), 6
            ),
            "max_mean_tile_l1_rel_change": round(max(r["mean_tile_l1_rel_change"] for r in subset), 6),
            "min_median_tile_cosine": round(min(r["median_tile_cosine_similarity"] for r in subset), 6),
        }

    return {
        "n_transcripts": int(n_tx),
        "n_tiles": int(n_tiles),
        "n_genes": int(n_genes),
        "tile_size_um": float(tile_size_um),
        "n_offsets": len(per_offset),
        "diagnostic_only": True,
        "offset_selection_from_rna_allowed": False,
        "ring_2um": _ring_summary(2.0),
        "ring_4um": _ring_summary(4.0),
        "per_offset": per_offset,
    }
