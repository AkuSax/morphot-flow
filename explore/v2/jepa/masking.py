"""Spatial k-NN graph builder, variable RNA window masking, and half-slide splits.

All distances are in physical micrometers (um) so spatial neighborhoods and
window radii stay consistent across scanners and assays.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Tuple

import numpy as np
import torch
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class SpatialGraph:
    """Local k-NN graph on a 2D slide grid (O(N * k) attention structure)."""

    knn_idx: torch.Tensor    # (N, k) int64 neighbor indices (slot 0 is self)
    knn_valid: torch.Tensor  # (N, k) bool mask (distance <= max_radius_um)
    rel_pos: torch.Tensor    # (N, k, 3) float32 normalized (dx, dy, dist) / max_radius_um


def build_knn_graph(
    coords_um: torch.Tensor,
    k: int = 32,
    max_radius_um: float = 700.0,
) -> SpatialGraph:
    """Build an O(N * k) physical-distance k-NN spatial graph for a slide.

    Uses scipy cKDTree so it scales cleanly from 500-spot Visium slides up to
    50,000-cell Xenium slides without O(N^2) memory.
    """
    if coords_um.ndim != 2 or coords_um.shape[1] != 2:
        raise ValueError(f"Expected coords_um shape (N, 2), got {tuple(coords_um.shape)}")
    n = coords_um.shape[0]
    if n < 1:
        raise ValueError("Slide must contain at least 1 spot")
    k_eff = min(int(k), n)
    device = coords_um.device

    pts = coords_um.detach().cpu().numpy().astype(np.float64)
    tree = cKDTree(pts)
    dists, idx = tree.query(pts, k=k_eff)
    if k_eff == 1:
        dists = dists[:, None]
        idx = idx[:, None]

    # Ensure slot 0 is always self (distance 0) even with duplicate coordinates.
    self_ids = np.arange(n, dtype=np.int64)
    for row in range(n):
        if idx[row, 0] != row:
            pos = np.where(idx[row] == row)[0]
            if len(pos) > 0:
                j = int(pos[0])
                idx[row, [0, j]] = idx[row, [j, 0]]
                dists[row, [0, j]] = dists[row, [j, 0]]
            else:
                idx[row, 1:] = idx[row, :-1]
                dists[row, 1:] = dists[row, :-1]
                idx[row, 0] = row
                dists[row, 0] = 0.0

    valid = dists <= float(max_radius_um)
    valid[:, 0] = True

    knn_idx = torch.as_tensor(idx, dtype=torch.long, device=device)
    knn_valid = torch.as_tensor(valid, dtype=torch.bool, device=device)

    # Normalized relative physical displacement (neighbor - center) / max_radius_um.
    coords_f = coords_um.float()
    nbr_coords = coords_f[knn_idx]  # (N, k, 2)
    delta = nbr_coords - coords_f.unsqueeze(1)  # (N, k, 2)
    dist_t = torch.linalg.norm(delta, dim=-1, keepdim=True)  # (N, k, 1)
    scale = max(float(max_radius_um), 1e-6)
    rel_pos = torch.cat([delta / scale, dist_t / scale], dim=-1)  # (N, k, 3)

    return SpatialGraph(knn_idx=knn_idx, knn_valid=knn_valid, rel_pos=rel_pos)


def sample_rna_mask(
    coords_um: torch.Tensor,
    regime: str = "auto",
    p_zeroshot: float = 0.5,
    num_windows: Tuple[int, int] = (1, 4),
    window_radius_um: Tuple[float, float] = (250.0, 500.0),
    max_anchor_frac: float = 0.25,
    rng: np.random.Generator | None = None,
) -> Tuple[torch.Tensor, str]:
    """Sample a boolean RNA mask (True = masked target, False = visible anchor).

    Regimes:
    - 'zeroshot': 100% of spots masked (pure H&E -> RNA).
    - 'windows': 1..4 non-overlapping physical discs left unmasked as RNA anchors,
      simulating SlideCal wet-lab calibration windows.
    - 'auto': chooses 'zeroshot' with probability p_zeroshot, else 'windows'.
    """
    if rng is None:
        rng = np.random.default_rng()
    n = coords_um.shape[0]
    device = coords_um.device

    if regime == "auto":
        chosen = "zeroshot" if rng.random() < p_zeroshot else "windows"
    elif regime in ("zeroshot", "windows"):
        chosen = regime
    else:
        raise ValueError(f"Unknown masking regime: {regime}")

    if chosen == "zeroshot" or n < 8:
        return torch.ones(n, dtype=torch.bool, device=device), "zeroshot"

    pts = coords_um.detach().cpu().numpy().astype(np.float64)
    n_win = int(rng.integers(num_windows[0], num_windows[1] + 1))
    radius = float(rng.uniform(window_radius_um[0], window_radius_um[1]))
    max_anchors = max(1, int(math.floor(max_anchor_frac * n)))

    anchor_mask = np.zeros(n, dtype=bool)
    centers: list[np.ndarray] = []

    # Greedily place non-overlapping window centers on tissue spots.
    order = rng.permutation(n)
    for idx in order:
        if len(centers) >= n_win or anchor_mask.sum() >= max_anchors:
            break
        c = pts[idx]
        if any(np.linalg.norm(c - prev) < 1.5 * radius for prev in centers):
            continue
        in_disc = np.linalg.norm(pts - c, axis=1) <= radius
        if not in_disc.any():
            continue
        # Respect anchor budget without wiping out a whole tiny slide.
        if anchor_mask.sum() + (in_disc & ~anchor_mask).sum() > max_anchors:
            # Take closest spots inside the disc up to remaining budget.
            rem = max_anchors - int(anchor_mask.sum())
            if rem <= 0:
                break
            cand = np.where(in_disc & ~anchor_mask)[0]
            cand_d = np.linalg.norm(pts[cand] - c, axis=1)
            take = cand[np.argsort(cand_d)[:rem]]
            anchor_mask[take] = True
        else:
            anchor_mask |= in_disc
        centers.append(c)

    # Guarantee at least 1 anchor spot in 'windows' mode and at least 1 masked spot.
    if not anchor_mask.any():
        anchor_mask[int(order[0])] = True
    if anchor_mask.all():
        anchor_mask[int(order[-1])] = False

    rna_mask = torch.as_tensor(~anchor_mask, dtype=torch.bool, device=device)
    return rna_mask, "windows"


def split_slide_halves(
    coords_um: np.ndarray,
    guard_um: float = 200.0,
    axis: int = 0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Split a slide at the median along `axis` with a symmetric guard band.

    Matches the repo's SlideCal / density_decomp evaluation convention:
    acquisition half (<= median - guard/2) vs far test half (>= median + guard/2).
    """
    pts = np.asarray(coords_um, dtype=np.float64)
    coord = pts[:, axis]
    med = float(np.median(coord))
    half_guard = 0.5 * float(guard_um)
    acq_idx = np.where(coord <= med - half_guard)[0]
    test_idx = np.where(coord >= med + half_guard)[0]
    return acq_idx, test_idx


def select_physical_windows(
    coords_um: np.ndarray,
    features: np.ndarray,
    acq_idx: np.ndarray,
    test_idx: np.ndarray,
    num_windows: int = 4,
    window_radius_um: float = 300.0,
    method: str = "v_optimal",
    ridge_reg: float = 1e-2,
    seed: int = 0,
    scale_invariant: bool = False,
    include_intercept: bool = False,
) -> np.ndarray:
    """Select `num_windows` non-overlapping physical windows from `acq_idx`.

    Methods:
    - 'random': random non-overlapping windows on the acquisition half.
    - 'v_optimal': greedy V-optimal design (minimizes expected trace error on
      `test_idx` features, matching `explore/method.py` with Gamma = I).

    Returns sorted spot indices (within the full slide) belonging to the chosen windows.
    """
    if num_windows <= 0 or len(acq_idx) == 0:
        return np.array([], dtype=np.int64)

    pts = np.asarray(coords_um, dtype=np.float64)
    acq_pts = pts[acq_idx]

    # Build candidate windows centered on a grid/subsample of acquisition spots.
    rng = np.random.default_rng(seed)
    n_cand = min(len(acq_idx), 100)
    cand_local = rng.choice(len(acq_idx), size=n_cand, replace=False)
    cand_centers = acq_pts[cand_local]
    cand_members = []
    for c in cand_centers:
        in_disc = np.where(np.linalg.norm(acq_pts - c, axis=1) <= window_radius_um)[0]
        if len(in_disc) > 0:
            cand_members.append((c, acq_idx[in_disc]))

    if not cand_members:
        return np.array([], dtype=np.int64)

    if method == "random":
        order = rng.permutation(len(cand_members))
        chosen_centers: list[np.ndarray] = []
        picked: list[np.ndarray] = []
        for idx in order:
            c, members = cand_members[idx]
            if any(np.linalg.norm(c - prev) < 1.5 * window_radius_um for prev in chosen_centers):
                continue
            chosen_centers.append(c)
            picked.append(members)
            if len(picked) >= num_windows:
                break
        return np.unique(np.concatenate(picked)) if picked else np.array([], dtype=np.int64)

    if method != "v_optimal":
        raise ValueError(f"Unknown window selection method: {method}")

    # V-optimal greedy design: minimize trace(TargetCov @ (Z_picked^T Z_picked + reg * I)^{-1}).
    x = np.asarray(features, dtype=np.float64)
    x = x - x.mean(axis=0, keepdims=True)
    # Reduce dim via SVD on slide features if D > 64 for fast exact matrix updates.
    if x.shape[1] > 64 and x.shape[0] > 64:
        _, _, vt = np.linalg.svd(x, full_matrices=False)
        x = x @ vt[:64].T
    if scale_invariant:
        # Normalize feature scale so ridge_reg is invariant to unit-norm vs raw UNI2-h norms.
        rms = float(np.sqrt(np.mean(np.sum(x * x, axis=1))) + 1e-8)
        x = x / rms
    if include_intercept:
        # Append constant column so V-optimal design jointly minimizes slide-mean (G_const)
        # AND within-slide spatial slope (ΔG_spatial) estimation variance.
        x = np.concatenate([np.ones((len(x), 1), dtype=np.float64), x], axis=1)
    d = x.shape[1]
    xt = x[test_idx]
    target_cov = (xt.T @ xt) / max(len(xt), 1)
    if scale_invariant:
        eff_reg = max(float(ridge_reg) * float(np.trace(target_cov)) / max(d, 1), 1e-6)
    else:
        eff_reg = float(ridge_reg)
    gram = eff_reg * np.eye(d, dtype=np.float64)

    chosen_centers = []
    picked = []
    used = set()
    for _ in range(num_windows):
        best_score = np.inf
        best_i = -1
        for i, (c, members) in enumerate(cand_members):
            if i in used:
                continue
            if any(np.linalg.norm(c - prev) < 1.5 * window_radius_um for prev in chosen_centers):
                continue
            xm = x[members]
            g_cand = gram + xm.T @ xm
            # trace(target_cov @ g_cand^{-1})
            score = float(np.trace(np.linalg.solve(g_cand, target_cov)))
            if score < best_score:
                best_score = score
                best_i = i
        if best_i < 0:
            break
        used.add(best_i)
        c, members = cand_members[best_i]
        chosen_centers.append(c)
        picked.append(members)
        xm = x[members]
        gram = gram + xm.T @ xm

    return np.unique(np.concatenate(picked)) if picked else np.array([], dtype=np.int64)
