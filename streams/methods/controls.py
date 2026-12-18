"""Controls that perturb the E block (or smooth C). Each returns new arrays; inputs are not modified.

What each control can and cannot rule out is listed in CONTROL_NOTES and reported in the summary.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from core.eval import center

CONTROL_NOTES = {
    "E_comp_shuffle": (
        "Permutes E rows within strata of similar composition (PC1 x PC2 quantile bins of C). "
        "Rules out spot-level E-RNA alignment within composition strata. Does not rule out "
        "E information about composition finer than the strata, or spatially shared patterns "
        "inside a stratum."
    ),
    "E_full_shuffle": (
        "Permutes all E rows within a slide. Removes every spot-level link between E and "
        "anything else, including composition, so it cannot isolate the part of an E gain "
        "that lies beyond C. Does not rule out slide-level effects (E is standardised per slide)."
    ),
    "E_torus_shift": (
        "Replaces E by the field sampled at coordinates shifted by half the slide span "
        "(toroidal shift, nearest spot). Keeps E's local smoothness and marginal distribution "
        "but misplaces it relative to RNA. Does not rule out gains from large-scale patterns "
        "that remain correlated after the shift, nor gains from E-composition agreement."
    ),
    "E_gaussian": (
        "Independent Gaussian E with the same width. Rules out gains from extra columns or "
        "penalty tuning alone. Does not test whether a real image signal exists."
    ),
    "C_smooth": (
        "Averages C over 6 nearest spots (self included). Tests whether a wider composition "
        "context explains an E gain. Does not rule out E carrying cell-state signal absent "
        "from any smoothed composition."
    ),
}


def _strata(C, n_bins=3):
    c = center(C)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    scores = c @ vt[:2].T
    bins = np.zeros(C.shape[0], dtype=int)
    for axis in range(scores.shape[1]):
        edges = np.quantile(scores[:, axis], np.linspace(0, 1, n_bins + 1)[1:-1])
        bins = bins * n_bins + np.searchsorted(edges, scores[:, axis], side="right")
    return bins


def composition_matched_shuffle(E, C, rng, n_bins=3):
    out = E.copy()
    bins = _strata(C, n_bins)
    for b in np.unique(bins):
        idx = np.flatnonzero(bins == b)
        out[idx] = E[rng.permutation(idx)]
    return out


def full_shuffle(E, rng):
    return E[rng.permutation(E.shape[0])]


def torus_shift(E, xy, frac=(0.5, 0.5)):
    xy = np.asarray(xy, dtype=float)
    lo = xy.min(axis=0)
    span = np.where(xy.max(axis=0) - lo > 0, xy.max(axis=0) - lo, 1.0)
    target = lo + np.mod(xy - lo + np.asarray(frac) * span, span)
    _, j = cKDTree(xy).query(target)
    return E[j]


def gaussian_block(n, d, rng):
    return rng.standard_normal((n, d))


def smooth_composition(C, xy, k=6):
    tree = cKDTree(np.asarray(xy, dtype=float))
    _, idx = tree.query(np.asarray(xy, dtype=float), k=min(k, C.shape[0]))
    idx = idx.reshape(C.shape[0], -1)
    return C[idx].mean(axis=1)


def neighbour_roughness(E, xy, k=6):
    """Mean squared difference to k nearest spots, relative to total variance (smaller is smoother)."""
    xy = np.asarray(xy, dtype=float)
    _, idx = cKDTree(xy).query(xy, k=min(k + 1, xy.shape[0]))
    diff = E[idx[:, 1:]] - E[:, None, :]
    return float((diff**2).mean() / (E.var(axis=0).mean() * 2 + 1e-12))


def apply_control(slides, name, seed):
    """Return new slide records with the named perturbation applied. Deterministic in seed."""
    from dataclasses import replace

    out = []
    for idx, s in enumerate(sorted(slides, key=lambda x: x.slide_id)):
        rng = np.random.default_rng([seed, idx])
        C = np.asarray(s.C, dtype=float)
        E = np.asarray(s.E, dtype=float)
        if name == "E_comp_shuffle":
            E2, C2 = composition_matched_shuffle(E, C, rng), C
        elif name == "E_full_shuffle":
            E2, C2 = full_shuffle(E, rng), C
        elif name == "E_torus_shift":
            E2, C2 = torus_shift(E, s.xy), C
        elif name == "E_gaussian":
            E2, C2 = gaussian_block(E.shape[0], E.shape[1], rng), C
        elif name == "C_smooth":
            E2, C2 = E, smooth_composition(C, s.xy)
        elif name == "none":
            E2, C2 = E, C
        else:
            raise ValueError(name)
        out.append(replace(s, E=E2, C=C2))
    return sorted(out, key=lambda x: x.slide_id)
