"""Paired summaries at the study level. Each study has equal weight.

Bootstrap caveat: with about seven study groups, a resampled mean takes few distinct values.
The percentile interval is descriptive only, and the number of distinct resamples is reported.
"""
from __future__ import annotations

import itertools
from math import comb

import numpy as np

from core.eval import paired


def study_deltas(rows, method, base="C"):
    """Per-study mean of slide-level (method - base) PCC, paired by slide_id."""
    a = {r["slide_id"]: r["pcc"] for r in rows if r["method"] == method}
    b = {r["slide_id"]: r["pcc"] for r in rows if r["method"] == base}
    study = {r["slide_id"]: r["study_id"] for r in rows}
    if set(a) != set(b) or not a:
        raise ValueError("unpaired slides between method and base")
    delta = {sid: a[sid] - b[sid] for sid in a}
    _, _ = paired({s: study[s] for s in a}, {s: 0.0 for s in a}, delta)  # validates pairing
    groups = sorted({study[s] for s in a})
    return {g: float(np.mean([delta[s] for s in a if study[s] == g])) for g in groups}


def paired_summary(deltas, seed=48317, n_boot=10000):
    groups = sorted(deltas)
    d = np.array([deltas[g] for g in groups], dtype=float)
    k = d.size
    observed = float(d.mean())
    loso_means = [float(np.delete(d, j).mean()) for j in range(k)]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, k, size=(n_boot, k))
    boot = d[idx].mean(axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    signs = np.array(list(itertools.product([-1.0, 1.0], repeat=k)))
    flipped = (signs * d).mean(axis=1)
    tol = 1e-12
    return {
        "groups": groups,
        "per_study_delta": {g: float(x) for g, x in zip(groups, d)},
        "mean_equal_study_weight": observed,
        "n_positive": int((d > 0).sum()),
        "n_negative": int((d < 0).sum()),
        "n_zero": int((d == 0).sum()),
        "loso_mean_min": min(loso_means),
        "loso_mean_max": max(loso_means),
        "bootstrap_seed": seed,
        "bootstrap_draws": n_boot,
        "bootstrap_ci95_descriptive": [float(lo), float(hi)],
        "bootstrap_distinct_resamples_possible": comb(2 * k - 1, k),
        "signflip_p_two_sided": float(np.mean(np.abs(flipped) >= abs(observed) - tol)),
        "signflip_p_one_sided": float(np.mean(flipped >= observed - tol)),
        "signflip_min_p_two_sided": 2.0 / 2**k,
        "signflip_min_p_one_sided": 1.0 / 2**k,
        "n_groups": k,
    }
