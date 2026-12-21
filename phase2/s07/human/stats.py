"""Small, dependency-light interval and design estimators for the s07 human-audit reassessment.

All functions are pure. They take counts or 0/1 arrays and return plain floats or dicts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import stats as st

Z95 = 1.959963984540054


def wilson(x: int, n: int, z: float = Z95) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = x / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def clopper_pearson(x: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if x == 0 else float(st.beta.ppf(alpha / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(st.beta.ppf(1 - alpha / 2, x + 1, n - x))
    return (lo, hi)


def hypergeom_total(x: int, n: int, N: int, alpha: float = 0.05) -> tuple[int, int]:
    """Exact two-sided (alpha/2 each tail) interval for the number K of marked units in a finite
    frame of N, given x marked in a simple random sample of n. Approximate for stratified draws."""
    ks = np.arange(0, N + 1)
    ok = [K for K in ks if x <= K and n - x <= N - K
          and st.hypergeom.sf(x - 1, N, K, n) > alpha / 2      # P(X >= x | K)
          and st.hypergeom.cdf(x, N, K, n) > alpha / 2]        # P(X <= x | K)
    return (int(min(ok)), int(max(ok)))


def stratified_mean(y_by_stratum: list[list[float]], N_h: int) -> dict:
    """Design-based estimate of a frame proportion with equal-size strata (N_h units each) and
    SRS without replacement inside each stratum. Returns estimate, SE, normal 95% interval."""
    H = len(y_by_stratum)
    means, var = [], 0.0
    for y in y_by_stratum:
        y = np.asarray(y, dtype=float)
        n_h = len(y)
        means.append(y.mean())
        if n_h > 1:
            var += (1 - n_h / N_h) * y.var(ddof=1) / n_h
    est = float(np.mean(means))
    se = math.sqrt(var) / H
    return dict(est=est, se=se, lo=max(0.0, est - Z95 * se), hi=min(1.0, est + Z95 * se))


def cluster_bootstrap(y: np.ndarray, cluster: np.ndarray, reps: int = 4000, seed: int = 0) -> tuple[float, float]:
    """Percentile 95% interval of the mean, resampling whole clusters with replacement."""
    y = np.asarray(y, dtype=float)
    ids = np.unique(cluster)
    groups = [y[cluster == c] for c in ids]
    sums = np.array([g.sum() for g in groups])
    sizes = np.array([len(g) for g in groups])
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, len(ids), size=(reps, len(ids)))
    boot = sums[pick].sum(1) / sizes[pick].sum(1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return (float(lo), float(hi))


def unknown_bounds(k_known: int, k_unknown: int, n: int) -> dict:
    """Rate when k_unknown items could be either class: [k_known/n, (k_known+k_unknown)/n], plus
    the widest exact interval over both extremes (CP lower of the low end, CP upper of the high)."""
    lo_pt, hi_pt = k_known / n, (k_known + k_unknown) / n
    return dict(point_low=lo_pt, point_high=hi_pt,
                ci_low=clopper_pearson(k_known, n)[0], ci_high=clopper_pearson(k_known + k_unknown, n)[1])


def fisher_2x2(a: int, b: int, c: int, d: int) -> float:
    return float(st.fisher_exact([[a, b], [c, d]])[1])


def mannwhitney(x, y) -> float | None:
    x, y = [v for v in x if v is not None], [v for v in y if v is not None]
    if not x or not y:
        return None
    return float(st.mannwhitneyu(x, y, alternative="two-sided").pvalue)


def poisson_binomial_tail(ps: list[float], k: int) -> float:
    """P(S >= k) for S = sum of independent Bernoulli(p_i)."""
    dist = np.array([1.0])
    for p in ps:
        dist = np.convolve(dist, [1 - p, p])
    return float(dist[k:].sum())
