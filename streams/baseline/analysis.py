"""Paired deltas, leave-one-study-out means, bootstrap over groups and power."""
import numpy as np
from scipy import stats


def group_table(scores):
    """scores: {method: {study: group mean}} -> per-study matrix and overall means."""
    studies = sorted(next(iter(scores.values())).keys())
    mat = {m: np.array([scores[m][s] for s in studies]) for m in scores}
    return studies, mat


def paired(mat, a, b):
    d = mat[a] - mat[b]
    n = len(d)
    rng = np.random.default_rng(48317)
    boots = np.array([d[rng.integers(0, n, n)].mean() for _ in range(10000)])
    loo = [float(np.delete(d, i).mean()) for i in range(n)]
    return {
        "mean": float(d.mean()),
        "sd": float(d.std(ddof=1)) if n > 1 else float("nan"),
        "n_positive": int((d > 0).sum()),
        "n_groups": n,
        "ci95_group_bootstrap_lo": float(np.percentile(boots, 2.5)),
        "ci95_group_bootstrap_hi": float(np.percentile(boots, 97.5)),
        "loo_min": float(min(loo)),
        "loo_max": float(max(loo)),
        "per_study": d,
    }


def min_detectable(sd, n):
    """Smallest mean gain with 80 percent power, two-sided 0.05, one-sample t on n groups."""
    df = n - 1
    crit = stats.t.ppf(0.975, df)

    def power(delta):
        nc = delta * np.sqrt(n) / sd
        return 1 - stats.nct.cdf(crit, df, nc) + stats.nct.cdf(-crit, df, nc)

    lo, hi = 0.0, 10.0 * sd + 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if power(mid) < 0.8:
            lo = mid
        else:
            hi = mid
    return hi
