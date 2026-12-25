"""Retrospective cell analysis. Select rows before normalization or thinning."""
import numpy as np
from scipy import sparse

from explore.v2.a3_calibration.calibrator import calibrate


def rows(index, n):
    a = np.asarray(index)
    if a.ndim != 1 or (a.size and a.dtype.kind not in "iu") or np.any((a < 0) | (a >= n)):
        raise ValueError("invalid row index")
    if len(np.unique(a)) != len(a):
        raise ValueError("duplicate rows")
    return a.astype(int)


def prepare(counts, index, panel, seed, *, scoring=False):
    """Use a fixed nominal panel. Keep full row totals for normalization."""
    block = counts[rows(index, counts.shape[0])]
    x = block.toarray() if sparse.issparse(block) else np.asarray(block)
    if not np.isfinite(x).all() or (x < 0).any() or (x != np.floor(x)).any():
        raise ValueError("invalid counts")
    panel = rows(panel, x.shape[1])
    rng = np.random.default_rng([seed, int(scoring)])
    half = rng.binomial(x.astype(np.int64), .5)

    def norm(a):
        return np.log1p(100. * a[:, panel] / np.maximum(a.sum(1, keepdims=True), 1))

    return norm(x), norm(half), norm(x - half)


def predict(counts, features, public, windows, targets, panel, seed, method="ridge"):
    """Public predictions must follow panel order. No evaluation counts enter the fit."""
    if len(windows) != 4:
        raise ValueError("expected four windows")
    n = counts.shape[0]
    train = rows(np.concatenate([rows(w, n) for w in windows]), n)
    targets = rows(targets, n)
    if np.intersect1d(train, targets).size:
        raise ValueError("training and evaluation overlap")
    folds = np.split(np.arange(len(train)), np.cumsum(list(map(len, windows)))[:-1])
    y, b, c = prepare(counts, train, panel, seed)
    fit = calibrate(features[train], y, public[train], folds, sigma=method, halves=(b, c))
    pred = public[targets].copy()
    if fit.status == "fitted":
        pred = pred + (features[targets] - fit.center) @ fit.D
    return fit, pred
