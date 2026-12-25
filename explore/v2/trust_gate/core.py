"""Shared pieces: section loading, moments, pre-RNA features. Nothing here writes files.

A target slide enters the feature code only as a Slide: image features, cell positions and the list of gene names. Counts are read by outcomes.py only.
"""
import sys
import zlib
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
sys.path[:0] = [str(HERE.parent / "a3_calibration")]
import data_a3 as D  # noqa: E402

IDS, KEEP, UNIT = D.IDS, D.KEEP, D.hest_units()
NAMES = D.unit_names()
UID = np.array([NAMES.index(UNIT[i]) for i in IDS])                # unit number of each HEST section, in the order of a3's W_<k>.npz
PUBLIC, LOCAL = 1e6, 1e5
FAMILIES = dict(
    coverage=["n_units", "n_sections", "n_cells", "prevalence", "variance", "mean_expr", "reliability"],
    stability=["hist_mean", "hist_sd", "hist_min", "hist_p25", "hist_frac20"],
    shift=["cos_min", "maha_min", "maha_mean", "knn"],
    ensemble=["pred_sd", "pred_sd_ratio", "pred_moran", "agree_mean", "agree_min", "agree_pool", "disagree"],
    matched=["hist_matched"])
SLIDE = ("shift", "ensemble", "matched")                           # families that look at the target slide
NAMES_F = [f for v in FAMILIES.values() for f in v]


class Slide:
    """What an H&E-only user has. Reads no counts and none of the count-derived arrays in cells.npz."""

    def __init__(self, i, x=None, feats=None):
        new = i not in IDS
        x = Path(x) if x else (D.NEW / "x" if new else D.HEST / "features/x")
        feats = Path(feats) if feats else (D.NEW if new else D.HEST) / f"features/{D.ENC}"
        with np.load(x / f"{i}.cells.npz") as z:
            keep, self.um, self.genes = ~z["dense"], z["um"][~z["dense"]], np.array([str(g) for g in z["genes"]])
        self.id, self.unit = i, None if new else NAMES.index(UNIT[i])
        self.Z = np.load(feats / f"{i}.npy")[keep].astype(np.float64)


def ridge(G, c, a):
    G = G.astype(np.float64)
    G[np.diag_indices(len(G))] += a
    return cho_solve(cho_factor(G, overwrite_a=True, check_finite=False), c, check_finite=False)


def quad(G, W):
    return np.maximum((W * (G @ W)).sum(0), 0)


def image_moments(slide):
    """Everything the features need from the image."""
    Z = slide.Z
    m = Z.mean(0)
    c = Z - m
    near = cKDTree(slide.um).query(slide.um, k=9)[1][:, 1:]
    lag = sum(c[near[:, k]] for k in range(8)) / 8
    M = c.T @ lag / len(c)
    pick = np.random.default_rng(zlib.crc32(slide.id.encode())).permutation(len(Z))[:500]
    return dict(mean=m, cov=c.T @ c / len(c), lag=(M + M.T) / 2, cells=Z[pick])


def ratio(a, b):
    return np.divide(a, b, out=np.zeros_like(a), where=b > 1e-12)


def nearest(a, b):
    """Distance of every row of a to its nearest row of b."""
    return np.sqrt(np.maximum((a ** 2).sum(1) + ((b ** 2).sum(1)[:, None] - 2 * b @ a.T).min(0), 0))


def shift_features(img, ref, mask):
    """mask: genes x HEST sections, True where the section measured the gene and is allowed. One value per gene and measure, and the section distances."""
    d = ref["means"] - img["mean"]
    maha = np.sqrt(np.maximum((d @ ref["whiten"] * d).sum(1), 0))
    cos = 1 - ref["means"] @ img["mean"] / np.linalg.norm(ref["means"], axis=1) / np.linalg.norm(img["mean"])
    near = np.stack([nearest(img["cells"], c) for c in ref["cells"]], 1)
    pats, back = np.unique(mask, axis=0, return_inverse=True)
    out = np.full((len(pats), 4), np.nan)
    for k, p in enumerate(pats):
        if p.any():
            out[k] = cos[p].min(), maha[p].min(), maha[p].mean(), near[:, p].min(1).mean()
    return out[back.ravel()], maha


def ensemble_features(img, W, members, have, spread):
    """W: public weights, 512 x genes. members: units x 512 x genes; have: units x genes. All numbers come from the covariance of the image features."""
    G, K = img["cov"], len(members)
    GW = G @ W
    v = np.maximum((W * GW).sum(0), 0)
    out = dict(pred_sd=np.sqrt(v), pred_sd_ratio=np.sqrt(ratio(v, quad(spread, W))), pred_moran=ratio((W * (img["lag"] @ W)).sum(0), v))
    GM = np.stack([G @ m for m in members])
    C = np.empty((K, K, W.shape[1]))
    for a in range(K):
        for b in range(a, K):
            C[a, b] = C[b, a] = (members[a] * GM[b]).sum(0)
    var = np.maximum(C[np.arange(K), np.arange(K)], 0)
    pool = np.stack([ratio((m * GW).sum(0), np.sqrt(var[k] * v)) for k, m in enumerate(members)])
    ok = have & (var > 1e-12)
    a, b = np.triu_indices(K, 1)
    both = ok[a] & ok[b]
    r = np.where(both, ratio(C[a, b], np.sqrt(var[a] * var[b])), np.nan)
    n, enough = ok.sum(0), both.any(0)
    fill = lambda x, good: np.where(good, x, np.nan)
    with np.errstate(all="ignore"):
        out["agree_mean"] = fill(np.where(both, r, 0).sum(0) / np.maximum(both.sum(0), 1), enough)
        out["agree_min"] = fill(np.where(both, r, np.inf).min(0), enough)
        out["agree_pool"] = fill(np.where(ok, pool, 0).sum(0) / np.maximum(n, 1), n > 0)
        total = np.where(ok, var, 0).sum(0) / np.maximum(n, 1)                       # variance between members over their mean variance
        mean = (np.where(both, C[a, b], 0).sum(0) * 2 + np.where(ok, var, 0).sum(0)) / np.maximum(n, 1) ** 2
        out["disagree"] = fill(1 - ratio(mean, total), enough)
    return out


def matched_history(hist, maha, exclude=None):
    """Historical r of each unit, weighted by 1 / (distance of its nearest section to the slide)^2. hist: units x genes, NaN where unknown."""
    d = np.array([maha[UID == k].min() for k in range(len(NAMES))])
    w = np.where(np.isfinite(hist), 1 / np.maximum(d[:, None], 1e-9) ** 2, 0)
    return np.where(w.sum(0) > 0, ratio((w * np.nan_to_num(hist)).sum(0), w.sum(0)), np.nan)


def history_features(h):
    """h: units x genes."""
    n, out = np.isfinite(h).sum(0), np.full((5, h.shape[1]), np.nan)
    a, b = n > 0, n > 1
    x = h[:, a]
    out[0, a], out[2, a], out[3, a], out[4, a] = np.nanmean(x, 0), np.nanmin(x, 0), np.nanquantile(x, .25, axis=0), np.nanmean(np.where(np.isfinite(x), x > .2, np.nan), 0)
    out[1, b] = np.nanstd(h[:, b], 0, ddof=1)
    return dict(zip(FAMILIES["stability"], out))


def coverage_features(stats, mask):
    """stats: dict of sections x genes arrays (NaN where not measured), HEST only. Unit means, then the mean over units."""
    have = np.stack([mask[:, UID == k].any(1) for k in range(len(NAMES))])                          # units x genes
    out = dict(n_units=np.log1p(have.sum(0)), n_sections=np.log1p(mask.sum(1)), n_cells=np.log1p(mask @ stats["cells"]))
    for f in FAMILIES["coverage"][3:]:
        x = np.where(mask.T, stats[f], np.nan)
        u = np.stack([np.where(have[k], np.nansum(x[UID == k], 0) / np.maximum(np.isfinite(x[UID == k]).sum(0), 1), 0) for k in range(len(NAMES))])
        out[f] = u.sum(0) / np.maximum(have.sum(0), 1)
    return out
