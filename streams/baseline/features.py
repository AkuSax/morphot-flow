"""Composition features from predicted nuclei (cells.npy) and spot coordinates only."""
import numpy as np
from scipy.spatial import cKDTree

from core.eval import zscore

from .config import COUNT_COLS, DENSITY_COLS, FRACTION_COLS, RADII_UM, RFF_DIM, SEED


def smooth_fractions(xy, frac, radii=RADII_UM):
    """Mean of neighbouring spot fractions within each radius, self included."""
    n = len(xy)
    tree = cKDTree(xy)
    blocks = []
    for r in radii:
        nb = tree.query_ball_point(xy, r, return_sorted=False)
        lens = np.fromiter((len(a) for a in nb), dtype=np.int64, count=n)
        rows = np.repeat(np.arange(n), lens)
        cols = np.fromiter((j for a in nb for j in a), dtype=np.int64, count=int(lens.sum()))
        out = np.zeros((n, frac.shape[1]))
        np.add.at(out, rows, frac[cols])
        blocks.append(out / lens[:, None])
    return np.hstack(blocks)


def base_blocks(cells, xy):
    frac = cells[:, FRACTION_COLS].astype(np.float64)
    dens = cells[:, DENSITY_COLS].astype(np.float64)
    cnt = cells[:, COUNT_COLS].astype(np.float64)
    sm = smooth_fractions(xy, frac)
    return {
        "density": dens,
        "fractions": frac,
        "counts": cnt,
        "all28": cells.astype(np.float64),
        "smooth": sm,
        "combined": np.hstack([frac, cnt, dens, sm]),
        "fracdens": np.hstack([frac, dens]),
    }


def rff_projection(p, lengthscale):
    """Fixed random Fourier basis; depends only on input width, scale and the locked seed."""
    rng = np.random.default_rng([SEED, p, int(round(lengthscale * 100))])
    omega = rng.normal(0.0, 1.0 / lengthscale, size=(p, RFF_DIM))
    phase = rng.uniform(0.0, 2 * np.pi, size=RFF_DIM)
    return omega, phase


def rff_features(x, lengthscale):
    """Per-slide standardised input, random Fourier map, then per-slide standardisation."""
    z = zscore(x)
    omega, phase = rff_projection(z.shape[1], lengthscale)
    phi = np.sqrt(2.0 / RFF_DIM) * np.cos(z @ omega + phase)
    return zscore(phi)
