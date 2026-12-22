"""Alignment by tissue block, from the 56 um crops only. Blind to accuracy.
For each block of a 4 x 4 grid over the section with at least 200 cells: average haematoxylin crop, distance of its peak from the centre.

python qc_blocks.py DATA OUT.json [PREFIX]
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

LUT = -np.log((np.arange(256, dtype=np.float32) + 1) / 256)
HEMA = np.array([0.65, 0.70, 0.29], np.float32)
UM = 0.25


def peak(m):
    """Offset of the darkest spot within 20 um of the centre, and its height over the median."""
    m = gaussian_filter(m, 3)
    c = m[32:192, 32:192]
    y, x = np.unravel_index(c.argmax(), c.shape)
    return float(np.hypot(x - 79.5, y - 79.5) * UM), float((c.max() - np.median(m)) / np.median(m)), [float((x - 79.5) * UM), float((y - 79.5) * UM)]


def one(p):
    i = p.stem
    z = np.load(p.parent / f"{i}.cells.npz")
    a, keep, um = np.load(p.parent / f"{i}.56.npy", mmap_mode="r"), np.flatnonzero(~z["dense"]), z["um"]
    q = np.stack([np.searchsorted(np.quantile(um[keep, k], [.25, .5, .75]), um[keep, k]) for k in (0, 1)], 1)
    block, sums, n = q[:, 0] * 4 + q[:, 1], np.zeros((16, 224, 224)), np.zeros(16)
    for k in range(0, len(keep), 200):
        h = LUT[a[keep[k]:keep[min(k + 200, len(keep)) - 1] + 1]] @ HEMA
        h = h[keep[k:k + 200] - keep[k]]
        for b in np.unique(block[k:k + 200]):
            w = block[k:k + 200] == b
            sums[b] += h[w].sum(0)
            n[b] += w.sum()
    use = n >= 200
    off = [peak(sums[b] / n[b])[0] for b in np.flatnonzero(use)]
    g = peak(sums.sum(0) / n.sum())
    return dict(id=i, offset=g[0], contrast=g[1], shift=g[2], blocks=len(off), block_median=float(np.median(off)) if off else None,
                block_bad=float(np.mean(np.array(off) > 5)) if off else None, cells=int(n.sum()))


if __name__ == "__main__":
    P = [p for p in sorted(Path(sys.argv[1]).glob("*.done")) if p.stem.startswith(sys.argv[3] if len(sys.argv) > 3 else "")]
    with ProcessPoolExecutor(12) as ex:
        R = list(ex.map(one, P))
    Path(sys.argv[2]).write_text(json.dumps(R))
    for r in R:
        print({k: round(v, 2) if isinstance(v, float) else v for k, v in r.items()}, flush=True)
