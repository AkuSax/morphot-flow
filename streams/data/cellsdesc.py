"""Nuclear descriptors per spot (28 columns), re-derived from CellViT polygons.

This mirrors the pilot formulas in pilot/audit_bowel.py. Coordinates are full-resolution
pixels; areas and distances are converted with px_um. Radii are 35 and 150 micrometres.
Rows with no nuclei inside a radius are all zeros, so use column 10 (or 24) to detect them.
"""
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

CLASSES = ["Neoplastic", "Inflammatory", "Connective", "Epithelial", "Dead"]
COLUMNS = (
    [f"r35_count_log1p_{c}" for c in CLASSES] + [f"r35_fraction_{c}" for c in CLASSES]
    + ["r35_total_log1p", "r35_area_mean_um2", "r35_area_std_um2", "r35_circularity_mean"]
    + [f"r150_count_log1p_{c}" for c in CLASSES] + [f"r150_fraction_{c}" for c in CLASSES]
    + ["r150_total_log1p", "r150_area_mean_um2", "r150_area_std_um2", "r150_circularity_mean"]
)
assert len(COLUMNS) == 28


def polygon_stats(geometry, px_um):
    """Return centroid (pixels), area (um^2) and perimeter (um) for WKB single-ring polygons."""
    lens = np.array([len(g) for g in geometry])
    out = np.empty((len(geometry), 4))
    for length in np.unique(lens):
        which = np.flatnonzero(lens == length)
        if (length - 13) % 16:
            raise ValueError("unexpected polygon byte length %d" % length)
        n = (length - 13) // 16
        buf = b"".join(geometry[j] for j in which)
        a = np.ndarray((len(which), n, 2), buffer=buf, offset=13, strides=(length, 16, 8), dtype="<f8")
        x, y = a.transpose(2, 0, 1)
        out[which, 0:2] = a.mean(axis=1)
        out[which, 2] = abs((x[:, :-1] * y[:, 1:] - x[:, 1:] * y[:, :-1]).sum(1)) * 0.5 * px_um ** 2
        out[which, 3] = np.hypot(np.diff(x), np.diff(y)).sum(1) * px_um
    return out


def descriptors(parquet_path, xy_px, px_um, radii=(35.0, 150.0), batch=30000):
    """Return an (N, 28) float32 array aligned with xy_px rows."""
    xy_px = np.asarray(xy_px, dtype=float)
    cent, codes = [], []
    pf = pq.ParquetFile(parquet_path)
    for part in pf.iter_batches(batch, columns=["geometry", "class"]):
        geom = part.column(0).to_pylist()
        cls = pd.Categorical(part.column(1).to_pylist(), categories=CLASSES).codes
        if (cls < 0).any():
            raise ValueError("unknown nuclear class label")
        cent.append(polygon_stats(geom, px_um))
        codes.append(cls)
    pts = np.vstack(cent)
    codes = np.concatenate(codes)
    tree = cKDTree(pts[:, :2])
    area = pts[:, 2]
    circ = np.clip(4 * np.pi * area / (pts[:, 3] ** 2 + 1e-6), 0, 1.5)
    X = np.zeros((len(xy_px), 28), "f")
    for off, r in zip((0, 14), radii):
        for j, idx in enumerate(tree.query_ball_point(xy_px, r / px_um)):
            if not idx:
                continue
            c = np.bincount(codes[idx], minlength=len(CLASSES))
            k = len(idx)
            X[j, off:off + 14] = [*np.log1p(c), *(c / k), np.log1p(k),
                                  area[idx].mean(), area[idx].std(), circ[idx].mean()]
    return X
