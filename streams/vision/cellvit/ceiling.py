"""End-to-end check without any image or model: redraw HEST's own outlines as perfect network output, then
run the retest's tiling, watershed, cleaning and scoring. Reports the best agreement the pipeline allows.

    python -m streams.vision.cellvit.ceiling SLIDE
"""
import json
import sys
from pathlib import Path

import numpy as np

from streams.vision.cellvit import retest as rt, step0 as s0


def main(slide):
    import cv2
    import pyarrow.parquet as pq
    from tools.project import path_for
    p = next(path_for("MORPH_HEST").rglob(f"{slide}_cellvit_seg.parquet")); g = rt.SCANS[slide]["step"] / 32
    inv = {v: k for k, v in s0.TYPES.items()}; P, K = [], []
    for b in pq.ParquetFile(p).iter_batches(30000, columns=["geometry", "class"]):
        P += [np.rint(np.frombuffer(x, offset=13, dtype="<f8").reshape(-1, 2) / g).astype(int) for x in b.column(0).to_pylist()]
        K += [inv[k] for k in b.column(1).to_pylist()]
    lo, hi = np.array([v.min(0) for v in P]), np.array([v.max(0) for v in P]); run = rt.LOCAL / "test" / f"ceiling_{slide}_0"
    run.mkdir(parents=True, exist_ok=True)
    for c, r in rt.needed_tiles(slide):
        o = np.array([960 * c - 32, 960 * r - 32]); ty, nb = np.zeros((2, 1024, 1024), np.uint8); hv = np.zeros((2, 1024, 1024), "f4")
        for i in np.flatnonzero(((hi >= o) & (lo < o + 1024)).all(1)):
            m = np.zeros((1024, 1024), np.uint8); cv2.fillPoly(m, [(P[i] - o).astype(np.int32)], 1); y, x = np.nonzero(m)
            if len(y) < 3:
                continue
            ty[y, x] = K[i]; nb[y, x] = 1
            for ch, q in ((0, x), (1, y)):
                d = q - q.mean(); hv[ch, y, x] = np.where(d < 0, d / max(-d.min(), 1e-6), d / max(d.max(), 1e-6))
        np.savez_compressed(run / f"{slide}_c{c}_r{r}.npz", type=ty, binary=nb, hv=hv)
    a = rt.score(slide, run); print(slide, {k: round(a[k], 3) for k in ("precision", "recall", "f1", "class_agreement")}, "nuclei", a["nuclei_hest"])
    return a


if __name__ == "__main__":
    main(sys.argv[1])
