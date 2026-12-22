"""Alignment check from averaged crops: a dark centred spot means RNA nuclei sit on H&E nuclei."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

for p in sorted(Path(sys.argv[1]).glob("*.done")):
    z = np.load(p.parent / f"{p.stem}.cells.npz")
    h = gaussian_filter(z["mean_h"], 3)
    c = h[144:304, 144:304]                              # search within 20 um of the centre
    y, x = np.unravel_index(c.argmax(), c.shape)
    off = np.hypot(x - 80, y - 80) * 0.25
    bg = np.median(h)
    r = json.loads((p.parent / f"{p.stem}.json").read_text())
    print(p.stem, r["organ"], "offset_um", round(off, 2), "peak_over_background", round((c.max() - bg) / bg, 3), "cells", r["n_cells"], "genes", r["genes"], "counts", r["median_counts"], flush=True)
