"""python preview.py ID ...    maps of the exported cells in 200 um bins, one color scale per gene. Only a check for Phase C, not the figure."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
COL = dict(truth="Measured", public="Public zero-shot", random="Random 4 regions", vopt="V-optimal 4 regions", reference="In-section reference")
for i in sys.argv[1:]:
    d, r = pd.read_csv(HERE / f"showcase/{i}.csv.gz"), json.loads((HERE / f"showcase/{i}.json").read_text())
    genes = list(r["genes"])
    d = d[d.test_half >= 0]
    key = [np.floor(d.x_um / 200), np.floor(d.y_um / 200)]
    m = d.groupby(key)[[f"{g}_{k}" for g in genes for k in COL]].mean()[d.groupby(key).size() >= 3]
    x, y = (m.index.get_level_values(k) for k in (0, 1))
    fig, ax = plt.subplots(len(genes), len(COL), figsize=(3 * len(COL), 3 * len(genes)), squeeze=False)
    for a, g in enumerate(genes):
        lo, hi = np.percentile(m[f"{g}_truth"], [2, 98])
        for b, (k, name) in enumerate(COL.items()):
            p = ax[a, b].scatter(x, -y, c=m[f"{g}_{k}"], s=2500 / max(np.ptp(x), np.ptp(y)) ** 1.3, marker="s", vmin=lo, vmax=hi, cmap="viridis")
            ax[a, b].set(aspect="equal", xticks=[], yticks=[], title=name if a == 0 else "", ylabel=g if b == 0 else "")
        fig.colorbar(p, ax=ax[a], fraction=.01, label="z-score")
    fig.suptitle(f"{i} {r['organ']} ({r['role']})")
    fig.savefig(HERE / f"showcase/{i}_preview.png", dpi=80, bbox_inches="tight")
    plt.close(fig)
