"""Per-donor plot for the descriptive cohorts (PROTOCOL: B-HD and H get estimates and per-donor plots only)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import analyze as A

_, data = A.load()
fig, axes = plt.subplots(2, 4, figsize=(12, 6), sharey="col")
for row, cohort in enumerate(("B-HD", "H")):
    sids = A.members(data, cohort)
    values = A.hypothesis_values(data, sids)
    for col, h in enumerate(("H1", "H2", "H3", "H4")):
        v = values[h]
        v = v[0] if isinstance(v, tuple) else v
        ax = axes[row, col]
        ax.plot(range(len(v)), list(v.values()), "o")
        ax.axhline(0, color="grey", lw=0.8)
        ax.set_xticks(range(len(v)), list(v), fontsize=8)
        ax.set_xlim(-0.5, len(v) - 0.5)
        ax.set_title(f"{cohort} {h}")
fig.tight_layout()
fig.savefig(Path(__file__).parent / "descriptive_donors.png", dpi=150)
