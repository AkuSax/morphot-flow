"""python qc.py DIR : image / count QC per section from units.npz and nuclei.npz downloaded into DIR/<sid>/. Writes qc.json."""
import json
import sys
from pathlib import Path

import numpy as np

r = lambda a, b: None if np.std(a) == 0 or np.std(b) == 0 else float(np.corrcoef(a, b)[0, 1])
out = {}
for d in sorted(Path(sys.argv[1]).iterdir()):
    if not (d / "nuclei.npz").exists():
        continue
    u, n = np.load(d / "units.npz"), np.load(d / "nuclei.npz")
    L = np.log1p(u["T"])
    out[d.name] = {"n_units": int(len(L)), "median_total_rna": float(np.median(u["T"])), "median_nuclei": float(np.median(n["N"])),
                   "frac_zero_nuclei": float((n["N"] == 0).mean()), "r_logN_logT": r(np.log1p(n["N"]), L), "r_od_logT": r(n["od"], L),
                   "r_tissue_fraction_logT": r(u["tf"], L)}
(Path(__file__).parent / "qc.json").write_text(json.dumps(out, indent=1))
print(len(out))
