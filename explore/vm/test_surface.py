"""The home scorer against plain NumPy, and the surface against the stored GPU rows of H15. Shows no accuracy, only differences."""
import json
import sys

import numpy as np
import torch

import home
import surface

rng = np.random.default_rng(1)
Z, W = rng.normal(size=(500, 20)) * np.linspace(3, .2, 20), rng.normal(size=(8, 20, 7))
sig = Z @ rng.normal(size=(20, 7))
B, C = sig + 6 * rng.normal(size=sig.shape), sig + 6 * rng.normal(size=sig.shape)
mine = surface.Scorer(*(torch.tensor(v) for v in (Z, B, C)))(torch.tensor(W)).numpy()
for a in range(8):
    for g in range(7):
        p = Z @ W[a, :, g]
        r = (np.corrcoef(p, B[:, g])[0, 1] + np.corrcoef(p, C[:, g])[0, 1]) / 2 / np.sqrt(np.corrcoef(B[:, g], C[:, g])[0, 1])
        assert abs(r - mine[a, g]) < 1e-10, (a, g, r, mine[a, g])
print("scorer equals NumPy")
if len(sys.argv) > 1:
    old = {(r["id"], r["half"]): r["r"] for r in json.loads((home.HOME / "runs/H15.rows.json").read_text())}
    new = json.loads(open(sys.argv[1]).read())
    names = {f"K{k}|n0": f"studies_{k}" for k in (1, 2, 4, 8, 16, "all")} | {f"Kall|n{q}": f"local_{q}" for q in (100, 300, 1000)} | {"within": "within"}
    for a, b in names.items():
        print(a, "largest difference from the GPU run", round(max(np.abs(np.array(r["r"][a]) - old[r["id"], r["half"]][b]).max() for r in new), 5), len(new))
