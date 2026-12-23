"""near.py against plain NumPy on one section. python test_near.py ID ROWS.json (prints differences only)"""
import json
import sys

import numpy as np
from scipy.spatial.distance import cdist

import confirm
import home
import ladder as L

i, rows = sys.argv[1], json.load(open(sys.argv[2]))
s, T = confirm.new_section(i) if i.startswith("N") and not i.startswith("NCBI") else home.section(i, "uni2h_56"), home.sums("uni2h_56")
um, Z, y, B, C = s["um"], s["Z"].numpy(), s["y"].numpy().astype(float), s["B"].numpy().astype(float), s["C"].numpy().astype(float)
for r in (r for r in rows if r["id"] == i):
    ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
    cut = np.median(um[:, ax])
    lo, hi = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
    tr, te = (lo, hi) if r["half"] == 0 else (hi, lo)
    pub = [t for t in T.values() if t["study"] != s["study"]]
    rel = np.array([np.corrcoef(B[te, g], C[te, g])[0, 1] if B[te, g].std() * C[te, g].std() > 0 else 0 for g in range(B.shape[1])])
    good = [g for g in range(len(rel)) if rel[g] >= .1 and any(s["genes"][g] in t["col"] for t in pub)]
    z = Z[tr] - Z[tr].mean(0)
    v = (y[tr] - y[tr].mean(0)) / np.maximum(y[tr].std(0), 1e-6)
    d = np.concatenate([cdist(um[te[k:k + 500]], um[tr]).min(1) for k in range(0, len(te), 500)])
    diff, n = 0, 0
    for a in (0, 3, 5):                                  # three of the penalties
        W1 = np.linalg.solve(z.T @ z + L.ALPHAS[a] * np.eye(512), z.T @ v[:, good])
        W0 = np.zeros_like(W1)
        for k, g in enumerate(good):
            ts = [t for t in pub if s["genes"][g] in t["col"]]
            key = tuple(id(t) for t in ts)
            if key not in (seen := globals().setdefault("seen", {})):
                seen[key] = sum(t["gram"].numpy() for t in ts)
            W0[:, k] = np.linalg.solve(seen[key] + L.ALPHAS[a] * np.eye(512), sum(t["cross"][:, t["col"][s["genes"][g]]].numpy() for t in ts))
        for b, (x, w) in {"": (0, 9e9), "|0-500": (0, 500), "|1000-2000": (1000, 2000), "|1000+": (1000, 9e9)}.items():
            q = te[(d >= x) & (d < w)]
            for name, W in (("within", W1), ("all_public", W0)):
                if name + b in r["r"]:
                    P = Z[q] @ W
                    cc = lambda u, v: np.corrcoef(u, v)[0, 1] if u.std() * v.std() > 0 else 0.   # as ladder.corr
                    m = np.mean([(cc(P[:, k], B[q, g]) + cc(P[:, k], C[q, g])) / 2 / np.sqrt(rel[g]) for k, g in enumerate(good)])
                    n += 1
                    diff = max(diff, abs(m - r["r"][name + b][a])) if np.isfinite(m) else np.inf
    print(i, "half", r["half"], "genes", len(good), n, "numbers, largest difference", f"{diff:.1e}", flush=True)
