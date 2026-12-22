"""Work on the H11 data at home: 16 GB of memory, no GPU, one section at a time.

python home.py build ENCODER_FOV        sums per section (all that a ridge on whole sections needs)
python home.py check ENCODER_FOV N      recompute H11 for N sections and compare with the stored rows

The compact features are already standardized and rotated. Never pass them to ladder.load, which would rescale them.
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

import ladder as L
from ladder import F, centre, corr, halves, scale, solver, zscore

HOME = Path(__file__).resolve().parents[2] / "local/explore/h11"
X = HOME / "features/x"
IDS = sorted(p.name[:-10] for p in X.glob("*.cells.npz"))


def section(i, enc, split=True):
    """One section as ladder.load gives it, with the same count split."""
    info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
    keep = ~z["dense"]
    Y = sparse.load_npz(X / f"{i}.counts.npz")[np.flatnonzero(keep)].toarray()
    s = dict(id=i, study=info["study"], organ=info["organ"], um=z["um"][keep], genes=[str(g) for g in z["genes"]],
             patient=None if info["patient"] in ("nan", "None", "") else f"{info['study']}|{info['patient']}",
             Z=torch.tensor(np.load(HOME / f"features/{enc}/{i}.npy")[keep]).to(F), y=torch.tensor(scale(Y)))
    if split:
        B = np.random.default_rng(IDS.index(i)).binomial(Y, 0.5)
        s["B"], s["C"] = torch.tensor(scale(B)), torch.tensor(scale(Y - B))
    s["col"] = {g: j for j, g in enumerate(s["genes"])}
    return s


def build(enc):
    (HOME / "sums" / enc).mkdir(parents=True, exist_ok=True)
    for i in IDS:
        s = section(i, enc, split=False)
        z = centre(s["Z"])
        np.savez(HOME / f"sums/{enc}/{i}.npz", gram=(z.T @ z).numpy(), cross=(z.T @ zscore(s["y"].to(F))).numpy(), genes=s["genes"],
                 study=s["study"], organ=s["organ"], patient=s["patient"] or "", n=len(z))


def sums(enc):
    """Every section's sums, about 0.4 GB for one encoder."""
    out = {}
    for i in IDS:
        z = np.load(HOME / f"sums/{enc}/{i}.npz")
        out[i] = dict(gram=torch.tensor(z["gram"]), cross=torch.tensor(z["cross"]), col={str(g): j for j, g in enumerate(z["genes"])},
                      study=str(z["study"]), organ=str(z["organ"]), patient=str(z["patient"]), n=int(z["n"]))
    return out


def pooled(T, who, genes):
    """Ridge weights from whole sections `who`, each gene on the sections that measured it."""
    groups, at = {}, {g: k for k, g in enumerate(genes)}
    for g in genes:
        groups.setdefault(tuple(i for i in who if g in T[i]["col"]), []).append(g)
    W = torch.zeros(len(L.ALPHAS), 512, len(genes), dtype=F)
    for ids, gs in groups.items():
        if ids:
            W[:, :, [at[g] for g in gs]] = solver(sum(T[i]["gram"] for i in ids), sum(T[i]["cross"][:, [T[i]["col"][g] for g in gs]] for i in ids))
    return W


def check(enc, n):
    name = "H11" if enc == "uni2h_56" else f"H11_{enc}"
    rows, T = json.loads((HOME / f"runs/{name}.rows.json").read_text()), sums(enc)
    worst = {}
    for i in IDS[:: max(len(IDS) // n, 1)]:
        s = section(i, enc)
        for r in (r for r in rows if r["id"] == i):
            tr, te = halves(s, "far")[r["half"]]
            root = np.sqrt(r["rel"])
            for arm in ("within", "all_public"):
                k = r["cols"].get(arm, range(len(r["genes"])))
                genes = [r["genes"][j] for j in k]
                c = [s["col"][g] for g in genes]
                W = L.fit([(s, tr)], genes) if arm == "within" else pooled(T, [j for j in T if T[j]["study"] != s["study"]], genes)
                P = centre(s["Z"][te]) @ W
                mine = ((corr(P, s["B"][te][:, c].to(F)) + corr(P, s["C"][te][:, c].to(F))) / 2).numpy() / root[list(k)]
                d = np.abs(mine.mean(1) - np.mean(r["r"][arm], 1)).max()
                worst[arm] = max(worst.get(arm, 0), d)
        print(i, s["organ"], {a: round(float(v), 5) for a, v in worst.items()}, flush=True)
    print("largest difference in a section mean, any penalty:", {a: round(float(v), 5) for a, v in worst.items()})


if __name__ == "__main__":
    build(sys.argv[2]) if sys.argv[1] == "build" else check(sys.argv[2], int(sys.argv[3]))
