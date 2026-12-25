"""Linear sensitivities, raw and CP100.  python vm_sens.py    writes /ssd/p1/sens.json
all: every spot;  rna_spots: only spots with at least one transcript;  D = count: log(1 + H&E nuclei count);  D = joint: H&E fraction, H&E count, mean stain and cell count together."""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import sparse

import decomp as D
from vm_eval import O, predictors


def one(i):
    q, X = np.load(O / f"spots/{i}.npz"), sparse.load_npz(O / f"spots/{i}.counts.npz").tocsc()
    at = {str(g): k for k, g in enumerate(q["genes"])}
    genes = [str(g) for g in np.load(O / f"ridge/{i}.npz")["genes"]]
    C, tot = X[:, [at[g] for g in genes]].toarray().astype(float), q["total"].astype(float)
    _, P, R = predictors(i, q, np.log1p(tot[:, None] - C))
    n, c = np.log1p(q["nuc_count"]), np.log1p(q["n_cells"])
    out = {}
    for h, (_, te0) in enumerate(D.far_halves(q["um"])):
        for w in ("all", "rna_spots"):
            te = te0 if w == "all" else te0[tot[te0] > 0]
            if len(te0) < 50 or len(te) < 50:
                continue
            for t in ("raw", "cp"):
                Y = D.raw_target(C[te]) if t == "raw" else D.cp100_target(C[te], tot[te])
                for a in ("molf", "public", "within", "hne_density", "hne_count", "cell_count"):
                    p = (P[a] if a in P else R[f"{a}_{t}"])[te]
                    k = lambda s: f"{w}|{t}|{a}|{s}"
                    v = {"shuf": D.shuffled(p, Y).mean()}
                    for d, x in dict(cells=c[te], count=n[te], joint=np.c_[q["nuc_frac"], n, q["h_mean"], c][te]).items():
                        s = D.split_linear(p, Y, x)
                        v |= {"r": s["r"].mean(), f"{d}_shared": s["shared"].mean(), f"{d}_residual": s["residual"].mean()}
                    out |= {f"{h}|{k(s)}": float(x) for s, x in v.items()}
    return i, out


if __name__ == "__main__":
    ids = sorted(p.stem for p in (O / "ridge").glob("*.npz"))
    with ProcessPoolExecutor(6) as ex:
        (O / "sens.json").write_text(json.dumps(dict(ex.map(one, ids))))
    print("SENS", len(ids))
