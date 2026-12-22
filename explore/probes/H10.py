"""H10 probe: same-section training against other-donor training at equal cell counts.

python -B -m explore.probes.H10 [RUN]
"""
import json
import sys

import numpy as np
from scipy.spatial import cKDTree

from explore import data
from explore.swarm import RESULTS
from phase2.s10 import core

BLOCK, BUFFER, SEEDS = 300.0, 50.0, 3


def oracle(Ztr, Ytr, Zte, B, C, root):
    """Best noise-corrected r over the penalty grid. Each arm gets the same favour."""
    A = sum(core.centre(z).T @ core.centre(z) for z in Ztr)
    c = sum(core.centre(z).T @ core.centre(y) for z, y in zip(Ztr, Ytr))
    w, U = np.linalg.eigh(A)
    Uc, ZU = U.T @ c, Zte @ U
    out = []
    for a in core.ALPHAS:
        P = ZU @ (Uc / (np.maximum(w, 0) + a)[:, None])
        out.append(float(((core.corr(P, B) + core.corr(P, C)) / 2 / root).mean()))
    return max(out)


def main(run):
    D = [data.load(c, run) for c in data.POOL]
    X = np.concatenate([d["X"] for d in D])
    m, s = X.mean(0), X.std(0) + 1e-6
    V = np.linalg.eigh(np.cov(((X - m) / s).T))[1][:, ::-1][:, :512]
    for d in D:
        d["Z"] = (d["X"] - m) / s @ V
        d["full"] = data.scale(d["Y"][d["idx"]]).astype(float)
        d["B"], d["C"] = (data.scale(h[d["idx"]]) for h in data.halves(d["Y"]))
        d["det"], d["p"] = (d["Y"] > 0).mean(0), d["xy"][d["idx"]]
    rows = {}
    for t, d in enumerate(D):
        others = [o for i, o in enumerate(D) if i != t]
        genes = np.argsort(-np.mean([o["det"] for o in others], 0))[:100]
        rel = core.corr(d["B"][:, genes], d["C"][:, genes])
        genes, root = genes[rel >= 0.05], np.sqrt(rel[rel >= 0.05])
        half = np.floor(d["p"] / BLOCK).astype(int).sum(1) % 2
        res = {k: [] for k in ("within", "cross_equal", "cross_full", "permuted")}
        n_tr = []
        for side in (0, 1):
            tr = np.flatnonzero(half == side)
            te = np.flatnonzero(half != side)
            te = te[cKDTree(d["p"][tr]).query(d["p"][te])[0] > BUFFER]
            Zte, B, C = d["Z"][te], d["B"][te][:, genes], d["C"][te][:, genes]
            n_tr.append((len(tr), len(te)))
            fit = lambda Z, Y: oracle(Z, Y, Zte, B, C, root)
            res["within"].append(fit([d["Z"][tr]], [d["full"][tr][:, genes]]))
            res["cross_full"].append(fit([o["Z"] for o in others], [o["full"][:, genes] for o in others]))
            for k in range(SEEDS):
                rng = np.random.default_rng((t, side, k))
                q = [rng.choice(len(o["Z"]), len(tr) // 8, replace=False) for o in others]
                res["cross_equal"].append(fit([o["Z"][i] for o, i in zip(others, q)],
                                              [o["full"][i][:, genes] for o, i in zip(others, q)]))
                res["permuted"].append(fit([d["Z"][tr]], [d["full"][rng.permutation(tr)][:, genes]]))
        rows[d["code"]] = {k: float(np.mean(v)) for k, v in res.items()}
        print(d["code"], n_tr, {k: round(v, 3) for k, v in rows[d["code"]].items()}, flush=True)
    a = {k: np.array([r[k] for r in rows.values()]) for k in ("within", "cross_equal", "cross_full", "permuted")}
    out = dict(metrics=dict(within_over_cross_equal=float(a["within"].mean() / a["cross_equal"].mean()),
                            donors_up_equal=int((a["within"] > a["cross_equal"]).sum()),
                            permuted_r=float(a["permuted"].mean()),
                            within_minus_cross_full=float((a["within"] - a["cross_full"]).mean()),
                            donors_up_full=int((a["within"] > a["cross_full"]).sum())),
               means={k: data.donor_ci(v) for k, v in a.items()}, rows=rows,
               notes="Oracle penalty in all arms, so permuted r is biased up. Exploration donors only.")
    (RESULTS / f"{run}.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out["metrics"], indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "H10")
