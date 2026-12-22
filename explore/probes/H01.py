"""H01 probe: is H&E-to-RNA short of its ceiling because of too few cells, too few donors, or neither?

python -B -m explore.probes.H01 [RUN]
"""
import json
import sys

import numpy as np

from explore import data
from explore.swarm import RESULTS
from phase2.s10 import core

DONORS, CELLS, SEEDS, N_GENES, N_PC = (2, 4, 8), (188, 375, 750, 1500), 3, 100, 512


def main(run):
    D = [data.load(c, run) for c in data.POOL]
    for d in D:
        d["full"] = data.scale(d["Y"][d["idx"]])
        d["B"], d["C"] = (data.scale(h[d["idx"]]) for h in data.halves(d["Y"]))
        d["det"] = (d["Y"] > 0).mean(0)
    curve = np.zeros((len(D), len(DONORS), len(CELLS)))
    ceiling, null = np.zeros(len(D)), np.zeros(len(D))
    for t, test in enumerate(D):
        tr = [d for i, d in enumerate(D) if i != t]
        genes = np.argsort(-np.mean([d["det"] for d in tr], 0))[:N_GENES]
        X = np.concatenate([d["X"] for d in tr])          # images are free, so the PCA uses all of them
        m, s = X.mean(0), X.std(0) + 1e-6
        w, V = np.linalg.eigh(np.cov(((X - m) / s).T))
        V = V[:, ::-1][:, :N_PC]
        Z = [((d["X"] - m) / s @ V).astype(np.float32) for d in tr]
        Zt = ((test["X"] - m) / s @ V).astype(np.float32)
        B, C = test["B"][:, genes], test["C"][:, genes]
        rel = core.corr(B, C)                              # split-half reliability per gene
        ok = rel >= 0.05
        # correlation with noise-free truth = mean half correlation / sqrt(split-half reliability)
        root = np.sqrt(rel[ok])
        fit = lambda P: float((((core.corr(P, B) + core.corr(P, C)) / 2)[ok] / root).mean())
        ceiling[t] = np.sqrt(2 * rel[ok] / (1 + rel[ok])).mean()
        rng = np.random.default_rng(t)
        for a, nd in enumerate(DONORS):
            for b, nc in enumerate(CELLS):
                r = []
                for _ in range(1 if (nd, nc) == (8, 1500) else SEEDS):
                    who = rng.choice(len(tr), nd, replace=False)
                    sub = [rng.choice(len(Z[j]), min(nc, len(Z[j])), replace=False) for j in who]
                    W = core.ridge([Z[j][q] for j, q in zip(who, sub)],
                                   [tr[j]["full"][q][:, genes] for j, q in zip(who, sub)])
                    r.append(fit(Zt @ W))
                curve[t, a, b] = np.mean(r)
        W = core.ridge(Z, [d["full"][rng.permutation(len(d["full"]))][:, genes] for d in tr])
        null[t] = fit(Zt @ W)
        print(test["code"], "full", round(curve[t, -1, -1], 3), "null", round(null[t], 3), flush=True)
    cells = data.donor_ci(curve[:, 2, 3] - curve[:, 2, 2])            # 750 to 1500 cells, 8 donors
    donors = data.donor_ci(curve[:, 2, 1] - curve[:, 0, 3])           # 8 x 375 against 2 x 1500 cells
    full = data.donor_ci(curve[:, 2, 3])
    out = dict(
        metrics=dict(
            true_r=full["mean"], true_r_hi=full["hi"],
            last_doubling_gain=cells["mean"], last_doubling_donors_up=cells["above"],
            spread_gain=donors["mean"], spread_gain_lo=donors["lo"], spread_donors_up=donors["above"],
            permuted_r=float(null.mean())),
        curve={str(nd): dict(zip(map(str, CELLS), curve[:, a].mean(0).round(4).tolist())) for a, nd in enumerate(DONORS)},
        per_donor=dict(zip(data.POOL, curve[:, 2, 3].round(4).tolist())),
        measurement_ceiling=float(ceiling.mean()), last_doubling=cells, spread=donors,
        notes="Frozen Phikon, ridge, 100 most detected genes, noise-corrected r. Exploration donors only.")
    (RESULTS / f"{run}.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out["metrics"], indent=1), json.dumps(out["curve"]))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "H01")
