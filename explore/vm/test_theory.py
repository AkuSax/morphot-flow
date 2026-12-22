"""theory.components on simulated studies whose variance parts are known, with noisy targets. python test_theory.py"""
import numpy as np

import theory as T

rng, D, G, U = np.random.default_rng(0), 30, 400, 14
l = 20.0 * np.arange(1, D + 1) ** -1.0
unit = np.ones(D) / l.sum()
part = dict(a=.15, t=.08, g=.05, p=.06)
draw = lambda k: rng.normal(size=(D, G)) * np.sqrt(part[k] * unit)[:, None]
rel_full, genes = .6, [f"g{k}" for k in range(G)]                 # share of the full-count variance that is real


def cells(b, n):
    z = rng.normal(size=(n, D)) * np.sqrt(l)
    s = (l[:, None] * b ** 2).sum(0)
    y = z @ b + rng.normal(size=(n, G)) * np.sqrt(np.maximum(1 - s, .05))
    y = np.sqrt(rel_full) * y + np.sqrt(1 - rel_full) * rng.normal(size=y.shape)
    return z, y


def c(z, y):
    z, y = z - z.mean(0), (y - y.mean(0)) / y.std(0)
    return z.T @ y / len(z)


a, P, rows = draw("a"), {}, []
for u in range(U):
    slide, d = a + draw("t"), dict(genes=genes, col={g: k for k, g in enumerate(genes)}, study=f"s{u}", patient="", organ="x", n=8000)
    H = []
    for h in (0, 1):
        reg = slide + draw("g")
        z, y = cells(reg, 4000)
        H.append((z, y))
        d[f"half{h}"], d[f"a{h}"], d[f"b{h}"], d[f"n{h}"] = c(z, y), c(z[:2000], y[:2000]), c(z[2000:], y[2000:]), 4000
        pz, py = cells(reg + draw("p"), 2000)
        d[f"p{h}"], d[f"q{h}"] = c(pz[:1000], py[:1000]), c(pz[1000:], py[1000:])
        d[f"rel{h}"] = np.full(G, rel_full / (2 - rel_full))       # half counts against half counts
    z, y = np.concatenate([H[0][0], H[1][0]]), np.concatenate([H[0][1], H[1][1]])
    d["all"], d["cov"] = c(z, y), np.cov(z.T)
    P[f"i{u}"] = d
    rows += [dict(id=f"i{u}", half=h, genes=genes) for h in (0, 1)]
got_l, groups = T.components(P, rows, [f"s{u}" for u in range(U)])
got = {k: np.mean([g[k] for g in groups], 0) for k in T.KEYS}
v = {k: part[k] * unit * l ** 2 for k in part}
r = rel_full
truth = dict(PD=r * v["a"], PL=r * v["a"], PT=np.sqrt(r) * v["a"], LL=r * (v["a"] + v["t"] + v["g"]), LT=np.sqrt(r) * (v["a"] + v["t"]),
             CC=r * (v["a"] + v["t"] + v["g"] + v["p"]), PQ=r * (v["a"] + v["t"] + v["g"] / 2))
print("variances", np.abs(got_l / l - 1).max().round(3))
for k in T.KEYS:                                                    # sums over directions, in units of explained variance
    print(k, "found", round(float((got[k] / got_l).sum()), 4), "true", round(float((truth[k] / l).sum()), 4))
