"""W6: the main numbers when the RNA target, the genes or the pooling change. HEST, merged units (10x datasets of one organ are one study).

python robust.py run OUT.json [VARIANT ...]     all variants by default
python robust.py test ID                        one variant against plain NumPy

base      whole-cell counts per 100 of all measured genes, log1p
nuclear   the same with transcripts over the nucleus only
raw       log1p of counts, no division by the cell total
shared    cell total over the genes that at least 40 of the 60 sections measured, so that panels are comparable
trainrel  genes chosen, and noise corrected, by the reliability in the training half instead of the test half
balanced  every public study gets the same weight
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

import home
import ladder as L
from ladder import F, centre, corr, halves, solver, zscore
from stats import summary, units

VARIANTS, START, DRAWS = ("base", "nuclear", "raw", "shared", "trainrel", "balanced"), 5, 5
SHARED = 40


def counts(i, kind):
    z = np.load(home.X / f"{i}.cells.npz")
    name = "nuc" if kind == "nuclear" else "counts"
    return sparse.load_npz(home.X / f"{i}.{name}.npz")[np.flatnonzero(~z["dense"])].toarray()


def common():
    n = {}
    for i in home.IDS:
        for g in np.load(home.X / f"{i}.cells.npz")["genes"]:
            n[str(g)] = n.get(str(g), 0) + 1
    return {g for g, k in n.items() if k >= SHARED}


def target(Y, genes, kind, keep):
    if kind == "raw":
        return np.log1p(Y).astype(np.float32)
    if kind == "shared":
        t = Y[:, [g in keep for g in genes]].sum(1, keepdims=True)
        return np.log1p(100 * Y / np.maximum(t, 1)).astype(np.float32)
    return L.scale(Y)


def load(a):
    """Section with this target, its split halves, and its sums for the public pool."""
    i, kind, keep = a
    torch.set_num_threads(2)
    s = home.section(i, "uni2h_56", split=False)
    Y = counts(i, kind)
    B = np.random.default_rng(home.IDS.index(i)).binomial(Y, 0.5)
    s["y"], s["B"], s["C"] = (torch.tensor(target(v, s["genes"], kind, keep)) for v in (Y, B, Y - B))
    z = centre(s["Z"])
    return s, dict(gram=z.T @ z, cross=z.T @ zscore(s["y"].to(F)), col=s["col"], study=s["study"], organ=s["organ"], n=len(z))


_G = {}                                                 # sections and sums of the current variant, inherited by forked workers


def one(a):
    s, T, U, kind = a if len(a) == 4 else (_G["S"][a[0]], _G["T"], _G["U"], _G["kind"])
    torch.set_num_threads(2)
    i, rows = s["id"], []
    pool = {j: t for j, t in T.items() if U[j] != U[i]}
    if kind == "balanced":
        from baselines import balanced
        pool = balanced(pool, list(pool))
    measured = {g for t in pool.values() for g in t["col"]}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        ref = tr if kind == "trainrel" else te
        rel = corr(s["B"][ref].to(F), s["C"][ref].to(F))
        good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
        if len(good) < L.MIN_GENES:
            continue
        col = [s["col"][g] for g in good]
        rt, Z, y = rel[col].sqrt(), centre(s["Z"][te]), s["y"][:, col].to(F)
        B, C = s["B"][te][:, col].to(F), s["C"][te][:, col].to(F)
        score = lambda W: ((corr(Z @ W, B) + corr(Z @ W, C)) / 2 / rt).mean(1).tolist()
        W0 = home.pooled(pool, list(pool), good)
        r, got, rng = {"within": score(L.fit([(s, tr)], good)), "all_public": score(W0)}, [], np.random.default_rng([home.IDS.index(i), h])
        for _ in range(DRAWS):
            p = rng.permutation(tr)[:300]
            z = centre(s["Z"][p])
            got.append(score(W0[START] + solver(z.T @ z, z.T @ (zscore(y[p]) - z @ W0[START]))))
        r["adapted_300"] = np.mean(got, 0).tolist()
        rows.append(dict(id=i, unit=U[i], patient=s["patient"] or i, half=h, n_genes=len(good), rel=float(rel[col].median()), r=r))
    return rows


def table(rows):
    out = {}
    for a in ("within", "all_public", "adapted_300"):
        tree = {}
        for x in rows:
            best = int(np.mean([q["r"][a] for q in rows if q["unit"] != x["unit"]], 0).argmax())
            tree.setdefault(x["unit"], {}).setdefault(x["patient"], {}).setdefault(x["id"], []).append(x["r"][a][best])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    out["diag"] = out["alone_300"] = out["all_public"]                                 # not part of this check
    return out


def run(out, kinds):
    keep, res = common(), json.loads(Path(out).read_text()) if Path(out).exists() else {}
    from concurrent.futures import ThreadPoolExecutor
    for kind in kinds:
        with ThreadPoolExecutor(12) as ex:
            got = list(ex.map(load, [(i, kind, keep) for i in home.IDS]))
        T = {s["id"]: t for s, t in got}
        _G.update(S={s["id"]: s for s, _ in got}, T=T, U=units(T), kind=kind)
        with ProcessPoolExecutor(min(30, os.cpu_count() // 2)) as ex:
            rows = sum(ex.map(one, [(i,) for i in home.IDS]), [])
            t = table(rows)
            m = {k: v for k, v in summary(t).items() if k in ("ratio", "gap", "closes_300", "wins_300")}
            res[kind] = dict(m, r={a: float(np.mean(list(t[a].values()))) for a in ("within", "all_public", "adapted_300")}, units=len(t["within"]), sections=len({x["id"] for x in rows}),
                             median_genes=float(np.median([x["n_genes"] for x in rows])), by_unit=t, shared_genes=len(keep))
            Path(out).write_text(json.dumps(res, indent=1))
            print(kind, {k: v for k, v in res[kind].items() if k != "by_unit"}, flush=True)


def test(i):
    """Target, public weights and score of one gene set in NumPy."""
    keep, worst = common(), {}
    for kind in ("nuclear", "raw", "shared", "trainrel"):
        got = [load((j, kind, keep)) for j in home.IDS]
        T = {s["id"]: t for s, t in got}
        U, s = units(T), got[home.IDS.index(i)][0]
        rows = one((s, T, U, kind))
        x = rows[0]
        tr, te = halves(s, "far")[x["half"]]
        c, a = lambda p, q: np.corrcoef(p, q)[0, 1], 5
        B, C = s["B"].numpy().astype(float), s["C"].numpy().astype(float)
        ref, vals = tr if kind == "trainrel" else te, []
        for g, k in s["col"].items():
            if B[ref, k].std() == 0 or C[ref, k].std() == 0 or not (rel := c(B[ref, k], C[ref, k])) >= .10:
                continue
            who = [j for j in T if U[j] != U[i] and g in T[j]["col"]]
            if not who:
                continue
            G, b = np.zeros((512, 512)), np.zeros(512)
            for j in who:
                q = got[home.IDS.index(j)][0]
                z, y = q["Z"].numpy() - q["Z"].numpy().mean(0), q["y"][:, q["col"][g]].numpy().astype(float)
                G += z.T @ z
                b += z.T @ ((y - y.mean()) / max(y.std(), 1e-6))
            p = s["Z"].numpy()[te] @ np.linalg.solve(G + L.ALPHAS[a] * np.eye(512), b)
            vals.append((c(p, B[te, k]) + c(p, C[te, k])) / 2 / np.sqrt(rel))
        assert len(vals) == x["n_genes"], (len(vals), x["n_genes"])
        worst[kind] = abs(np.mean(vals) - x["r"]["all_public"][a])
        print(kind, len(vals), "genes, difference", f"{worst[kind]:.1e}", flush=True)


if __name__ == "__main__":
    a = sys.argv
    test(a[2]) if a[1] == "test" else run(a[2], a[3:] or VARIANTS)
