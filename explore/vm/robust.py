"""W6: the main numbers when the RNA target, the genes or the pooling change. HEST, merged units (10x datasets of one organ are one study).

python robust.py run OUT.json [VARIANT ...]     all variants by default
python robust.py test OUT.json ID ...           every variant of some sections, and the averages of all, in plain NumPy

base      whole-cell counts per 100 of all measured genes, log1p
nuclear   the same with transcripts over the nucleus only
raw       log1p of counts, no division by the cell total
shared    cell total over the 83 genes that at least 40 of the 60 sections measured; a panel has between 30 and 83 of them (coverage is saved)
trainrel  genes chosen, and noise corrected, by the reliability in the training half instead of the test half; changes the evaluation only
balanced  every dataset title gets the same total weight in the public pool

The 300 cells always correct the public model with penalty index 5, for every variant; the penalties of the reported arms are chosen on the
other units and saved, so that a difference between the two can be seen.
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


ARMS = ("within", "all_public", "adapted_300")


def table(rows):
    out, pen = {}, {}
    for a in ARMS:
        tree = {}
        for x in rows:
            best = int(np.mean([q["r"][a] for q in rows if q["unit"] != x["unit"]], 0).argmax())
            pen.setdefault(a, {})[x["unit"]] = best
            tree.setdefault(x["unit"], {}).setdefault(x["patient"], {}).setdefault(x["id"], []).append(x["r"][a][best])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    return out, pen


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
            t, pen = table(rows)
            full = summary(dict(t, diag=t["all_public"], alone_300=t["all_public"]))     # the two arms this check does not have
            res[kind] = dict({k: full[k] for k in ("ratio", "gap", "closes_300", "wins_300")}, r={a: full["r"][a] for a in ARMS}, units=len(t["within"]), sections=len({x["id"] for x in rows}),
                             median_genes=float(np.median([x["n_genes"] for x in rows])), by_unit=t, penalties=pen, start=START, rows=rows)
            if kind == "shared":
                res[kind].update(shared_genes=len(keep), covered={s["id"]: sum(g in keep for g in s["genes"]) for s, _ in got},
                                 cells_without={s["id"]: float((counts(s["id"], kind)[:, [g in keep for g in s["genes"]]].sum(1) == 0).mean()) for s, _ in got})
            Path(out).write_text(json.dumps(res, indent=1))
            print(kind, {k: v for k, v in res[kind].items() if k not in ("by_unit", "rows", "covered", "cells_without")}, flush=True)


def test(out, ids):
    """Targets from the counts, pooled weights, within, 300 cells and averages, without using the functions above."""
    res, A = json.loads(Path(out).read_text()), 10.0 ** np.arange(1, 9)
    c = lambda x, y: np.corrcoef(x, y)[0, 1]
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    lab = {j: json.loads((home.X / f"{j}.json").read_text()) for j in home.IDS}
    zf = {j: np.load(home.X / f"{j}.cells.npz") for j in home.IDS}
    names = {j: [str(g) for g in zf[j]["genes"]] for j in home.IDS}
    many = [g for g in set(sum(names.values(), [])) if sum(g in v for v in names.values()) >= 40]
    U = units({j: dict(lab[j]) for j in home.IDS})

    def solve(G, b):
        e, V = np.linalg.eigh(G)
        return np.stack([V @ ((V.T @ b) / (e + a)[:, None]) for a in A])

    def cells(j, kind):
        keep = ~zf[j]["dense"]
        Y = sparse.load_npz(home.X / f"{j}.{'nuc' if kind == 'nuclear' else 'counts'}.npz").toarray()[keep]
        t = lambda V: np.log1p(V) if kind == "raw" else np.log1p(100 * V / np.maximum((V[:, [g in many for g in names[j]]] if kind == "shared" else V).sum(1, keepdims=True), 1))
        B = np.random.default_rng(home.IDS.index(j)).binomial(Y, 0.5)
        return np.load(home.HOME / f"features/uni2h_56/{j}.npy")[keep].astype(float), t(Y), t(B), t(Y - B), zf[j]["um"][keep]
    for kind in VARIANTS:
        D = {j: cells(j, kind) for j in home.IDS}
        S = {}
        for j, (Z, Y, *_) in D.items():
            z = Z - Z.mean(0)
            S[j] = z.T @ z, z.T @ std(Y.astype(float))
        size = {}
        for j in home.IDS:
            size[lab[j]["study"]] = size.get(lab[j]["study"], 0) + len(D[j][0])
        for i in ids:
            Z, Y, B, C, um = D[i]
            who, worst = [j for j in home.IDS if U[j] != U[i]], 0
            ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
            cut = np.median(um[:, ax])
            two = [np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)]
            mine = [x for x in res[kind]["rows"] if x["id"] == i]
            for x in mine:
                tr, te = two[x["half"]], two[1 - x["half"]]
                ref = tr if kind == "trainrel" else te
                rel = {k: c(B[ref, k], C[ref, k]) for k in range(len(names[i])) if B[ref, k].std() > 0 and C[ref, k].std() > 0}
                good = [k for k in range(len(names[i])) if rel.get(k, 0) >= .10 and any(names[i][k] in names[j] for j in who)]
                if len(good) != x["n_genes"]:
                    raise ValueError(f"{kind} {i}: other genes")
                W, sets = np.zeros((8, 512, len(good))), {}
                for q, k in enumerate(good):
                    sets.setdefault(tuple(j for j in who if names[i][k] in names[j]), []).append(q)
                for js, qs in sets.items():
                    w = {j: np.mean([size[u] for u in {lab[v]["study"] for v in who}]) / size[lab[j]["study"]] if kind == "balanced" else 1 for j in js}
                    W[:, :, qs] = solve(sum(w[j] * S[j][0] for j in js), sum(w[j] * S[j][1][:, [names[j].index(names[i][good[q]]) for q in qs]] for j in js))
                score = lambda w: np.mean([(c(P, B[te, k]) + c(P, C[te, k])) / 2 / np.sqrt(rel[k]) for P, k in zip((Z[te] @ w).T, good)])
                z, y = Z[tr] - Z[tr].mean(0), Y[:, good].astype(float)
                got, rng = {"all_public": [score(w) for w in W], "within": [score(w) for w in solve(z.T @ z, z.T @ std(y[tr]))]}, np.random.default_rng([home.IDS.index(i), x["half"]])
                v = []
                for _ in range(5):
                    p = rng.permutation(tr)[:300]
                    z = Z[p] - Z[p].mean(0)
                    v.append([score(W[5] + w) for w in solve(z.T @ z, z.T @ (std(y[p]) - z @ W[5]))])
                got["adapted_300"] = np.mean(v, 0)
                worst = max(worst, *(float(np.abs(np.array(v) - x["r"][a]).max()) for a, v in got.items()))
            print(kind, i, len(mine), "halves", f"{worst:.1e}", "PASS" if mine and worst < 1e-5 else "FAIL", flush=True)
            if not mine or not worst < 1e-5:
                raise ValueError("NumPy disagrees")
        import pandas as pd                             # averages and penalties once more
        d, val = pd.DataFrame([dict(unit=x["unit"], patient=x["patient"], id=x["id"], half=x["half"]) for x in res[kind]["rows"]]), {}
        for a in ARMS:
            M = np.array([x["r"][a] for x in res[kind]["rows"]])
            best = {u: M[(d.unit != u).values].mean(0).argmax() for u in d.unit.unique()}
            d[a] = [m[best[u]] for m, u in zip(M, d.unit)]
        val = d.groupby(["unit", "patient", "id"])[list(ARMS)].mean().groupby(["unit", "patient"]).mean().groupby("unit").mean().mean()
        ratio, closes = val.within / val.all_public, (val.adapted_300 - val.all_public) / (val.within - val.all_public)
        if abs(ratio - res[kind]["ratio"]["value"]) > 1e-9 or abs(closes - res[kind]["closes_300"]["value"]) > 1e-9:
            raise ValueError(f"{kind}: averages disagree")
        print(kind, "averages PASS", flush=True)


if __name__ == "__main__":
    a = sys.argv
    test(a[2], a[3:]) if a[1] == "test" else run(a[2], a[3:] or VARIANTS)
