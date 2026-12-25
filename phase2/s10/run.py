"""s10: residual prediction for the nine approved samples.

python -B -m phase2.s10.run            (from the repository root)
"""
import json
import pickle
import time
import zlib

import numpy as np

from phase2.s09.prepare import CLEAN, OUT as S09, ROOT, pair
from phase2.s10 import core

OUT = ROOT / "local/phase2/s10"
SEEDS = range(5)
PCS = 512
PLANT = (0.02, 0.05, 0.10)
BLOCKS = {"both": slice(None), "cls": slice(0, 768), "centre": slice(768, None)}
VARIANTS = ["both", "cls", "centre", "pooled", "nodepth", "broad"]


def rng(*key):
    return np.random.default_rng(zlib.crc32("|".join(map(str, key)).encode()))


def load():
    genes, data = None, {}
    for c in CLEAN:
        k, h, f = (np.load(S09 / f"{c}.{s}.npz") for s in ("counts", "he", "feat"))
        order = np.argsort(k["genes"])
        g = list(k["genes"][order])
        genes = g if genes is None else genes
        if g != genes:
            raise ValueError("gene panels differ")
        j = pair(h["xy"], k["xy"])[f["idx"]]
        if (j < 0).any():
            raise ValueError("clean pairing changed")
        data[c] = dict(xy=k["xy"], Y=k["Y"][:, order].astype(np.int32), cell=j, X=f["X"])
    return genes, data


def projections(data):
    """Standardize and PCA on training donors, once per held-out donor and feature block."""
    out = {}
    for name, sl in BLOCKS.items():
        for test in CLEAN:
            A = np.concatenate([data[c]["X"][:, sl] for c in CLEAN if c != test])
            mu, sd = A.mean(0), A.std(0) + 1e-6
            A = (A - mu) / sd
            V = np.linalg.eigh((A.T @ A).astype(np.float64))[1][:, ::-1][:, :PCS].astype(np.float32)
            out[name, test] = {c: ((data[c]["X"][:, sl] - mu) / sd) @ V for c in CLEAN}
        print("pca", name, flush=True)
    # directions for the planted effect only; no RNA involved
    A = np.concatenate([data[c]["X"] for c in CLEAN])
    A = (A - A.mean(0)) / (A.std(0) + 1e-6)
    V = np.linalg.eigh((A.T @ A).astype(np.float64))[1][:, ::-1][:, :50]
    out["global50"] = A @ V.astype(np.float32)
    return out


def prepare_sample(d, genes, seed, code, broad):
    """Thin, type, and keep baseline statistics for all cells plus the embedded cells' designs."""
    T, B, C = core.thirds(d["Y"], rng("thin", code, seed))
    lab = core.assign(T, genes)
    K = len(core.TYPES)
    if broad:
        lab, K = np.where(lab >= 0, core.TO_BROAD[np.maximum(lab, 0)], -1), len(core.BROAD)
    cells = core.Cells(d["xy"], core.scale(d["Y"]), lab, np.log1p(T.sum(1)).astype(np.float32), K)
    yB, yC = core.scale(B), core.scale(C)
    det = d["Y"] > 0
    emb = lab[d["cell"]]
    out = dict(counts=np.bincount(lab[lab >= 0], minlength=K), unassigned=int((lab < 0).sum()),
               embedded=np.bincount(emb[emb >= 0], minlength=K), types={}, lab_emb=emb)
    for t in range(K):
        q = cells.by[t]
        if len(q) < 60:
            continue
        parts = []
        for i in range(0, len(q), 8000):
            sub = q[i:i + 8000]
            parts.append(core.stats(*cells.design(t, sub), yB[sub], yC[sub]))
        n = sum(p["n"] for p in parts)
        S = {k: sum(p["n"] * p[k] for p in parts) / n for k in parts[0] if k != "n"}
        S["n"] = n
        rows = np.flatnonzero(emb == t)
        e = dict(stats=S, det=det[q].sum(0), rows=rows)
        if len(rows):
            i = d["cell"][rows]
            Z, V = cells.design(t, i)
            j = cells.partner(t, i)
            has = j >= 0
            e.update(Z=Z, V=V, yB=yB[i], yC=yC[i], has=has)
            if has.any():
                Zs, Vs = cells.design(t, j[has], exclude=i[has])
                e.update(Zs=Zs, Vs=Vs, sB=yB[j[has]], sC=yC[j[has]])
        out["types"][t] = e
    return out


def both_reps(P, a, b):
    return (core.corr(P, a) + core.corr(P, b)) / 2


def run_seed(samples, proj, seed, variant):
    """One thinning seed. Returns one row per held-out donor and type."""
    block = variant if variant in BLOCKS else "both"
    pooled, nodepth, full = variant == "pooled", variant == "nodepth", variant == "both"
    rows = []
    for test in CLEAN:
        tr = [c for c in CLEAN if c != test]
        Z = proj[block, test]
        prepared = {}
        for t in sorted({t for c in CLEAN for t in samples[c]["types"]}):
            have = [c for c in tr if t in samples[c]["types"]]
            fit = [c for c in have if len(samples[c]["types"][t]["rows"])]
            e = samples[test]["types"].get(t)
            if e is None or len(e["rows"]) < 50 or sum(len(samples[c]["types"][t]["rows"]) for c in fit) < 200:
                continue
            S = [samples[c]["types"][t]["stats"] for c in have]
            b = core.fit_baseline(S, drop_depth=nodepth)
            det = sum(samples[c]["types"][t]["det"] for c in have) / sum(s["n"] for s in S)
            G = np.flatnonzero((det >= 0.10) & (core.reliability(S, b) >= 0.05))
            n_det = int((det >= 0.10).sum())
            if not len(G):
                rows.append(dict(donor=test, type=t, genes=G, n=len(e["rows"]), n_det=n_det))
                continue
            res = {}
            for c in fit + [test]:
                x = samples[c]["types"][t]
                base = core.predict_baseline(b, x["Z"], x["V"])
                res[c] = ((x["yB"] - base)[:, G], (x["yC"] - base)[:, G], base[:, G])
            prepared[t] = dict(G=G, n_det=n_det, fit=fit, res=res, b=b, rel=core.reliability([e["stats"]], b)[G])

        if pooled and prepared:
            # one ridge over all types; genes outside a type's eligible set are zero (its mean)
            union = np.unique(np.concatenate([p["G"] for p in prepared.values()]))
            Zs, Ys = [], []
            for c in tr:
                zz, yy = [], []
                for t, p in prepared.items():
                    if c in p["fit"]:
                        y = np.zeros((len(p["res"][c][0]), len(union)), np.float32)
                        y[:, np.searchsorted(union, p["G"])] = core.centre((p["res"][c][0] + p["res"][c][1]) / 2)
                        zz.append(core.centre(Z[c][samples[c]["types"][t]["rows"]]))
                        yy.append(y)
                Zs.append(np.concatenate(zz))
                Ys.append(np.concatenate(yy))
            W = core.ridge(Zs, Ys)

        for t, p in prepared.items():
            G, fit, res = p["G"], p["fit"], p["res"]
            e = samples[test]["types"][t]
            Zte = Z[test][e["rows"]]
            rB, rC = res[test][0], res[test][1]
            if pooled:
                P = Zte @ W[:, np.searchsorted(union, G)]
            else:
                Ztr = [Z[c][samples[c]["types"][t]["rows"]] for c in fit]
                Ytr = [(res[c][0] + res[c][1]) / 2 for c in fit]
                P = Zte @ core.ridge(Ztr, Ytr)
            row = dict(donor=test, type=t, genes=G, n=len(rB), n_det=p["n_det"], rel=p["rel"],
                       r=both_reps(P, rB, rC),
                       base_r=both_reps(res[test][2], e["yB"][:, G], e["yC"][:, G]))
            if full:
                has = e["has"]
                if has.sum() >= 50:
                    base = core.predict_baseline(p["b"], e["Zs"], e["Vs"])
                    row["r_sub"] = both_reps(P[has], rB[has], rC[has])
                    row["r_swap"] = both_reps(P[has], (e["sB"] - base)[:, G], (e["sC"] - base)[:, G])
                    row["n_swap"] = int(has.sum())
                g = rng("perm", test, t, seed)
                Yp = [y[g.permutation(len(y))] for y in Ytr]
                row["r_perm"] = both_reps(Zte @ core.ridge(Ztr, Yp), rB, rC)
                # planted effect on a shuffled (null) background
                w = rng("plant", seed).standard_normal(50)
                s = proj["global50"] @ (w / np.linalg.norm(w)).astype(np.float32)
                s = dict(zip(CLEAN, np.split((s - s.mean()) / s.std(), len(CLEAN))))
                null = {}
                for c in fit + [test]:
                    order = g.permutation(len(res[c][0]))
                    null[c] = (res[c][0][order], res[c][1][order])
                sd = np.concatenate([(null[c][0] + null[c][1]) / 2 for c in fit]).std(0)
                for rho in PLANT:
                    a = rho / np.sqrt(1 - rho ** 2) * sd
                    add = {c: np.outer(s[c][samples[c]["types"][t]["rows"]], a).astype(np.float32)
                           for c in fit + [test]}
                    W2 = core.ridge(Ztr, [(null[c][0] + null[c][1]) / 2 + add[c] for c in fit])
                    row[f"plant{rho}"] = both_reps(Zte @ W2, null[test][0] + add[test], null[test][1] + add[test])
            rows.append(row)
    return rows


def classify(samples, proj):
    """Leave-one-donor-out cell type from the image; balanced accuracy and chance."""
    out = {}
    lab = {c: samples[c]["lab_emb"] for c in CLEAN}
    for test in CLEAN:
        Z = proj["both", test]
        A = np.concatenate([Z[c][lab[c] >= 0] for c in CLEAN if c != test])
        y = np.concatenate([lab[c][lab[c] >= 0] for c in CLEAN if c != test])
        kinds, counts = np.unique(y, return_counts=True)
        prior = (counts / len(y)).astype(np.float32)
        Y = (y[:, None] == kinds).astype(np.float32) - prior
        mu = A.mean(0)
        W = np.linalg.solve((A - mu).T @ (A - mu) + 1e3 * np.eye(A.shape[1], dtype=np.float32), (A - mu).T @ Y)
        m = lab[test] >= 0
        pred = kinds[(((Z[test][m] - mu) @ W + prior) / prior).argmax(1)]
        truth = lab[test][m]
        present = [k for k in kinds if (truth == k).sum() >= 20]
        out[test] = dict(balanced_accuracy=float(np.mean([(pred[truth == k] == k).mean() for k in present])),
                         chance=1 / len(kinds), types=len(present))
    return out


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    genes, data = load()
    proj = projections(data)
    allrows, typing, clf = {v: [] for v in VARIANTS}, {}, []
    for seed in SEEDS:
        for broad in (False, True):
            samples = {c: prepare_sample(data[c], genes, seed, c, broad) for c in CLEAN}
            names = core.BROAD if broad else core.TYPES
            if seed == 0:
                typing["broad" if broad else "fine"] = {
                    c: dict(cells=dict(zip(names, s["counts"].tolist())), unassigned=s["unassigned"],
                            embedded=dict(zip(names, s["embedded"].tolist()))) for c, s in samples.items()}
                if not broad:
                    print(json.dumps(typing["fine"]), flush=True)
            if not broad:
                clf.append(classify(samples, proj))
            for v in (["broad"] if broad else VARIANTS[:-1]):
                allrows[v] += [dict(r, seed=seed) for r in run_seed(samples, proj, seed, v)]
                print("seed", seed, v, len(allrows[v]), f"{time.time() - t0:.0f}s", flush=True)
            with open(OUT / "rows.pkl", "wb") as f:
                pickle.dump(dict(rows=allrows, typing=typing, clf=clf, genes=genes), f)


if __name__ == "__main__":
    main()
    from phase2.s10.report import report
    report()
