"""H18 scorer: seven public models on held-out studies, their gap to the section's own model, and 300 local cells on top of each.

python baselines.py a|b|c W3 OUT          three passes over all sections, because each pass needs the penalties chosen on the one before
python baselines.py test W3 OUT ID ...    the rows of some sections in plain NumPy; prints differences only, never scores
python baselines.py report OUT RESULT.json

W3: stainc/uni2h_56_macenko/ID.npy and _reinhard (512 components each, own basis), mlp/mlp/ID.npz, lora/ID.npz (predictions), lora/Z/ID.npy
(features of the adapted encoder). Folds, genes and training sections are those of deep.py. No penalty sees the unit it is used on.
"""
import json
import os
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
from confirm import signflip
from deep import folds
from ladder import F, centre, corr, halves, solver, zscore
from stats import units

REPS = ("frozen", "macenko", "reinhard", "lora")                    # what a ridge can be trained on
ARMS = {"ridge": "frozen", "balanced": "frozen", "organ": "frozen", "macenko": "macenko", "reinhard": "reinhard", "mlp": "frozen", "lora": "lora"}
DRAWS, N = 5, 300


def rep(W3, name, i):
    if name == "frozen":
        return home.HOME / f"features/uni2h_56/{i}.npy"
    return Path(W3) / (f"lora/Z/{i}.npy" if name == "lora" else f"stainc/uni2h_56_{name}/{i}.npy")


def sums(W3, name):
    """Sums of every section for one kind of features. The adapted encoder has none: its public model is its own head."""
    T = home.sums("uni2h_56")
    if name != "frozen":
        for i, t in T.items():
            keep = ~np.load(home.X / f"{i}.cells.npz")["dense"]
            z = centre(torch.tensor(np.load(rep(W3, name, i))[keep]).to(F))
            y = zscore(home.section(i, "uni2h_56", split=False)["y"].to(F))
            t.update(gram=z.T @ z, cross=z.T @ y)
    return T


def ready(W3, out):
    """Sums of the normalized features, once."""
    for name in ("macenko", "reinhard"):
        p = Path(out) / f"sums_{name}.pt"
        if not p.exists():
            torch.save({i: (t["gram"], t["cross"]) for i, t in sums(W3, name).items()}, p)


_T = {}


def pool(out, name):
    if name not in _T:
        T = home.sums("uni2h_56")
        if name != "frozen":
            for i, (g, c) in torch.load(Path(out) / f"sums_{name}.pt").items():
                T[i].update(gram=g, cross=c)
        _T[name] = T
    return _T[name]


def fold_of(T):
    return folds({i: dict(study=T[i]["study"], organ=T[i]["organ"]) for i in T})


def balanced(T, who):
    """The same total weight for every study, the number of cells unchanged overall."""
    n = {}
    for j in who:
        n[T[j]["study"]] = n.get(T[j]["study"], 0) + T[j]["n"]
    m = np.mean(list(n.values()))
    return {j: dict(T[j], gram=T[j]["gram"] * m / n[T[j]["study"]], cross=T[j]["cross"] * m / n[T[j]["study"]]) for j in who}


def organ(T, who, me, genes, W0):
    """Weights to add to W0 from sections of the same organ; zero where no training section of that organ measured the gene."""
    same = [j for j in who if T[j]["organ"] == me]
    if not same:
        return None
    left = {j: dict(T[j], cross=T[j]["cross"] - T[j]["gram"] @ torch.stack([W0[:, genes.index(g)] if g in genes else torch.zeros(512, dtype=F) for g in T[j]["col"]], 1)) for j in same}
    return home.pooled(left, same, genes)


def job(a):
    step, W3, out, i, pen = a
    torch.set_num_threads(2)
    T = pool(out, "frozen")
    f = fold_of(T)
    who = [j for j in T if f[T[j]["study"]] != f[T[i]["study"]]]
    s, U = home.section(i, "uni2h_56"), units(T)
    keep = ~np.load(home.X / f"{i}.cells.npz")["dense"]
    Z = {r: s["Z"] if r == "frozen" else torch.tensor(np.load(rep(W3, r, i))[keep]).to(F) for r in REPS}
    nets = {k: np.load(Path(W3) / (f"mlp/mlp/{i}.npz" if k == "mlp" else f"lora/{i}.npz")) for k in ("mlp", "lora")}
    for k, z in nets.items():
        if int(z["fold"]) != f[T[i]["study"]] or len(z["P"]) != len(s["y"]):
            raise ValueError(f"{k} {i}: wrong fold or cells")
    measured, rows = {g for j in who for g in T[j]["col"]}, []
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h])
        draws = [rng.permutation(tr)[:N] for _ in range(DRAWS)]
        rel = corr(s["B"][te].to(F), s["C"][te].to(F))
        good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
        if len(good) < L.MIN_GENES:
            continue
        col = [s["col"][g] for g in good]
        rt, B, C, y = rel[col].sqrt(), s["B"][te][:, col].to(F), s["C"][te][:, col].to(F), s["y"][:, col].to(F)
        score = lambda P: ((corr(P, B) + corr(P, C)) / 2 / rt).mean(-1).tolist()
        r = {}

        def net(k):
            at = {str(g): q for q, g in enumerate(nets[k]["genes"])}
            return torch.tensor(nets[k]["P"][:, [at[g] for g in good]]).to(F)

        def public(k, a):
            """Predictions of one arm for every spread cell, with its chosen penalty."""
            if k in ("mlp", "lora"):
                return net(k)
            if k == "organ":
                W0 = home.pooled(T, who, good)[pen["ridge"][U[i]]]
                W = organ(T, who, T[i]["organ"], good, W0)
                return s["Z"] @ (W0 if W is None else W0 + W[a])
            t = pool(out, ARMS[k])
            return Z[ARMS[k]] @ home.pooled(balanced(t, who) if k == "balanced" else t, who, good)[a]
        if step == "a":
            for q in REPS:
                r[f"within|{q}"] = score(centre(Z[q][te]) @ L.fit([(dict(s, Z=Z[q]), tr)], good))
            for k in ("ridge", "balanced", "macenko", "reinhard"):
                t = pool(out, ARMS[k])
                r[k] = score(centre(Z[ARMS[k]][te]) @ home.pooled(balanced(t, who) if k == "balanced" else t, who, good))
            for k in ("mlp", "lora"):
                r[k] = [score(net(k)[te])]
        elif step == "b":
            W0 = home.pooled(T, who, good)[pen["ridge"][U[i]]]
            W = organ(T, who, T[i]["organ"], good, W0)
            r["organ"] = score(centre(s["Z"][te]) @ (W0.expand(len(L.ALPHAS), -1, -1) if W is None else W0 + W))
        else:
            for k in ARMS:
                P, z, got = public(k, pen[k][U[i]]), Z[ARMS[k]], []
                for p in draws:
                    x = centre(z[p])
                    got.append(score(P[te] + centre(z[te]) @ solver(x.T @ x, x.T @ (zscore(y[p]) - centre(P[p])))))
                r[f"{k}+300"] = np.mean(got, 0).tolist()
        rows.append(dict(id=i, study=s["study"], unit=U[i], patient=s["patient"] or i, organ=s["organ"], half=h, fold=f[T[i]["study"]], n_genes=len(good), n_train=len(tr), r=r))
    return rows


def load(out, *steps):
    rows = {}
    for p in steps:
        for x in json.loads((Path(out) / f"rows_{p}.json").read_text()):
            rows.setdefault((x["id"], x["half"]), dict(x, r={}))["r"].update(x["r"])
    return list(rows.values())


def penalties(rows):
    """{arm: {unit: index of the penalty with the best mean over the other units' rows}}"""
    us = sorted({x["unit"] for x in rows})
    return {a: {u: int(np.mean([x["r"][a] for x in rows if x["unit"] != u], 0).argmax()) for u in us} for a in rows[0]["r"]}


def main(step, W3, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    ready(W3, out)
    pen = {} if step == "a" else penalties(load(out, *"ab"[: "abc".index(step)]))
    with ProcessPoolExecutor(min(24, os.cpu_count() // 2)) as ex:
        rows = sum(ex.map(job, [(step, W3, str(out), i, pen) for i in home.IDS]), [])
    (out / f"rows_{step}.json").write_text(json.dumps(rows))
    print(step, len(rows), "rows of", len({r["id"] for r in rows}), "sections")


def test(W3, out, ids):
    """Every arm of one half again, with NumPy alone: normal equations per gene, np.corrcoef, explicit loops over genes."""
    T, rows = home.sums("uni2h_56"), load(out, *"abc")
    pen, f, A, U = penalties(rows), fold_of(T), L.ALPHAS, units(T)
    keep = {j: ~np.load(home.X / f"{j}.cells.npz")["dense"] for j in T}
    c = lambda x, y: np.corrcoef(x, y)[0, 1]
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    solve = lambda G, b, a: np.linalg.solve(G + a * np.eye(512), b)
    for i in ids:
        x = next(r for r in rows if r["id"] == i)
        s, worst = home.section(i, "uni2h_56"), {}
        tr, te = halves(s, "far")[x["half"]]
        B, C, y = (s[k].numpy().astype(float) for k in "BCy")
        who = [j for j in T if f[T[j]["study"]] != f[T[i]["study"]]]
        rel = {g: c(B[te, k], C[te, k]) for g, k in s["col"].items() if B[te, k].std() > 0 and C[te, k].std() > 0}
        good = [g for g in s["genes"] if rel.get(g, 0) >= .10 and any(g in T[j]["col"] for j in who)]
        assert len(good) == x["n_genes"]
        Z = {r: np.load(rep(W3, r, i))[keep[i]].astype(float) for r in REPS}
        y = y[:, [s["col"][g] for g in good]]
        rng = np.random.default_rng([zlib.crc32(i.encode()), x["half"]])
        draws = [rng.permutation(tr)[:N] for _ in range(DRAWS)]

        def score(P):
            return np.mean([(c(P[:, k], B[te, s["col"][g]]) + c(P[:, k], C[te, s["col"][g]])) / 2 / np.sqrt(rel[g]) for k, g in enumerate(good)])
        get = {}
        for r in ("frozen", "macenko", "reinhard"):                 # raw cells of the training sections, not the stored sums
            get[r] = {}
            for j in who:
                z = np.load(rep(W3, r, j))[keep[j]].astype(float)
                z -= z.mean(0)
                yj = home.section(j, "uni2h_56", split=False)["y"].numpy().astype(float)
                g = [k for k, q in enumerate(good) if q in T[j]["col"]]
                v = np.zeros((512, len(good)))
                v[:, g] = z.T @ std(yj[:, [T[j]["col"][good[k]] for k in g]])
                get[r][j] = z.T @ z, v
        cells = {}
        for j in who:
            cells[T[j]["study"]] = cells.get(T[j]["study"], 0) + T[j]["n"]

        def fit(r, a, js, w=lambda j: 1.0, start=None):
            W = np.zeros((512, len(good)))
            for k, g in enumerate(good):
                q = [j for j in js if g in T[j]["col"]]
                if q:
                    G, b = sum(w(j) * get[r][j][0] for j in q), sum(w(j) * get[r][j][1][:, k] for j in q)
                    W[:, k] = solve(G, b if start is None else b - G @ start[:, k], a)
            return W
        u, P = U[i], {}
        for k in ("mlp", "lora"):
            z = np.load(Path(W3) / (f"mlp/mlp/{i}.npz" if k == "mlp" else f"lora/{i}.npz"))
            P[k] = z["P"][:, [[str(q) for q in z["genes"]].index(g) for g in good]].astype(float)
        W0 = fit("frozen", A[pen["ridge"][u]], who)
        P["ridge"] = Z["frozen"] @ W0
        m = np.mean(list(cells.values()))
        P["balanced"] = Z["frozen"] @ fit("frozen", A[pen["balanced"][u]], who, lambda j: m / cells[T[j]["study"]])
        P["organ"] = Z["frozen"] @ (W0 + fit("frozen", A[pen["organ"][u]], [j for j in who if T[j]["organ"] == T[i]["organ"]], start=W0))
        for k in ("macenko", "reinhard"):
            P[k] = Z[k] @ fit(k, A[pen[k][u]], who)
        for k, p in P.items():
            worst[k] = abs(score(p[te]) - x["r"][k][pen[k][u]])
            got, a = [], pen[f"{k}+300"][u]
            for q in draws:
                z = Z[ARMS[k]][q] - Z[ARMS[k]][q].mean(0)
                w = solve(z.T @ z, z.T @ (std(y[q]) - (p[q] - p[q].mean(0))), A[a])
                got.append(score(p[te] + Z[ARMS[k]][te] @ w))
            worst[f"{k}+300"] = abs(np.mean(got) - x["r"][f"{k}+300"][a])
        for r in REPS:
            z, a = Z[r][tr] - Z[r][tr].mean(0), pen[f"within|{r}"][u]
            worst[f"within|{r}"] = abs(score(Z[r][te] @ solve(z.T @ z, z.T @ std(y[tr]), A[a])) - x["r"][f"within|{r}"][a])
        print(i, len(good), "genes, largest difference", f"{max(worst.values()):.1e}", max(worst, key=worst.get), flush=True)


def report(out, result):
    rows = load(out, *"abc")
    pen = penalties(rows)

    def tab(rows):
        t = {}
        for a in rows[0]["r"]:
            tree = {}
            for x in rows:
                tree.setdefault(x["unit"], {}).setdefault(x["patient"], {}).setdefault(x["id"], []).append(x["r"][a][pen[a][x["unit"]]])
            t[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
        us = sorted(t["ridge"])
        return us, {a: np.array([v[u] for u in us]) for a, v in t.items()}

    def numbers(rows):
        us, v = tab(rows)
        d = {}
        for k, r in ARMS.items():
            own, p, c = v[f"within|{r}"], v[k], v[f"{k}+300"]
            d[k] = dict(public=float(p.mean()), own=float(own.mean()), gap=float((own - p).mean()), ratio=float(own.mean() / p.mean()), with_300=float(c.mean()),
                        closes_300=float((c - p).mean() / (own - p).mean()), p_300=signflip(c - p), wins_300=float((c > p).mean()),
                        over_ridge=float((p - v["ridge"]).mean()), p_over_ridge=signflip(p - v["ridge"]),
                        closes_frozen_gap=float((p - v["ridge"]).mean() / (v["within|frozen"] - v["ridge"]).mean()))
            d[k]["gap_left"] = d[k]["gap"] / d["ridge"]["gap"]
        order, top = sorted(ARMS, key=lambda k: d[k]["p_300"]), 0
        for n, k in enumerate(order):
            top = max(top, min(1, d[k]["p_300"] * (len(order) - n)))
            d[k]["holm_300"] = top
        best = max(ARMS, key=lambda k: d[k]["public"])
        return dict(units=len(us), best=best, best_gap_left=d[best]["gap_left"], best_300_closes=d[best]["closes_300"], best_300_holm=d[best]["holm_300"], arms=d,
                    by_unit={u: {a: float(x[j]) for a, x in v.items()} for j, u in enumerate(us)})
    main_, other = numbers(rows), [x for x in rows if not x["unit"].startswith("10x") and not x["id"].startswith("TENX")]
    if not all(np.isfinite(list(v.values())).all() for v in main_["by_unit"].values()):
        raise ValueError("a score is not finite")
    Path(result).write_text(json.dumps(dict(metrics=main_, without_10x=numbers(other) if other else None, penalties=pen), indent=1))
    print(json.dumps({k: v for k, v in main_.items() if k not in ("by_unit", "arms")}))
    for k, v in main_["arms"].items():
        print(k, {a: round(b, 3) for a, b in v.items()})


if __name__ == "__main__":
    a = sys.argv
    test(a[2], a[3], a[4:]) if a[1] == "test" else report(a[2], a[3]) if a[1] == "report" else main(a[1], a[2], a[3])
