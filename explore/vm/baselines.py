"""H18 scorer: seven public models on held-out studies, their gap to the section's own model, and 300 local cells on top of each.

python baselines.py a|b|c W3 OUT          three passes over all sections, because each pass needs the penalties chosen on the one before
python baselines.py test W3 OUT ID ...    both halves of some sections in plain NumPy, every penalty of every arm; prints differences only, never scores
python baselines.py report OUT RESULT.json   needs a passed test on these rows; recomputes the final numbers a second way

W3: stainc/uni2h_56_macenko/ID.npy and _reinhard (512 components each, own basis), mlp/mlp/ID.npz, lora/ID.npz (predictions), lora/Z/ID.npy
(features of the adapted encoder). Folds, genes and training sections are those of deep.py. No penalty sees the unit it is used on.
"""
import hashlib
import json
import os
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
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
        d = hashlib.sha256(b"".join(rep(W3, name, i).read_bytes() for i in home.IDS)).hexdigest()[:12]
        p = Path(out) / f"sums_{name}_{d}.pt"           # never sums of other features
        if not p.exists():
            torch.save({i: (t["gram"], t["cross"]) for i, t in sums(W3, name).items()}, p)


_T = {}


def only(xs):
    x, = xs                                             # an old file beside the new one is an error
    return x


def pool(out, name):
    if name not in _T:
        T = home.sums("uni2h_56")
        if name != "frozen":
            for i, (g, c) in torch.load(only(Path(out).glob(f"sums_{name}_*.pt"))).items():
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


def stamp(W3):
    """Checksum of the predictions, features and code the rows come from."""
    h, W3 = hashlib.sha256(), Path(W3)
    for p in sorted([*W3.glob("stainc/uni2h_56_*/*.npy"), *W3.glob("mlp/mlp/*.npz"), *W3.glob("lora/*.npz"), *W3.glob("lora/Z/*.npy")]):
        h.update(p.name.encode() + hashlib.sha256(p.read_bytes()).digest())
    for n in ("baselines.py", "deep.py", "home.py", "ladder.py"):
        h.update((Path(__file__).parent / n).read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def load(out, *steps):
    """Rows of the passes, which must come from the same files and hold the same sections, halves and genes."""
    got = [json.loads((Path(out) / f"rows_{p}.json").read_text()) for p in steps]
    key = [[(x["id"], x["half"], x["n_genes"], x["n_train"], x["unit"]) for x in g["rows"]] for g in got]
    if any(k != key[0] for k in key) or len(set(key[0])) != len(key[0]) or len({g["stamp"] for g in got}) != 1:
        raise ValueError("the passes do not belong together")
    rows = [dict(x, r={k: v for g in got for k, v in g["rows"][n]["r"].items()}) for n, x in enumerate(got[0]["rows"])]
    if not all(np.isfinite(v).all() for x in rows for v in x["r"].values()):
        raise ValueError("a score is not finite")
    return rows


def penalties(rows):
    """{arm: {unit: index of the penalty with the best mean over the other units' rows}}"""
    us = sorted({x["unit"] for x in rows})
    return {a: {u: int(np.mean([x["r"][a] for x in rows if x["unit"] != u], 0).argmax()) for u in us} for a in rows[0]["r"]}


def main(step, W3, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    ready(W3, out)
    mark = stamp(W3)
    pen = {} if step == "a" else penalties(load(out, *"ab"[: "abc".index(step)]))
    with ProcessPoolExecutor(min(24, os.cpu_count() // 2), mp_context=get_context("spawn")) as ex:      # a fork after torch used threads hangs
        rows = sum(ex.map(job, [(step, W3, str(out), i, pen) for i in home.IDS]), [])
    (out / f"rows_{step}.json").write_text(json.dumps(dict(stamp=mark, rows=rows)))
    print(step, len(rows), "rows of", len({r["id"] for r in rows}), "sections")


def test(W3, out, ids):
    """Every arm of both halves again, with NumPy alone: normal equations per gene, np.corrcoef, explicit loops over genes."""
    T, rows, tol = home.sums("uni2h_56"), load(out, *"abc"), 1e-5
    pen, f, A, U = penalties(rows), fold_of(T), L.ALPHAS, units(T)
    keep = {j: ~np.load(home.X / f"{j}.cells.npz")["dense"] for j in T}
    c = lambda x, y: np.corrcoef(x, y)[0, 1]
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)

    def solve(G, b):                                    # all penalties, from the eigenvalues
        e, V = np.linalg.eigh(G)
        return [V @ ((V.T @ b) / (e + a)[:, None] if b.ndim == 2 else (V.T @ b) / (e + a)) for a in A]
    if len({f[T[i]["study"]] for i in ids}) < 3:
        raise ValueError("take sections of three folds")
    for i in ids:
        s, worst = home.section(i, "uni2h_56"), {}
        B, C, Y = (s[k].numpy().astype(float) for k in "BCy")
        who = [j for j in T if f[T[j]["study"]] != f[T[i]["study"]]]
        Z = {r: np.load(rep(W3, r, i))[keep[i]].astype(float) for r in REPS}
        nets = {k: np.load(Path(W3) / (f"mlp/mlp/{i}.npz" if k == "mlp" else f"lora/{i}.npz")) for k in ("mlp", "lora")}
        names = {k: [str(q) for q in z["genes"]] for k, z in nets.items()}
        # the files belong to these cells: the head of the adapted encoder on its features, and the ridge saved beside the small network
        head = np.load(Path(W3) / f"lora/head{f[T[i]['study']]}.npz")
        at = {str(g): k for k, g in enumerate(head["genes"])}
        worst["lora file"] = float(np.abs(np.load(rep(W3, "lora", i))[keep[i]].astype(np.float32) @ head["W"][:, [at[g] for g in names["lora"]]] - nets["lora"]["P"]).mean() / np.abs(nets["lora"]["P"]).mean())
        side = np.load(Path(W3) / f"mlp/ridge/{i}.npz")
        k, a = np.random.default_rng(0).permutation(len(names["mlp"]))[:20], float(side["alpha"])
        w = np.stack([np.linalg.solve(sum(T[j]["gram"].numpy() for j in who if g in T[j]["col"]) + a * np.eye(512),
                                      sum(T[j]["cross"].numpy()[:, T[j]["col"][g]] for j in who if g in T[j]["col"])) for g in (names["mlp"][q] for q in k)], 1)
        worst["ridge file"] = float(np.abs(Z["frozen"] @ w - side["P"][:, k]).mean() / np.abs(side["P"][:, k]).mean())
        same = np.median([c(nets["mlp"]["P"][:, q].astype(float), side["P"][:, q].astype(float)) for q in k])
        if worst["lora file"] > .02 or worst["ridge file"] > .02 or same < .3:
            raise ValueError(f"{i}: a prediction file does not belong to these cells {worst} {same}")
        worst = {}
        get = {}
        for r in ("frozen", "macenko", "reinhard"):     # raw cells of the training sections, not the stored sums
            get[r] = {}
            for j in who:
                z = np.load(rep(W3, r, j))[keep[j]].astype(float)
                z -= z.mean(0)
                get[r][j] = z.T @ z, z.T @ std(home.section(j, "uni2h_56", split=False)["y"].numpy().astype(float))
        cells = {}
        for j in who:
            cells[T[j]["study"]] = cells.get(T[j]["study"], 0) + T[j]["n"]
        m, u, done = np.mean(list(cells.values())), U[i], 0
        for x in (r for r in rows if r["id"] == i):
            tr, te = halves(s, "far")[x["half"]]
            rel = {g: c(B[te, k], C[te, k]) for g, k in s["col"].items() if B[te, k].std() > 0 and C[te, k].std() > 0}
            good = [g for g in s["genes"] if rel.get(g, 0) >= .10 and any(g in T[j]["col"] for j in who)]
            if len(good) != x["n_genes"]:
                raise ValueError("other genes")
            y = Y[:, [s["col"][g] for g in good]]
            rng = np.random.default_rng([zlib.crc32(i.encode()), x["half"]])
            draws = [rng.permutation(tr)[:N] for _ in range(DRAWS)]

            def score(P):
                return np.mean([(c(P[:, k], B[te, s["col"][g]]) + c(P[:, k], C[te, s["col"][g]])) / 2 / np.sqrt(rel[g]) for k, g in enumerate(good)])

            def fit(r, js, w=lambda j: 1.0, start=None):
                W = np.zeros((len(A), 512, len(good)))
                sets = {}
                for k, g in enumerate(good):
                    sets.setdefault(tuple(j for j in js if g in T[j]["col"]), []).append(k)
                for q, ks in sets.items():
                    if q:
                        G, b = sum(w(j) * get[r][j][0] for j in q), sum(w(j) * get[r][j][1][:, [T[j]["col"][good[k]] for k in ks]] for j in q)
                        W[:, :, ks] = solve(G, b if start is None else b - G @ start[:, ks])
                return W

            def see(name, many):
                """Differences for all penalties, because the choice uses all of them."""
                v = np.abs(np.array([score(P) for P in many]) - x["r"][name])
                worst[name] = max(worst.get(name, 0), float(v.max()) if len(v) == len(x["r"][name]) else np.inf)
            W = fit("frozen", who)
            W0, P = W[pen["ridge"][u]], {k: z["P"][:, [names[k].index(g) for g in good]].astype(float) for k, z in nets.items()}
            see("ridge", (Z["frozen"][te] @ w for w in W))
            P["ridge"] = Z["frozen"] @ W0
            W = fit("frozen", who, lambda j: m / cells[T[j]["study"]])
            see("balanced", (Z["frozen"][te] @ w for w in W))
            P["balanced"] = Z["frozen"] @ W[pen["balanced"][u]]
            W = fit("frozen", [j for j in who if T[j]["organ"] == T[i]["organ"]], start=W0)
            see("organ", (Z["frozen"][te] @ (W0 + w) for w in W))
            P["organ"] = Z["frozen"] @ (W0 + W[pen["organ"][u]])
            for k in ("macenko", "reinhard"):
                W = fit(k, who)
                see(k, (Z[k][te] @ w for w in W))
                P[k] = Z[k] @ W[pen[k][u]]
            for k in ("mlp", "lora"):
                see(k, [P[k][te]])
            for k, p in P.items():
                got = []
                for q in draws:
                    z = Z[ARMS[k]][q] - Z[ARMS[k]][q].mean(0)
                    got.append([score(p[te] + Z[ARMS[k]][te] @ w) for w in solve(z.T @ z, z.T @ (std(y[q]) - (p[q] - p[q].mean(0))))])
                worst[f"{k}+300"] = max(worst.get(f"{k}+300", 0), float(np.abs(np.mean(got, 0) - x["r"][f"{k}+300"]).max()))
            for r in REPS:
                z = Z[r][tr] - Z[r][tr].mean(0)
                see(f"within|{r}", (Z[r][te] @ w for w in solve(z.T @ z, z.T @ std(y[tr]))))
            done += 1
        ok = done > 0 and len(worst) == len(rows[0]["r"]) and all(np.isfinite(v) and v < tol for v in worst.values())
        print(i, "fold", f[T[i]["study"]], done, "halves, largest difference", f"{max(worst.values()):.1e}", max(worst, key=worst.get), "PASS" if ok else "FAIL", flush=True)
        if not ok:
            raise ValueError("NumPy disagrees")
    (Path(out) / "tested.json").write_text(json.dumps(dict(ids=ids, stamp=json.loads((Path(out) / "rows_c.json").read_text())["stamp"])))


def again(rows, pen):
    """Winner, gaps, sign flips and Holm once more, with pandas and brute force."""
    import itertools
    import pandas as pd
    d = pd.DataFrame([dict(unit=x["unit"], patient=x["patient"], id=x["id"], **{a: v[pen[a][x["unit"]]] for a, v in x["r"].items()}) for x in rows])
    t = d.groupby(["unit", "patient", "id"]).mean().groupby(["unit", "patient"]).mean().groupby("unit").mean()
    best = t[list(ARMS)].mean().idxmax()
    gap = lambda k: (t[f"within|{ARMS[k]}"] - t[k]).mean()
    S = np.array(list(itertools.product((1, -1), repeat=len(t))))
    p = {k: float((S @ (t[f"{k}+300"] - t[k]).values >= (t[f"{k}+300"] - t[k]).sum() - 1e-12).mean()) for k in ARMS}
    holm = max(min(1, p[k] * sum(p[q] >= p[k] for q in ARMS)) for k in ARMS if p[k] <= p[best])
    return dict(best=best, best_gap_left=gap(best) / gap("ridge"), best_300_closes=(t[f"{best}+300"] - t[best]).mean() / gap(best), best_300_holm=holm)


def report(out, result):
    rows = load(out, *"abc")
    pen = penalties(rows)
    if json.loads((Path(out) / "tested.json").read_text())["stamp"] != json.loads((Path(out) / "rows_a.json").read_text())["stamp"]:
        raise ValueError("these rows have not passed the NumPy test")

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
    check = again(rows, pen)
    if any((v != main_[k]) if k == "best" else abs(v - main_[k]) > 1e-9 for k, v in check.items()):
        raise ValueError(f"two ways to the final numbers disagree: {check}")
    Path(result).write_text(json.dumps(dict(metrics=main_, without_10x=numbers(other) if other else None, penalties=pen), indent=1))
    print(json.dumps({k: v for k, v in main_.items() if k not in ("by_unit", "arms")}))
    for k, v in main_["arms"].items():
        print(k, {a: round(b, 3) for a, b in v.items()})


if __name__ == "__main__":
    a = sys.argv
    test(a[2], a[3], a[4:]) if a[1] == "test" else report(a[2], a[3]) if a[1] == "report" else main(a[1], a[2], a[3])
