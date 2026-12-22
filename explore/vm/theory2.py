"""H20: the value of studies and cells from variance components, with each slide's own feature covariance (H17 gave all slides the same one).

python theory2.py parts OUT [FIRST STEP]              moments of halves, their split halves and patches, with covariances (HEST)
python theory2.py parts-new OUT                       covariances and gene lists of the new sections; their expression is not used
python theory2.py cross PARTS OUT ROWS...             development on HEST: spectra without the unit of a section, then its table
python theory2.py new PARTS NEW_PARTS OUT ROWS...     spectra from all of HEST, tables for the new sections
python theory2.py compare OUT ROWS...                 predicted against observed table
python theory2.py verdict OUT NEW_ROWS RESULT ROWS... H20: tables of the new sections, every penalty fixed on the HEST rows; writes the result file
python theory2.py test                                closed form against simulated studies with different covariances

Gene coefficients on a slide: b = shared + organ + (study and slide) + region (+ patch), each with independent directions of variance g(j) in the mean
within-section eigenbasis. Section u has covariance C_u (images only) and moment c_u = C_u b_u + noise. Everything the estimators do is
linear in these, so expected accuracy is a ratio of traces: ridge on the actual public covariances, then ridge on n local cells through its
deterministic equivalent in the eigenbasis of the test slide. No accuracy is used anywhere.
"""
import json
import sys
from pathlib import Path

import numpy as np

ALPHAS = 10.0 ** np.arange(1, 9)
KS, ORDERS, NS, PATCH = (1, 2, 4, 8, 16, "all"), 3, (30, 100, 300, 1000, 3000), (300, 1000, 2000)
EDGES, KAPPA0, GROUPS = (0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512), 5.0, 4
# LL cells of one half; LT opposite halves, target without cell noise; CC cells of one patch; V public x public, L public x local, T public x test,
# each for two studies of one organ (s) or of two organs (d)
SETS = ("LL", "LT", "CC", "Vs", "Vd", "Ls", "Ld", "Ts", "Td")


def sym(M):
    return (M + M.T) / 2


def kappa(l, n, a):
    lo, hi = a / n, a / n + l.sum() / n + 1e-9
    for _ in range(80):
        k = (lo + hi) / 2
        lo, hi = (k, hi) if k - k / n * (l / (l + k)).sum() < a / n else (lo, k)
    return (lo + hi) / 2


# ---------- closed form ----------
def public_stage(blocks, organ, g, sig, alphas):
    """Weights W = (Q + alpha)^-1 (sum of n c) of the public ridge. blocks: {study: {organ: sum n_u C_u}}; organ: that of the test slide.

    For each penalty: E[W W'], E[W b_local'] and E[W b_test'].
    """
    Q = sum(q for b in blocks.values() for q in b.values())
    by = {}
    for b in blocks.values():
        for o, q in b.items():
            by[o] = by.get(o, 0) + q
    e, E = np.linalg.eigh(Q)
    e, mine = np.maximum(e, 0), by.get(organ)
    M = (Q * g["Vd"]) @ Q + sum((q * (g["Vs"] - g["Vd"])) @ q for q in by.values())
    M = M + sum((q * (g["LL"] - g["Vs"])) @ q for q in (sum(b.values()) for b in blocks.values()))
    M = E.T @ M @ E + sig * np.diag(e)
    to = {k: E.T @ (Q * g[k + "d"] + (0 if mine is None else mine * (g[k + "s"] - g[k + "d"]))) for k in "LT"}
    return [(sym(E @ (h[:, None] * M * h) @ E.T), (E * h) @ to["L"], (E * h) @ to["T"]) for h in (1 / (e + a) for a in alphas)]


class Slide:
    """Covariance of the half that trains and of the half that is tested, in the eigenbasis of the first."""

    def __init__(self, train, test):
        l, self.U = np.linalg.eigh(train)
        self.l, self.C = np.maximum(l, 1e-9), self.U.T @ test @ self.U

    def turn(self, M):
        return self.U.T @ M @ self.U if M.ndim == 2 else (self.U.T * M) @ self.U


def curve(x, stage, g, n, local="LL"):
    """Accuracy over all residual penalties, with public weights (stage; None without them) and n local cells (0: none). x: Slide."""
    l, C, zero = x.l, x.C, np.zeros((len(x.l),) * 2)
    ww, wl, wt = (zero,) * 3 if stage is None else (x.turn(M) for M in stage)
    if not n:
        return np.array([(C * wt.T).sum() / np.sqrt((C * ww).sum())])
    bb, bt, out = x.turn(g[local]), x.turn(g["LT"]), []
    sig = max(1 - (l * np.diag(bb)).sum(), .05)
    res = np.diag(bb) - 2 * np.diag(wl) + np.diag(ww)
    pt, lt = (C * wt.T).sum(0), (C * bt).sum(0)         # traces with the test covariance, one term per training direction
    Cw, Cl, Cb, c = C * ww, C * wl, C * bb, np.diag(C)
    for a in ALPHAS:
        k = kappa(l, n, a)
        S, df2 = l / (l + k), (l ** 2 / (l + k) ** 2).sum()
        e = l / (l + k) ** 2 * (sig + k ** 2 * (l * res / (l + k) ** 2).sum()) / (n - df2)
        num = ((1 - S) * pt + S * lt).sum()
        den = (1 - S) @ Cw @ (1 - S) + 2 * (1 - S) @ Cl @ S + S @ Cb @ S + (c * e).sum()
        out.append(num / np.sqrt(max(den, 1e-12)))
    return np.array(out)


def table(halves, organ, studies, G, orders, ks=KS):
    """One test slide, mean over its two directions. halves: [(covariance of the training half, of the test half, training cells)].

    studies: {name: {organ: sum n_u C_u}}; orders: lists of public studies; G: spectra of the gene groups.
    Every K is averaged over the orders; "all" uses every study of an order (the studies that measured one gene).
    """
    X, sig = [(Slide(tr, te), n) for tr, te, n in halves], [max(1 - g["explained"], .05) for g in G]
    mean, best, out = lambda x: np.mean(x, 0), lambda x: float(np.max(x)), {}

    def put(name, f):                                   # f(slide, cells): curve over penalties, averaged over gene groups
        out.setdefault(name, []).append(float(np.mean([best(f(x, n)) for x, n in X])))
    put("within", lambda x, n: mean([curve(x, None, g, n) for g in G]))
    for m in NS:
        put(f"K0|n{m}", lambda x, n: mean([curve(x, None, g, m) for g in G]))
    for m in PATCH:
        put(f"K0|patch{m}", lambda x, n: mean([curve(x, None, g, m, "CC") for g in G]))
    for k in ks:
        for o in orders:
            blocks = {u: studies[u] for u in (o if k == "all" else o[:k])}
            stage = [public_stage(blocks, organ, g, s, ALPHAS) for g, s in zip(G, sig)]
            start = {}                                  # the public penalty is the best one for this slide and direction
            for x, _ in X:
                start[x] = [mean([[curve(x, st, g, 0)[0] for st in sts] for g, sts in zip(G, stage)])]
                start[x].append(int(np.argmax(start[x][0])))
            put(f"K{k}|n0", lambda x, n: start[x][0])
            for m in NS:
                put(f"K{k}|n{m}", lambda x, n: mean([curve(x, sts[start[x][1]], g, m) for g, sts in zip(G, stage)]))
            for m in PATCH if k == "all" else ():
                put(f"K{k}|patch{m}", lambda x, n: mean([curve(x, sts[start[x][1]], g, m, "CC") for g, sts in zip(G, stage)]))
    return {a: float(np.mean(v)) for a, v in out.items()}


# ---------- spectra ----------
def solve_gamma(d, A, l):
    """d = A g with g constant inside index bins and not negative, errors weighted by the variance of each direction."""
    from scipy.optimize import nnls
    B = np.zeros((len(l), len(EDGES) - 1))
    for b, (x, y) in enumerate(zip(EDGES, EDGES[1:])):
        B[x:y, b] = 1
    g, _ = nnls((A @ B) * l[:, None], d * l)
    return B @ g


def moments(z, y):
    z, y = z - z.mean(0), y - y.mean(0)
    y = y / np.maximum(np.sqrt((y ** 2).mean(0)), 1e-6)
    return (z.T @ y / len(z)).astype(np.float32), (z.T @ z / len(z)).astype(np.float32)


def parts(out, ids, new=False):
    import home
    import ladder as L
    from surface import patch_cells
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in ids:
        if new:
            import confirm
            s, t = confirm.new_section(i), 0
        else:
            s, t = home.section(i, "uni2h_56"), home.IDS.index(i)
            Zp, yp, up = (np.asarray(v) for v in patch_cells(i, "uni2h_56"))
        Z, y, d, rng = s["Z"].numpy(), s["y"].numpy().astype(np.float64), {}, np.random.default_rng(11000 + t)
        d["n_half"] = np.array([len(tr) for tr, _ in L.halves(s, "far")])
        z = Z - Z.mean(0)
        d["cov"] = z.T @ z / len(z)
        for h, (tr, _) in enumerate(L.halves(s, "far")):
            q = Z[tr] - Z[tr].mean(0)
            d[f"Chalf{h}"] = (q.T @ q / len(q)).astype(np.float32)
        if not new:                                     # the RNA of new sections is not touched
            ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
            d["all"] = moments(Z, y)[0]
            for h, (tr, te) in enumerate(L.halves(s, "far")):
                p = rng.permutation(tr)
                for k, r in (("half", tr), ("a", p[: len(p) // 2]), ("b", p[len(p) // 2:])):
                    d[f"{k}{h}"], d[f"C{k}{h}"] = moments(Z[r], y[r])
                q = np.flatnonzero((up[:, ax] >= s["um"][tr, ax].min()) & (up[:, ax] <= s["um"][tr, ax].max()))
                if len(q) >= 1000:
                    q = rng.permutation(q)
                    for k, r in (("p", q[: len(q) // 2]), ("q", q[len(q) // 2:])):
                        d[f"{k}{h}"], d[f"C{k}{h}"] = moments(Zp[r].astype(np.float64), yp[r].astype(np.float64))
                d[f"rel{h}"] = L.corr(s["B"][te].double(), s["C"][te].double()).numpy()
        np.savez(Path(out) / f"{i}.npz", genes=s["genes"], n=len(Z), study=s["study"], patient=s["patient"] or "", organ=s["organ"], **d)
        print(i, flush=True)


def load(folder):
    P = {}
    for p in sorted(Path(folder).glob("*.npz")):
        z = np.load(p)
        P[p.stem] = {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files}
        P[p.stem]["genes"] = [str(g) for g in z["genes"]]
        P[p.stem]["col"] = {g: k for k, g in enumerate(P[p.stem]["genes"])}
    return P


def tree_weights(paths):
    """Weights of a mean over halves, then sections, patients and studies. paths: (study, patient, section) per item."""
    paths, w = [(a, b or c, c) for a, b, c in paths], np.ones(len(paths))
    for depth in range(4):
        n = {}
        for q in {p[:depth + 1] if depth < 3 else (*p, k) for k, p in enumerate(paths)}:
            n[q[:depth]] = n.get(q[:depth], 0) + 1
        w /= [n[p[:depth]] for p in paths]
    return w


def gamma(P, rows, studies, unit=None):
    """Eigenbasis of the mean covariance of these studies, and spectra per gene group (quarters of reliability inside a section).

    unit: {section: unit}; if given, test and public sections must come from different units (new data share no donor with the pool).
    Every estimate is a product of two ridge coefficients from disjoint cells, so cell noise cancels; the known shrinkage is undone in solve_gamma.
    """
    from theory import tree_mean
    ids = [i for i in P if P[i]["study"] in studies]
    l, U = np.linalg.eigh(tree_mean([(P[i]["study"], P[i]["patient"], i, P[i]["cov"]) for i in ids]))
    l, U = np.maximum(l[::-1], 1e-9), U[:, ::-1]
    cache = {}

    def coef(i, k, cov):
        if (i, k) not in cache:
            C = U.T @ P[i][cov].astype(np.float64) @ U
            H = np.linalg.solve(C + KAPPA0 * np.eye(len(C)), np.eye(len(C)))
            cache[i, k] = (H @ (U.T @ P[i][k])).astype(np.float32), (H @ C).astype(np.float32)
        return cache[i, k]
    items = {(s, q): [] for s in SETS for q in range(GROUPS)}         # path, two coefficient keys, columns, weights of genes
    for r in rows:
        i, h, p = r["id"], r["half"], P[r["id"]]
        if p["study"] not in studies:
            continue
        col = np.array([p["col"][g] for g in r["genes"]])
        rel = p[f"rel{h}"][col]
        up = 1 / np.sqrt(2 * rel / (1 + rel))           # the target without cell noise has unit variance
        rank = np.argsort(np.argsort(rel)) * GROUPS // len(rel)
        half, test = (i, f"half{h}", f"Chalf{h}"), (i, f"half{1 - h}", f"Chalf{1 - h}")
        two = {"LL": ((i, f"a{h}", f"Ca{h}"), (i, f"b{h}", f"Cb{h}"), 0), "LT": (half, test, 1)}
        if f"p{h}" in p:
            two["CC"] = ((i, f"p{h}", f"Cp{h}"), (i, f"q{h}", f"Cq{h}"), 0)
        for q in range(GROUPS):
            k = np.flatnonzero(rank == q)
            for s, (x, y, t) in two.items():
                items[s, q].append(((p["study"], p["patient"], i), x, y, col[k], col[k], up[k] if t else np.ones(len(k))))
            for v in ids:
                if P[v]["study"] == p["study"]:
                    continue
                m = [j for j in k if r["genes"][j] in P[v]["col"]]
                if len(m) < 5:
                    continue
                o, e = np.array([P[v]["col"][r["genes"][j]] for j in m]), "s" if P[v]["organ"] == p["organ"] else "d"
                path, one = (p["study"], P[v]["study"], i), np.ones(len(m))
                items["V" + e, q].append((path, half, (v, "all", "cov"), col[m], o, one))
                if unit is None or unit[v] != unit[i]:
                    items["L" + e, q].append((path, half, (v, "all", "cov"), col[m], o, one))
                    items["T" + e, q].append((path, test, (v, "all", "cov"), col[m], o, up[m]))
    out = []
    for q in range(GROUPS):
        g = {}
        for s in SETS:
            if not items[s, q]:                         # no pair of units shares an organ
                continue
            d, A = np.zeros(len(l)), np.zeros((len(l),) * 2)
            for w, (_, x, y, m, o, u) in zip(tree_weights([t[0] for t in items[s, q]]), items[s, q]):
                x, y = coef(*x), coef(*y)
                d += w * (x[0][:, m] * y[0][:, o] * u).mean(1)
                A += w * (x[1] * y[1])
            g[s] = solve_gamma(d, A, l)
        out.append(finish(g, l))
    return l, U, out


def finish(g, l):
    """A shared part can not be larger than the total it belongs to. Without same-organ pairs the two kinds are equal."""
    g = dict(g)
    for k in "VLT":
        g[k + "s"] = g.get(k + "s", g[k + "d"])
    g["Vs"] = np.minimum(g["Vs"], g["LL"])
    g["Vd"] = np.minimum(g["Vd"], g["Vs"])
    g["explained"] = float((l * g["LL"]).sum())
    return g


# ---------- prediction ----------
def predict_one(i, P, G, U, genes, pool, draws=3, need=16):
    """The table of section i. pool: public section names. Studies per order are those that measured one random gene; no accuracy is read."""
    from zlib import crc32
    p, by, has = P[i], {}, {}
    for v in pool:
        if P[v]["study"] != p["study"]:
            by.setdefault(P[v]["study"], []).append(v)
    for g in genes:
        has[g] = [u for u in sorted(by) if any(g in P[v]["col"] for v in by[u])]
    rng = np.random.default_rng(crc32(i.encode()))
    ok = sorted(g for g in has if len(has[g]) >= need)
    orders = [rng.permutation(has[g]).tolist() for g in rng.choice(ok, draws)]
    turn = lambda C: sym(U.T @ C.astype(np.float64) @ U)
    studies = {}
    for u, vs in by.items():
        for v in vs:
            o = studies.setdefault(u, {})
            o[P[v]["organ"]] = o.get(P[v]["organ"], 0) + P[v]["n"] * turn(P[v]["cov"])
    both = [turn(p[f"Chalf{h}"]) for h in (0, 1)]
    return table([(both[h], both[1 - h], float(p["n_half"][h])) for h in (0, 1)], p["organ"], studies, G, orders)


_D = {}                                                 # inherited by forked workers


def spectra_of(u):
    P, unit = _D["P"], _D["unit"]
    out = gamma(P, _D["rows"], sorted({P[i]["study"] for i in P if unit[i] != u}), unit if _D["merged"] else None)
    print(u[:40], {s: [round(float((out[0] * g[s]).sum()), 3) for g in out[2]] for s in SETS}, flush=True)
    return out


def section_of(i):
    P, unit, m = _D["P"], _D["unit"], _D["merged"]
    l, U, G = _D["spectra"][unit[i]]
    return dict(study=P[i]["study"], patient=P[i]["patient"], unit=unit[i],
                table=predict_one(i, P, G, U, sorted(_D["genes"][i]), [v for v in P if not m or unit[v] != unit[i]], need=1 if m else 16))


def cross(folder, surf, out, merged=False):
    """Development on HEST: spectra without the unit of the test section, then its table. The pool is that of surface.py, or without the whole unit (merged)."""
    from concurrent.futures import ProcessPoolExecutor
    from stats import units
    P, genes = load(folder), {}
    rows = sum((json.loads(Path(p).read_text()) for p in surf), [])
    for r in rows:
        genes.setdefault(r["id"], set()).update(r["genes"])
    _D.update(P=P, rows=rows, genes=genes, unit=units(P), merged=merged)
    us = sorted({_D["unit"][i] for i in genes})
    kept = Path(f"{out}.spectra.npz")
    if kept.exists():
        z = np.load(kept)
        _D["spectra"] = {u: (z[f"{k}|l"], z[f"{k}|U"], [finish({s: z[f"{k}|{s}{q}"] for s in SETS}, z[f"{k}|l"]) for q in range(GROUPS)]) for k, u in enumerate(us)}
    else:
        with ProcessPoolExecutor(15) as ex:
            _D["spectra"] = dict(zip(us, ex.map(spectra_of, us)))
        np.savez(kept, **{f"{k}|{n}": v for k, u in enumerate(us) for n, v in (("l", _D["spectra"][u][0]), ("U", _D["spectra"][u][1]),
                          *((f"{s}{q}", g[s]) for q, g in enumerate(_D["spectra"][u][2]) for s in SETS))})
    with ProcessPoolExecutor(30) as ex:
        res = dict(zip(sorted(genes), ex.map(section_of, sorted(genes))))
    Path(out).write_text(json.dumps(res))


def new(folder, fresh, surf, out):
    """The frozen test: spectra from all HEST studies, tables for new sections from their images and gene lists alone."""
    from concurrent.futures import ProcessPoolExecutor
    from stats import units
    P, Q = load(folder), load(fresh)
    rows = sum((json.loads(Path(p).read_text()) for p in surf), [])
    l, U, G = gamma(P, rows, sorted({p["study"] for p in P.values()}), units(P))
    np.savez(f"{out}.gamma.npz", l=l, U=U, **{f"{s}{q}": g[s] for q, g in enumerate(G) for s in SETS})
    ids = sorted(Q)
    with ProcessPoolExecutor(12) as ex:
        T = list(ex.map(predict_one, ids, *([x] * len(ids) for x in ({**P, **Q}, G, U)), [Q[i]["genes"] for i in ids], [list(P)] * len(ids)))
    Path(out).write_text(json.dumps({i: dict(study=Q[i]["study"], patient=Q[i]["patient"], table=t) for i, t in zip(ids, T)}))


# ---------- comparison with the observed table ----------
def tables(pred, rows, pen=None):
    """Study means of both tables on the same sections. pen: {arm: penalty}; without it the penalty comes from the other studies."""
    from theory import tree_mean
    who = [r for r in rows if r["id"] in pred]
    arms = [a for a in pred[who[0]["id"]]["table"] if any(a in r["r"] for r in who)]
    obs, prd = {}, {}
    full = [a for a in arms if "patch" not in a]
    who = [r for r in who if all(a in r["r"] for a in full)]
    for a in arms:
        here = [r for r in who if a in r["r"]]
        val = [r["r"][a][pen[a] if pen else int(np.mean([q["r"][a] for q in here if q["study"] != r["study"]], 0).argmax())] for r in here]
        obs[a] = float(tree_mean([(r["study"], r["patient"], r["id"], v) for r, v in zip(here, val)]))
        prd[a] = float(tree_mean([(r["study"], r["patient"], r["id"], pred[r["id"]]["table"][a]) for r in here]))
        if "patch" in a:                                # patches exist in fewer sections: their margins on the same rows
            for m in ("within", "Kall|n0"):
                v = [r["r"][m][pen[m] if pen else int(np.mean([q["r"][m] for q in here if q["study"] != r["study"]], 0).argmax())] for r in here]
                obs[f"{m}@{a}"] = float(tree_mean([(r["study"], r["patient"], r["id"], x) for r, x in zip(here, v)]))
                prd[f"{m}@{a}"] = float(tree_mean([(r["study"], r["patient"], r["id"], pred[r["id"]]["table"][m]) for r in here]))
    return prd, obs, len({r["study"] for r in who})


def compare(pred, rows, pen=None):
    p, o, n = tables(pred, rows, pen)
    sp, so = ({k: v / t["within"] for k, v in t.items()} for t in (p, o))
    cells = [(k, m) for k in KS for m in NS]
    err = lambda f, c=cells: float(np.mean([abs(f(k, m) - so[f"K{k}|n{m}"]) for k, m in c]))
    a, b, w = lambda k: o[f"K{k}|n0"], lambda m: o[f"K0|n{m}"], o["within"]
    rivals = dict(maximum=err(lambda k, m: max(a(k), b(m)) / w), independent=err(lambda k, m: np.sqrt(1 - (1 - a(k) ** 2) * (1 - b(m) ** 2)) / w))
    share = lambda t: (t["Kall|patch2000"] - t["Kall|n0@Kall|patch2000"]) / (t["within@Kall|patch2000"] - t["Kall|n0@Kall|patch2000"])
    out = dict(studies=n, mae_inside=err(lambda k, m: sp[f"K{k}|n{m}"]), mae_public=float(np.mean([abs(sp[f"K{k}|n0"] - so[f"K{k}|n0"]) for k in KS])),
               mae_local=float(np.mean([abs(sp[f"K0|n{m}"] - so[f"K0|n{m}"]) for m in NS])), rivals=rivals, ratio=dict(predicted=p["within"] / p["Kall|n0"], observed=o["within"] / o["Kall|n0"]),
               closes_300=dict(predicted=(p["Kall|n300"] - p["Kall|n0"]) / (p["within"] - p["Kall|n0"]), observed=(o["Kall|n300"] - o["Kall|n0"]) / (o["within"] - o["Kall|n0"])),
               level=dict(predicted=p["within"], observed=o["within"]), predicted=p, observed=o)
    if "Kall|patch2000" in o:
        out["patch2000"] = dict(predicted=share(p), observed=share(o))
    out["mae_over_best_rival"] = out["mae_inside"] / min(rivals.values())
    return out


def verdict(pred, fresh, hest, result):
    """The numbers of the frozen rule and the rest of the comparison."""
    pen = {a: int(np.mean([r["r"][a] for r in hest if a in r["r"]], 0).argmax()) for a in {k for r in hest for k in r["r"]}}
    m = compare(pred, fresh, pen)
    share = lambda k: 1 / m["ratio"][k]
    main = dict(studies=m["studies"], inside_error=m["mae_inside"], over_best_rival=m["mae_over_best_rival"], share_error=abs(share("predicted") - share("observed")),
                closes_error=abs(m["closes_300"]["predicted"] - m["closes_300"]["observed"]))
    Path(result).write_text(json.dumps(dict(metrics=main, more=m), indent=1))
    print(main)
    show(m)


def show(m):
    print({k: ({a: round(b, 3) for a, b in v.items()} if isinstance(v, dict) else round(v, 3)) for k, v in m.items() if k not in ("predicted", "observed")})
    for k in (0, *KS):
        print(k, *(f"{m['predicted'].get(f'K{k}|n{n}', 0) / m['predicted']['within']:.2f}/{m['observed'].get(f'K{k}|n{n}', 0) / m['observed']['within']:.2f}" for n in (0, *NS)))


# ---------- simulation ----------
def test():
    """Slides with different covariances, known spectra, estimators in plain NumPy."""
    rng, D, G = np.random.default_rng(3), 120, 80
    l = 60.0 * np.arange(1, D + 1) ** -1.0
    unit = np.arange(1, D + 1) ** -0.5
    unit = unit / (l * unit).sum()
    share = dict(a=.10, o=.05, t=.07, g=.05, p=.06)      # all studies, organ, study and slide, region, patch
    draw = lambda k: rng.normal(size=(D, G)) * np.sqrt(share[k] * unit)[:, None]

    def cov():                                          # turn neighbouring directions into each other and rescale
        A = np.linalg.qr(np.eye(D) + .25 * rng.normal(size=(D, D)) / np.sqrt(D) * 4)[0]
        A = A * np.sign(np.diag(A))
        r = np.diag(np.sqrt(l * np.exp(.5 * rng.normal(size=D))))
        return A @ r @ r @ A.T

    def cells(b, C, n):
        z = rng.normal(size=(n, D)) @ np.linalg.cholesky(C).T
        y = z @ b + rng.normal(size=(n, G)) * np.sqrt(np.maximum(1 - (b * (C @ b)).sum(0), .05))
        return z - z.mean(0), (y - y.mean(0)) / y.std(0)
    score = lambda W, b, C: ((W * (C @ b)).sum(0) / np.sqrt((W * (C @ W)).sum(0) * (b * (C @ b)).sum(0))).mean()
    arms, n_u, reps = [(k, n) for k in (0, 1, 4, 12) for n in (0, 30, 300, 3000) if k or n] + [(12, "patch")], 1500, 16
    got, want = {a: [] for a in arms}, {a: [] for a in arms}
    g = {k + e: (share["a"] + (share["o"] if e == "s" else 0)) * unit for k in "VLT" for e in "sd"}
    g["LL"] = sum(share[k] for k in "aotg") * unit
    g["LT"], g["CC"] = sum(share[k] for k in "aot") * unit, sum(share.values()) * unit
    g = finish(g, l)
    for _ in range(reps):
        a, S, c, organ = draw("a"), [cov() for _ in range(12)], [], [draw("o") for _ in range(3)]
        for j, C in enumerate(S):
            z, y = cells(a + organ[j % 3] + draw("t") + draw("g"), C, n_u)
            c.append((z.T @ z, z.T @ y))
        Ct, slide = cov(), a + organ[0] + draw("t")
        A = np.eye(D) + .15 * rng.normal(size=(D, D)) / np.sqrt(D)
        Cf = A @ Ct @ A.T                               # the far half has another covariance than the near one
        near, far, patch = slide + draw("g"), slide + draw("g"), slide + draw("g") + draw("p")
        lu = Slide(Ct, Cf)
        norm = np.sqrt((g["LL"] * np.diag(Cf)).sum())   # accuracy against a target of unit variance
        for k, n in arms:
            W0 = [np.linalg.solve(sum(x[0] for x in c[:k]) + al * np.eye(D), sum(x[1] for x in c[:k])) for al in ALPHAS] if k else [np.zeros((D, G))]
            r0 = [score(w, far, Cf) for w in W0] if k else [0]
            w0 = W0[int(np.argmax(r0))]
            if n:
                m = 1000 if n == "patch" else n
                z, y = cells(patch if n == "patch" else near, Ct, m)
                r0 = [score(w0 + np.linalg.solve(z.T @ z + al * np.eye(D), z.T @ (y - z @ w0)), far, Cf) for al in ALPHAS]
            got[k, n].append(r0)
            st = public_stage({j: {j % 3: n_u * C} for j, C in enumerate(S[:k])}, 0, g, 1 - g["explained"], ALPHAS) if k else [None]
            p = [curve(lu, x, g, 0)[0] for x in st] if k else [0]
            x = st[int(np.argmax(p))]
            want[k, n].append((curve(lu, x, g, 1000 if n == "patch" else n, "CC" if n == "patch" else "LL") if n else np.array(p)) / norm)
    o, w = {a: np.max(np.mean(got[a], 0)) for a in arms}, {a: np.max(np.mean(want[a], 0)) for a in arms}
    for a in arms:
        print(a, "closed form", round(w[a], 3), "simulated", round(o[a], 3), "| over (0, 3000):", round(w[a] / w[0, 3000], 3), round(o[a] / o[0, 3000], 3))
    print("largest difference of the shares", round(max(abs(w[a] / w[0, 3000] - o[a] / o[0, 3000]) for a in arms), 3))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "test":
        test()
    elif a[1] == "cross-merged":
        cross(a[2], a[4:], a[3], True)
    elif a[1] == "cross":
        cross(a[2], a[4:], a[3])
    elif a[1] == "new":
        new(a[2], a[3], a[5:], a[4])
    elif a[1] == "parts-new":
        import confirm
        parts(a[2], json.loads((confirm.NEW / "gate.json").read_text())["keep"], new=True)
    elif a[1] == "compare":
        rows = sum((json.loads(Path(p).read_text()) for p in a[3:]), [])
        show(compare(json.loads(Path(a[2]).read_text()), rows))
    elif a[1] == "verdict":
        read = lambda ps: sum((json.loads(Path(p).read_text()) for p in ps), [])
        verdict(json.loads(Path(a[2]).read_text()), read([a[3]]), read(a[5:]), a[4])
    elif a[1] == "parts":
        import home
        first, step = (int(v) for v in a[3:5]) if len(a) > 4 else (0, 1)
        parts(a[2], home.IDS[first::step])
