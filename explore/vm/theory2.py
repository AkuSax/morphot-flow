"""H20: the value of studies and cells from variance components, with each slide's own feature covariance (H17 gave all slides the same one).

python theory2.py parts OUT [FIRST STEP]              moments of halves, their split halves and patches, with covariances (HEST)
python theory2.py parts-new OUT                       the same for new sections; expression moments are not needed to predict them
python theory2.py gamma PARTS ROWS... OUT.npz [FOLD]  spectra of the coefficients from products between disjoint cell sets
python theory2.py predict GAMMA PARTS OUT ID...       the K-studies by n-cells table for each section
python theory2.py test                                closed form against simulated studies with different covariances

Gene coefficients on a slide: b = shared + (study and slide) + region (+ patch), each with independent directions of variance g(j) in the mean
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
SETS = ("LL", "LT", "LTr", "PD", "PT", "CC")            # one half; opposite halves (raw, and for the noise-free target); studies (same two); patch


def sym(M):
    return (M + M.T) / 2


def kappa(l, n, a):
    lo, hi = a / n, a / n + l.sum() / n + 1e-9
    for _ in range(80):
        k = (lo + hi) / 2
        lo, hi = (k, hi) if k - k / n * (l / (l + k)).sum() < a / n else (lo, k)
    return (lo + hi) / 2


# ---------- closed form ----------
def public_stage(Q, blocks, g, sig, alphas):
    """Weights W = (Q + alpha)^-1 (sum of n c) for Q = sum n_u C_u; blocks: sum n_u C_u of each study.

    For each penalty: E[W W'] and the operator HQ with E[W b'] = HQ diag(g shared).
    """
    e, E = np.linalg.eigh(Q)
    e = np.maximum(e, 0)
    own = np.maximum(g["LL"] - g["PD"], 0)
    M = E.T @ (sum((q * own) @ q for q in blocks) + (Q * g["PD"]) @ Q) @ E + sig * np.diag(e)
    out = []
    for a in alphas:
        h = 1 / (e + a)
        out.append((sym(E @ (h[:, None] * M * h) @ E.T), (E * (e * h)) @ E.T))
    return out


def curve(lu, W2, HQ, g, n, local="LL"):
    """Accuracy over all residual penalties, with public weights (W2, HQ; None without them) and n local cells (0: none).

    lu: eigenvalues and eigenvectors of the covariance of the test slide.
    """
    l, U = lu
    d = lambda M: ((U.T @ M) * U.T).sum(1)              # diagonal in the eigenbasis of the slide
    dg = lambda v: (U.T ** 2) @ v
    zero = np.zeros_like(l)
    ww, wt = (zero, zero) if W2 is None else (d(W2), d(HQ * g["PT"]))
    if not n:
        return np.array([(l * wt).sum() / np.sqrt((l * ww).sum())])
    wl = zero if W2 is None else d(HQ * g["PD"])
    bb, bt, out = dg(g[local]), dg(g["LT"]), []
    sig = max(1 - (l * bb).sum(), .05)
    for a in ALPHAS:
        k = kappa(l, n, a)
        S, df2 = l / (l + k), (l ** 2 / (l + k) ** 2).sum()
        res = bb - 2 * wl + ww
        e = l / (l + k) ** 2 * (sig + k ** 2 * (l * res / (l + k) ** 2).sum()) / (n - df2)
        num = (l * ((1 - S) * wt + S * bt)).sum()
        den = (l * ((1 - S) ** 2 * ww + 2 * S * (1 - S) * wl + S ** 2 * bb + e)).sum()
        out.append(num / np.sqrt(max(den, 1e-12)))
    return np.array(out)


def table(C, studies, G, orders, n_half, ks=KS):
    """One test slide, covariance C. studies: {name: sum n_u C_u}; orders: lists of public studies; G: spectra of the gene groups.

    Every K is averaged over the orders; "all" uses every study of an order (the studies that measured one gene).
    """
    l, U = np.linalg.eigh(C)
    lu, out, sig = (np.maximum(l, 1e-9), U), {}, [max(1 - g["explained"], .05) for g in G]
    mean, best = lambda x: np.mean(x, 0), lambda x: float(np.max(x))
    out["within"] = best(mean([curve(lu, None, None, g, n_half) for g in G]))
    for n in NS:
        out[f"K0|n{n}"] = best(mean([curve(lu, None, None, g, n) for g in G]))
    for n in PATCH:
        out[f"K0|patch{n}"] = best(mean([curve(lu, None, None, g, n, "CC") for g in G]))
    for k in ks:
        got = {}
        for o in orders:
            blocks = [studies[u] for u in (o if k == "all" else o[:k])]
            stage = [public_stage(sum(blocks), blocks, g, s, ALPHAS) for g, s in zip(G, sig)]
            p = mean([[curve(lu, *st, g, 0)[0] for st in sts] for g, sts in zip(G, stage)])
            a = int(np.argmax(p))
            got.setdefault("n0", []).append(p[a])
            for n in NS:
                got.setdefault(f"n{n}", []).append(best(mean([curve(lu, *sts[a], g, n) for g, sts in zip(G, stage)])))
            if k == "all":
                for n in PATCH:
                    got.setdefault(f"patch{n}", []).append(best(mean([curve(lu, *sts[a], g, n, "CC") for g, sts in zip(G, stage)])))
        out.update({f"K{k}|{n}": float(np.mean(v)) for n, v in got.items()})
    return out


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


def gamma(P, rows, studies):
    """Eigenbasis of the mean covariance of these studies, and spectra per gene group (quarters of reliability inside a section).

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
        two = {"LL": ((i, f"a{h}", f"Ca{h}"), (i, f"b{h}", f"Cb{h}"), 0), "LTr": (half, test, 0), "LT": (half, test, 1)}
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
                if len(m) >= 5:
                    o = np.array([P[v]["col"][r["genes"][j]] for j in m])
                    path = (p["study"], P[v]["study"], i)
                    items["PD", q].append((path, half, (v, "all", "cov"), col[m], o, np.ones(len(m))))
                    items["PT", q].append((path, test, (v, "all", "cov"), col[m], o, up[m]))
    out = []
    for q in range(GROUPS):
        g = {}
        for s in SETS:
            d, A = np.zeros(len(l)), np.zeros((len(l),) * 2)
            for w, (_, x, y, m, o, u) in zip(tree_weights([t[0] for t in items[s, q]]), items[s, q]):
                x, y = coef(*x), coef(*y)
                d += w * (x[0][:, m] * y[0][:, o] * u).mean(1)
                A += w * (x[1] * y[1])
            g[s] = solve_gamma(d, A, l)
        out.append(finish(g, l))
    return l, U, out


def finish(g, l):
    """The shared part can not be larger than the total it belongs to."""
    g = dict(g)
    g["PD"], g["explained"] = np.minimum(g["PD"], g["LL"]), float((l * g["LL"]).sum())
    return g


# ---------- prediction ----------
def predict_one(i, P, G, U, genes, pool, draws=3):
    """The table of section i. pool: public section names. Studies per order are those that measured one random gene; no accuracy is read."""
    p, by, has = P[i], {}, {}
    for v in pool:
        if P[v]["study"] != p["study"]:
            by.setdefault(P[v]["study"], []).append(v)
    for g in genes:
        has[g] = [u for u in sorted(by) if any(g in P[v]["col"] for v in by[u])]
    rng = np.random.default_rng(int(__import__("zlib").crc32(i.encode())))
    ok = sorted(g for g in has if len(has[g]) >= 16)
    orders = [rng.permutation(has[g]).tolist() for g in rng.choice(ok, draws)]
    turn = lambda C: sym(U.T @ C.astype(np.float64) @ U)
    studies = {u: sum(P[v]["n"] * turn(P[v]["cov"]) for v in vs) for u, vs in by.items()}
    return table(turn(p["cov"]), studies, G, orders, float(np.mean(p["n_half"])))


def cross(folder, surf, out, only=None):
    """Development on HEST: spectra from one fold of studies, tables for the other, and the reverse."""
    from concurrent.futures import ProcessPoolExecutor
    from theory import folds
    P = load(folder)
    rows = sum((json.loads(Path(p).read_text()) for p in surf), [])
    genes, A, res = {}, folds(P), {}
    for r in rows:
        genes.setdefault(r["id"], set()).update(r["genes"])
    for f, (train, test) in enumerate((A, A[::-1])):
        l, U, G = gamma(P, rows, train)
        print("fold", f, "explained", [round(g["explained"], 3) for g in G], {s: [round(float((l * g[s]).sum()), 3) for g in G] for s in SETS}, flush=True)
        here = [i for i in genes if P[i]["study"] in test]
        with ProcessPoolExecutor(24) as ex:
            for i, t in zip(here, ex.map(predict_one, here, *([x] * len(here) for x in (P, G, U)), [sorted(genes[i]) for i in here], [list(P)] * len(here))):
                res[i] = dict(study=P[i]["study"], patient=P[i]["patient"], fold=f, table=t)
        np.savez(f"{out}.gamma{f}.npz", l=l, U=U, **{f"{s}{q}": g[s] for q, g in enumerate(G) for s in SETS})
    Path(out).write_text(json.dumps(res))


# ---------- simulation ----------
def test():
    """Slides with different covariances, known spectra, estimators in plain NumPy."""
    rng, D, G = np.random.default_rng(3), 120, 80
    l = 60.0 * np.arange(1, D + 1) ** -1.0
    unit = np.arange(1, D + 1) ** -0.5
    unit = unit / (l * unit).sum()
    share = dict(a=.14, t=.08, g=.05, p=.06)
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
    g = {s: share["a"] * unit for s in ("PD", "PT")}
    g["LL"] = sum(share[k] for k in "atg") * unit
    g["LT"], g["CC"] = (share["a"] + share["t"]) * unit, sum(share.values()) * unit
    g = finish(g, l)
    for _ in range(reps):
        a, S, c = draw("a"), [cov() for _ in range(12)], []
        for C in S:
            z, y = cells(a + draw("t") + draw("g"), C, n_u)
            c.append((z.T @ z, z.T @ y))
        Ct, slide = cov(), a + draw("t")
        near, far, patch = slide + draw("g"), slide + draw("g"), slide + draw("g") + draw("p")
        lu = np.linalg.eigh(Ct)
        norm = np.sqrt((g["LL"] * np.diag(Ct)).sum())   # accuracy against a target of unit variance
        for k, n in arms:
            W0 = [np.linalg.solve(sum(x[0] for x in c[:k]) + al * np.eye(D), sum(x[1] for x in c[:k])) for al in ALPHAS] if k else [np.zeros((D, G))]
            r0 = [score(w, far, Ct) for w in W0] if k else [0]
            w0 = W0[int(np.argmax(r0))]
            if n:
                m = 1000 if n == "patch" else n
                z, y = cells(patch if n == "patch" else near, Ct, m)
                r0 = [score(w0 + np.linalg.solve(z.T @ z + al * np.eye(D), z.T @ (y - z @ w0)), far, Ct) for al in ALPHAS]
            got[k, n].append(r0)
            st = public_stage(sum(n_u * C for C in S[:k]), [n_u * C for C in S[:k]], g, 1 - g["explained"], ALPHAS) if k else [(None, None)]
            p = [curve(lu, *x, g, 0)[0] for x in st] if k else [0]
            x = st[int(np.argmax(p))]
            want[k, n].append((curve(lu, *x, g, 1000 if n == "patch" else n, "CC" if n == "patch" else "LL") if n else np.array(p)) / norm)
    o, w = {a: np.max(np.mean(got[a], 0)) for a in arms}, {a: np.max(np.mean(want[a], 0)) for a in arms}
    for a in arms:
        print(a, "closed form", round(w[a], 3), "simulated", round(o[a], 3), "| over (0, 3000):", round(w[a] / w[0, 3000], 3), round(o[a] / o[0, 3000], 3))
    print("largest difference of the shares", round(max(abs(w[a] / w[0, 3000] - o[a] / o[0, 3000]) for a in arms), 3))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "test":
        test()
    elif a[1] == "cross":
        cross(a[2], a[4:], a[3])
    elif a[1] == "parts":
        import home
        first, step = (int(v) for v in a[3:5]) if len(a) > 4 else (0, 1)
        parts(a[2], home.IDS[first::step])
