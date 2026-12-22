"""H17: predict the whole K-studies by n-cells table from variance components, then compare with surface.py.

python theory.py parts ENCODER_FOV PARTS.npz          cross-moments of halves, their split halves and patches
python theory.py run ENCODER_FOV PARTS SURFACE... OUT  components on one fold of studies, curves on the other, and the reverse
python theory.py test                                  simulated studies with known components against the closed form

Model, per direction j of the within-section feature covariance (variance l_j) and gene: the coefficient seen in one half of a slide is
    b = shared + (study and slide) + region,   cell noise on top.
Second moments of cross-moments c = Z'y / n between disjoint cell sets give each part without fitting any accuracy:
    PD different studies, PQ one study, PL public x local, PT public x test, LL two cell sets of one half, LT opposite halves, CC two cell
    sets of one patch. By the model a patch has the same product with the far half as spread cells (LT).
Ridge with penalty a on n cells follows its deterministic equivalent: shrinkage S = l/(l+k), k = a/n + (k/n) sum l/(l+k).

Readings of the card fixed before the first run: genes are split into 4 groups by reliability inside a section and the predicted accuracy is
averaged over groups; "inside" is K >= 1 and n >= 30 spread cells; errors are averaged over both fold directions. The number of public cells
and effective studies is that of the real training sets (studies that measured the gene, without the test study). Rivals: the card writes
1-(1-a^2)(1-b^2), which is a squared correlation; both this and its square root are computed, and the best of all three rivals counts.
"""
import json
import sys
from pathlib import Path

import numpy as np

ALPHAS = 10.0 ** np.arange(1, 9)
KS, NS, PATCH = (1, 2, 4, 8, 16, "all"), (30, 100, 300, 1000, 3000), (300, 1000, 2000)
KEYS = ("PD", "PQ", "PL", "PT", "LL", "LT", "CC")


# ---------- closed form ----------
def kappa(l, n, a):
    lo, hi = a / n, a / n + l.sum() / n + 1e-9
    for _ in range(100):
        k = (lo + hi) / 2
        lo, hi = (k, hi) if k - k / n * (l / (l + k)).sum() < a / n else (lo, k)
    return (lo + hi) / 2


def noise(l, n, k, sig, b2):
    """Per-direction variance of the ridge weights for true coefficients with second moment b2 and residual variance sig."""
    df2 = (l ** 2 / (l + k) ** 2).sum()
    return l / (l + k) ** 2 * (sig + k ** 2 * (l * b2 / (l + k) ** 2).sum()) / (n - df2)


def public(l, m, N, keff, a):
    """Second moment and shrinkage of the weights after K studies with N cells in total."""
    k = kappa(l, N, a)
    b2 = (m["PD"] + (m["PQ"] - m["PD"]) / keff) / l ** 2
    S = l / (l + k)
    return S, S ** 2 * b2 + noise(l, N, k, max(1 - (m["PQ"] / l).sum(), .05), b2)


def accuracy(l, m, N=None, keff=None, n=0, local="LL"):
    """Best-penalty accuracy with K public studies (N cells, keff effective studies) and n local cells."""
    S0, w2 = np.zeros_like(l), np.zeros_like(l)
    if N:
        best = -np.inf
        for a in ALPHAS:
            S, w = public(l, m, N, keff, a)
            r = (S * m["PT"] / l).sum() / np.sqrt((l * w).sum())
            if r > best:
                best, S0, w2 = r, S, w
        if not n:
            return best
    LL, out = m[local], []
    for a in ALPHAS:
        k = kappa(l, n, a)
        S = l / (l + k)
        res = LL / l ** 2 - 2 * S0 * m["PL"] / l ** 2 + w2
        e = noise(l, n, k, max(1 - (LL / l).sum(), .05), res)
        num = ((1 - S) * S0 * m["PT"] + S * m["LT"]) / l
        den = l * ((1 - S) ** 2 * w2 + e) + (2 * S * (1 - S) * S0 * m["PL"] + S ** 2 * LL) / l
        out.append(num.sum() / np.sqrt(max(den.sum(), 1e-12)))
    return max(out)


def designs(P, rows, draws=20, genes=30):
    """{K: (public cells, effective studies)} averaged over test rows, genes and random study orders. Uses which genes were measured, no accuracy."""
    rng, studies = np.random.default_rng(0), sorted({p["study"] for p in P.values()})
    size = {}
    for p in P.values():
        for g in p["genes"]:
            size.setdefault(g, {}).setdefault(p["study"], []).append(p["n"])
    out = {k: [] for k in KS}
    for r in rows:
        me = P[r["id"]]["study"]
        for g in rng.choice(r["genes"], min(genes, len(r["genes"])), replace=False):
            x = np.array([sum(v) for u, v in size[g].items() if u != me], float)
            for k in KS:
                for _ in range(1 if k == "all" else draws):
                    y = x if k == "all" else rng.permutation(x)[:k]
                    out[k].append((y.sum(), (y ** 2).sum() / y.sum() ** 2))
    return {k: (np.mean([v[0] for v in x]), 1 / np.mean([v[1] for v in x])) for k, x in out.items()}


def predict(l, groups, design, n_half):
    """The table, averaged over gene groups."""
    f = lambda **kw: float(np.mean([accuracy(l, m, **kw) for m in groups]))
    t = {"within": f(n=n_half)}
    for n in NS:
        t[f"K0|n{n}"] = f(n=n)
    for n in PATCH:
        t[f"K0|patch{n}"] = f(n=n, local="CC")
    for k in KS:
        N, ke = design[k]
        t[f"K{k}|n0"] = f(N=N, keff=ke)
        for n in NS:
            t[f"K{k}|n{n}"] = f(N=N, keff=ke, n=n)
    for n in PATCH:
        t[f"Kall|patch{n}"] = f(N=design["all"][0], keff=design["all"][1], n=n, local="CC")
    return t


# ---------- components ----------
def parts(enc, out):
    """c and covariance for each half, two disjoint random parts of it, and two disjoint parts of the patch on its side."""
    import torch
    import home
    import ladder as L
    from ladder import F, centre, corr, halves, zscore
    from surface import patch_cells
    Path(out).mkdir(parents=True, exist_ok=True)
    for t, i in enumerate(home.IDS):
        s = home.section(i, enc)
        Zp, yp, up = patch_cells(i, enc)
        rng, d = np.random.default_rng(11000 + t), {}
        ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
        y = s["y"].to(F)
        c = lambda z, v: (centre(z).T @ zscore(v) / len(z)).numpy().astype(np.float32)
        for h, (tr, te) in enumerate(halves(s, "far")):
            p = rng.permutation(tr)
            a, b = p[: len(p) // 2], p[len(p) // 2:]
            d[f"half{h}"], d[f"a{h}"], d[f"b{h}"] = c(s["Z"][tr], y[tr]), c(s["Z"][a], y[a]), c(s["Z"][b], y[b])
            d[f"rel{h}"] = corr(s["B"][te].to(F), s["C"][te].to(F)).numpy()
            d[f"n{h}"] = len(tr)
            q = np.flatnonzero((up[:, ax] >= s["um"][tr, ax].min()) & (up[:, ax] <= s["um"][tr, ax].max()))
            if len(q) >= 1000:
                q = rng.permutation(q)
                a, b = q[: len(q) // 2], q[len(q) // 2:]
                d[f"p{h}"], d[f"q{h}"] = c(Zp[a], yp[a].to(F)), c(Zp[b], yp[b].to(F))
        z = centre(s["Z"])
        np.savez(Path(out) / f"{i}.npz", cov=(z.T @ z / len(z)).numpy(), all=c(s["Z"], y), genes=s["genes"], n=len(z), study=s["study"],
                 patient=s["patient"] or "", organ=s["organ"], **d)
        print(i, flush=True)


def tree_mean(items):
    """[(study, patient, id, value)] -> mean over halves, sections, patients, studies."""
    t = {}
    for u, p, i, v in items:
        t.setdefault(u, {}).setdefault(p or i, {}).setdefault(i, []).append(v)
    return np.mean([np.mean([np.mean([np.mean(h, 0) for h in ps.values()], 0) for ps in s.values()], 0) for s in t.values()], 0)


def components(P, rows, studies):
    """Second moments on the sections of `studies`, with the genes that surface.py scored. Public products use the same studies only."""
    ids = [i for i in P if P[i]["study"] in studies]
    l, U = np.linalg.eigh(tree_mean([(P[i]["study"], P[i]["patient"], i, P[i]["cov"]) for i in ids]))
    l, U = np.maximum(l[::-1], 1e-9), U[:, ::-1]
    by = {u: [i for i in ids if P[i]["study"] == u] for u in studies}
    names = sorted({g for i in ids for g in P[i]["col"]})
    at = {g: k for k, g in enumerate(names)}
    C, has = np.zeros((len(studies), len(l), len(names)), np.float32), np.zeros((len(studies), len(names)))
    N = np.zeros((len(studies), len(names)))
    for k, u in enumerate(studies):
        for i in by[u]:
            c = [at[g] for g in P[i]["genes"]]
            C[k][:, c] += U.T @ P[i]["all"]
            has[k, c] += 1
            N[k, c] += P[i]["n"]
        C[k] /= np.maximum(has[k], 1)
    items = {k: [[] for _ in range(4)] for k in KEYS}
    for r in rows:
        i, h = r["id"], r["half"]
        if P[i]["study"] not in studies:
            continue
        p, me = P[i], studies.index(P[i]["study"])
        g = np.array([at[x] for x in r["genes"]])
        there = has[:, g] > 0
        there[me] = False
        ok = there.sum(0) >= 2
        g, there, col = g[ok], there[:, ok], np.array([p["col"][x] for x in r["genes"]])[ok]
        rel = p[f"rel{h}"][col]
        full = np.sqrt(2 * rel / (1 + rel))
        rot = lambda k: U.T @ p[k][:, col]
        loc, test = rot(f"half{h}"), rot(f"half{1 - h}") / full
        cu = C[:, :, g] * there[:, None]
        m = there.sum(0)
        s1, s2 = cu.sum(0), (cu ** 2).sum(0)
        v = dict(PD=(s1 ** 2 - s2) / (m * (m - 1)), PQ=(s2 - (there[:, None] * l[None, :, None] / np.maximum(N[:, g], 1)[:, None]).sum(0)) / m,
                 PL=s1 / m * loc, PT=s1 / m * test, LL=rot(f"a{h}") * rot(f"b{h}"), LT=loc * test)
        if f"p{h}" in p:
            v["CC"] = rot(f"p{h}") * rot(f"q{h}")
        rank = np.argsort(np.argsort(rel)) * 4 // len(rel)
        for k, x in v.items():
            for b in range(4):
                if (rank == b).any():
                    items[k][b].append((p["study"], p["patient"], i, x[:, rank == b].mean(1)))
    return l, [{k: tree_mean(items[k][b]) for k in KEYS} for b in range(4)]


def observed(rows, studies):
    from gap import table
    t = table([r for r in rows if r["study"] in studies])
    arms = ["within", *(f"K0|n{n}" for n in NS), *(f"K{k}|n{n}" for k in KS for n in (0, *NS)), *(f"{k}|patch{n}" for k in ("K0", "Kall") for n in PATCH)]
    flat = [a for a in arms if "patch" not in a]
    s1 = [s for s in t["within"] if all(s in t[a] for a in flat)]
    s2 = [s for s in s1 if all(s in t[a] for a in arms)]
    o = {a: float(np.mean([t[a][s] for s in s1])) for a in flat}
    p = {a: float(np.mean([t[a][s] for s in s2])) for a in ("within", "Kall|n0", *(a for a in arms if "patch" in a))}
    return o, p, len(s1), len(s2)


def folds(P):
    """Two halves of the studies, 10x datasets of one organ kept together."""
    tenx = lambda i: i.startswith("TENX")
    unit = {}
    for i in P:
        unit.setdefault(f"10x|{P[i]['organ']}" if tenx(i) else P[i]["study"], set()).add(P[i]["study"])
    groups = []                                         # a study may cover several organs
    for g in unit.values():
        hit = [x for x in groups if x & g]
        groups = [x for x in groups if not x & g] + [set().union(g, *hit)]
    groups = sorted(groups, key=lambda g: sorted(g)[0])
    a, b = set(), set()
    for k in np.random.default_rng(0).permutation(len(groups)):
        (a if len(a) <= len(b) else b).update(groups[k])
    return sorted(a), sorted(b)


def run(enc, src, surf, out):
    rows = sum((json.loads(Path(p).read_text()) for p in surf), [])
    P = {}
    for p in sorted(Path(src).glob("*.npz")):
        z = np.load(p)
        P[p.stem] = {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files}
        P[p.stem]["genes"] = [str(g) for g in z["genes"]]
        P[p.stem]["col"] = {g: k for k, g in enumerate(P[p.stem]["genes"])}
    A = folds(P)
    res = []
    for train, test in (A, A[::-1]):
        l, groups = components(P, rows, train)
        here = [r for r in rows if r["study"] in test]
        design = designs(P, here)
        t = predict(l, groups, design, np.mean([r["n_train"] for r in here]))
        o, op, n1, n2 = observed(rows, set(test))
        rel = lambda d: {a: v / d["within"] for a, v in d.items()}
        t_, o_, op_ = rel(t), rel(o), rel(op)
        cells = [(k, n) for k in KS for n in NS]
        err = lambda f: float(np.mean([abs(f(k, n) - o_[f"K{k}|n{n}"]) for k, n in cells]))
        a, b = lambda k: o[f"K{k}|n0"], lambda n: o[f"K0|n{n}"]
        w = o["within"]
        rivals = dict(maximum=err(lambda k, n: max(a(k), b(n)) / w), independent=err(lambda k, n: np.sqrt(1 - (1 - a(k) ** 2) * (1 - b(n) ** 2)) / w),
                      independent_as_written=err(lambda k, n: (1 - (1 - a(k) ** 2) * (1 - b(n) ** 2)) / w))
        share = lambda d: (d["Kall|patch2000"] - d["Kall|n0"]) / (d["within"] - d["Kall|n0"])
        res.append(dict(train=train, test=test, design={str(k): v for k, v in design.items()}, studies=n1, patch_studies=n2, mae=err(lambda k, n: t_[f"K{k}|n{n}"]), rivals=rivals,
                        patch_share=dict(predicted=share(t), observed=share(op)), predicted=t_, observed=o_, observed_patch=op_, predicted_raw=t,
                        observed_raw=o, spectra=dict(l=l.tolist(), **{k: np.mean([g[k] for g in groups], 0).tolist() for k in KEYS})))
    mae = float(np.mean([r["mae"] for r in res]))
    rival = min(float(np.mean([r["rivals"][k] for r in res])) for k in res[0]["rivals"])
    m = dict(mae_inside=mae, mae_over_best_rival=mae / rival, best_rival_mae=rival,
             patch2000_share_error=float(np.mean([abs(r["patch_share"]["predicted"] - r["patch_share"]["observed"]) for r in res])),
             folds=[dict(mae=r["mae"], rivals=r["rivals"], patch_share=r["patch_share"], studies=r["studies"], patch_studies=r["patch_studies"]) for r in res])
    Path(out).write_text(json.dumps(dict(metrics=m, folds=res)))
    print(json.dumps(m, indent=1))
    for r in res:
        for k in ("0", *map(str, KS)):
            print(k, *(f"{r['predicted'].get(f'K{k}|n{n}', 0):.2f}/{r['observed'].get(f'K{k}|n{n}', 0):.2f}" for n in (0, *NS)))


# ---------- simulation ----------
def test():
    """Gaussian cells, coefficients with known parts, estimators written out in plain NumPy."""
    rng, D, G = np.random.default_rng(1), 200, 60
    l = 50.0 * np.arange(1, D + 1) ** -1.0
    base = np.arange(1, D + 1) ** -0.7
    unit = base / (l * base).sum()                      # coefficient variances; each part explains the stated share of variance
    share = dict(a=.12, t=.06, g=.05, p=.05)
    draw = lambda k: rng.normal(size=(D, G)) * np.sqrt(share[k] * unit)[:, None]

    def cells(b, n):
        z = rng.normal(size=(n, D)) * np.sqrt(l)
        y = z @ b + rng.normal(size=(n, G)) * np.sqrt(np.maximum(1 - (l[:, None] * b ** 2).sum(0), .05))
        return z - z.mean(0), (y - y.mean(0)) / y.std(0)
    ridge = lambda A, c, a: np.linalg.solve(A + a * np.eye(D), c)

    def score(W, b):
        return ((W * (l[:, None] * b)).sum(0) / np.sqrt((W ** 2 * l[:, None]).sum(0) * (l[:, None] * b ** 2).sum(0))).mean()
    arms, n_u = [(k, n) for k in (0, 1, 4, 16) for n in (0, 30, 300, 3000) if k or n], 2000
    got = {a: [] for a in [*arms, "patch"]}
    for _ in range(12):
        a = draw("a")
        A, c = [], []
        for _ in range(16):
            z, y = cells(a + draw("t") + draw("g"), n_u)
            A.append(z.T @ z), c.append(z.T @ y)
        slide = a + draw("t")
        near, far, patch = slide + draw("g"), slide + draw("g"), slide + draw("g") + draw("p")
        for k, n in arms + [(16, "patch")]:
            W0 = [np.zeros((D, G))]
            if k:
                W0 = [ridge(sum(A[:k]), sum(c[:k]), al) for al in ALPHAS]
            if n == 0:
                got[k, n].append([score(w, far) for w in W0])
                continue
            z, y = cells(patch if n == "patch" else near, 1000 if n == "patch" else n)
            w0 = max(W0, key=lambda w: score(w, far)) if k else W0[0]
            got["patch" if n == "patch" else (k, n)].append([score(w0 + ridge(z.T @ z, z.T @ (y - z @ w0), al), far) for al in ALPHAS])
    v = {k: share[k] * unit * l ** 2 for k in share}
    total = np.sqrt(sum(share[k] for k in "atg"))       # test signal in units of the target
    one = v["a"] + v["t"] + v["g"]
    m = dict(PD=v["a"], PQ=one, PL=v["a"], PT=v["a"] / total, LL=one, LT=(v["a"] + v["t"]) / total, CC=one + v["p"])
    worst = 0
    for a in [*arms, "patch"]:
        k, n = (16, 1000) if a == "patch" else a
        p = accuracy(l, m, N=k * n_u or None, keff=k, n=n, local="CC" if a == "patch" else "LL")
        o = np.max(np.mean(got[a], 0))
        worst = max(worst, abs(p - o))
        print(a, "closed form", round(p, 3), "simulated", round(o, 3))
    print("largest difference", round(worst, 3))


if __name__ == "__main__":
    a = sys.argv
    test() if a[1] == "test" else parts(a[2], a[3]) if a[1] == "parts" else run(a[2], a[3], a[4:-1], a[-1])
