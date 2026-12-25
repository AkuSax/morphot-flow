"""Biological endpoints of worker A4. Rules: PLAN.md. NumPy only, one section at a time, under 0.7 GB."""
import json
import zlib
from functools import cached_property
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

import ontology as O

HERE = Path(__file__).resolve().parent
EXPLORE = HERE.parents[2] / "local/explore"
CACHE = HERE / "cache"
MIN_REL, REF, SCALE, GAIN, DISC = .10, 1e5, 2e-5, 1e-4, 75
BIN, MIN_CELLS, MIN_BINS, SVG, DOMAIN_GENES, KS = 200., 5, 20, 50, 100, (6, 4, 8)
ARMS = ("public", "random", "vopt", "reference")
META = json.loads((CACHE / "meta.json").read_text()) if (CACHE / "meta.json").exists() else {}

centre = lambda a: a - a.mean(0)


def zscore(a):
    a = centre(np.asarray(a, np.float64))
    return a / np.maximum(np.sqrt((a * a).mean(0)), 1e-6)


def corr(P, T):
    P, T = centre(P), centre(T)
    d = np.sqrt((P * P).sum(0, dtype=np.float64) * (T * T).sum(0, dtype=np.float64))
    return np.where(d > 1e-9, (P * T).sum(0, dtype=np.float64) / np.maximum(d, 1e-9), 0.)


def norm(M):
    """ladder.scale on a sparse table: zeros stay zero."""
    M = M.tocsr().astype(np.float64)
    M.data = np.log1p(100 * M.data / np.repeat(np.maximum(np.asarray(M.sum(1)).ravel(), 1), np.diff(M.indptr)))
    return M.astype(np.float32)


class Section:
    """The section, count split and halves of confirm.new_section or home.section, kept sparse."""

    def __init__(self, i, sham=False):
        m = META[i]
        self.id, self.unit, self.patient, self.organ, self.study = i, m["unit"], m["patient"], m["organ"], m["study"]
        root, feat = (EXPLORE / "new/x", EXPLORE / "new/features/uni2h_56") if m["new"] else (EXPLORE / "h11/features/x", EXPLORE / "h11/features/uni2h_56")
        z = np.load(root / f"{i}.cells.npz")
        keep = np.flatnonzero(~z["dense"])
        self.um, self.he, self.genes = z["um"][keep], z["he"][keep], np.array([str(g) for g in z["genes"]])
        Y = sparse.load_npz(root / f"{i}.counts.npz").tocsr()[keep]
        Y.sort_indices()
        if sham:
            Y = Y[np.random.default_rng(7).permutation(Y.shape[0])]
        B = Y.copy()                                                     # zero counts draw nothing, so this is the dense split
        B.data = np.random.default_rng(m["seed"]).binomial(Y.data, .5)
        self.Y, self.y, self.B, self.C = Y, norm(Y), norm(B), norm(Y - B)
        self.Z = np.load(feat / f"{i}.npy")[keep].astype(np.float64)
        w = np.load(CACHE / f"public_{m['pool']}.npz")
        at = {g: k for k, g in enumerate(w["genes"].tolist())}
        self.pub = np.array([k for k, g in enumerate(self.genes) if g in at])                 # columns known to the public pool
        self.names, w0 = self.genes[self.pub], [at[g] for g in self.genes[self.pub]]
        self.W0, self.titles = w["W"][:, w0].astype(np.float64), w["titles"][w0]

    def halves(self):
        p = self.um
        ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
        cut = np.median(p[:, ax])
        a, b = np.flatnonzero(p[:, ax] < cut - 100), np.flatnonzero(p[:, ax] > cut + 100)
        return [(a, b), (b, a)]

    def dense(self, name, rows, cols):
        return getattr(self, name)[rows][:, self.pub[cols]].toarray()


def candidates(s, h, tr):
    um = s.um[tr]
    cen = np.random.default_rng([zlib.crc32(s.id.encode()), h, 5]).permutation(len(tr))[:100]
    return cen, [np.argsort(((um - um[c]) ** 2).sum(1), kind="stable") for c in cen]


def disc_cells(near, picks, n):
    free, rows = np.ones(n, bool), []
    for a in picks:
        x = near[a][free[near[a]]][:DISC]
        free[x] = False
        rows.append(x)
    return np.concatenate(rows)


def v_optimal(s, tr, te, near, count=4):
    """Greedy choice of discs by the expected drop of the squared error on the test images. No RNA."""
    zt, picks = centre(s.Z[te]), []
    A = zt.T @ zt / len(te)

    def gain(rows):
        p = centre(s.Z[tr[rows]]) * GAIN ** .5
        return float((np.linalg.solve(p @ p.T + np.eye(len(p)), GAIN * p @ A) * p).sum())
    for _ in range(count):
        left = [a for a in range(len(near)) if a not in picks]
        picks.append(left[int(np.argmax([gain(disc_cells(near, picks + [a], len(tr))) for a in left]))])
    return picks


def weights(s, tr, near, stored, h, cols):
    """Weights of every arm for the public genes `cols`. random holds ten matrices."""
    W0 = s.W0[:, cols]

    def corrected(picks):
        rows = tr[disc_cells(near, picks, len(tr))]
        z = centre(s.Z[rows])
        R = zscore(s.dense("y", rows, cols)) - z @ W0
        return W0 + SCALE * z.T @ np.linalg.solve(SCALE * z @ z.T + np.eye(len(z)), R)
    z = centre(s.Z[tr])
    ref = np.linalg.solve(z.T @ z + REF * np.eye(z.shape[1]), z.T @ zscore(s.dense("y", tr, cols)))
    return dict(public=[W0], random=[corrected(p) for p in stored[f"{h}|i|4x75|random"].reshape(-1, 4)], vopt=[corrected(stored[f"{h}|i|4x75|identity"])], reference=[ref])


def each(P, f, draws=None):
    """f of every arm; random designs are scored one by one and averaged."""
    return {a: np.mean([f(p) for p in v[:draws]], 0) for a, v in P.items()}


def lists(d, n=5):
    return {a: np.round(np.atleast_1d(v), n).tolist() for a, v in d.items()}


def corrected_score(B, C, root):
    return lambda P: (corr(P, B) + corr(P, C)) / 2 / root


# ---- endpoint 2

def assign(Y, names):
    """Compartment of every cell from the counts of its markers, -1 if unclear."""
    total = np.asarray(Y.sum(1)).ravel().astype(float)
    z, c = [], []
    for m in O.MARKERS.values():
        k = np.flatnonzero(np.isin(names, list(m)))
        n = np.asarray(Y[:, k].sum(1)).ravel().astype(float)
        e = total * n.sum() / total.sum()
        z.append((n - e) / np.sqrt(e + 1))
        c.append(n)
    z, c = np.stack(z, 1), np.stack(c, 1)
    top, o = z.argmax(1), np.sort(z, 1)
    ok = (o[:, -1] >= 1) & (o[:, -1] - o[:, -2] >= 1) & (c[np.arange(len(c)), top] >= 2)
    return np.where(ok, top, -1)


def drop_small(lab, least):
    n = np.bincount(lab[lab >= 0], minlength=1)
    return np.where((lab >= 0) & (n[np.maximum(lab, 0)] >= least), lab, -1)


def residual(X, lab):
    """X minus the mean of its group."""
    X = np.asarray(X, np.float64).copy()
    for g in np.unique(lab):
        X[lab == g] -= X[lab == g].mean(0)
    return X


def within(P, B, C, lab, k):
    """Usual and within-group scores on the same cells and genes. k: columns that may be scored."""
    r = lab >= 0
    l, B, C = lab[r], B[r][:, k], C[r][:, k]
    b, c = residual(B, l), residual(C, l)
    total, inner = corr(B, C), corr(b, c)
    g = np.flatnonzero((total >= MIN_REL) & (inner >= MIN_REL))
    if len(g) < 5:
        return None
    b, c, sub = b[:, g], c[:, g], {a: [p[r][:, k[g]] for p in v] for a, v in P.items()}
    return dict(genes=k[g], total=each(sub, corrected_score(B[:, g], C[:, g], np.sqrt(total[g]))), rel_total=total[g], rel_within=inner[g],
                within=each(sub, lambda p: corrected_score(b, c, np.sqrt(inner[g]))(residual(p, l))))


def expression_clusters(y, k, seed=0):
    from sklearn.cluster import KMeans
    from sklearn.utils.extmath import randomized_svd
    U, S, _ = randomized_svd(np.clip(zscore(y), -10, 10), 20, random_state=seed)
    return KMeans(k, n_init=3, random_state=seed).fit_predict(U * S)


# ---- endpoint 4

def moran(X, um, k=10):
    n = cKDTree(um).query(um, k + 1)[1][:, 1:]
    W = sparse.csr_matrix((np.full(n.size, 1 / k, np.float32), n.ravel(), np.arange(0, n.size + 1, k)), shape=(len(um), len(um)))
    z = zscore(X).astype(np.float32)
    return (z * (W @ z)).mean(0)


class Bins:
    def __init__(self, um):
        key, at, n = np.unique(np.floor(um / BIN).astype(int), axis=0, return_inverse=True, return_counts=True)
        good = np.flatnonzero(n >= MIN_CELLS)
        self.n, self.xy = len(good), (key[good] + .5) * BIN
        at = at.ravel()
        r = np.flatnonzero(np.isin(at, good))
        self.M = sparse.csr_matrix((1 / n[at[r]], (np.searchsorted(good, at[r]), r)), shape=(len(good), len(um)))
        self.mirror = cKDTree(self.xy).query(self.xy.min(0) + self.xy.max(0) - self.xy)[1] if self.n else None

    def __call__(self, X):
        return self.M @ np.asarray(X, np.float64)


def niches(X, near, k):
    from sklearn.cluster import KMeans
    X = zscore(X[near].mean(1))
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    F = U[:, :10] * S[:10]
    return [KMeans(q, n_init=5, random_state=0).fit_predict(F) for q in k]


# ---- all endpoints of one half

def evaluate(s, h, tr, te, stored):
    Bf, Cf = (s.dense(a, te, slice(None)) for a in "BC")
    rel = corr(Bf, Cf)
    good = np.flatnonzero(rel >= MIN_REL)
    I = np.where((Bf > 0).mean(0) >= .02, moran(Bf, s.um[te]), -1)
    svg = np.argsort(-I, kind="stable")[:DOMAIN_GENES]
    marks = np.flatnonzero(np.isin(s.names, [g for k in O.SIGNATURE for g in O.LEAF[k]]))
    use = np.unique(np.concatenate([good, svg, marks]))
    at = {c: j for j, c in enumerate(use)}
    to = lambda cols: np.array([at[c] for c in cols], int)
    cen, near = candidates(s, h, tr)
    zt = s.Z[te]
    zt = zt - zt.mean(0)
    P = {a: [(zt @ w).astype(np.float32) for w in v] for a, v in weights(s, tr, near, stored, h, use).items()}
    B, C, names = Bf[:, use], Cf[:, use], s.names[use]
    del Bf, Cf
    out = dict(half=h, n_train=len(tr), n_test=len(te))

    # E1, gene by gene
    g = to(good)
    sub = {a: [p[:, g] for p in v] for a, v in P.items()}
    r = each(sub, corrected_score(B[:, g], C[:, g], np.sqrt(rel[good])))
    full = stored[f"{h}|r|4x75|chosen"][0] / np.sqrt(stored[f"{h}|rel"])
    out["e1"] = dict(genes=names[g].tolist(), rel=np.round(rel[good], 4).tolist(), titles=s.titles[good].tolist(), expr=np.round(s.dense("y", te, good).mean(0), 4).tolist(), r=lists({**r, "full_method": full}))
    pairs = dict(public="public", random="4x75|random", vopt="4x75|identity", reference="within")
    out["repeat"] = max(float(np.abs(r[a] * np.sqrt(rel[good]) - stored[f"{h}|r|{b}"][1]).max()) for a, b in pairs.items()) if len(good) == len(stored[f"{h}|genes"]) else 9.

    # E2
    Yt = s.Y[te][:, s.pub]
    lab = drop_small(assign(Yt, s.names), 50)
    free = g[~np.isin(names[g], list(O.HELD_OUT))]
    kinds = [int(k) for k in np.unique(lab[lab >= 0])]
    out["cells"] = {c: int((lab == k).sum()) for k, c in enumerate(O.COMPARTMENT)} | {"unclear": int((lab < 0).sum())}
    if len(kinds) >= 2 and (lab >= 0).sum() >= 300:
        w = within(P, B, C, lab, free)
        if w:
            out["e2"] = dict(genes=names[w["genes"]].tolist(), total=lists(w["total"]), within=lists(w["within"]))
        out["e2_each"] = {}
        for k in kinds:
            c = np.flatnonzero(lab == k)
            q = corr(B[c][:, free], C[c][:, free])
            j = free[q >= MIN_REL]
            if len(c) >= 100 and len(j) >= 5:
                out["e2_each"][list(O.COMPARTMENT)[k]] = dict(cells=len(c), genes=len(j), r={a: float(v.mean()) for a, v in each({a: [p[c][:, j] for p in v] for a, v in P.items()}, corrected_score(B[c][:, j], C[c][:, j], np.sqrt(q[q >= MIN_REL]))).items()})
    side = np.array([zlib.crc32(x.encode()) % 2 for x in names[g]])
    fine = []
    for q in (0, 1):
        by = good[side == q]
        if (side == q).sum() < 20 or (side != q).sum() < 10:
            continue
        w = within(P, B, C, drop_small(expression_clusters(s.dense("y", te, by), 10), 30), g[side != q])
        if w:
            fine.append({x: {a: float(v.mean()) for a, v in w[x].items()} for x in ("total", "within")} | dict(genes=len(w["genes"])))
    if fine:
        out["e2_fine"] = dict(genes=sum(f["genes"] for f in fine), **{x: {a: float(np.mean([f[x][a] for f in fine])) for a in ARMS} for x in ("total", "within")})

    # E3
    bins, out["e3"] = Bins(s.um[te]), {}
    zb, zc = zscore(B), zscore(C)
    for k in O.SIGNATURE:
        j = np.flatnonzero(np.isin(names, O.LEAF[k]))
        if len(j) < 3:
            continue
        b, c, f = zb[:, j].mean(1, keepdims=True), zc[:, j].mean(1, keepdims=True), {a: [p[:, j].mean(1, keepdims=True) for p in v] for a, v in P.items()}
        d, q = dict(genes=len(j)), corr(b, c)[0]
        if q >= MIN_REL:
            d.update(rel=float(q), cell={a: float(v[0]) for a, v in each(f, corrected_score(b, c, q ** .5)).items()})
        if bins.n >= MIN_BINS:
            b, c = bins(b), bins(c)
            q = corr(b, c)[0]
            if q >= MIN_REL:
                d.update(rel_bin=float(q), bin={a: float(v[0]) for a, v in each({a: [bins(p) for p in v] for a, v in f.items()}, corrected_score(b, c, q ** .5)).items()})
        out["e3"][k] = d

    # E4
    if bins.n >= MIN_BINS:
        j = to(svg[:SVG])
        b, c, f = bins(B[:, j]), bins(C[:, j]), {a: [bins(p[:, j]) for p in v] for a, v in P.items()}
        q = corr(b, c)
        ok = q >= MIN_REL
        r = each(f, lambda p: corr(p, c))
        out["e4a"] = dict(bins=bins.n, genes=names[j].tolist(), moran=np.round(I[svg[:SVG]], 4).tolist(), rel=np.round(q, 4).tolist(), r=lists(r), corrected={a: float((v[ok] / np.sqrt(q[ok])).mean()) for a, v in r.items()},
                          mirrored={a: float(v.mean()) for a, v in each(f, lambda p: corr(p[bins.mirror], c)).items()}, half_B=float(q.mean()),
                          moran_of_map={a: float(v.mean()) for a, v in each({a: [p[:, j] for p in v] for a, v in P.items()}, lambda p: moran(p, s.um[te]), 1).items()})
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    j, near15 = to(svg), cKDTree(s.um[te]).query(s.um[te], 15)[1]
    truth, again = niches(C[:, j], near15, KS), niches(B[:, j], near15, KS)
    both = lambda L: np.array([[m(t, l) for t, l in zip(truth, L)] for m in (adjusted_rand_score, normalized_mutual_info_score)])
    r = each({a: [p[:, j] for p in v] for a, v in P.items()}, lambda p: both(niches(p, near15, KS)), 3)
    out["e4b"] = {m: {str(k): {a: float(v[x, y]) for a, v in (r | {"ceiling": both(again)}).items()} for y, k in enumerate(KS)} for x, m in enumerate(("ari", "nmi"))}
    return out


def section(i, sham=False):
    s, stored, out = Section(i, sham), np.load(CACHE / f"regions/{i}.npz"), []
    for h, (tr, te) in enumerate(s.halves()):
        if f"{h}|genes" in stored:
            out.append(evaluate(s, h, tr, te, stored))
    return dict(id=i, unit=s.unit, patient=s.patient, organ=s.organ, halves=out)
