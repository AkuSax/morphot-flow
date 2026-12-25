"""s10 calculations. No file access here, so tests can use synthetic data. See PROTOCOL.md."""
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

MARKERS = {
    "AT2": "SFTPC SFTPD LAMP3 SFTA2 PGC NAPSA",
    "AT1": "AGER RTKN2",
    "secretory": "SCGB1A1 SCGB3A2 MUC5B MUC5AC BPIFA1",
    "ciliated": "FOXJ1 C20orf85 AGR3",
    "basal": "KRT5 KRT14 KRT15 TP63 KRT17",
    "epithelial_other": "EPCAM NKX2-1",
    "fibroblast": "COL1A1 COL1A2 COL3A1 DCN LUM MFAP5 PI16 SFRP2 PDGFRA CTHRC1",
    "endothelial": "PECAM1 CLDN5 RAMP2 APLNR CA4 ACKR1 PLVAP KDR FCN3 CCL21",
    "myeloid": "CD68 MARCO MRC1 MS4A7 C1QC AIF1 LYZ FCN1 S100A12 S100A8 S100A9 MCEMP1",
    "T_NK": "CD3D CD3E CD3G TRAC CD2 NKG7 GNLY CD8A IL7R",
    "B_plasma": "JCHAIN MS4A1 CD79A TNFRSF17 DERL3",
    "mast": "CPA3 TPSAB1 KIT",
}
TYPES = list(MARKERS)
BROAD = ["epithelial", "fibroblast", "endothelial", "myeloid", "lymphoid_mast"]
TO_BROAD = np.array([0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 4, 4])
ALPHAS = 10.0 ** np.arange(1, 7)
SWAP_UM = 30.0


def thirds(Y, rng):
    T = rng.binomial(Y, 1 / 3)
    B = rng.binomial(Y - T, 0.5)
    return T, B, Y - T - B


def scale(Y):
    Y = Y.astype(np.float32)
    return np.log1p(100 * Y / np.maximum(Y.sum(1, keepdims=True), 1))


def assign(T, genes):
    """Lineage index per cell from the typing third; -1 is unassigned."""
    col = {g: i for i, g in enumerate(genes)}
    S = np.stack([T[:, [col[g] for g in m.split() if g in col]].sum(1) for m in MARKERS.values()], 1)
    top = S.argmax(1)
    two = np.sort(S, 1)[:, -2:]
    return np.where((two[:, 1] >= 2) & (two[:, 1] > two[:, 0]), top, -1)


def nearest(tree, xy, query, k, pool=None, exclude=None):
    """k nearest pool cells of each query cell, never itself or `exclude`; -1 pads."""
    pool = np.arange(len(xy)) if pool is None else pool
    m = min(k + 2, len(pool))
    j = pool[tree.query(xy[query], k=m)[1].reshape(len(query), m)]
    bad = j == query[:, None]
    if exclude is not None:
        bad |= j == exclude[:, None]
    order = np.argsort(bad, axis=1, kind="stable")
    j, bad = np.take_along_axis(j, order, 1), np.take_along_axis(bad, order, 1)
    return np.where(bad, -1, j)[:, :k]


def mean_of(N, values):
    """Mean of values over each row of neighbour ids, skipping -1."""
    ok = N >= 0
    n = ok.sum(1)
    W = sparse.csr_matrix((np.repeat(1 / np.maximum(n, 1), n).astype(np.float32), N[ok],
                           np.concatenate([[0], np.cumsum(n)])), (len(N), len(values)))
    return np.asarray(W @ values, np.float32)


class Cells:
    """One sample: positions, types, scaled full counts, and the context design of any cells."""

    def __init__(self, xy, full, lab, depth, n_types):
        self.xy, self.full, self.lab, self.depth, self.K = xy, full, lab, depth, n_types
        self.tree = cKDTree(xy)
        self.by = {t: np.flatnonzero(lab == t) for t in range(n_types)}
        self.trees = {t: cKDTree(xy[i]) for t, i in self.by.items() if len(i)}
        self.onehot = np.zeros((len(xy), n_types), np.float32)
        self.onehot[lab >= 0, lab[lab >= 0]] = 1

    def design(self, t, q, exclude=None):
        """Shared columns Z (n, p) and gene-specific columns V (n, genes, 4) for cells q of type t."""
        V = [mean_of(nearest(self.tree, self.xy, q, k, exclude=exclude), self.full) for k in (3, 10, 50)]
        V.append(mean_of(nearest(self.trees[t], self.xy, q, 10, self.by[t], exclude), self.full))
        frac = mean_of(nearest(self.tree, self.xy, q, 50, exclude=exclude), self.onehot)
        Z = np.column_stack([np.ones(len(q), np.float32), frac, self.depth[q]])
        return Z, np.stack(V, 2)

    def partner(self, t, q):
        """Nearest other cell of the same type within SWAP_UM, or -1."""
        j = nearest(self.trees[t], self.xy, q, 1, self.by[t])[:, 0]
        far = (j < 0) | (np.hypot(*(self.xy[np.maximum(j, 0)] - self.xy[q]).T) > SWAP_UM)
        return np.where(far, -1, j)


def stats(Z, V, yB, yC, chunk=4000):
    """Sufficient statistics per gene, mean-scaled, for the least-squares baseline."""
    n, p, G = len(Z), Z.shape[1] + V.shape[2], V.shape[1]
    XX, XB, XC = np.zeros((G, p, p)), np.zeros((G, p)), np.zeros((G, p))
    q = Z.shape[1]
    for i in range(0, n, chunk):
        z = Z[i:i + chunk].astype(np.float64)
        v = np.moveaxis(V[i:i + chunk].astype(np.float64), 1, 0)  # genes, cells, 4
        XX[:, :q, :q] += z.T @ z
        zv = np.matmul(z.T, v)
        XX[:, :q, q:] += zv
        XX[:, q:, :q] += zv.transpose(0, 2, 1)
        XX[:, q:, q:] += np.matmul(v.transpose(0, 2, 1), v)
        for y, out in ((yB, XB), (yC, XC)):
            yy = y[i:i + chunk].astype(np.float64)
            out[:, :q] += (z.T @ yy).T
            out[:, q:] += np.matmul(v.transpose(0, 2, 1), yy.T[:, :, None])[:, :, 0]
    B, C = yB.astype(np.float64), yC.astype(np.float64)
    return dict(n=n, XX=XX / n, XB=XB / n, XC=XC / n, B=B.mean(0), C=C.mean(0),
                BB=(B * B).mean(0), CC=(C * C).mean(0), BC=(B * C).mean(0))


def fit_baseline(S, drop_depth=False):
    n = sum(s["n"] for s in S)
    XX = sum(s["n"] * s["XX"] for s in S) / n
    Xy = sum(s["n"] * (s["XB"] + s["XC"]) / 2 for s in S) / n
    p = XX.shape[1]
    keep = np.ones(p, bool)
    if drop_depth:
        keep[p - 5] = False
    A = XX[:, keep][:, :, keep] + 1e-7 * np.eye(keep.sum())
    b = np.zeros_like(Xy)
    b[:, keep] = np.linalg.solve(A, Xy[:, keep, None])[:, :, 0]
    return b


def predict_baseline(b, Z, V):
    q = Z.shape[1]
    return (Z @ b[:, :q].T.astype(np.float32)) + np.einsum("ngk,gk->ng", V, b[:, q:].astype(np.float32))


def moments(s, b):
    """Within-donor residual covariance and variances of replicates B and C."""
    q = np.einsum("gi,gij,gj->g", b, s["XX"], b)
    m = (b * s["XX"][:, 0]).sum(1)  # column 0 is the intercept: that row holds the column means
    mb, mc = s["B"] - m, s["C"] - m
    cov = s["BC"] - (b * (s["XB"] + s["XC"])).sum(1) + q - mb * mc
    vb = s["BB"] - 2 * (b * s["XB"]).sum(1) + q - mb ** 2
    vc = s["CC"] - 2 * (b * s["XC"]).sum(1) + q - mc ** 2
    return cov, vb, vc


def reliability(S, b):
    M = [moments(s, b) for s in S]
    cov, vb, vc = (sum(s["n"] * m[i] for s, m in zip(S, M)) for i in range(3))
    return cov / np.sqrt(np.maximum(vb * vc, 1e-20))


def centre(a):
    return a - a.mean(0)


def corr(P, T):
    """Per-column Pearson r; constant prediction or truth gives 0."""
    P, T = centre(P.astype(np.float64)), centre(T.astype(np.float64))
    d = np.sqrt((P ** 2).sum(0) * (T ** 2).sum(0))
    return np.where(d > 1e-10, (P * T).sum(0) / np.maximum(d, 1e-10), 0.0)


def ridge(Zs, Ys):
    """Zs, Ys: per training donor, already for one type. Penalty by inner leave-one-donor-out."""
    Zs, Ys = [centre(z) for z in Zs], [centre(y) for y in Ys]
    S = [(z.T @ z, z.T @ y) for z, y in zip(Zs, Ys)]
    A, c = sum(s[0] for s in S), sum(s[1] for s in S)

    def solve(A, c):
        w, V = np.linalg.eigh(A.astype(np.float64))
        V = V.astype(np.float32)
        Vc = V.T @ c
        return lambda a: V @ (Vc / (np.maximum(w, 0) + a).astype(np.float32)[:, None])

    score = np.zeros(len(ALPHAS))
    for k, (z, y) in enumerate(zip(Zs, Ys)):
        if len(z) < 20:
            continue
        f = solve(A - S[k][0], c - S[k][1])
        score += [corr(z @ f(a), y).mean() for a in ALPHAS]
    return solve(A, c)(ALPHAS[score.argmax()])


def t_summary(x):
    from scipy import stats as st
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        return dict(mean=float(x.mean()) if n else None, lo=None, hi=None, n=n, above=int((x > 0).sum()))
    h = st.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return dict(mean=float(x.mean()), lo=float(x.mean() - h), hi=float(x.mean() + h), n=n,
                above=int((x > 0).sum()))


def positive(s):
    return s["lo"] is not None and s["lo"] > 0 and s["above"] >= s["n"] - 1 and s["n"] >= 7


def verdict(r, ratio, excess, share, perm_diff, ceiling, planted_ok):
    """The frozen rule. planted_ok: an effect of at most 0.10 x ceiling was detected."""
    if r["n"] < 7 or ceiling < 0.20:
        return "CANNOT TELL"
    if positive(r) and r["mean"] >= 0.03 and ratio["mean"] >= 0.10 and positive(perm_diff):
        if positive(excess) and share >= 0.5:
            return "CLEAR SIGNAL"
        return "SIGNAL NOT CELL-SPECIFIC"
    if ratio["hi"] < 0.10 and planted_ok:
        return "NO SIGNAL"
    return "CANNOT TELL"
