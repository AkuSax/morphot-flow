"""All arms of SPEC section 3 from second moments and sparse counts. Same arithmetic as calibrator.py and compare.py, checked in test_bench.py.

The public prediction is linear, P = Z W, so a fit needs of every fold only n, sums and Z'Z, Z'Y, sum Y^2 and the number of cells with a count.
With C = Q s Q' and T = Z'R the ridge posterior is D = Q phi Q'T, phi = a / (1 + a s); this is the primal route of calibrator.Block and equals its dual route.
Scores need Z'Z of the target cells and Z'B, Z'C of their thinned halves, never a targets x genes matrix.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

from explore.v2.a3_calibration import calibrator as K

GRID, FIXED, CHUNK = K.GRID, 2e-5, 20000
ARMS = ("ridge", "fixed", "local", "cap800", "two")


# ---------- counts ----------
def lognorm(block, panel):
    total = np.maximum(np.asarray(block.sum(1)).ravel(), 1)
    y = block[:, panel].astype(np.float64)
    y.data = np.log1p(100. * y.data / np.repeat(total, np.diff(y.indptr)))
    return y


def thin(block, rng):
    """Two halves. Zeros draw nothing, so this equals rng.binomial of the dense block, also in pieces."""
    half, rest = block.copy(), block.copy()
    half.data = rng.binomial(block.data.astype(np.int64), .5)
    rest.data = block.data - half.data
    return half, rest


def cross(Z, M):
    return np.asarray(M.T @ Z).T


@dataclass
class Moments:
    """Sums over the cells of one fold."""
    n: int
    z: np.ndarray
    zz: np.ndarray
    zy: np.ndarray
    y: np.ndarray
    yy: np.ndarray
    seen: np.ndarray

    def __add__(self, o):
        return Moments(*(getattr(self, k) + getattr(o, k) for k in self.__dataclass_fields__))


def moments(Z, counts, index, panel):
    out = None
    for k in range(0, max(len(index), 1), CHUNK):
        i = index[k:k + CHUNK]
        z, y = Z[i].astype(np.float64), lognorm(counts[i], panel)
        m = Moments(len(i), z.sum(0), z.T @ z, cross(z, y), np.asarray(y.sum(0)).ravel(), np.asarray(y.multiply(y).sum(0)).ravel(),
                    np.bincount(y.indices[y.data > 0], minlength=len(panel)))
        out = m if out is None else out + m
    return out


# ---------- co-expression ----------
def spectrum(B, C, seed=0):
    """V and lam of calibrator.spectrum for sparse halves, without the permutation edge, which cap and two do not use. Same three routes."""
    n, G = B.shape
    r, stats = min(K.MAX_RANK, max(G - 1, 1)), []
    if G <= min(2 * n, 1500) or 2 * n > 1500:
        for M in (B, C):
            m = np.asarray(M.mean(0)).ravel()
            dense = [M[:, k:k + 500].toarray().std(0) for k in range(0, G, 500)]
            stats.append((m, np.maximum(np.concatenate(dense), 1e-6)))
        (mb, sb), (mc, sc) = stats
    if G <= min(2 * n, 1500):
        M = (np.asarray((B.T @ C).todense()) - n * np.outer(mb, mc)) / np.outer(sb, sc)
        lam, V = eigh((M + M.T) / 2 / n, subset_by_index=[G - r, G - 1], check_finite=False)
        return V[:, ::-1], lam[::-1]
    if 2 * n <= 1500:
        W = np.vstack([(M - m) / s for M in (B.toarray(), C.toarray()) for m, s in [K.standardiser(M)]])
        T = W @ W.T
        if not np.trace(T) > 0:
            return np.zeros((G, 0)), np.zeros(0)
        T[np.diag_indices(2 * n)] += 1e-12 * np.trace(T)
        L = K.cholesky(T, lower=True, check_finite=False)
        k = min(r, 2 * n)
        M = L[:n].T @ L[n:]
        lam, E = eigh((M + M.T) / 2 / n, subset_by_index=[2 * n - k, 2 * n - 1], check_finite=False)
        real = lam > 1e-9 * G
        lam, E = lam[real], E[:, real]
        V, _ = np.linalg.qr(W.T @ K.solve_triangular(L, E, lower=True, trans=1, check_finite=False))
        return V[:, ::-1], lam[::-1]
    Bt, Ct = B.T.tocsr(), C.T.tocsr()

    def times(v):
        v = v.ravel()
        b, c = v / sb, v / sc
        b, c = B @ b - mb @ b, C @ c - mc @ c
        return ((Bt @ c - mb * c.sum()) / sb + (Ct @ b - mc * b.sum()) / sc) / 2 / n
    lam, V = eigsh(LinearOperator((G, G), matvec=times, dtype=float), k=r, which="LA", v0=np.random.default_rng(seed).normal(size=G), tol=1e-9)
    q = np.argsort(lam)[::-1]
    return V[:, q], lam[q]


# ---------- one training set ----------
class Block:
    """calibrator.Block from moments. The eigenvectors of Z'Z do not depend on the gene mask, so arms share them."""

    def __init__(self, m):
        if m.n < 1:
            raise K.CalibrationError("no training cells")
        self.m, self.n = m, m.n
        self.zm, self.ym = m.z / m.n, m.y / m.n
        self.ys = np.maximum(np.sqrt(np.maximum(m.yy / m.n - self.ym ** 2, 0)), 1e-6)
        self.C = m.zz - m.n * np.outer(self.zm, self.zm)
        self.genes = np.flatnonzero(m.seen >= max(3, .01 * m.n))
        self.size = float(np.trace(self.C)) / m.n

    def ready(self, tuned=True):
        if tuned and not len(self.genes):
            raise K.CalibrationError(f"no eligible genes in {self.n} training cells")
        if not 1e-12 * float(np.trace(self.m.zz)) < self.size * self.n < np.inf:
            raise K.CalibrationError("training features do not vary")
        s, self.Q = eigh(self.C, driver="evd", check_finite=False)
        self.s = np.maximum(s, 0)
        return self

    def cross(self, genes):
        """Z'Y of the standardised RNA."""
        x = self.m.zy[:, genes]
        x -= np.outer(self.zm, self.m.y[genes])
        x /= self.ys[genes]
        return x

    def held(self, v):
        """Held-out moments in the frame of this training set: Gram, Z'Y and sum Y^2 of the standardised RNA."""
        if v.n < 1:
            raise K.CalibrationError("no held-out cells")
        k = self.genes
        ym, ys = self.ym[k], self.ys[k]
        g = v.zz - np.outer(v.z, self.zm) - np.outer(self.zm, v.z) + v.n * np.outer(self.zm, self.zm)
        x = v.zy[:, k]
        x -= np.outer(self.zm, v.y[k] - v.n * ym)
        x -= np.outer(v.z, ym)
        x /= ys
        return g, x, float(((v.yy[k] - 2 * ym * v.y[k] + v.n * ym ** 2) / ys ** 2).sum())

    def phi(self, g, l=1.):
        a = g / self.size
        return a * l / (1 + a * l * self.s)

    def D(self, g, x, l=1.):
        """Q phi Q' x"""
        return (self.Q * self.phi(g, l)) @ self.Q.T @ x


class Loss:
    """Held-out loss of one fold for every strength. T = Z'R of the training cells and H = Z'R of the held-out cells, both p x genes.
    In the eigenbasis X = Q'T, and the loss needs only X X', the diagonal of Q'H X' and Q' g Q."""

    def __init__(self, b, g, SS, HT, total):
        self.b, Q = b, b.Q
        self.AA, self.S, self.every, self.total = Q.T @ g @ Q, Q.T @ SS @ Q, np.einsum("ij,ij->j", Q, HT @ Q), total

    def quad(self, S, lin, l=1.):
        AS = self.AA * S
        q = np.stack([self.b.phi(g, l) for g in GRID])
        return np.einsum("ij,ij->i", q @ AS, q) - 2 * q @ lin

    def ridge(self):
        return self.total + self.quad(self.S, self.every)

    def cap(self, V, lam, TV, HV):
        """TV = T V and HV = H V for the modules V."""
        l, d = K.sigma("cap800", (V, lam, None, None, None), len(self.b.genes), self.b.n)[1:]
        XV = self.b.Q.T @ TV[:, :len(l)]
        lin = (self.b.Q.T @ HV[:, :len(l)]) * XV
        e = self.total + self.quad(self.S - XV @ XV.T, self.every - lin.sum(1), d)
        return e + sum(self.quad(np.outer(XV[:, k], XV[:, k]), lin[:, k], l[k]) for k in range(len(l)))

    def two(self, TV, HV):
        """Losses on the product grid, outside x inside. The two parts of D are orthogonal over genes, so the loss is a sum."""
        XV = self.b.Q.T @ TV[:, :K.RANK]
        lin, inner = ((self.b.Q.T @ HV[:, :K.RANK]) * XV).sum(1), XV @ XV.T
        return self.total + self.quad(self.S - inner, self.every - lin)[:, None] + self.quad(inner, lin)[None]


def fold(b, v, W, want_local, want_public):
    """(Loss of the local arm, Loss of the public arms, function V -> T V, H V) from four large products."""
    g, zy, total = b.held(v)
    zr = b.cross(b.genes)
    SS, HT = zr @ zr.T, zy @ zr.T
    local = Loss(b, g, SS, HT, total) if want_local else None
    if not want_public:
        return local, None, None
    U = W[:, b.genes]
    RW, HW, WW = zr @ U.T, zy @ U.T, U @ U.T                    # T = zr - C U, H = zy - g U
    CR, WC = b.C @ RW.T, WW @ b.C
    public = Loss(b, g, SS - CR - CR.T + b.C @ WC, HT - HW @ b.C - g @ RW.T + g @ WC, total - 2 * float(np.trace(HW)) + float((g * WW).sum()))

    def project(V):
        UV = U @ V
        return zr @ V - b.C @ UV, zy @ V - g @ UV
    return local, public, project


@dataclass
class Fit:
    D: np.ndarray | None                                        # None: zero
    center: np.ndarray | None
    status: str
    strength: float | list | None = None
    reason: str | None = None
    failures: dict = field(default_factory=dict)
    losses: np.ndarray | None = None


def halves(counts, folds, panel, seed):
    """Thinned halves of the training cells, in window order, as acquired.prepare."""
    train = np.concatenate(folds)
    return [lognorm(h, panel) for h in thin(counts[train], np.random.default_rng([seed, 0]))]


def fit(parts, W, arms=ARMS, thinned=None, need=2, fixed_mask=False):
    """{arm: Fit}. parts: Moments per fold. thinned: halves(...), needed by cap800 and two. need: valid folds that a tuned fit must have.

    fixed_mask False: the fixed arm corrects every gene, as in A2 and H22."""
    n, G = [p.n for p in parts], W.shape[1]
    tuned, out = [a for a in arms if a != "fixed"], {}
    spectral = [a for a in tuned if a in ("cap800", "two")]
    loss = {a: np.full((len(parts), len(GRID) ** (1 + (a == "two"))), np.nan) for a in tuned}
    bad, edge = {a: {} for a in arms}, np.r_[0, np.cumsum(n)]

    def modules(b, keep):
        with np.errstate(all="ignore"):
            V, lam = spectrum(*(h[keep][:, b.genes] for h in thinned))
        if not np.isfinite(V).all() or not np.isfinite(lam).all():
            raise K.CalibrationError("nonfinite co-expression")
        return V, lam

    def attempt(names, do, q):
        try:
            return do()
        except K.FAILURES as error:
            bad_reason = K.reason(error)
            for a in names:
                if q is None:
                    final[a] = bad_reason
                else:
                    bad[a][q] = bad_reason

    for q in range(len(parts)) if tuned else ():
        def start():
            if not n[q]:
                raise K.CalibrationError("no held-out cells")
            b = Block(sum((p for k, p in enumerate(parts) if k != q and k != (q == 0)), parts[int(q == 0)])).ready()
            return b, fold(b, parts[q], W, "local" in tuned, bool(set(tuned) - {"local"}))
        got = attempt(tuned, start, q)
        if got is None:
            continue
        b, (alone, joint, project) = got
        size, keep = n[q] * len(b.genes), np.r_[np.arange(edge[q]), np.arange(edge[q + 1], edge[-1])]
        if alone:
            loss["local"][q] = alone.ridge() / size
        if "ridge" in tuned:
            loss["ridge"][q] = joint.ridge() / size
        if spectral:
            spec = attempt(spectral, lambda: modules(b, keep), q)
            if spec is not None:
                TV, HV = project(spec[0])
                if "cap800" in spectral:
                    loss["cap800"][q] = joint.cap(*spec, TV, HV) / size
                if "two" in spectral:
                    loss["two"][q] = joint.two(TV, HV).ravel() / size
        for a in tuned:
            if q not in bad[a] and not np.isfinite(loss[a][q]).all():
                bad[a][q] = "nonfinite validation loss"
            if q in bad[a]:
                loss[a][q] = np.nan

    final, pick = {}, {}
    for a in tuned:
        ok = np.isfinite(loss[a]).all(1)
        if ok.sum() < need:
            final[a] = f"{int(ok.sum())} valid folds, {need} needed"
        else:
            pick[a] = int(np.argmin(loss[a][ok].mean(0)))
    names = [a for a in tuned if a in pick]
    todo = names + (["fixed"] if "fixed" in arms else [])
    b = attempt(todo, lambda: Block(sum(parts[1:], parts[0])).ready(False), None) if todo else None
    if b is not None and names and not len(b.genes):
        final.update({a: f"no eligible genes in {b.n} training cells" for a in names})
        names = []

    def whole(genes, x):
        D = np.zeros((len(b.zm), G))
        D[:, genes] = x
        return D
    if b is not None:
        if "fixed" in arms:
            k = b.genes if fixed_mask else np.arange(G)
            out["fixed"] = Fit(whole(k, b.D(FIXED * b.size, b.cross(k) - b.C @ W[:, k])), b.zm, "fitted", FIXED)
        k = b.genes
        zr = b.cross(k) if names else None
        T = zr - b.C @ W[:, k] if set(names) - {"local"} else None
        spec = attempt([a for a in names if a in spectral], lambda: modules(b, np.arange(edge[-1])), None) if set(names) & set(spectral) else None
        for a in names:
            if a in final:
                continue
            g = [float(GRID[j]) for j in divmod(pick[a], len(GRID))] if a == "two" else float(GRID[pick[a]])
            if not np.any(g):
                out[a] = Fit(None, b.zm, "zero", g)
                continue
            if a in ("ridge", "local"):
                x = b.D(g, T if a == "ridge" else zr)
            elif a == "two":
                V = spec[0][:, :K.RANK]
                TV = T @ V
                x = b.D(g[0], T) + (b.D(g[1], TV) - b.D(g[0], TV)) @ V.T
            else:
                V, l, d = K.sigma("cap800", (*spec, None, None, None), len(k), b.n)
                TV = T @ V
                x = b.D(g, T, d) + (np.column_stack([b.D(g, TV[:, j], l[j]) for j in range(len(l))]) - b.D(g, TV, d)) @ V.T
            out[a] = Fit(whole(k, x), b.zm, "fitted", g)
    for a in arms:
        if a in out and out[a].D is not None and not np.isfinite(out[a].D).all():
            final[a] = "nonfinite weights"
        if a in final:
            text = "; ".join(sorted(set(bad[a].values())))
            out[a] = Fit(None, None, "failed", None, final[a] + (f" (folds: {text})" if text else ""))
        out[a].failures, out[a].losses = {int(k): v for k, v in bad[a].items()}, loss.get(a)
    return {a: out[a] for a in arms}


def fit_cells(Z, counts, folds, W, panel, seed, arms=ARMS, need=2, fixed_mask=False):
    """({arm: Fit}, basis). fit() on the cells of the folds.

    With fewer cells than features, features and public weights are first rotated into the span of these cells (Z = Z V V' for them), which
    changes nothing in the fit and makes it small. Then the D of a Fit is in that basis: the correction is V D. basis is None without rotation."""
    train = np.concatenate(folds)
    thinned = halves(counts, folds, panel, seed) if {"cap800", "two"} & set(arms) else None
    if not 0 < len(train) < .8 * W.shape[0]:
        return fit([moments(Z, counts, f, panel) for f in folds], W, arms, thinned, need, fixed_mask), None
    z = Z[train].astype(np.float64)
    V = np.linalg.qr(z.T)[0]
    z, block, at = z @ V, counts[train], np.split(np.arange(len(train)), np.cumsum([len(f) for f in folds])[:-1])
    out = fit([moments(z, block, i, panel) for i in at], V.T @ W, arms, thinned, need, fixed_mask)
    for f in out.values():
        f.center = None if f.center is None else V @ f.center
    return out, V


# ---------- scores ----------
class Score:
    """compare.py's score of Z (W + D) for a fixed set of targets, from second moments."""

    def __init__(self, Z, counts, index, panel, seed, W):
        rng, G = np.random.default_rng([seed, 1]), len(panel)
        self.n = n = len(index)
        if n < 2:
            raise ValueError("fewer than two targets")
        p = W.shape[0]
        z, zz, t, bc = np.zeros(p), np.zeros((p, p)), [[np.zeros((p, G)), np.zeros(G), np.zeros(G)] for _ in "BC"], np.zeros(G)
        for k in range(0, n, CHUNK):
            i = index[k:k + CHUNK]
            x, both = Z[i].astype(np.float64), [lognorm(h, panel) for h in thin(counts[i], rng)]
            z, zz = z + x.sum(0), zz + x.T @ x
            for s, y in zip(t, both):
                s[0] += cross(x, y)
                s[1] += np.asarray(y.sum(0)).ravel()
                s[2] += np.asarray(y.multiply(y).sum(0)).ravel()
            bc += np.asarray(both[0].multiply(both[1]).sum(0)).ravel()
        self.C = zz - np.outer(z, z) / n
        self.t = [(a - np.outer(z / n, b), np.maximum(c - b ** 2 / n, 0)) for a, b, c in t]
        d = np.sqrt(self.t[0][1] * self.t[1][1])
        self.rel = np.divide(bc - t[0][1] * t[1][1] / n, d, out=np.zeros(G), where=d > 1e-9)
        self.good, self.W = self.rel >= .10, W
        self.CW = self.C @ W
        self.var = (W * self.CW).sum(0)
        self.cov = [(W * a).sum(0) for a, _ in self.t]

    def rotated(self, V):
        """The same scores for corrections V D, given D."""
        if V is None:
            return self
        q = object.__new__(Score)
        q.__dict__.update(self.__dict__, C=V.T @ self.C @ V, CW=V.T @ self.CW, t=[(V.T @ a, b) for a, b in self.t])
        return q

    def genes(self, D, base):
        var, cov = (self.var, self.cov) if base else (0., (0., 0.))
        if D is not None:
            x = self.C @ D
            var = var + (D * (x + 2 * self.CW if base else x)).sum(0)
            cov = [c + (D * a).sum(0) for c, (a, _) in zip(cov, self.t)]
        out = 0
        for c, (_, ss) in zip(cov, self.t):
            d = np.sqrt(np.maximum(var, 0) * ss)
            out = out + np.divide(c, d, out=np.zeros(len(ss)), where=d > 1e-9)
        return out / 2

    def __call__(self, D=None, base=True):
        """base False: the prediction is Z D alone (local arms); no D gives 0."""
        raw = self.genes(D, base)
        good = self.good
        return dict(raw=float(raw.mean()), corrected=float((raw[good] / np.sqrt(self.rel[good])).mean()) if good.any() else None)
