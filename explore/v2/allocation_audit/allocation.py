"""Conditional Gene-Allocation Score (Astra plan, section 6).  NumPy / SciPy only.

One "table" is the 2 x 2 count table of two spots i, j (rows) and two genes g, h (columns).  Conditionally on both
margins, X = c_ig follows Fisher's noncentral hypergeometric law (classical; not new here)

    p_eta(x | m) = C(R_i, x) C(R_j, K - x) exp(x eta - A_m(eta)),    L = max(0, K - R_j) <= x <= U = min(K, R_i)

with R_i = c_ig + c_ih, R_j = c_jg + c_jh, K = c_ig + c_jg and eta = f_ig - f_ih - f_jg + f_jh (f = log rate).
For a predicted log-rate matrix the same double difference is t, and

    S(t) = log p_t(X | m) - log p_0(X | m) = X t - log E_0[exp(t X)].

S is a gain over "no interaction".  It ignores any factor that multiplies a whole spot or a whole gene of the
predicted rates, because such factors cancel in t.  Degenerate tables (L = U) score exactly 0.
"""
import hashlib
import math

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import gammaln

EPS = np.finfo(float).eps
FLOORS = (1e-4, 1e-3, 1e-2)
PRIMARY_FLOOR = 1e-3                                  # fixed before any count table was scored
BANDS_UM = ((0.0, 150.0), (150.0, 400.0), (400.0, 1000.0), (1000.0, 2500.0))
PAIR_TYPES = ("random", "matched", "coexpressed")


def seed_for(*parts):
    return int(hashlib.sha256(("alloc-v1|" + "|".join(map(str, parts))).encode()).hexdigest()[:8], 16)


# ----------------------------------------------------------------------------- predictions -> positive rates
def rates_from_log1p(pred, floor=PRIMARY_FLOOR):
    """Frozen image-only conversion: rate = max(expm1(prediction), floor).  The floor acts BEFORE any later scaling."""
    with np.errstate(over="ignore"):
        r = np.expm1(np.minimum(np.asarray(pred, np.float64), 50.0))
    return np.maximum(r, floor)


def log_rates(rates):
    r = np.asarray(rates, np.float64)
    if not (r > 0).all() or not np.isfinite(r).all():
        raise ValueError("rates must be positive and finite")
    return np.log(r)


# ----------------------------------------------------------------------------- the 2 x 2 tables
class Tables:
    """Margins and null law of a list of tables.  The null law is computed once; every predictor reuses it.

    C: (spots, genes) integer counts.  i, j, g, h: equal-length index arrays."""

    CHUNK = 4_000_000                                  # flattened support points per block

    def __init__(self, C, i, j, g, h):
        C = np.asarray(C)
        self.i, self.j, self.g, self.h = (np.asarray(v, np.int64) for v in (i, j, g, h))
        cell = lambda a, b: np.rint(C[a, b]).astype(np.int64)
        self.cig, self.cih = cell(self.i, self.g), cell(self.i, self.h)
        self.cjg, self.cjh = cell(self.j, self.g), cell(self.j, self.h)
        self._finish()

    @classmethod
    def from_cells(cls, cig, cih, cjg, cjh):
        self = cls.__new__(cls)
        self.cig, self.cih, self.cjg, self.cjh = (np.atleast_1d(np.asarray(v, np.int64)) for v in (cig, cih, cjg, cjh))
        self.i = self.j = self.g = self.h = None
        self._finish()
        return self

    def _finish(self):
        for v in (self.cig, self.cih, self.cjg, self.cjh):
            if (v < 0).any():
                raise ValueError("negative count")
        self.n = len(self.cig)
        self.X = self.cig
        self.Ri = self.cig + self.cih
        self.Rj = self.cjg + self.cjh
        self.K = self.cig + self.cjg
        self.L = np.maximum(0, self.K - self.Rj)
        self.U = np.minimum(self.K, self.Ri)
        self.informative = self.U > self.L
        self.idx = np.flatnonzero(self.informative)
        self._build()

    def _build(self):
        idx = self.idx
        width = (self.U[idx] - self.L[idx] + 1).astype(np.int64)
        self.blocks = []
        start = 0
        cum = np.cumsum(width)
        while start < len(idx):
            base = cum[start] - width[start]
            stop = max(start + 1, int(np.searchsorted(cum, base + self.CHUNK, side="right")))
            sel, w = idx[start:stop], width[start:stop]
            off = np.r_[0, np.cumsum(w)[:-1]]
            rep = np.repeat(np.arange(len(sel)), w)
            x = np.arange(int(w.sum()), dtype=np.int64) - np.repeat(off, w) + np.repeat(self.L[sel], w)
            Ri, Rj, K = self.Ri[sel][rep], self.Rj[sel][rep], self.K[sel][rep]
            logw = (-gammaln(x + 1.0) - gammaln(Ri - x + 1.0) - gammaln(K - x + 1.0) - gammaln(Rj - K + x + 1.0))
            logw += np.repeat(gammaln(self.Ri[sel] + 1.0) + gammaln(self.Rj[sel] + 1.0), w)
            top = np.maximum.reduceat(logw, off)
            logw -= np.repeat(top, w)
            # reference point of every table: its null mode (first maximiser); d = x - mode keeps exponents small
            at_top = np.flatnonzero(logw == 0.0)
            first = at_top[np.searchsorted(at_top, off)]
            mode = x[first]
            prob = np.exp(logw)
            z = np.add.reduceat(prob, off)
            prob /= np.repeat(z, w)
            logw -= np.repeat(np.log(z), w)
            d = (x - np.repeat(mode, w)).astype(np.float64)
            self.blocks.append(dict(sel=sel, off=off, w=w, d=d, logp=logw, p=prob, mode=mode))
            start = stop

    # ---------------------------------------------------------------- scores
    def score(self, t):
        """S(t) per table (nats).  Exactly 0 where t = 0 or the table is degenerate."""
        t = np.broadcast_to(np.asarray(t, np.float64), (self.n,))
        out = np.zeros(self.n)
        for b in self.blocks:
            sel, off, w = b["sel"], b["off"], b["w"]
            tb = t[sel]
            u = np.repeat(tb, w) * b["d"]
            e = b["logp"] + u
            top = np.maximum.reduceat(e, off)
            logm = top + np.log(np.add.reduceat(np.exp(e - np.repeat(top, w)), off))
            small = np.abs(tb) * w < 0.5            # near t = 0 use the form that loses no digits
            if small.any():
                near = np.log1p(np.add.reduceat(b["p"] * np.expm1(np.where(np.repeat(small, w), u, 0.0)), off))
                logm = np.where(small, near, logm)
            val = (self.X[sel] - b["mode"]) * tb - logm
            out[sel] = np.where(tb == 0.0, 0.0, val)
        return out

    def null_moments(self):
        """E0[X] and Var0(X) per table (0 variance where degenerate)."""
        mean = self.X.astype(np.float64).copy()
        var = np.zeros(self.n)
        for b in self.blocks:
            m1 = np.add.reduceat(b["p"] * b["d"], b["off"])
            m2 = np.add.reduceat(b["p"] * b["d"] ** 2, b["off"])
            mean[b["sel"]] = b["mode"] + m1
            var[b["sel"]] = np.maximum(m2 - m1 ** 2, 0.0)
        return mean, var

    def log_odds(self, F):
        """Double difference t of a log-rate matrix F (spots, genes) on these tables.  A value that is zero up to the
        rounding of the four entries is set to exactly zero, so that additive (separable) matrices give t = 0."""
        a, b = F[self.i, self.g], F[self.i, self.h]
        c, d = F[self.j, self.g], F[self.j, self.h]
        t = (a - b) - (c - d)
        tol = 32 * EPS * np.maximum.reduce([np.ones(self.n), np.abs(a), np.abs(b), np.abs(c), np.abs(d)])
        return np.where(np.abs(t) <= tol, 0.0, t)

    def cross_sign(self):
        """sign of c_ig c_jh - c_ih c_jg."""
        return np.sign(self.cig * self.cjh - self.cih * self.cjg)

    def concordance(self, t):
        """Per table: 1 if sign(t) = sign(observed cross difference), 0 if opposite, 1/2 if either is 0.
        NaN on degenerate tables."""
        s, d = np.sign(t), self.cross_sign()
        out = np.where((s == 0) | (d == 0), 0.5, (s == d).astype(float))
        return np.where(self.informative, out, np.nan)


def score_counts(cig, cih, cjg, cjh, t):
    """Vectorised S for cell counts given directly."""
    return Tables.from_cells(cig, cih, cjg, cjh).score(t)


# ----------------------------------------------------------------------------- exact reference (small tables)
def support(Ri, Rj, K):
    return range(max(0, K - Rj), min(K, Ri) + 1)


def brute_force_law(Ri, Rj, K, t):
    """p_t(x) from exact integer binomials and math.fsum (reference; small tables)."""
    xs = list(support(Ri, Rj, K))
    base = [math.comb(Ri, x) * math.comb(Rj, K - x) for x in xs]
    top = max(x * t for x in xs)
    w = [b * math.exp(x * t - top) for x, b in zip(xs, base)]
    z = math.fsum(w)
    return xs, [v / z for v in w]


def brute_force_score(cig, cih, cjg, cjh, t):
    Ri, Rj, K = cig + cih, cjg + cjh, cig + cjg
    xs, pt = brute_force_law(Ri, Rj, K, t)
    _, p0 = brute_force_law(Ri, Rj, K, 0.0)
    if len(xs) == 1:
        return 0.0
    k = xs.index(cig)
    return math.log(pt[k]) - math.log(p0[k])


def expected_score(Ri, Rj, K, eta, t):
    """E over X ~ p_eta of S(t), by enumeration."""
    xs, pe = brute_force_law(Ri, Rj, K, eta)
    return math.fsum(p * brute_force_score(x, Ri - x, K - x, Rj - K + x, t) for x, p in zip(xs, pe))


# ----------------------------------------------------------------------------- temperature
TEMPERATURES = np.r_[0.0, np.geomspace(0.02, 4.0, 36)]


def temperature_curve(tables, t, grid=TEMPERATURES, weights=None):
    """Mean S(T t) over the tables for every T of the grid."""
    w = np.full(tables.n, 1.0 / tables.n) if weights is None else weights
    return np.array([float(w @ tables.score(T * t)) for T in grid])


def best_temperature(curve, grid=TEMPERATURES):
    """Arg max of a concave curve sampled on the grid, refined by a parabola in log T."""
    k = int(np.argmax(curve))
    if k == 0:
        return 0.0
    if k == 1 or k == len(grid) - 1:
        return float(grid[k])
    x, y = np.log(grid[k - 1:k + 2]), np.asarray(curve)[k - 1:k + 2]
    den = y[0] - 2 * y[1] + y[2]
    if den >= 0:
        return float(grid[k])
    step = 0.5 * (y[0] - y[2]) / den
    return float(np.exp(x[1] + step * (x[2] - x[1])))


# ----------------------------------------------------------------------------- sampling
def spot_pair_pool(um, group, bands=BANDS_UM):
    """All unordered spot pairs of the same group (spatial half) in each distance band.  Geometry only."""
    um = np.asarray(um, float)
    pools = [[] for _ in bands]
    hi = max(b[1] for b in bands)
    for v in np.unique(group):
        if v < 0:
            continue
        idx = np.flatnonzero(group == v)
        if len(idx) < 2:
            continue
        pr = cKDTree(um[idx]).query_pairs(hi + 1e-6, output_type="ndarray")
        if not len(pr):
            continue
        a, b = idx[pr[:, 0]], idx[pr[:, 1]]
        d = np.sqrt(((um[a] - um[b]) ** 2).sum(1))
        for k, (lo, up) in enumerate(bands):
            m = (d > lo + 1e-6) & (d <= up + 1e-6)
            if m.any():
                pools[k].append(np.c_[a[m], b[m]])
    return [np.concatenate(p) if p else np.zeros((0, 2), np.int64) for p in pools]


def sample_gene_pairs(kind, n, rng, G, strata=None, partners=None):
    """n ordered gene pairs (g != h).  Uses no outcome of the scored section.
    random: uniform.  matched: h from the training expression/prevalence stratum of g.
    coexpressed: h among the training-set co-expression partners of g (partners: list of index arrays)."""
    if kind == "random":
        g = rng.integers(0, G, n)
        h = (g + rng.integers(1, G, n)) % G
        return g, h
    if kind == "matched":
        st = np.asarray(strata)
        members = {v: np.flatnonzero(st == v) for v in np.unique(st)}
        eligible = np.flatnonzero(np.array([len(members[v]) > 1 for v in st]))
    else:
        eligible = np.flatnonzero(np.array([len(p) > 0 for p in partners]))
    if not len(eligible):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    g = eligible[rng.integers(0, len(eligible), n)]
    h = np.empty(n, np.int64)
    u = rng.random(n)
    order = np.argsort(g, kind="stable")
    cuts = np.r_[0, np.flatnonzero(np.diff(g[order])) + 1, n]
    for a, b in zip(cuts[:-1], cuts[1:]):
        sel = order[a:b]
        gene = g[sel[0]]
        if kind == "matched":
            pool = members[st[gene]]
            pool = pool[pool != gene]
        else:
            pool = partners[gene]
        h[sel] = pool[(u[sel] * len(pool)).astype(np.int64)]
    return g, h


def sample_tables(um, group, G, strata, partners, n_total, seed, bands=BANDS_UM):
    """Stratified sample: equal numbers per (half, distance band, gene-pair type).  Returns arrays i, j, g, h, half,
    band, type.  Empty strata are left out (reported through the counts).  Independent of every outcome."""
    rng = np.random.default_rng(seed)
    halves = [v for v in np.unique(group) if v >= 0]
    per = max(1, int(np.ceil(n_total / (len(halves) * len(bands) * len(PAIR_TYPES)))))
    cols = {k: [] for k in ("i", "j", "g", "h", "half", "band", "type")}
    for v in halves:
        pools = spot_pair_pool(um, np.where(group == v, v, -1), bands)
        for b, pool in enumerate(pools):
            if not len(pool):
                continue
            for k, kind in enumerate(PAIR_TYPES):
                g, h = sample_gene_pairs(kind, per, rng, G, strata, partners)
                if not len(g):
                    continue
                pr = pool[rng.integers(0, len(pool), per)]
                flip = rng.random(per) < 0.5
                cols["i"].append(np.where(flip, pr[:, 1], pr[:, 0]))
                cols["j"].append(np.where(flip, pr[:, 0], pr[:, 1]))
                cols["g"].append(g)
                cols["h"].append(h)
                for name, val in (("half", v), ("band", b), ("type", k)):
                    cols[name].append(np.full(per, val))
    return {k: np.concatenate(v).astype(np.int64) for k, v in cols.items()}


def cell_codes(s):
    """One code per (half, band, type) stratum."""
    return s["half"] * 100 + s["band"] * 10 + s["type"]


class Strata:
    """Equal weight over sampling strata: estimate = mean over strata of the stratum mean."""

    def __init__(self, codes, informative):
        self.codes, self.k = np.unique(codes, return_inverse=True)
        self.K = len(self.codes)
        self.n = np.bincount(self.k, minlength=self.K).astype(float)
        self.inf = np.asarray(informative, bool)
        self.ni = np.bincount(self.k, weights=self.inf.astype(float), minlength=self.K)

    def per_sampled(self, v):
        """(estimate, Monte-Carlo variance)."""
        v = np.asarray(v, float)
        m = np.bincount(self.k, weights=v, minlength=self.K) / self.n
        m2 = np.bincount(self.k, weights=v * v, minlength=self.K) / self.n
        var = np.maximum(m2 - m * m, 0) * self.n / np.maximum(self.n - 1, 1) / self.n
        return float(m.mean()), float(var.sum() / self.K ** 2)

    def per_informative(self, v):
        v = np.where(self.inf, np.nan_to_num(np.asarray(v, float)), 0.0)
        ok = self.ni > 0
        if not ok.any():
            return float("nan"), float("nan")
        ni = np.maximum(self.ni, 1)
        m = np.bincount(self.k, weights=v, minlength=self.K) / ni
        m2 = np.bincount(self.k, weights=v * v, minlength=self.K) / ni
        var = np.maximum(m2 - m * m, 0) * ni / np.maximum(ni - 1, 1) / ni
        return float(m[ok].mean()), float(var[ok].sum() / ok.sum() ** 2)


# ----------------------------------------------------------------------------- Astra section 2: D in linear time
def standardise_then_residualise(M, Q):
    """Centre each column over spots, scale to unit norm, then project the basis Q (orthonormal, centred) out.
    Constant columns become zero."""
    M = np.asarray(M, np.float64)
    M = M - M.mean(0)
    n = np.sqrt((M * M).sum(0))
    ok = n > 1e-9 * np.sqrt(len(M))
    U = M * np.where(ok, 1.0 / np.where(ok, n, 1.0), 0.0)
    return U - Q @ (Q.T @ U)


def delta_identity_linear(U, V, groups):
    """D = sum over groups (m_k / M) (m_k - 1)^-1 sum_g (u_g - ubar_k)'(v_g - vbar_k).  Cost linear in entries of U."""
    M = sum(len(c) for c in groups)
    total = 0.0
    for c in groups:
        m = len(c)
        if m < 2:
            raise ValueError("a group needs two genes")
        u = U[:, c] - U[:, c].mean(1, keepdims=True)
        v = V[:, c] - V[:, c].mean(1, keepdims=True)
        total += m / (m - 1) * float((u * v).sum())
    return total / M


def delta_identity_explicit(U, V, groups):
    """The same from the explicit cross matrix C = U'V: mean diagonal minus mean off-diagonal inside each group."""
    M = sum(len(c) for c in groups)
    total = 0.0
    for c in groups:
        C = U[:, c].T @ V[:, c]
        m = len(c)
        total += m * (np.trace(C) / m - (C.sum() - np.trace(C)) / (m * (m - 1)))
    return total / M


# ----------------------------------------------------------------------------- spectral gap (Astra section 6)
def incidence(n, edges):
    B = np.zeros((len(edges), n))
    for e, (a, b) in enumerate(edges):
        B[e, a], B[e, b] = 1.0, -1.0
    return B


def lambda2(B):
    return float(np.linalg.eigvalsh(B.T @ B)[1])


def double_centre(E):
    E = E - E.mean(0, keepdims=True)
    return E - E.mean(1, keepdims=True)
