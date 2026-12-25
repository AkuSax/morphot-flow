"""Physical ROI acquisition from image tiles only.

Nothing in this module accepts cells, counts or genes. The inputs are tile centres in um, tile features and the rectangle of
the assay. A candidate is an axis-aligned square window of fixed area, entirely on the acquisition side of the cut.

V-optimal rule. Prior on the weight shift: Cov = a K. Every tile stands for `kappa` cells with unit noise. For a set P of windows

    gain(P) = tr[C (aK - S(P))],    S(P) = ((aK)^-1 + kappa Zp' Zp)^-1,    Zp centred over all tiles of P,

with C the covariance of the target tiles. Adding window j to P changes the centred Gram matrix by U'U with
U = [Zj - mj ; sqrt(wP wj / (wP + wj)) (mj - mP)], of rank at most n_j, so the change of the gain is

    d gain = kappa tr[(I + kappa U S U')^-1 U S C S U']            (Sherman-Morrison-Woodbury),

which costs a solve of size n_j + 1. For a window with more than p / 2 rows it is cheaper to stay in the p x p space: there the rule keeps
the Gram matrix of the window and takes tr[C M^-1] = |L^-1 C^(1/2)|^2 with L the Cholesky factor of M = I + a kappa Gram. No step ever builds
a matrix over all cells. a and kappa enter only as the product a * kappa.
"""
from copy import copy
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular

TILE = 56.0                                                             # um, spacing and width of the image tiles


# ---------- geometry ----------
def cut(um, gap=200.0):
    """Two sides of a section from tile positions alone: (axis, position of the cut, tiles below, tiles above) with a guard band."""
    ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
    c = float(np.median(um[:, ax]))
    return ax, c, np.flatnonzero(um[:, ax] < c - gap / 2), np.flatnonzero(um[:, ax] > c + gap / 2)


@dataclass
class Pool:
    """Candidate windows. lo: lower corners, side: um, members: tile indices per window, tissue: share of the window that is tissue."""
    lo: np.ndarray
    side: float
    members: list
    tissue: np.ndarray
    clash: np.ndarray = field(init=False)
    found: int = 0

    def __post_init__(self):
        d = np.abs(self.lo[:, None] - self.lo[None])
        self.clash = (d < self.side - 1e-6).all(-1)                      # interiors intersect; a window clashes with itself

    def __len__(self):
        return len(self.lo)

    def inside(self, um, j):
        """Rows of any points in window j. Half-open, so that windows which share an edge share no point."""
        return np.flatnonzero(((um >= self.lo[j]) & (um < self.lo[j] + self.side)).all(1))


def windows(um, box, side, geometry="lattice", min_tissue=.5, kept=1.0, least=2, most=None, rng=None):
    """Windows of `side` um in the rectangle box = (lower corner, upper corner).

    lattice: corners every side / 2, candidates may overlap but a design may not. fov: one fixed grid of adjoining squares, centred in the box.
    kept: share of the tissue tiles that were embedded; it is known from the image. A window needs `min_tissue` tissue and `least` tiles.
    most: if more windows qualify, this many are drawn with rng, once for all rules. The number that qualified is kept in pool.found.
    """
    lo, hi = (np.asarray(b, float) for b in box)
    room = hi - lo
    empty = Pool(np.zeros((0, 2)), side, [], np.zeros(0))
    if (room < side).any():
        return empty
    step = side / 2 if geometry == "lattice" else side
    k = np.floor((room - side) / step + 1e-9).astype(int) + 1
    start = lo + (room - side - (k - 1) * step) / 2
    at = [start[a] + step * np.arange(k[a]) for a in (0, 1)]
    x, y = (((um[:, a] >= at[a][:, None]) & (um[:, a] < at[a][:, None] + side)) for a in (0, 1))
    n = (x.astype(np.float32) @ y.T.astype(np.float32)).round().astype(int)           # tiles of every window
    share = np.minimum(1.0, n * TILE ** 2 / kept / side ** 2)
    u, v = np.nonzero((n >= least) & (share >= min_tissue))
    found = len(u)
    if not found:
        return empty
    if most and found > most:
        q = np.sort(rng.permutation(found)[:most])
        u, v = u[q], v[q]
    pool = Pool(np.c_[at[0][u], at[1][v]], side, [np.flatnonzero(x[a] & y[b]) for a, b in zip(u, v)], share[u, v])
    pool.found = found
    return pool


def packing(pool, free):
    """Size of a set of disjoint windows among `free`, built corner by corner: a lower bound of the largest one."""
    n, left = 0, free.copy()
    for j in np.lexsort(pool.lo.T):
        if left[j]:
            n += 1
            left &= ~pool.clash[j]
    return n


def allowed(pool, chosen, R):
    """Windows disjoint from the chosen ones that still leave room for a design of R windows. The same for every rule."""
    free = ~pool.clash[chosen].any(0) if chosen else np.ones(len(pool), bool)
    need = R - len(chosen) - 1
    most = int(pool.clash.sum(0).max())                                  # a window rules out at most this many, itself included
    if need <= 0 or free.sum() > need * most:
        return np.flatnonzero(free)
    return np.array([j for j in np.flatnonzero(free) if packing(pool, free & ~pool.clash[j]) >= need], int)


def greedy(pool, R, score):
    """score(chosen, options) -> one value per option; the largest wins, the first on ties."""
    ch = []
    for _ in range(R):
        opt = allowed(pool, ch, R)
        if not len(opt):
            raise ValueError("no room for the design")
        ch.append(int(opt[int(np.argmax(score(ch, opt)))]))
    return ch


# ---------- the rule ----------
class VOptimal:
    """Greedy expected-error rule in feature space. Z: features of all tiles, target: rows of the tissue to predict."""

    def __init__(self, Z, target, pool, a=1e-4, kappa=2.5, factor=None):
        Z = np.asarray(Z, float)
        if factor is not None:                                          # K = factor factor'
            Z = Z @ factor
        t = Z[target] - Z[target].mean(0)
        self.C, self.scale, self.p = t.T @ t / len(t), a * kappa, Z.shape[1]
        self.a, self.kappa = a, kappa
        self.n = np.array([len(m) for m in pool.members], float)
        self.mean = np.array([Z[m].mean(0) for m in pool.members])
        used = np.unique(np.concatenate(pool.members))                  # windows share tiles: every product with a tile is made once
        self.at = [np.searchsorted(used, m) for m in pool.members]
        self.Z, self.ZC = Z[used], Z[used] @ self.C
        self.gram = {}
        for j, k in enumerate(self.at):
            if len(k) > self.p / 2:
                z = self.Z[k] - self.mean[j]
                self.gram[j] = z.T @ z
        if self.gram:
            w, E = np.linalg.eigh(self.C)
            self.half = E * np.sqrt(w.clip(0))
        self.restart()

    def restart(self):
        self.S, self.w, self.m, self.done = np.eye(self.p), 0.0, np.zeros(self.p), []          # S in units of a
        self.M = np.eye(self.p)                                                                # its inverse

    def rescaled(self, a):
        """The same rule at another prior scale, without the set-up."""
        v = copy(self)
        v.a, v.scale = a, a * self.kappa
        v.restart()
        return v

    def update(self, j):
        """Rows U with (Gram after) - (Gram before) = U'U."""
        return np.vstack([self.Z[self.at[j]] - self.mean[j], self.between(j)])

    def between(self, j):
        return (np.sqrt(self.w * self.n[j] / (self.w + self.n[j])) * (self.mean[j] - self.m))[None]

    def larger(self, j):
        """M after adding window j."""
        if j in self.gram:
            b = self.between(j)
            return self.M + self.scale * (self.gram[j] + b.T @ b)
        u = self.update(j)
        return self.M + self.scale * u.T @ u

    def gains(self, options):
        """Gain added by each option, times 1 / a."""
        options = np.asarray(options)
        big = np.array([j in self.gram for j in options], bool)
        out = np.zeros(len(options))
        if (~big).any():
            out[~big] = self.small(options[~big])
        if big.any():
            now = float((self.S * self.C).sum())
            for k in np.flatnonzero(big):
                L = cholesky(self.larger(options[k]), lower=True, check_finite=False)
                out[k] = now - float((solve_triangular(L, self.half, lower=True, check_finite=False) ** 2).sum())
        return out

    def small(self, options):
        ZS = self.Z @ self.S if self.done else self.Z
        ZSC = ZS @ self.C if self.done else self.ZC
        mS, out = self.m @ self.S, []
        mSC = mS @ self.C
        for j in options:
            k, f = self.at[j], np.sqrt(self.w * self.n[j] / (self.w + self.n[j]))
            us, usc = ZS[k], ZSC[k]
            c, d = us.mean(0), usc.mean(0)
            us, usc = np.vstack([us - c, f * (c - mS)]), np.vstack([usc - d, f * (d - mSC)])
            A = np.eye(len(us)) + self.scale * us @ self.update(j).T
            out.append(self.scale * np.trace(cho_solve(cho_factor(A, lower=True, check_finite=False), usc @ us.T, check_finite=False)))
        return np.array(out)

    def add(self, j):
        M = self.larger(j)
        if j in self.gram:
            self.S = cho_solve(cho_factor(M, lower=True, check_finite=False), np.eye(self.p), check_finite=False)
        else:
            u = self.update(j)
            us = u @ self.S
            A = np.eye(len(u)) + self.scale * us @ u.T
            self.S = self.S - self.scale * us.T @ cho_solve(cho_factor(A, lower=True, check_finite=False), us, check_finite=False)
        self.M, self.S = M, (self.S + self.S.T) / 2
        self.m = (self.w * self.m + self.n[j] * self.mean[j]) / (self.w + self.n[j])
        self.w += self.n[j]
        self.done.append(j)

    def __call__(self, chosen, options):
        for j in chosen[len(self.done):]:
            self.add(j)
        return self.gains(options)


def auto_scale(Z, target, share=.1):
    """Prior scale at which the shift explains `share` of the unit variance of a gene in one average cell: a = share / tr(C)."""
    t = np.asarray(Z, float)[target]
    return share / float(t.var(0).sum())


def direct_gain(Z, target, members, a, kappa, K=None):
    """The definition, by matrix inversion. For tests."""
    Z = np.asarray(Z, float)
    K, t, z = np.eye(Z.shape[1]) if K is None else K, Z[target] - Z[target].mean(0), Z[members] - Z[members].mean(0)
    C = t.T @ t / len(t)
    return float(np.trace(C @ (a * K - np.linalg.inv(np.linalg.inv(a * K) + kappa * z.T @ z))))


# ---------- rivals ----------
def kmeans(X, k, rng, starts=5, steps=50):
    best = None
    k = min(k, len(X))
    for _ in range(starts):
        c = X[[int(rng.integers(len(X)))]]
        for _ in range(k - 1):
            d = ((X[:, None] - c[None]) ** 2).sum(-1).min(1)
            c = np.vstack([c, X[int(rng.choice(len(X), p=d / d.sum())) if d.sum() > 0 else 0]])
        for _ in range(steps):
            d = (X ** 2).sum(1)[:, None] - 2 * X @ c.T + (c ** 2).sum(1)
            lab = d.argmin(1)
            new = np.stack([X[lab == j].mean(0) if (lab == j).any() else c[j] for j in range(k)])
            if np.allclose(new, c):
                break
            c = new
        inertia = float(d.min(1).sum())
        if best is None or inertia < best[0]:
            best = inertia, lab, c
    return best[1], best[2]


def clusters(Z, use, rng, K=12, dims=64):
    """Cluster of every tile in `use` (tiles of both sides), -1 elsewhere."""
    lab = np.full(len(Z), -1)
    lab[use] = kmeans(np.asarray(Z[use], float)[:, :dims], K, rng, starts=3)[0]
    return lab


class Rivals:
    """Competing rules on the same candidates, tiles and target. lab: result of clusters()."""

    def __init__(self, Z, side_tiles, target, pool, R, rng, lab, dims=64):
        self.pool, self.R, self.rng = pool, R, rng
        use = np.concatenate([side_tiles, target])
        X, K = np.asarray(Z[:, :dims], float), int(lab.max()) + 1
        self.total = len(use)
        self.count = np.array([np.bincount(lab[m], minlength=K) for m in pool.members], float)
        self.goal = np.bincount(lab[target], minlength=K) / len(target)
        self.whole = np.bincount(lab[use], minlength=K) / len(use)
        self.embed = np.array([X[m].mean(0) for m in pool.members])

    def _cosine(self, ch, opt, goal):
        c = self.count[ch].sum(0) + self.count[opt]
        return c @ goal / np.linalg.norm(c, axis=1) / np.linalg.norm(goal)

    def random(self):
        return greedy(self.pool, self.R, lambda ch, opt: self.rng.random(len(opt)))

    def mix_target(self):
        return greedy(self.pool, self.R, lambda ch, opt: self._cosine(ch, opt, self.goal))

    def mix_section(self):
        return greedy(self.pool, self.R, lambda ch, opt: self._cosine(ch, opt, self.whole))

    def s2(self, density):
        """ROI score of S2-omics as in its public code (p6_roi_selection_rectangle.py, equal weights): the cube root of
        1 / (1 + exp(-2 N / N_total)) x sqrt(valid share of the window area) x cosine(cluster shares, uniform).
        density=False keeps the cosine only. The original draws designs at random; here the score is maximized greedily, like every rule."""
        even = np.ones(self.count.shape[1])

        def score(ch, opt):
            c = self._cosine(ch, opt, even)
            if not density:
                return c
            valid = (self.pool.tissue[ch].sum() + self.pool.tissue[opt]) / (len(ch) + 1)
            size = 1 / (1 + np.exp(-2 * (self.count[ch].sum() + self.count[opt].sum(1)) / self.total))
            return np.cbrt(size * np.sqrt(valid) * c)
        return greedy(self.pool, self.R, score)

    def tissue(self):
        """Most tissue, ties at random. A control: does a rule win only because its windows are fuller?"""
        return greedy(self.pool, self.R, lambda ch, opt: self.pool.tissue[opt] + 1e-9 * self.rng.random(len(opt)))

    def kmeans(self, medoid=False):
        """One window per cluster of window embeddings: the one closest to the centre, or the medoid, among those still allowed."""
        lab, c = kmeans(self.embed, self.R, self.rng)
        order = np.argsort(-np.bincount(lab, minlength=len(c)), kind="stable")
        D = ((self.embed[:, None] - self.embed[None]) ** 2).sum(-1) ** .5

        def score(ch, opt):
            j = order[len(ch) % len(order)]
            if medoid:
                return -D[np.ix_(opt, np.flatnonzero(lab == j))].sum(1)
            return -((self.embed[opt] - c[j]) ** 2).sum(1)
        return greedy(self.pool, self.R, score)

    def matched(self, chosen, value, near=8):
        """A random design whose windows are each among the `near` most similar to the chosen ones in `value`; the chosen itself is not barred."""
        def score(ch, opt):
            d = np.abs(value[opt] - value[chosen[len(ch)]])
            ok = d <= np.sort(d)[min(near, len(d)) - 1]
            return np.where(ok, self.rng.random(len(opt)), -1)
        return greedy(self.pool, self.R, score)
