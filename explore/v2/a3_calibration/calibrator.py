"""Fold-clean, self-tuned calibration of a public H&E -> RNA model with a few labelled cells.

    fit = calibrate(Z, Y, public, folds, halves=(B, C))                     # Y: log-normalised RNA of the labelled cells, B and C: its thinned halves
    prediction = public_new + (Z_new - fit.center) @ fit.D                 # up to a constant per gene

Model: the standardised residual of the public model is Z D + noise with Cov(D) = a * Gamma x Sigma. Gamma = I unless a factor f (Gamma = f f') is given.
The strength is a = g / mean |z|^2 with g from a dimensionless grid that starts with 0, the unchanged public model.

Fold-clean: every quantity that a fold needs (centres, target means and SDs, gene mask, Sigma, |z|^2) is computed from its training cells. The held-out ROI is
only scored. No argument of any function here carries test cells, so the gene mask cannot depend on them.

Solver: with Z Z' = U s U' (n <= p) or Z'Z = Q s Q' (n > p) the posterior mean is D = M [phi_0 X (I - VV') + sum_k phi_k X v_k v_k'], phi = a l / (1 + a l s),
Sigma = d I + V (diag(l) - d) V'. Losses for all strengths come from m x m products (m = min(n, p)), so the panel size enters once.

Failures: a fold that cannot be fitted or scored has a row of NaN losses and a reason. It never takes part in the choice of the strength. If no fold is left, or if the
final fit fails, the public prediction stays (D = 0) and fit.status is "failed". A zero strength that valid folds chose has the status "zero".
"""
import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import cholesky, eigh, solve_triangular
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh

GRID = np.r_[0., 10. ** (np.arange(-24, 1) / 6)]                # 0, 1e-4 ... 1
SHARE, RANK, CAP, MAX_RANK = .1, 10, 400, 20
SIGMAS = ("ridge", "full", "cap", "signal", "signal_add")


class CalibrationError(ValueError):
    """These cells do not allow a fit, a score or a choice. The message is the reason that Fit reports."""


FAILURES = (CalibrationError, np.linalg.LinAlgError, ArpackError)       # what counts as a failed fold; every other error is a bug and is raised


def reason(error):
    return str(error) if isinstance(error, CalibrationError) else f"{type(error).__name__}: {error}"


def standardiser(Y):
    return Y.mean(0), np.maximum(Y.std(0), 1e-6)


def gene_mask(Y):
    """Genes seen in at least three training cells and in at least 1% of them. The others keep the public prediction."""
    return (Y > 0).sum(0) >= max(3, .01 * len(Y))


def spectrum(B, C, seed=0):
    """Leading eigenpairs of the co-expression between two thinned halves, M = (B'C + C'B) / 2n.

    Returns V, lam, tau (total variance along V), the noise edge (largest eigenvalue after permuting the cells of one half) and tr M.
    There are at most MAX_RANK components. The few-cell route returns only those with positive co-expression (at most n - 1); the others do not change Sigma."""
    (mb, sb), (mc, sc), (n, G) = standardiser(B), standardiser(C), B.shape
    B, C, r = (B - mb) / sb, (C - mc) / sc, min(MAX_RANK, max(G - 1, 1))

    shuffled = np.random.default_rng(seed).permutation(n)
    last = lambda M, k, vectors=True: eigh((M + M.T) / 2 / n, subset_by_index=[len(M) - k, len(M) - 1], check_finite=False, eigvals_only=not vectors)
    if G <= min(2 * n, 1500):                                   # small panel: M itself
        (lam, V), edge = last(B.T @ C, r), last(B.T @ C[shuffled], 1, False)[0]
    elif 2 * n <= 1500:                                         # few cells: M = W'JW, W = [B; C], has the eigenvalues of L'JL, W W' = L L'
        W = np.vstack([B, C])
        T = W @ W.T
        if not np.trace(T) > 0:                                 # no cell differs from another
            return np.zeros((G, 0)), np.zeros(0), np.zeros(0), 0., 0.
        T[np.diag_indices(2 * n)] += 1e-12 * np.trace(T)
        root = lambda T: cholesky(T, lower=True, check_finite=False)
        L, order = root(T), np.r_[:n, n + shuffled]
        lam, E = last(L[:n].T @ L[n:], min(r, 2 * n))
        real = lam > 1e-9 * G                                   # W has rank 2n - 2 at most; its null directions would spoil the QR below
        lam, E = lam[real], E[:, real]
        V, up = np.linalg.qr(W.T @ solve_triangular(L, E, lower=True, trans=1, check_finite=False))
        V *= np.sign(np.diag(up))
        L = root(T[np.ix_(order, order)])
        edge = last(L[:n].T @ L[n:], 1, False)[0]
    else:                                                       # many of both: Lanczos
        op = lambda C: LinearOperator((G, G), matvec=lambda v: (B.T @ (C @ v) + C.T @ (B @ v)) / 2 / n, dtype=float)
        start = np.random.default_rng(seed).normal(size=G)
        lam, V = eigsh(op(C), k=r, which="LA", v0=start, tol=1e-9)
        lam, V = np.sort(lam), V[:, np.argsort(lam)]
        edge = eigsh(op(C[shuffled]), k=1, which="LA", v0=start, tol=1e-4, return_eigenvectors=False)[0]
    lam, V = lam[::-1], V[:, ::-1]
    return V, lam, (((B @ V) ** 2).sum(0) + ((C @ V) ** 2).sum(0)) / 2 / n, float(edge), float((B * C).sum() / n)


def sigma(kind, spec, G, n):
    """V, l, d of Sigma = d I + V (diag(l) - d) V'.

    ridge       the identity
    full, cap   the old prior: ten components scaled to trace G, or to min(G, 400); cap800 sets another limit and is the default (chosen on HEST)
    signal      l = reliability of the module over the reliability of the average remaining gene. A module that contains more genes has more
                signal but its cell-to-cell noise grows alike, so the ratio does not grow with the panel. Components above the permutation edge.
    signal_add  l = 1 + reliability of the module"""
    if kind == "ridge":
        return np.zeros((G, 0)), np.zeros(0), 1.
    if spec is None:
        raise CalibrationError("no co-expression spectrum")
    V, lam, tau, edge, trace = spec
    if kind == "full" or kind.startswith("cap"):                # "cap" or "cap800"
        w, limit = np.maximum(lam[:RANK], 0), G if kind == "full" else int(kind[3:] or CAP)
        return V[:, :len(w)], SHARE * w * min(G, limit) / max(w.sum(), 1e-12) + 1 - SHARE, 1 - SHARE
    k = int((lam > max(edge, 0)).sum())
    full = lambda r: 2 * r / (1 + r)                            # both halves together (Spearman-Brown)
    rel = full(np.clip(lam[:k] / np.maximum(tau[:k], 1e-12), 0, 1))
    if kind == "signal_add":
        return V[:, :k], 1 + rel, 1.
    rest = full(np.clip((trace - lam[:k].sum()) / max(G - tau[:k].sum(), 1e-12), 1 / n, 1))
    return V[:, :k], np.maximum(rel / rest, 1), 1.


class Block:
    """Training cells of one fold (or all labelled cells), solved once for every strength and every Sigma."""

    def __init__(self, Z, Y, P, halves=None, f=None, mask=None, spec=None):
        self.f, self.n = f, len(Z)
        self.genes = np.flatnonzero(gene_mask(Y) if mask is None else mask)
        if not len(self.genes):
            raise CalibrationError(f"no eligible genes in {self.n} training cells")
        Y, P = Y[:, self.genes], P[:, self.genes]
        halves = None if halves is None or spec is not None else [h[:, self.genes] for h in halves]
        if not all(np.isfinite(x).all() for x in (Z, Y, P, *(halves or ()))):
            raise CalibrationError("nonfinite training values")
        self.zm, self.pm, (self.ym, self.ys) = Z.mean(0), P.mean(0), standardiser(Y)
        self.size = float(((Z - self.zm) ** 2).sum() / self.n)  # mean |z|^2, turns g into a
        if not 0 < self.size < np.inf:
            raise CalibrationError("training features do not vary")
        z = self.features(Z)
        self.R = self.residual(Y, P)
        self.dual = len(z) <= z.shape[1]
        if self.dual:
            s, U = eigh(z @ z.T, driver="evd", overwrite_a=True, check_finite=False)
            self.M, self.X = z.T @ U, U.T @ self.R
        else:
            s, self.M = eigh(z.T @ z, driver="evd", overwrite_a=True, check_finite=False)
            self.X = self.M.T @ (z.T @ self.R)
        self.s, self.A, self.parts = np.maximum(s, 0), z @ self.M, {}
        self.L = U if self.dual else self.A                     # X = L'R, so the hat matrix is A phi L'
        self.spec, self.problem = spec, None
        if spec is None and halves is not None:
            try:
                self.spec = spectrum(*halves)
            except FAILURES as error:                           # ridge does not need it
                self.problem = "co-expression: " + reason(error)

    def features(self, Z):
        z = Z - self.zm
        return z if self.f is None else z @ self.f

    def residual(self, Y, P):
        return (Y - self.ym) / self.ys - (P - self.pm)

    def part(self, kind):
        """V, l, d, X V and (X - X V V')(X - X V V')'."""
        if kind not in self.parts:
            if "S" not in self.parts:
                self.parts["S"] = self.X @ self.X.T
            if self.problem and kind != "ridge":
                raise CalibrationError(self.problem)
            V, l, d = sigma(kind, self.spec, len(self.genes), self.n)
            XV = self.X @ V
            self.parts[kind] = V, l, d, XV, self.parts["S"] - XV @ XV.T
        return self.parts[kind]

    def phi(self, g, l):
        a = g / self.size
        return a * l / (1 + a * l * self.s)

    def losses(self, kinds, Z, Y, P, grid=GRID):
        """Mean squared error of the standardised residual on held-out cells, kinds x strengths."""
        if not len(Z):
            raise CalibrationError("no held-out cells")
        Y, P = Y[:, self.genes], P[:, self.genes]
        if not all(np.isfinite(x).all() for x in (Z, Y, P)):
            raise CalibrationError("nonfinite held-out values")
        A, R = self.features(Z) @ self.M, self.residual(Y, P)
        AA, AR, total = A.T @ A, A.T @ R, (R ** 2).sum()
        every, out = np.einsum("ij,ij->i", AR, self.X), []
        for kind in kinds:
            V, l, d, XV, S = self.part(kind)
            lin_k, AS = (AR @ V) * XV, AA * S
            lin_0 = every - lin_k.sum(1)
            for g in grid:
                q = self.phi(g, d)
                e = total + q @ AS @ q - 2 * q @ lin_0
                if len(l):
                    q = np.stack([self.phi(g, v) for v in l], 1)
                    v = q * XV
                    e += (v * (AA @ v)).sum() - 2 * (q * lin_k).sum()
                out.append(e / R.size)
        return np.array(out).reshape(len(kinds), -1)

    def analytic(self, kind, grid=GRID):
        """Pooled GCV and (ridge only) exact leave-one-cell-out error with fixed standardisation. The mean costs one degree of freedom."""
        V, l, d, XV, S = self.part(kind)
        s, n, G, total = self.s, self.n, len(self.genes), (self.R ** 2).sum()
        real = s > 1e-9 * s.max()
        w = np.where(real, 1. if self.dual else 1 / np.where(real, s, 1), 0)            # X_i^2 w_i = |u_i'R|^2
        own, RX, gcv, loo = (self.R ** 2).sum(1), None, [], []
        if kind == "ridge":
            RX = self.R @ self.X.T
        for g in grid:
            h = self.phi(g, d) * s
            rss, df = total - (h * (2 - h) * w * np.diag(S)).sum(), (G - len(l)) * h.sum()
            for k in range(len(l)):
                h = self.phi(g, l[k]) * s
                rss, df = rss - (h * (2 - h) * w * XV[:, k] ** 2).sum(), df + h.sum()
            gcv.append(rss / (n * G) / (1 - 1 / n - df / (n * G)) ** 2)
            if RX is not None:
                B = self.A * self.phi(g, 1.)
                r2 = own - 2 * np.einsum("ij,ij->i", B, RX) + np.einsum("ij,ij->i", B @ S, B)
                loo.append((r2 / (1 - 1 / n - np.einsum("ij,ij->i", B, self.L)) ** 2).sum() / (n * G))
        return np.array(gcv), np.array(loo) if loo else None

    def coef(self, kind, g, genes):
        """x with D = M x (before the factor of Gamma) for those wanted genes that are in the mask, and their places in `genes`."""
        V, l, d, XV, _ = self.part(kind)
        genes = np.asarray(genes)
        at = np.searchsorted(self.genes, genes).clip(max=len(self.genes) - 1)
        col = np.flatnonzero(self.genes[at] == genes)
        V = V[at[col]]
        x = (self.X[:, at[col]] - XV @ V.T) * self.phi(g, d)[:, None]
        return (x + (XV * np.stack([self.phi(g, v) for v in l], 1)) @ V.T if len(l) else x), col

    def weights(self, kind, g, genes):
        """D for the wanted columns of the panel; genes outside the mask get zero."""
        x, col = self.coef(kind, g, genes)
        D = self.M @ x
        out = np.zeros((len(self.zm), len(genes)))
        out[:, col] = D if self.f is None else self.f @ D
        return out


def choose(rule, losses=None, gcv=None, loo=None):
    """Index into the grid. losses: folds x strengths.

    argmin  smallest mean loss
    one_se  weakest correction within one standard error (of the paired differences between folds) of the best
    jack    mean over folds of the choice made without that fold, rounded towards the weaker correction
    gcv, loo   minimum of the analytic criterion

    A fold with any nonfinite loss is left out, so that all strengths are compared on the same folds. CalibrationError if nothing valid is left."""
    if rule in ("gcv", "loo"):
        x = np.asarray(gcv if rule == "gcv" else loo, float)
        if not np.isfinite(x).any():
            raise CalibrationError(f"no finite {rule} criterion")
        return int(np.argmin(np.where(np.isfinite(x), x, np.inf)))
    if rule not in ("argmin", "one_se", "jack"):
        raise ValueError(rule)
    losses = np.asarray(losses, float)
    losses = losses[np.isfinite(losses).all(1)] if losses.size else losses
    need = 1 if rule == "argmin" else 2                         # the spread between folds needs two
    if len(losses) < need:
        raise CalibrationError(f"{len(losses)} valid folds, {rule} needs {need}")
    m = losses.mean(0)
    best = int(np.argmin(m))
    if rule == "argmin":
        return best
    if rule == "one_se":
        d = losses - losses[:, [best]]
        return int(np.flatnonzero(d.mean(0) <= d.std(0, ddof=1) / np.sqrt(len(d)))[0]) if best else 0
    return int(np.floor(np.mean([np.argmin(np.delete(losses, k, 0).mean(0)) for k in range(len(losses))])))


def fold_losses(Z, Y, P, folds, kinds, halves=None, f=None, grid=GRID, specs=None, failures=None):
    """{kind: folds x strengths}; every fold is standardised, masked and given its Sigma without the held-out cells. A failed fold keeps its row, filled with NaN.

    specs: an empty dict that keeps the co-expression of every fold for a second call with another f.
    failures: an empty dict that receives {(kind, fold): reason}. Without it, failed folds give a RuntimeWarning."""
    out, specs = {k: np.full((len(folds), len(grid)), np.nan) for k in kinds}, {} if specs is None else specs
    failed = {} if failures is None else failures
    for q, v in enumerate(folds):
        try:
            if not len(v):
                raise CalibrationError("no held-out cells")
            t = np.setdiff1d(np.arange(len(Z)), v)
            b = Block(Z[t], Y[t], P[t], None if halves is None else [h[t] for h in halves], f, spec=specs.get(q))
        except FAILURES as error:
            failed.update({(k, q): reason(error) for k in kinds})
            continue
        specs[q] = b.spec
        for some in ([kinds] if b.problem is None else [[k] for k in kinds]):           # after a failed spectrum ridge can still be scored
            try:
                for k, x in zip(some, b.losses(some, Z[v], Y[v], P[v], grid)):
                    if np.isfinite(x).all():
                        out[k][q] = x
                    else:
                        failed[k, q] = "nonfinite validation loss"
            except FAILURES as error:
                failed.update({(k, q): reason(error) for k in some})
    if failures is None and failed:
        warnings.warn(f"failed folds: {failed}", RuntimeWarning, stacklevel=2)
    return out


@dataclass
class Fit:
    """status: fitted (g > 0), zero (valid folds chose the public model) or failed (no valid fit, so the public model stays; index is None and reason says why).
    failures: {fold: reason}. A fold can fail while the fit is valid; its row of losses is NaN."""
    D: np.ndarray
    center: np.ndarray
    g: float
    index: int | None
    losses: np.ndarray | None
    status: str = "fitted"
    reason: str | None = None
    failures: dict = field(default_factory=dict)

    @property
    def ok(self):
        return self.status != "failed"


def calibrate(Z, Y, public, folds=None, sigma="cap800", select="argmin", halves=None, f=None, grid=GRID):
    """Z: cells x features. Y: log-normalised RNA (cells x nominal panel). public: prediction of the public model for the same cells, in SD units per gene.
    folds: held-out row numbers, one array per ROI; not needed for select = gcv or loo. halves: thinned halves of the counts, normalised like Y, if sigma needs them.

    Unusable data give a Fit with status "failed" and D = 0. Wrong arguments raise."""
    if sigma != "ridge" and halves is None:
        raise ValueError("this sigma needs the two thinned halves")
    if select not in ("gcv", "loo") and folds is None:
        raise ValueError("this rule needs folds")
    halves, losses, failed = halves if sigma != "ridge" else None, None, {}
    try:
        if select not in ("gcv", "loo"):
            losses = fold_losses(Z, Y, public, folds, [sigma], halves, f, grid, failures=failed)[sigma]
            q = choose(select, losses)
        block = Block(Z, Y, public, halves, f)
        if select in ("gcv", "loo"):
            q = choose(select, None, *block.analytic(sigma, grid))
        D = block.weights(sigma, grid[q], np.arange(Y.shape[1]))
        if not np.isfinite(D).all():
            raise CalibrationError("nonfinite weights")
        fit = Fit(D, block.zm, float(grid[q]), q, losses, "fitted" if grid[q] > 0 else "zero")
    except FAILURES as error:
        center = Z.mean(0) if len(Z) else np.zeros(Z.shape[1])
        fit = Fit(np.zeros((Z.shape[1], Y.shape[1])), np.where(np.isfinite(center), center, 0), 0., None, losses, "failed",
                  reason(error) + (f" (folds: {'; '.join(sorted(set(failed.values())))})" if failed else ""))
    fit.failures = {k: text for (_, k), text in failed.items()}
    return fit
