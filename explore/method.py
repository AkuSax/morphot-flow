"""The method of the paper in plain NumPy: correct public weights with a few labeled cells, and choose the regions to label from the image.

    gamma = feature_prior(shifts, spread)                      once, from past studies
    a     = pick_scale(W0, Z, counts, gamma, folds)            how strong the correction should be, from the labeled cells
    W     = correct(W0, Z, counts, gamma, a)                   weights for the new slide
    picks = choose(Z_candidates, regions, Z_target, gamma)     before any RNA is measured

Rows are cells, columns features or genes. W0 holds the public ridge weights, one column per gene, for features centered and targets standardized within a slide.
python method.py runs all three steps on simulated slides and compares the correction with a direct solver.
"""
import numpy as np

SCALE, GAIN, MIX_FEATURES, MIX_GENES, RANK, MU = 1.4e-5, 1e-4, .5, .1, 10, 1e4
SCALES = (0., 5e-7, 1e-6, 2e-6, 3.5e-6, 5e-6, 7e-6, 1e-5, 1.4e-5, 2e-5, 2.8e-5, 4e-5, 5.7e-5, 8e-5, 1.1e-4)


def normalize(counts):
    return np.log1p(100 * counts / np.maximum(counts.sum(1, keepdims=True), 1))


def standardize(Y):
    return (Y - Y.mean(0)) / np.maximum(Y.std(0), 1e-6)


def shift(Z, Y, W0):
    """The shift of one half of a past slide relative to public weights that were fitted without its study."""
    Z = Z - Z.mean(0)
    return np.linalg.solve(Z.T @ Z + MU * np.eye(Z.shape[1]), Z.T @ (standardize(Y) - Z @ W0))


def feature_prior(shifts, spread):
    """Gamma from the shifts of past slides. shifts: one list per study of pairs (D1, D2), the shifts in two halves of a slide; spread: feature covariance of public slides."""
    G = np.mean([np.mean([a @ b.T / a.shape[1] for a, b in study], 0) for study in shifts], 0)
    w, E = np.linalg.eigh((G + G.T) / 2)
    G = (E * np.maximum(w, 0)) @ E.T
    return (1 - MIX_FEATURES) * np.eye(len(G)) + MIX_FEATURES * G * np.trace(spread) / (G * spread).sum()


def thin(counts, seed=0):
    """Two halves of the counts with independent noise, each normalized."""
    half = np.random.default_rng(seed).binomial(counts, .5)
    return normalize(half), normalize(counts - half)


def gene_prior(B, C, limit=None):
    """Leading eigenvectors of Sigma and their eigenvalues, from the two halves of the labeled cells. All other eigenvalues are 1 - MIX_GENES.

    limit=None is the frozen version of the paper. limit=400 keeps the prior from growing with the panel and was better on panels of 5,000 genes (exploratory)."""
    B, C = standardize(B), standardize(C)
    Q, R = np.linalg.qr(np.vstack([B, C]).T)                                  # genes x 2n: B'C + C'B lies in this space
    M = R[:, :len(B)] @ R[:, len(B):].T
    w, E = np.linalg.eigh((M + M.T) / 2)
    w = np.maximum(w[-RANK:], 0)
    return Q @ E[:, -RANK:], MIX_GENES * w * min(B.shape[1], limit or B.shape[1]) / w.sum() + 1 - MIX_GENES


def posterior(Z, R, halves, gamma, scales, limit=None):
    """Posterior means of the shift, one per scale, from centered features Z and what the public weights leave."""
    V, l = gene_prior(*halves, limit)
    s, U = np.linalg.eigh(Z @ gamma @ Z.T)
    s, P = np.maximum(s, 0)[:, None], U.T @ R
    PV, rest, K = P @ V, 1 - MIX_GENES, gamma @ (Z.T @ U)
    for a in scales:
        yield K @ ((P - PV @ V.T) * a * rest / (a * rest * s + 1) + (PV * a * l / (a * s * l + 1)) @ V.T)


def correct(W0, Z, counts, gamma, scale=SCALE, halves=None, limit=None):
    """W0 plus the posterior mean of the shift, given features and counts of the labeled cells. The default scale is the frozen one of the paper."""
    Z = Z - Z.mean(0)
    return W0 + next(posterior(Z, standardize(normalize(counts)) - Z @ W0, halves or thin(counts), gamma, [scale], limit))


def pick_scale(W0, Z, counts, gamma, folds, scales=SCALES, halves=None, limit=None):
    """The scale with the smallest squared error on labeled cells that were left out. folds: row numbers, one region per fold or random fifths of spread cells.

    Exploratory in the paper, and needed when the public model is stronger than a ridge on frozen features."""
    Z, (B, C), loss = Z - Z.mean(0), halves or thin(counts), 0
    R = standardize(normalize(counts)) - Z @ W0
    for out in folds:
        t = np.setdiff1d(np.arange(len(Z)), out)
        z, r = Z[t].mean(0), R[t].mean(0)
        loss = loss + np.array([((R[out] - r - (Z[out] - z) @ D) ** 2).sum() for D in posterior(Z[t] - z, R[t] - r, (B[t], C[t]), gamma, scales, limit)])
    return scales[int(np.argmin(loss))]


def gain(Z, target, gamma, scale=GAIN):
    """Expected drop of the squared error on tissue with feature covariance `target` when the cells Z are labeled."""
    Z = Z - Z.mean(0)
    K = scale * gamma @ Z.T
    return float((np.linalg.solve(Z @ K + np.eye(len(Z)), K.T) * (K.T @ target)).sum())


def cells_of(picks, regions, size):
    """The first `size` rows of every picked region that no earlier one has taken."""
    rows = []
    for k in picks:
        taken = set(rows)
        rows += [r for r in regions[k] if r not in taken][:size]
    return np.array(rows)


def choose(Z, regions, Z_target, gamma, count=4, size=75):
    """Greedy choice of `count` regions of `size` cells. regions: for every candidate the row numbers of Z, the nearest to its center first."""
    T = Z_target - Z_target.mean(0)
    target, picks = T.T @ T / len(T), []
    for _ in range(count):
        left = [r for r in range(len(regions)) if r not in picks]
        picks.append(left[int(np.argmax([gain(Z[cells_of(picks + [r], regions, size)], target, gamma) for r in left]))])
    return picks


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    p, g, n = 40, 120, 300
    F = np.diag(np.linspace(3, .2, p))                                        # features differ in spread
    G = rng.normal(size=(p, 5)) @ rng.normal(size=(5, p)); G = G @ G.T; G *= p / np.trace(G)          # shifts live in few directions
    A = rng.normal(size=(g, 4)); S = A @ A.T; S *= g / np.trace(S)                                       # and genes move in modules
    root = lambda M: (lambda w, E: (E * np.sqrt(np.maximum(w, 0))) @ E.T)(*np.linalg.eigh(M))
    base = .05 * rng.normal(size=(p, g))
    slide = lambda: base + .06 * root(G) @ rng.normal(size=(p, g)) @ root(S)
    def cells(W, m):
        Z = rng.normal(size=(m, p)) @ F
        return Z, rng.poisson(3 * np.exp(Z @ W * .3))
    past = []
    for _ in range(12):
        W = slide()
        past.append([tuple(shift(Z, normalize(y), base * 0) - 0 for Z, y in (cells(W, 1500), cells(W, 1500)))])
    public = np.mean([a for study in past for pair in study for a in pair], 0)
    past = [[(a - public, b - public) for a, b in study] for study in past]
    gamma, W = feature_prior(past, F @ F), slide()
    Z, y = cells(W, n)
    test, truth = cells(W, 4000)
    score = lambda w: np.mean([np.corrcoef(test @ w[:, k], normalize(truth)[:, k])[0, 1] for k in range(g)])
    from scipy.linalg import solve_sylvester
    a = .02
    V, l = gene_prior(*thin(y))
    full = (1 - MIX_GENES) * np.eye(g) + (V * (l - 1 + MIX_GENES)) @ V.T
    z = Z - Z.mean(0)
    direct = public + solve_sylvester(a * gamma @ z.T @ z, np.linalg.inv(full), a * gamma @ z.T @ (standardize(normalize(y)) - z @ public))
    assert np.abs(direct - correct(public, Z, y, gamma, a)).max() < 1e-9
    ridge = public + np.linalg.solve(z.T @ z + np.eye(p) / a, z.T @ (standardize(normalize(y)) - z @ public))
    print(f"public {score(public):.3f}   ridge correction {score(ridge):.3f}   shift prior {score(correct(public, Z, y, gamma, a)):.3f}")
    a = pick_scale(public, Z, y, gamma, np.array_split(rng.permutation(n), 5), np.geomspace(1e-4, 1, 13))
    print(f"scale from the labeled cells {a:.4f}, shift prior {score(correct(public, Z, y, gamma, a)):.3f}")
    regions = [np.argsort(np.abs(Z[:, rng.integers(5)] - c), kind="stable") for c in rng.normal(size=20) * 2]
    picks = choose(Z, regions, test, gamma, 3)
    print("regions", picks, "with", len(cells_of(picks, regions, 75)), "cells")
