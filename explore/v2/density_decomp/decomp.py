"""Core arithmetic of the density decomposition. NumPy only; every function works on spots x genes.

Conventions fixed before scoring:
  raw target    log1p(C_bg)
  CP100 target  log1p(100 * C_bg / T_b), T_b = total over the FULL panel, taken before any gene is selected
  undefined correlation (a constant column) = 0, no further test-half variance filter
"""
import numpy as np

EPS = 1e-12


def raw_target(C):
    return np.log1p(np.asarray(C, np.float64))


def cp100_target(C, full_total):
    """C: spots x selected genes. full_total: one number per spot from the whole panel; it is never recomputed from C."""
    t = np.asarray(full_total, np.float64)
    C = np.asarray(C, np.float64)
    if t.shape != (len(C),):
        raise ValueError("full_total must hold one full-panel total per spot")
    if (C.sum(1) > t + 1e-6).any():
        raise ValueError("a selected-gene sum exceeds the full-panel total: wrong denominator")
    return np.log1p(100 * C / np.maximum(t, 1)[:, None])


def gene_universe(panels, sid, study, molf_genes):
    """Genes of the section's panel that MoLF predicts and that some other study measured. Input lists reflect section-wide observed Q >= 20 transcripts."""
    other = set().union(*[set(g) for i, g in panels.items() if study[i] != study[sid]]) if panels else set()
    m = set(molf_genes)
    return [g for g in panels[sid] if g in m and g in other]


def centre(X):
    X = np.asarray(X, np.float64)
    return X - X.mean(0, keepdims=True)


def norms(X):
    """Column norms of a centred matrix; 0 for columns that are constant up to rounding."""
    n = np.sqrt((X * X).sum(0))
    return np.where(n > 1e-9 * np.sqrt(len(X)), n, 0)


def div(a, d):
    return np.where(d > 0, a / np.maximum(d, EPS), 0.0)


def pearson(P, Y):
    P, Y = centre(P), centre(Y)
    return div((P * Y).sum(0), norms(P) * norms(Y))


def basis(D):
    """Orthonormal basis of the centred columns of D (spots x k). With the intercept removed this is the projection on D."""
    D = np.asarray(D, np.float64)
    D = centre(D if D.ndim == 2 else D[:, None])
    s = norms(D)
    if not (s > 0).any():
        return np.zeros((len(D), 0))
    U, w, _ = np.linalg.svd(D[:, s > 0] / s[s > 0], full_matrices=False)
    return U[:, w > 1e-10 * w[0]]


def split_linear(P, Y, D):
    """Exact finite-sample identity: P = HP + MP and Y = HY + MY with one projection H, so <P,Y> = <HP,HY> + <MP,MY>.

    D: spots x k, one conditioning set for all genes. Returns r, shared, residual (original correlation scale) and the partial r.
    The residual is computed from the residual maps, not as a difference, so the additivity can be tested.
    """
    P, Y, Q = centre(P), centre(Y), basis(D)
    d = norms(P) * norms(Y)
    HP, HY = Q @ (Q.T @ P), Q @ (Q.T @ Y)
    MP, MY = P - HP, Y - HY
    return dict(r=div((P * Y).sum(0), d), shared=div((HP * HY).sum(0), d), residual=div((MP * MY).sum(0), d),
                partial=div((MP * MY).sum(0), norms(MP) * norms(MY)))


def split_linear_pergene(P, Y, D):
    """The same with an own scalar D for every gene (spots x genes), for total RNA without the evaluated gene."""
    P, Y, D = centre(P), centre(Y), centre(D)
    s = norms(D)
    q = D * div(np.ones_like(s), s)
    d = norms(P) * norms(Y)
    HP, HY = q * (q * P).sum(0), q * (q * Y).sum(0)
    MP, MY = P - HP, Y - HY
    return dict(r=div((P * Y).sum(0), d), shared=div((HP * HY).sum(0), d), residual=div((MP * MY).sum(0), d),
                partial=div((MP * MY).sum(0), norms(MP) * norms(MY)))


def spline_design(train, x, q=(.05, .35, .65, .95)):
    """Natural cubic spline on training quantiles, linear outside them. Falls back to a line when D has few distinct values."""
    k = np.unique(np.quantile(train, q))
    s = train.std() or 1.0
    cols = [np.ones_like(x), (x - train.mean()) / s]
    if len(k) >= 3:
        d = lambda j: (np.maximum(x - k[j], 0) ** 3 - np.maximum(x - k[-1], 0) ** 3) / (k[-1] - k[j]) / (k[-1] - k[0]) ** 2 * 3
        cols += [d(j) - d(len(k) - 2) for j in range(len(k) - 2)]
    return np.stack(cols, 1)


def spatial_folds(um, block=500.0, k=5, seed=0):
    """Whole 500 um blocks go to one of k folds."""
    b = np.floor(np.asarray(um) / block).astype(np.int64)
    _, inv = np.unique(b, axis=0, return_inverse=True)
    inv = inv.ravel()
    n = inv.max() + 1
    f = np.random.default_rng(seed).permutation(np.arange(n) % k)[inv]
    return f


def oof(D, V, folds):
    """Out-of-fold spline estimate of E[V | D]. D: one value per spot, V: spots x anything."""
    D, V = np.asarray(D, np.float64), np.asarray(V, np.float64)
    out = np.empty_like(V)
    for f in np.unique(folds):
        a, b = folds != f, folds == f
        if a.sum() < 20:
            out[b] = V.mean(0)
            continue
        B = spline_design(D[a], D[a])
        G = B.T @ B + 1e-8 * len(B) * np.eye(B.shape[1])
        out[b] = spline_design(D[a], D[b]) @ np.linalg.solve(G, B.T @ V[a])
    return out


def split_given(P, Y, EP, EY):
    """Decomposition from estimated conditional means. The cross terms are the approximation error: r = shared + residual + error."""
    P, Y = centre(P), centre(Y)
    HP, HY = centre(EP), centre(EY)
    MP, MY = P - HP, Y - HY
    d = norms(P) * norms(Y)
    r, a, b = div((P * Y).sum(0), d), div((HP * HY).sum(0), d), div((MP * MY).sum(0), d)
    return dict(r=r, shared=a, residual=b, error=r - a - b)


def shuffled(P, Y):
    """Mean correlation when a gene is scored with the map of another gene: the exact average over all wrong pairs, per target gene."""
    P, Y = centre(P), centre(Y)
    p, y = P * div(np.ones(P.shape[1]), norms(P)), Y * div(np.ones(Y.shape[1]), norms(Y))
    G = P.shape[1]
    if G < 2:
        return np.zeros(G)
    return (p.sum(1) @ y - (p * y).sum(0)) / (G - 1)


def shuffled_residual(P, Y, D):
    """The residual part of split_linear when gene g is given the map of another gene, averaged over all wrong maps, on the same correlation scale.
    What remains here is spatial signal beyond D that does not depend on the gene's name."""
    P, Y, Q = centre(P), centre(Y), basis(D)
    a, b = div(np.ones(P.shape[1]), norms(P)), div(np.ones(Y.shape[1]), norms(Y))
    p, y = (P - Q @ (Q.T @ P)) * a, (Y - Q @ (Q.T @ Y)) * b
    G = P.shape[1]
    return (p.sum(1) @ y - (p * y).sum(0)) / (G - 1) if G > 1 else np.zeros(G)


def derangement(G, rng):
    """A permutation without fixed points."""
    while True:
        q = rng.permutation(G)
        if G < 2 or (q != np.arange(G)).all():
            return q


def within_strata(P, Y, D, k=5, least=20):
    """Mean Pearson r inside k quantile strata of D, weighted by spots."""
    e = np.unique(np.quantile(D, np.linspace(0, 1, k + 1)[1:-1]))
    s = np.searchsorted(e, D, side="right")
    tot, n = 0.0, 0
    for j in np.unique(s):
        w = s == j
        if w.sum() >= least:
            tot, n = tot + pearson(P[w], Y[w]) * w.sum(), n + w.sum()
    return tot / n if n else np.zeros(P.shape[1])


def far_halves(um, gap=200.0):
    """ladder.halves(mode='far'): cut at the median of the longer axis, spots within gap/2 of the cut are dropped."""
    p = np.asarray(um)
    ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
    cut = np.median(p[:, ax])
    a, b = np.flatnonzero(p[:, ax] < cut - gap / 2), np.flatnonzero(p[:, ax] > cut + gap / 2)
    return [(a, b), (b, a)]


# ---------- aggregation: genes -> halves -> sections -> donor or glass-slide blocks -> studies, studies weigh the same ----------
def blocks(rows):
    """Connected components of sections of one study that share a donor or a glass slide. rows: dicts with id, study, donor, slide."""
    comp = {r["id"]: r["id"] for r in rows}
    for a in rows:
        for b in rows:
            if a["study"] == b["study"] and a["id"] < b["id"] and ((a["donor"] and a["donor"] == b["donor"]) or (a["slide"] and a["slide"] == b["slide"])):
                x, y = comp[a["id"]], comp[b["id"]]
                comp = {k: (x if v == y else v) for k, v in comp.items()}
    return comp


def by_study(values, block, study):
    """values: {(section, half): number}."""
    t = {}
    for (i, h), v in values.items():
        t.setdefault(study[i], {}).setdefault(block[i], {}).setdefault(i, []).append(v)
    return {s: float(np.mean([np.mean([np.mean(h) for h in b.values()]) for b in bs.values()])) for s, bs in t.items()}


def signflip(d):
    d = np.asarray(d, np.float64)
    s = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((np.abs(s @ d) >= abs(d.sum()) - 1e-12).mean())


def boot(v, draws=10000, seed=0):
    v = np.asarray(v, np.float64)
    m = v[np.random.default_rng(seed).integers(len(v), size=(draws, len(v)))].mean(1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


def interior(grid, tissue):
    """Erode the eligible 100 um grid before any spatial split."""
    grid = np.asarray(grid)
    valid = tissue >= .50
    points = set(map(tuple, grid[valid]))
    if len(points) != valid.sum():
        raise ValueError("duplicate grid position")
    masks = {"baseline": valid, "t90": tissue >= .90, "t95": tissue >= .95}
    for n in (4, 8):
        offsets = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)
                   if 0 < abs(a) + abs(b) <= n // 4]
        masks[f"grid{n}"] = valid & np.array([all((x+a, y+b) in points for a,b in offsets) for x,y in grid])
    return masks


def strata(stats):
    """Nested balanced rank bins. Never create singleton bins."""
    groups = {"all": [np.arange(len(stats))]}
    for j, name in [(1, "prevalence"), (2, "spatial")]:
        order = np.argsort(stats[:, 0], kind="stable")
        bins = []
        for a in np.array_split(order, max(1, min(5, len(order)//8))):
            bins.extend(np.array_split(a[np.argsort(stats[a, j], kind="stable")],
                                       max(1, min(4, len(a)//2))))
        groups[name] = bins
    return groups


def identity_scores(P, Y, conditions, groups):
    """Half means. Exact expectation over within-bin derangements, including partial r."""
    p, y = centre(P), centre(Y)
    pn, yn = norms(p), norms(y)
    out = {}
    def score(key, a, b, matched=True):
        own = np.einsum("ij,ij->j", a, b)
        out[key] = float(own.mean())
        if matched:
            for name, bins in groups.items():
                wrong = 0.
                for c in bins:
                    if len(c) < 2:
                        raise ValueError("no wrong identity")
                    wrong += (a[:, c].sum(1) @ b[:, c].sum(1) - own[c].sum()) / (len(c)-1)
                out[key+"_"+name] = float(wrong / len(own))
                out[key+"_delta_"+name] = out[key] - out[key+"_"+name]
    def unit(a, n):
        return a * div(np.ones_like(n), n)
    score("r", unit(p, pn), unit(y, yn))
    for name, Q in conditions.items():
        u, v = Q.T @ p, Q.T @ y
        a, b = p - Q @ u, y - Q @ v
        out[name+"_shared"] = float(div((u*v).sum(0), pn*yn).mean())
        score(name+"_residual", unit(a, pn), unit(b, yn), name == "hne")
        score(name+"_partial", unit(a, norms(a)), unit(b, norms(b)), name == "hne")
        if abs(out["r"] - out[name+"_shared"] - out[name+"_residual"]) > 1e-9:
            raise ArithmeticError("linear decomposition")
    return out

