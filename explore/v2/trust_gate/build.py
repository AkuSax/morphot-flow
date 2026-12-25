"""Caches. Order: hest; nested 0..2 3 (parallel); merge; then features PART N and outcomes PART N (parallel).

python build.py hest              gene table, gene statistics and sums of the HEST sections, single-unit models
python build.py nested PART N     historical r of every gene with two units left out (the target's and the tested one)
python build.py merge             all histories in one file
python build.py features PART N   pre-RNA features of every section (never opens counts of the target)
python build.py outcomes PART N   accuracy of the public, LoRA, in-section and 300-cell models (reads RNA; evaluation only)
"""
import sys
import time
import zlib

import numpy as np

import core as K
from core import CACHE, D, IDS, KEEP, LOCAL, NAMES, PUBLIC, UID, Slide, image_moments, quad, ratio, ridge

P, T0 = 512, time.time()


def table():
    z = np.load(CACHE / "hest.npz")
    return {k: z[k] for k in z.files}


def sums():
    return np.load(CACHE / "grams.npy", mmap_mode="r"), np.load(CACHE / "cross.npy", mmap_mode="r")


def hest():
    CACHE.mkdir(exist_ok=True)
    genes = sorted({str(g) for i in IDS for g in D.panel(i)})
    at, S = {g: k for k, g in enumerate(genes)}, len(IDS)
    col = np.full((S, len(genes)), -1)                                   # column of each gene in the stored sums
    stats = {f: np.full((S, len(genes)), np.nan) for f in ("prevalence", "variance", "mean_expr", "reliability")}
    grams, cross, start = np.empty((S, P, P), np.float32), [], 0
    n, means, cells = np.empty(S), np.empty((S, P)), np.empty((S, 300, P))
    for j, i in enumerate(IDS):
        z = np.load(D.HEST / f"sums/{D.ENC}/{i}.npz")
        g = [at[str(q)] for q in z["genes"]]
        col[j, g] = np.arange(start, start + len(g))
        start += len(g)
        grams[j], n[j] = z["gram"], z["n"]
        cross.append(z["cross"].T.astype(np.float32))                    # genes x features
        s = D.Section(i)
        assert list(s.genes) == [str(q) for q in z["genes"]] and len(s.Z) == n[j]
        m = np.asarray(s.y.mean(0)).ravel()
        stats["mean_expr"][j, g], stats["variance"][j, g] = m, np.log10(np.maximum(np.asarray(s.y.multiply(s.y).mean(0)).ravel() - m ** 2, 1e-8))
        stats["prevalence"][j, g], stats["reliability"][j, g] = np.asarray((s.y > 0).mean(0)).ravel(), D.correlation(s.B, s.C)
        means[j] = s.Z.mean(0)
        cells[j] = s.Z[np.random.default_rng(zlib.crc32(i.encode())).permutation(len(s.Z))[:300]]
    cross = np.concatenate(cross)
    np.save(CACHE / "grams.npy", grams)
    np.save(CACHE / "cross.npy", cross)
    spread = np.load(D.CACHE / "spread.npy")
    whiten = np.linalg.inv(spread + 1e-2 * np.trace(spread) / P * np.eye(P))
    np.savez(CACHE / "hest.npz", genes=genes, col=col, n=n, means=means, cells=cells, spread=spread, whiten=whiten, **{f"s_{k}": v for k, v in stats.items()})
    M = np.zeros((len(NAMES), P, len(genes)), np.float32)
    for k in range(len(NAMES)):
        solve(grams, cross, col, UID == k, np.flatnonzero((col[UID == k] >= 0).any(0)), LOCAL, M[k])
    np.save(CACHE / "members.npy", M)


def solve(grams, cross, col, inside, genes, a, out):
    """Ridge of every gene on the allowed sections that measured it. Writes the columns of out."""
    mask = (col[:, genes] >= 0) & inside[:, None]
    pats, back = np.unique(mask, axis=1, return_inverse=True)
    order, flat = [k for k in range(pats.shape[1]) if pats[:, k].any()], grams.reshape(len(grams), -1)
    for a0 in range(0, len(order), 64):                                  # the sums of 64 gene groups in one product
        part = order[a0:a0 + 64]
        for k, G in zip(part, pats[:, part].T.astype(np.float32) @ flat):
            who, g = np.flatnonzero(pats[:, k]), genes[back.ravel() == k]
            c = 0
            for j in who:
                c = c + cross[col[j, g]].astype(np.float64)
            out[:, g] = ridge(G.reshape(P, P), c.T, a)


def section_r(grams, cross, col, n, W, j, g):
    """Raw r over a whole HEST section from its sums (cross holds z-scored RNA)."""
    w = W[:, g].astype(np.float64)
    return ratio((w * cross[col[j, g]].T).sum(0), np.sqrt(quad(grams[j].astype(np.float64), w) * n[j]))


def nested(part, step):
    h, (grams, cross) = table(), sums()
    grams, cross, col, n, G = np.array(grams), np.array(cross), h["col"], h["n"], len(h["genes"])
    in_unit = np.stack([(col[UID == k] >= 0).any(0) for k in range(len(NAMES))])
    out = {}
    pairs = [(u, v) for u in range(len(NAMES)) for v in range(u)]
    for q0, (u, v) in enumerate(pairs[part::step]):
        g = np.flatnonzero(in_unit[u] & in_unit[v] & np.delete(in_unit, [u, v], 0).any(0))
        W = np.zeros((P, G), np.float32)
        solve(grams, cross, col, (UID != u) & (UID != v), g, PUBLIC, W)
        for target, tested in ((u, v), (v, u)):
            r = np.full((int((UID == tested).sum()), G), np.nan)
            for q, j in enumerate(np.flatnonzero(UID == tested)):
                here = g[col[j, g] >= 0]
                r[q, here] = section_r(grams, cross, col, n, W, j, here)
            c = np.isfinite(r).sum(0)
            out[f"{target}|{tested}"] = np.where(c > 0, np.nansum(r, 0) / np.maximum(c, 1), np.nan).astype(np.float32)
        print(part, q0, u, v, len(g), round(time.time() - T0), "s", flush=True)
    np.savez(CACHE / f"nested_{part}.npz", **out)


def histories(steps=3):
    """[target unit or None]: units x genes. For external slides: the ordinary leave-one-unit-out models."""
    h, (grams, cross) = table(), sums()
    G, U, out = len(h["genes"]), len(NAMES), {}
    for p in range(steps):
        z = np.load(CACHE / f"nested_{p}.npz")
        for k in z.files:
            u, v = map(int, k.split("|"))
            out.setdefault(u, np.full((U, G), np.nan))[v] = z[k]
    full = np.full((U, G), np.nan)
    for v in range(U):
        W, r = public(v, h["genes"]), []
        for j in np.flatnonzero(UID == v):
            x, g = np.full(G, np.nan), np.flatnonzero((h["col"][j] >= 0) & np.isfinite(W[0]))
            x[g] = section_r(grams, cross, h["col"], h["n"], W, j, g)
            r.append(x)
        c = np.isfinite(r).sum(0)
        full[v] = np.where(c > 0, np.nansum(r, 0) / np.maximum(c, 1), np.nan)
    out[None] = full
    return out


def public(unit, genes):
    """Stored public weights without a unit (None: all of HEST), on the gene table; NaN where the pool never measured the gene."""
    z = np.load(D.CACHE / f"W_{'new' if unit is None else unit}.npz")
    at = {str(g): k for k, g in enumerate(z["genes"])}
    k = np.array([at.get(str(g), -1) for g in genes])
    return np.where(k >= 0, z["W"][:, k], np.nan)


def slide_features(img, unit, g, W, h, M, hist):
    """H&E-dependent features of the genes g (positions in the gene table) for one image and one allowed pool (unit left out)."""
    inside = np.ones(len(IDS), bool) if unit is None else UID != unit
    mask = (h["col"][:, g] >= 0).T & inside
    sh, maha = K.shift_features(img, h, mask)
    f = dict(zip(K.FAMILIES["shift"], sh.T))
    have = np.stack([mask[:, UID == k].any(1) for k in range(len(NAMES))])
    f.update(K.ensemble_features(dict(img, cov=img["cov"].astype(np.float32), lag=img["lag"].astype(np.float32)), W[:, g].astype(np.float32), M[:, :, g], have, h["spread"].astype(np.float32)))
    f["hist_matched"] = K.matched_history(hist[:, g], maha)
    return f


def gene_features(unit, g, h, hist):
    inside = np.ones(len(IDS), bool) if unit is None else UID != unit
    mask = (h["col"][:, g] >= 0).T & inside
    f = K.coverage_features(dict({k[2:]: v[:, g] for k, v in h.items() if k.startswith("s_")}, cells=h["n"]), mask)
    f.update(K.history_features(hist[:, g]))
    return f


def pre_rna(slide, h, M, hist, W, img=None):
    """All pre-RNA features of one slide, for the genes on its panel that the pool measured. Returns gene positions and a table."""
    at = {str(g): k for k, g in enumerate(h["genes"])}
    g = np.array([at[x] for x in slide.genes if x in at and np.isfinite(W[0, at[x]])])
    f = dict(gene_features(slide.unit, g, h, hist), **slide_features(img or image_moments(slide), slide.unit, g, W, h, M, hist))
    return g, np.stack([f[k] for k in K.NAMES_F], 1)


def merge():
    np.savez(CACHE / "histories.npz", **{str(k): v for k, v in histories().items()})


def features(part, step):
    h, M, H = table(), np.load(CACHE / "members.npy"), np.load(CACHE / "histories.npz")
    H = {None if k == "None" else int(k): H[k] for k in H.files}
    (CACHE / "features").mkdir(exist_ok=True)
    W0 = public(None, h["genes"])
    for i in [*IDS, *KEEP][part::step]:
        s = Slide(i)
        W = W0 if s.unit is None else public(s.unit, h["genes"])
        img = image_moments(s)
        g, X = pre_rna(s, h, M, H[s.unit], W, img)
        d = {}
        if s.unit is None:                                                # the same slide for every HEST gene, for the wrong-slide control
            a = np.arange(len(h["genes"]))
            f = slide_features(img, None, a, W0, h, M, H[None])
            d["every"] = np.stack([f[k] for q in K.SLIDE for k in K.FAMILIES[q]], 1).astype(np.float32)
        np.savez(CACHE / f"features/{i}.npz", g=g, X=X, **d)


class Truth:
    """RNA of the test cells reduced to what a correlation needs. M: list of sparse matrices of the same cells."""

    def __init__(self, Zc, M):
        self.G, self.t = Zc.T @ Zc, []                                   # Zc is centred, so the mean of the RNA drops out of the products
        for Y in M:
            m = np.asarray(Y.mean(0)).ravel()
            self.t.append(((Y.T @ Zc).T, np.maximum(np.asarray(Y.multiply(Y).sum(0)).ravel() - Y.shape[0] * m ** 2, 0)))

    def r(self, W):
        v = quad(self.G, W)
        return [ratio((W * c).sum(0), np.sqrt(v * ss)) for c, ss in self.t]


def zcross(Z, Y):
    """Centred features and their products with z-scored RNA, as ladder.zscore."""
    c, n = Z - Z.mean(0), len(Z)
    m = np.asarray(Y.mean(0)).ravel()
    sd = np.maximum(np.sqrt(np.maximum(np.asarray(Y.multiply(Y).sum(0)).ravel() / n - m ** 2, 0)), 1e-6)
    return c, (Y.T @ c).T / sd


def outcomes(part, step):
    h = table()
    (CACHE / "outcomes").mkdir(exist_ok=True)
    head = np.load(D.member("data/gpu/head.npz"))
    pos = {str(g): k for k, g in enumerate(head["genes"])}
    for i in [*IDS, *KEEP][part::step]:
        s = D.Section(i)
        unit = None if s.new else NAMES.index(K.UNIT[i])
        W0, at = public(unit, h["genes"]), {str(x): k for k, x in enumerate(h["genes"])}
        c = [k for k, x in enumerate(s.genes) if x in at and np.isfinite(W0[0, at[x]])]
        g = np.array([at[s.genes[k]] for k in c])
        W0, Y = W0[:, g].astype(np.float64), [m[:, c].tocsr() for m in (s.y, s.B, s.C)]
        rows = {}
        for q, (tr, te) in enumerate(s.halves()):
            if min(len(tr), len(te)) < 300:
                continue
            Zc, T = s.Z[te] - s.Z[te].mean(0), [m[te] for m in Y]
            frozen = Truth(Zc, T)

            def score(name, W, truth=frozen):
                a, b, d = truth.r(W)
                rows[f"{q}|{name}"] = np.stack([a, (b + d) / 2])
            score("public", W0)
            z, x = zcross(s.Z[tr], Y[0][tr])
            score("within", ridge(z.T @ z, x, LOCAL))
            rng, got = np.random.default_rng([zlib.crc32(i.encode()), q]), 0
            for p in [rng.permutation(tr)[:300] for _ in range(5)]:
                z, x = zcross(s.Z[p], Y[0][p])
                A = z.T @ z
                score("cal300", W0 + ridge(A, x - A @ W0, LOCAL))
                got = got + rows[f"{q}|cal300"] / 5
            rows[f"{q}|cal300"] = got
            if s.new:
                L = np.load(D.member(f"data/gpu/lora/{i}.npy"))[s.keep][te].astype(np.float64)
                L -= L.mean(0)
                score("lora", head["W"][:, [pos[str(h["genes"][k])] for k in g]].astype(np.float64), Truth(L, T))
            rows[f"{q}|rel"] = D.correlation(T[1], T[2])
        np.savez(CACHE / f"outcomes/{i}.npz", g=g, **rows)


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(hest=hest, nested=nested, merge=merge, features=features, outcomes=outcomes)[a[0]](*map(int, a[1:]))
