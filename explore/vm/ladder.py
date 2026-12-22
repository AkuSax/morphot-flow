"""H11: how much accuracy is lost at each step away from the section being predicted?

python ladder.py DATA FEATURES ENCODER_FOV OUT.json [--sham]
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

DEV = "cuda" if torch.cuda.is_available() else "cpu"
F = torch.float64
ALPHAS = 10.0 ** np.arange(1, 9)
N_PC, GAP, BLOCK, BUFFER, MIN_REL, MIN_GENES, MIN_TEST = 512, 200.0, 500.0, 50.0, 0.10, 15, 300
LOCAL = (100, 300, 1000, 3000)


def scale(Y):
    return np.log1p(100 * Y / np.maximum(Y.sum(1, keepdims=True), 1)).astype(np.float32)


def centre(a):
    return a - a.mean(-2, keepdim=True)                 # over cells, also when the first axis is the penalty


def zscore(y):
    y = centre(y)
    return y / y.pow(2).mean(0).sqrt().clamp_min(1e-6)


def corr(P, T):
    P, T = centre(P), centre(T)
    d = (P.pow(2).sum(-2) * T.pow(2).sum(-2)).sqrt()
    return torch.where(d > 1e-9, (P * T).sum(-2) / d.clamp_min(1e-9), torch.zeros_like(d))


def load(data, feats, sham=False, patch=False):
    S = []
    for p in sorted(Path(data).glob("*.done")):
        i, d = p.stem, Path(data)
        info, z = json.loads((d / f"{i}.json").read_text()), np.load(d / f"{i}.cells.npz")
        keep = ~z["dense"]
        Y = sparse.load_npz(d / f"{i}.counts.npz")[np.flatnonzero(keep)].toarray()
        rng = np.random.default_rng(len(S))
        if sham:
            Y = Y[rng.permutation(len(Y))]
        B = rng.binomial(Y, 0.5)
        full = np.load(Path(feats) / f"{i}.npy", mmap_mode="r")
        X = full[keep].astype(np.float32)
        S.append(dict(id=i, study=info["study"], organ=info["organ"], um=z["um"][keep], genes=[str(g) for g in z["genes"]], X=X,
                      patient=None if info["patient"] in ("nan", "None", "") else f"{info['study']}|{info['patient']}",
                      y=scale(Y), B=scale(B), C=scale(Y - B)))
        if patch:                                       # the block of neighbouring cells, for H14
            Yp = sparse.load_npz(d / f"{i}.counts.npz")[np.flatnonzero(~keep)].toarray()
            if sham:
                Yp = Yp[rng.permutation(len(Yp))]
            S[-1].update(Xp=full[~keep].astype(np.float32), yp=scale(Yp), up=z["um"][~keep])
    n = sum(len(s["X"]) for s in S)
    m = sum(s["X"].sum(0, dtype=np.float64) for s in S) / n
    sd = np.sqrt(sum(((s["X"] - m) ** 2).sum(0) for s in S) / n) + 1e-6
    G = 0
    for s in S:
        x = torch.tensor((s["X"] - m) / sd, device=DEV, dtype=torch.float32)
        G = G + (x.T @ x).to(F)
    V = torch.linalg.eigh(G)[1].flip(1)[:, :N_PC].float()
    for s in S:
        s["Z"] = (torch.tensor((s.pop("X") - m) / sd, device=DEV, dtype=torch.float32) @ V).to(F)
        if patch:
            s["Zp"] = (torch.tensor((s.pop("Xp") - m) / sd, device=DEV, dtype=torch.float32) @ V).to(F)
            s["yp"] = torch.tensor(s["yp"], device=DEV)
        for k in "yBC":
            s[k] = torch.tensor(s[k], device=DEV)
        s["col"] = {g: j for j, g in enumerate(s["genes"])}
    return S


def take(s, rows, genes, k="y"):
    return s[k][rows][:, [s["col"][g] for g in genes]].to(F)


def solver(A, c):
    """Ridge weights for every penalty at once: alphas x features x genes."""
    a = torch.tensor(ALPHAS, device=DEV, dtype=F)
    eye = torch.eye(len(A), device=DEV, dtype=F)
    return torch.cholesky_solve(c.expand(len(ALPHAS), *c.shape), torch.linalg.cholesky(A + a[:, None, None] * eye))


def fit(parts, genes):
    A, c = 0, 0
    for s, rows in parts:
        z = centre(s["Z"][rows])
        A, c = A + z.T @ z, c + z.T @ zscore(take(s, rows, genes))
    return solver(A, c)


def stack(S):
    """One table for all sections, so a gene group costs one lookup instead of one per section."""
    names = sorted({g for s in S for g in s["col"]})
    at = {g: j for j, g in enumerate(names)}
    N, D = sum(len(s["Z"]) for s in S), N_PC_(S)
    T = dict(at=at, Z=torch.cat([s["Z"] for s in S]), y=torch.zeros(N, len(names), device=DEV),
             gram=torch.zeros(len(S), D, D, device=DEV, dtype=F), cross=torch.zeros(len(S), D, len(names), device=DEV, dtype=F))
    k = 0
    for j, s in enumerate(S):
        c = torch.tensor([at[g] for g in s["genes"]], device=DEV)
        z = centre(s["Z"])
        T["y"][k:k + len(z)] = T["y"][k:k + len(z)].index_copy(1, c, s["y"].float())
        T["gram"][j], T["cross"][j] = z.T @ z, T["cross"][j].index_copy(1, c, z.T @ zscore(s["y"].to(F)))
        s["row"], s["pos"], s["all"] = k, j, T
        k += len(z)


def fit_even(parts, m, genes, rng):
    """fit() on m random cells from every section, in one step."""
    T = parts[0]["all"]
    rows = torch.tensor(np.concatenate([s["row"] + rng.permutation(len(s["Z"]))[:m] for s in parts]), device=DEV)
    c = torch.tensor([T["at"][g] for g in genes], device=DEV)
    z, y = T["Z"][rows].view(len(parts), m, -1), T["y"][rows[:, None], c].to(F).view(len(parts), m, -1)
    z, y = z - z.mean(1, keepdim=True), y - y.mean(1, keepdim=True)
    y = y / y.pow(2).mean(1, keepdim=True).sqrt().clamp_min(1e-6)
    z, y = z.flatten(0, 1), y.flatten(0, 1)
    return solver(z.T @ z, z.T @ y)


def pooled(pool, genes, n, rng):
    """Weights where every gene is trained on n cells from the sections that measured it (n None: all cells)."""
    groups = {}
    for g in genes:
        groups.setdefault(tuple(j for j, s in enumerate(pool) if g in s["col"]), []).append(g)
    W = torch.zeros(len(ALPHAS), N_PC_(pool), len(genes), device=DEV, dtype=F)
    where = {g: k for k, g in enumerate(genes)}
    for who, gs in groups.items():
        if n is None:                                   # whole sections: add up products computed once
            T, j = pool[0]["all"], torch.tensor([pool[j]["pos"] for j in who], device=DEV)
            w = solver(T["gram"][j].sum(0), T["cross"][j][:, :, torch.tensor([T["at"][g] for g in gs], device=DEV)].sum(0))
        else:
            m, parts = max(n // len(who), 1), [pool[j] for j in who]
            if min(len(s["Z"]) for s in parts) >= m:
                w = fit_even(parts, m, gs, rng)
            else:
                w = fit([(s, rng.permutation(len(s["Z"]))[:m]) for s in parts], gs)
        W[:, :, [where[g] for g in gs]] = w
    return W


def N_PC_(pool):
    return pool[0]["Z"].shape[1]


def halves(s, mode):
    from scipy.spatial import cKDTree
    p = s["um"]
    if mode == "far":
        ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
        cut = np.median(p[:, ax])
        a, b = np.flatnonzero(p[:, ax] < cut - GAP / 2), np.flatnonzero(p[:, ax] > cut + GAP / 2)
        return [(a, b), (b, a)]
    h = np.floor(p / BLOCK).astype(int).sum(1) % 2
    out = []
    for side in (0, 1):
        tr, te = np.flatnonzero(h == side), np.flatnonzero(h != side)
        out.append((tr, te[cKDTree(p[tr]).query(p[te])[0] > BUFFER]))
    return out


def rungs(S, t):
    s = S[t]
    o = [x for j, x in enumerate(S) if j != t]
    known = s["patient"] is not None
    return dict(
        patient=[x for x in o if known and x["patient"] == s["patient"]],
        study=[x for x in o if known and x["study"] == s["study"] and x["patient"] not in (None, s["patient"])],
        organ=[x for x in o if x["study"] != s["study"] and x["organ"] == s["organ"]],
        other_organ=[x for x in o if x["study"] != s["study"] and x["organ"] != s["organ"]],
        all_public=[x for x in o if x["study"] != s["study"]])


def run(S, log=print):
    rows = []
    stack(S)
    for t, s in enumerate(S):
        rng = np.random.default_rng(1000 + t)
        pools = {k: v for k, v in rungs(S, t).items() if v}
        for d, (tr, te) in enumerate(halves(s, "far")):
            if len(te) < MIN_TEST or len(tr) < MIN_TEST:
                continue
            rel = corr(take(s, te, s["genes"], "B"), take(s, te, s["genes"], "C"))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= MIN_REL]
            if len(good) < MIN_GENES:
                continue
            root = rel[[s["col"][g] for g in good]].sqrt()
            Z, B, C = centre(s["Z"][te]), take(s, te, good, "B"), take(s, te, good, "C")

            def score(W, k=slice(None)):
                P = Z @ W
                return (corr(P, B[:, k]) + corr(P, C[:, k])) / 2 / root[k]        # alphas x genes
            res = {"within": score(fit([(s, tr)], good))}
            res["permuted"] = score(solver(*(lambda z, y: (z.T @ z, z.T @ y))(
                centre(s["Z"][tr]), zscore(take(s, rng.permutation(tr), good)))))
            for k, (tr2, te2) in enumerate(halves(s, "block")):
                if k == d and len(te2) >= MIN_TEST:
                    B2, C2, Z2 = take(s, te2, good, "B"), take(s, te2, good, "C"), centre(s["Z"][te2])
                    r2 = corr(B2, C2).clamp_min(MIN_REL).sqrt()
                    P = Z2 @ fit([(s, tr2)], good)
                    res["within_block"] = (corr(P, B2) + corr(P, C2)) / 2 / r2
            sub = {q: rng.permutation(tr)[:q] for q in LOCAL if q <= len(tr)}
            for q, r in sub.items():
                res[f"local_{q}"] = score(fit([(s, r)], good))
            out = dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=d, n_train=len(tr), n_test=len(te),
                       genes=good, rel=root.pow(2).tolist(), r={}, cols={})
            for name, pool in pools.items():
                seen = {}
                for x in pool:
                    for g in x["col"]:
                        seen[g] = seen.get(g, 0) + 1
                k = [j for j, g in enumerate(good) if seen.get(g, 0) >= 1]
                if len(k) < MIN_GENES:
                    continue
                gs = [good[j] for j in k]
                W = pooled(pool, gs, None if name == "all_public" else len(tr), rng)
                res[name], out["cols"][name] = score(W, k), k
                if name == "all_public":
                    for q, r in sub.items():
                        z, y = centre(s["Z"][r]), zscore(take(s, r, gs))
                        best = int(corr(z @ W, y).mean(1).argmax())        # chosen on the local cells, never on test cells
                        R = solver(z.T @ z, z.T @ (y - z @ W[best]))
                        res[f"adapted_{q}"], out["cols"][f"adapted_{q}"] = score(W[best] + R, k), k
            out["r"] = {k: v.cpu().numpy().round(4).tolist() for k, v in res.items()}
            rows.append(out)
        log(s["id"], s["organ"], {k: round(max(np.mean(a) for a in v), 3) for k, v in (rows[-1]["r"] if rows else {}).items()}, flush=True)
    return rows


def summarize(rows):
    """Penalty from other studies, then genes, halves, sections, patients, studies. Pairs use the same genes."""
    arms = sorted({a for r in rows for a in r["r"]})
    pick = {}
    for a in arms:
        have = [(r["study"], np.mean(r["r"][a], 1)) for r in rows if a in r["r"]]
        for st in {r["study"] for r in rows}:
            other = [m for s2, m in have if s2 != st] or [m for _, m in have]
            pick[a, st] = int(np.mean(other, 0).argmax())

    def by_study(value):
        tree = {}
        for r in rows:
            v = value(r)
            if v is not None:
                tree.setdefault(r["study"], {}).setdefault(r["patient"] or r["id"], {}).setdefault(r["id"], []).append(v)
        return {s: np.mean([np.mean([np.mean(h, 0) for h in p.values()], 0) for p in ps.values()], 0) for s, ps in tree.items()}

    def arm(r, a, cols=None):
        v = np.array(r["r"][a][pick[a, r["study"]]])
        return v if cols is None else v[cols]
    out = {}
    for a in arms:
        ref = lambda r: None if a not in r["r"] else (
            float(arm(r, "within", r["cols"].get(a)).mean()), float(arm(r, a).mean()), len(r["r"][a][0]))
        m = np.array(list(by_study(ref).values()))
        if len(m):
            d = m[:, 0] - m[:, 1]
            rng = np.random.default_rng(0)
            q = rng.integers(len(m), size=(4000, len(m)))
            boot = m[q, 0].mean(1) / m[q, 1].mean(1) if m[:, 1].mean() > 0.05 else np.array([np.nan])
            out[a] = dict(studies=len(m), within=float(m[:, 0].mean()), arm=float(m[:, 1].mean()), genes=float(m[:, 2].mean()),
                          ratio=float(m[:, 0].mean() / m[:, 1].mean()), ratio_ci=np.percentile(boot, [2.5, 97.5]).round(3).tolist(),
                          within_better_frac=float((d > 0).mean()))
    return out


def metrics(t):
    return dict(within_over_organ=t["organ"]["ratio"], within_over_all_public=t["all_public"]["ratio"],
                studies_up_frac_organ=t["organ"]["within_better_frac"], studies_up_frac_public=t["all_public"]["within_better_frac"],
                permuted_r=t["permuted"]["arm"])


if __name__ == "__main__":
    data, feats, enc, out = sys.argv[1:5]
    rows = run(load(data, Path(feats) / enc, "--sham" in sys.argv))
    table = summarize(rows)
    Path(out).write_text(json.dumps(dict(encoder=enc, metrics=metrics(table), table=table)))
    Path(out).with_suffix(".rows.json").write_text(json.dumps(rows))
    print(json.dumps(metrics(table), indent=1))
    for k, v in table.items():
        print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()})
