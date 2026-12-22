"""H12 and H13, on the H11 data and splits.
H12: what closes the gap between all public data and the section itself: aligning images without RNA, or a few local RNA cells?
H13: how much of the accuracy is left inside a cell type?

python gap.py DATA FEATURES ENCODER_FOV OUT.json [--sham]
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

import ladder as L
from ladder import DEV, F, centre, corr, halves, scale, solver, take, zscore

K_TYPES, NEAR, KNN = 15, 5, 50
IMAGE_ONLY = ("diag", "coral", "near", "near_coral", "reweight")


def root(M, power, eps=1e-2):
    w, U = torch.linalg.eigh(M + eps * M.diagonal().mean() * torch.eye(len(M), device=DEV, dtype=F))
    return (U * w.clamp_min(1e-12) ** power) @ U.T


def kmeans(X, k, seed, steps=50):
    g = torch.Generator(device="cpu").manual_seed(seed)
    c = X[torch.randperm(len(X), generator=g)[:k].to(X.device)]
    for _ in range(steps):
        a = torch.cdist(X, c).argmin(1)
        c = torch.stack([X[a == j].mean(0) if (a == j).any() else c[j] for j in range(k)])
    return a


def thirds(S, data, sham):
    """Three independent count splits: types come from the first, scores from the other two."""
    torch.manual_seed(0)                              # pca_lowrank draws random vectors
    for n, s in enumerate(S):
        z = np.load(Path(data) / f"{s['id']}.cells.npz")
        Y = sparse.load_npz(Path(data) / f"{s['id']}.counts.npz")[np.flatnonzero(~z["dense"])].toarray()
        rng = np.random.default_rng(500 + n)
        if sham:
            Y = Y[rng.permutation(len(Y))]
        a = rng.binomial(Y, 1 / 3)
        b = rng.binomial(Y - a, 1 / 2)
        x = centre(torch.tensor(scale(a), device=DEV))
        _, _, V = torch.pca_lowrank(x, 30, center=False)
        s["type"] = kmeans(x @ V, K_TYPES, n)
        s["T1"], s["T2"] = torch.tensor(scale(b), device=DEV), torch.tensor(scale(Y - a - b), device=DEV)


def inside(M, t):
    """Remove each type's mean over the test cells."""
    H = torch.nn.functional.one_hot(t, K_TYPES).to(F)
    n = H.sum(0).clamp_min(1)
    return M - H @ ((H.T @ M) / n[:, None])


def stats(s, w, cols):
    z, y, w = s["Z"], s["Y"][:, cols], w[:, None]
    m = (w * z).sum(0) / w.sum()
    return (z - m).T @ (w * (z - m)), (z - m).T @ (w * y)


def run(S, log=print):
    for s in S:
        s["Z"], s["mu"] = centre(s["Z"]), s["Z"].mean(0)
        s["Y"] = zscore(s["y"].to(F))
        s["gram"], s["cross"] = s["Z"].T @ s["Z"], s["Z"].T @ s["Y"]
        s["cov"] = s["gram"] / len(s["Z"])
        s["down"], s["up"] = root(s["cov"], -0.5), root(s["cov"], 0.5)
    rows, n_pc = [], S[0]["Z"].shape[1]
    for t, s in enumerate(S):
        rng = np.random.default_rng(2000 + t)
        pool = [x for x in S if x["study"] != s["study"]]
        # image distance between sections: mean and covariance (Frechet, diagonal form)
        far = torch.stack([(x["mu"] - s["mu"]).pow(2).sum() + (x["cov"].diagonal().sqrt() - s["cov"].diagonal().sqrt()).pow(2).sum() for x in pool])
        order = far.argsort().tolist()
        # cells of other studies that look like cells of this section
        d = 64
        src = torch.cat([(x["Z"] + x["mu"])[:, :d] for x in pool]).float()
        hits = torch.zeros(len(src), device=DEV)
        for q in ((s["Z"] + s["mu"])[:, :d]).float().split(1000):
            hits += torch.bincount(torch.cdist(q, src).topk(KNN, 1, largest=False)[1].flatten(), minlength=len(src))
        w = (hits / hits.mean()).to(F).split([len(x["Z"]) for x in pool])
        sd = s["cov"].diagonal().sqrt()
        measured = {g for x in pool for g in x["col"]}
        want = [g for g in s["genes"] if g in measured]                        # one gene table for every arm
        spot = {g: j for j, g in enumerate(want)}
        kinds = {k: (torch.zeros(len(pool), n_pc, n_pc, device=DEV, dtype=F), torch.zeros(len(pool), n_pc, len(want), device=DEV, dtype=F))
                 for k in ("all_public", "reweight", "diag", "coral")}
        for j, (x, v) in enumerate(zip(pool, w)):
            have = [g for g in want if g in x["col"]]
            if not have:
                continue
            a, b = torch.tensor([spot[g] for g in have], device=DEV), torch.tensor([x["col"][g] for g in have], device=DEV)
            r, T = sd / x["cov"].diagonal().sqrt(), x["down"] @ s["up"]
            A, c = x["gram"], x["cross"][:, b]
            Aw, cw = stats(x, v + 1e-6, b)
            for k, (A1, c1) in dict(all_public=(A, c), reweight=(Aw, cw), diag=(A * r * r[:, None], c * r[:, None]),
                                    coral=(T.T @ A @ T, T.T @ c)).items():
                kinds[k][0][j] = A1
                kinds[k][1][j] = kinds[k][1][j].index_copy(1, a, c1)

        def public(kind, genes):
            groups = {}
            for g in genes:
                who = [j for j in order if g in pool[j]["col"]]
                groups.setdefault(tuple(who[:NEAR] if kind.startswith("near") else sorted(who)), []).append(g)
            base = {"near": "all_public", "near_coral": "coral"}.get(kind, kind)
            W = torch.zeros(len(L.ALPHAS), s["Z"].shape[1], len(genes), device=DEV, dtype=F)
            at = {g: k for k, g in enumerate(genes)}
            for who, gs in groups.items():
                j = torch.tensor(who, device=DEV)
                c = kinds[base][1][j][:, :, torch.tensor([spot[g] for g in gs], device=DEV)].sum(0)
                W[:, :, [at[g] for g in gs]] = solver(kinds[base][0][j].sum(0), c)
            return W

        for h, (tr, te) in enumerate(halves(s, "far")):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            out = dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=h, r={}, genes={})
            Z = centre(s["Z"][te])
            # H12
            rel = corr(take(s, te, s["genes"], "B"), take(s, te, s["genes"], "C"))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
            if len(good) >= L.MIN_GENES:
                rt = rel[[s["col"][g] for g in good]].sqrt()
                B, C = take(s, te, good, "B"), take(s, te, good, "C")

                def score(W):
                    P = Z @ W
                    return ((corr(P, B) + corr(P, C)) / 2 / rt).mean(1).tolist()
                W0 = public("all_public", good)
                res = {"within": score(L.fit([(s, tr)], good)), "all_public": score(W0)}
                for k in IMAGE_ONLY:
                    res[k] = score(public(k, good))
                p = rng.permutation(tr)
                for q in (30, 100, 300, 1000, 3000):
                    if q <= len(tr):
                        z, y = centre(s["Z"][p[:q]]), zscore(take(s, p[:q], good))
                        best = int(corr(z @ W0, y).mean(1).argmax())
                        res[f"adapted_{q}"] = score(W0[best] + solver(z.T @ z, z.T @ (y - z @ W0[best])))
                out["r"].update(res)
                out["genes"]["gap"] = len(good)
            # H13
            ty = s["type"][te]
            T1, T2 = take(s, te, s["genes"], "T1"), take(s, te, s["genes"], "T2")
            I1, I2 = inside(centre(T1), ty), inside(centre(T2), ty)
            rel_all, rel_in = corr(T1, T2), corr(I1, I2)
            k = [j for j, g in enumerate(s["genes"]) if rel_in[j] >= L.MIN_REL and rel_all[j] >= L.MIN_REL and g in measured]
            if len(k) >= 10:
                gs = [s["genes"][j] for j in k]
                for name, W in (("within", L.fit([(s, tr)], gs)), ("all_public", public("all_public", gs))):
                    P = Z @ W
                    Q = torch.stack([inside(p, ty) for p in P])
                    out["r"][f"{name}|all"] = ((corr(P, T1[:, k]) + corr(P, T2[:, k])) / 2 / rel_all[k].sqrt()).mean(1).tolist()
                    out["r"][f"{name}|inside"] = ((corr(Q, I1[:, k]) + corr(Q, I2[:, k])) / 2 / rel_in[k].sqrt()).mean(1).tolist()
                out["genes"]["type"] = len(k)
                out["type_share"] = float((1 - (I1[:, k] * I2[:, k]).sum(0) / (centre(T1[:, k]) * centre(T2[:, k])).sum(0)).mean())
            if out["r"]:
                rows.append(out)
        log(s["id"], s["organ"], {k: round(max(v), 3) for k, v in (rows[-1]["r"] if rows else {}).items()}, flush=True)
    return rows


def table(rows):
    """Study-level mean of every arm, penalty chosen on the other studies."""
    out = {}
    for a in sorted({a for r in rows for a in r["r"]}):
        have = [r for r in rows if a in r["r"]]
        tree = {}
        for r in have:
            other = [q["r"][a] for q in have if q["study"] != r["study"]] or [r["r"][a]]
            tree.setdefault(r["study"], {}).setdefault(r["patient"] or r["id"], {}).setdefault(r["id"], []).append(r["r"][a][int(np.mean(other, 0).argmax())])
        out[a] = {s: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for s, ps in tree.items()}
    return out


def metrics(t):
    ss = [s for s in t["within"] if all(s in t[a] for a in ("adapted_300", *IMAGE_ONLY))]
    m = {a: np.array([t[a][s] for s in ss]) for a in ("within", "all_public", "adapted_30", "adapted_100", "adapted_300", *IMAGE_ONLY)}
    gap = m["within"].mean() - m["all_public"].mean()
    gain = {a: float((m[a].mean() - m["all_public"].mean()) / gap) for a in m if a not in ("within", "all_public")}
    best = max(IMAGE_ONLY, key=gain.get)
    out = dict(studies=len(ss), gap=float(gap), image_only_closes=gain[best], image_only_best=best, local_300_closes=gain["adapted_300"],
               local_beats_image_frac=float((m["adapted_300"] > m[best]).mean()), closes=gain, r={a: float(v.mean()) for a, v in m.items()})
    ty = [s for s in t.get("within|all", {}) if s in t["all_public|all"]]
    if ty:
        v = {a: float(np.mean([t[a][s] for s in ty])) for a in ("within|all", "within|inside", "all_public|all", "all_public|inside")}
        out.update(type_studies=len(ty), inside_over_all_within=v["within|inside"] / v["within|all"],
                   inside_over_all_public=v["all_public|inside"] / v["all_public|all"], type_r=v,
                   retained_all=v["all_public|all"] / v["within|all"], retained_inside=v["all_public|inside"] / v["within|inside"])
        out["state_minus_type_retained"] = out["retained_inside"] - out["retained_all"]
    return out


if __name__ == "__main__":
    data, feats, enc, out = sys.argv[1:5]
    sham = "--sham" in sys.argv
    S = L.load(data, Path(feats) / enc, sham)
    thirds(S, data, sham)
    rows = run(S)
    t = table(rows)
    Path(out).write_text(json.dumps(dict(encoder=enc, metrics=metrics(t), table=t)))
    Path(out).with_suffix(".rows.json").write_text(json.dumps(rows))
    print(json.dumps(metrics(t), indent=1))
