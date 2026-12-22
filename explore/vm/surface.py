"""H17, observed side: accuracy after K public studies plus n local cells, one section at a time at home.

python surface.py ENCODER_FOV OUT.json [FIRST STEP]     FIRST STEP split the sections over processes
python surface.py new OUT.json [FIRST STEP]             H20: the same table on the new sections of H19, all public studies from HEST
K rows repeat the H15 study orders and cells exactly, so the n=0 row and the K=all column must equal its stored rows.
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
from ladder import F, centre, corr, halves, zscore

KS, ORDERS, NS, PATCH = (1, 2, 4, 8, 16), 3, (30, 100, 300, 1000, 3000), (300, 1000, 2000)


def chol(A):
    a = torch.tensor(L.ALPHAS, dtype=F)
    return torch.linalg.cholesky(A + a[:, None, None] * torch.eye(len(A), dtype=F))


def solve(C, c):
    return torch.cholesky_solve(c.expand(len(C), *c.shape), C)


class Scorer:
    """Noise-corrected r of every penalty, from cross-moments of the test cells. Same numbers as scoring cell by cell."""

    def __init__(self, Z, B, C):
        Z, B, C = centre(Z), centre(B), centre(C)
        self.G, self.b, self.c = Z.T @ Z, Z.T @ B, Z.T @ C
        self.vb, self.vc = (B ** 2).sum(0), (C ** 2).sum(0)
        self.root = ((B * C).sum(0) / (self.vb * self.vc).sqrt()).sqrt()

    def __call__(self, W):                              # alphas x features x genes -> alphas x genes
        v = (W * (self.G @ W)).sum(1).clamp_min(1e-30)
        r = (W * self.b).sum(1) / (v * self.vb).sqrt() + (W * self.c).sum(1) / (v * self.vc).sqrt()
        return torch.where(v > 1e-12, r / 2, torch.zeros_like(r)) / self.root


def patch_cells(i, enc, root=None):
    from scipy import sparse
    X, features = (root / "x", root / "features") if root else (home.X, home.HOME / "features")
    z = np.load(X / f"{i}.cells.npz")
    d = np.flatnonzero(z["dense"])
    Y = sparse.load_npz(X / f"{i}.counts.npz")[d].toarray()
    return torch.tensor(np.load(features / f"{enc}/{i}.npy")[d]).to(F), torch.tensor(L.scale(Y)), z["um"][d]


def run(enc, ids, log=print, new=False):
    T, rows = home.sums(enc), []
    studies = sorted({t["study"] for t in T.values()})
    secs = {u: [i for i in home.IDS if T[i]["study"] == u] for u in studies}
    for i in ids:
        if new:
            import confirm
            from zlib import crc32
            s, t = confirm.new_section(i, enc), crc32(i.encode())
        else:
            s, t = home.section(i, enc), home.IDS.index(i)
        rng, own = np.random.default_rng(4000 + t), np.random.default_rng(7000 + t)
        has = {g: [u for u in studies if u != s["study"] and any(g in T[j]["col"] for j in secs[u])] for g in s["genes"]}
        orders = [rng.permutation([u for u in studies if u != s["study"]]).tolist() for _ in range(ORDERS)]
        Zp, yp, up = patch_cells(i, enc, confirm.NEW if new else None)
        for h, (tr, te) in enumerate(halves(s, "far")):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            rel = corr(s["B"][te].to(F), s["C"][te].to(F))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and len(has[g]) >= KS[-1]]
            if len(good) < L.MIN_GENES:
                continue
            col = [s["col"][g] for g in good]
            score = Scorer(s["Z"][te], s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
            mean = lambda W: score(W).mean(1).tolist()

            def public(k, order):
                groups, at = {}, {g: j for j, g in enumerate(good)}
                for g in good:
                    who = [u for u in order if u in has[g]][:k]
                    groups.setdefault(tuple(sorted(j for u in who for j in secs[u] if g in T[j]["col"])), []).append(g)
                W = torch.zeros(len(L.ALPHAS), 512, len(good), dtype=F)
                for who, gs in groups.items():
                    W[:, :, [at[g] for g in gs]] = solve(chol(sum(T[j]["gram"] for j in who)),
                                                         sum(T[j]["cross"][:, [T[j]["col"][g] for g in gs]] for j in who))
                return W
            p, y = rng.permutation(tr), s["y"][:, col].to(F)
            local = {}
            for n in NS:
                if n <= len(tr):
                    local[f"n{n}"] = (centre(s["Z"][p[:n]]), zscore(y[p[:n]]))
            ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
            q = np.flatnonzero((up[:, ax] >= s["um"][tr, ax].min()) & (up[:, ax] <= s["um"][tr, ax].max()))
            if len(q) >= 1000:
                near = q[np.argsort(((up[q] - up[own.choice(q)]) ** 2).sum(1))]
                for n in PATCH:
                    if len(near) >= 0.75 * n:
                        local[f"patch{n}"] = (centre(Zp[near[:n]]), zscore(yp[near[:n]][:, col].to(F)))
            fac = {k: chol(z.T @ z) for k, (z, _) in local.items()}

            def on_top(W0, name):
                z, v = local[name]
                best = int(corr(z @ W0, v).mean(1).argmax())
                return mean(W0[best] + solve(fac[name], z.T @ (v - z @ W0[best])))
            z = centre(s["Z"][tr])
            r = {"within": mean(solve(chol(z.T @ z), z.T @ zscore(y[tr])))}
            for name, (z, v) in local.items():
                r[f"K0|{name}"] = mean(solve(fac[name], z.T @ v))
            for k in (*KS, "all"):
                W = [public(None if k == "all" else k, o) for o in (orders[:1] if k == "all" else orders)]
                r[f"K{k}|n0"] = np.mean([mean(w) for w in W], 0).tolist()
                for name in local:
                    if name.startswith("n") or k == "all":
                        r[f"K{k}|{name}"] = np.mean([on_top(w, name) for w in W], 0).tolist()
            rows.append(dict(id=i, study=s["study"], patient=s["patient"], organ=s["organ"], half=h, genes=good, n_train=len(tr), r=r))
        log(i, s["organ"], {k: round(max(v), 3) for k, v in rows[-1]["r"].items() if k in ("within", "Kall|n0", "K4|n300", "Kall|n300")} if rows else "", flush=True)
    return rows


if __name__ == "__main__":
    first, step = (int(v) for v in sys.argv[3:5]) if len(sys.argv) > 3 else (0, 1)
    torch.set_num_threads(max(1, 16 // step // 2))
    if sys.argv[1] == "new":
        import confirm
        ids = json.loads((confirm.NEW / "gate.json").read_text())["keep"][first::step]
        Path(sys.argv[2]).write_text(json.dumps(run("uni2h_56", ids, lambda *a, **k: print(a[0]), new=True)))
    else:
        Path(sys.argv[2]).write_text(json.dumps(run(sys.argv[1], home.IDS[first::step])))
