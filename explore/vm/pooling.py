"""The simplest rival of the correction: add the labelled cells to the public data with a weight. Written after H21 was read, so not a test.

python pooling.py run hest|new OUT PART N
python pooling.py test OUT ID ...              plain NumPy, prints differences only
python pooling.py report HEST_OUT NEW_OUT SHIFT_HEST SHIFT_NEW RESULT.json

Ridge on public cells (weight 1) and on the 300 labelled cells (weight w, features centred and targets standardized with these cells), with the penalty of the
public model. This is the posterior mean of shift.py with Gamma = (public Gram matrix + penalty)^-1, a = w and Sigma = I. The weight is chosen on HEST.
Cells, genes, halves and averages are those of shift.py.
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
import shift
from final import Scorer, load, new_ids, signflip
from ladder import F, centre, corr, halves, zscore
from stats import units

WEIGHTS = (1, 3, 10, 30, 100, 300, 1000)
NS = (100, 300, 1000)


def one(i, s, T):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col = shift.pooled_one(T, pub), [s["col"][g] for g in pub]
    groups, out = {}, {}
    for a, g in enumerate(pub):
        groups.setdefault(tuple(j for j, t in T.items() if g in t["col"]), []).append(a)
    f = {who: torch.linalg.cholesky(torch.linalg.inv(sum(T[j]["gram"] for j in who) + L.ALPHAS[5] * shift.EYE)) for who in groups}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h])
        draws = [rng.permutation(tr) for _ in range(shift.DRAWS)]
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score, at = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F)), {int(a): b for b, a in enumerate(k)}
        for n in NS:
            got, sets = 0, [p[:n] for p in draws] if n < len(tr) else []
            for p in sets:
                z = centre(s["Z"][p])
                R, D = zscore(s["y"][p][:, col].to(F)) - z @ W0, torch.zeros(len(WEIGHTS), 512, len(k), dtype=F)
                for who, a in groups.items():
                    a = [b for b in a if b in at]
                    if a:
                        D[:, :, [at[b] for b in a]] = shift.correction(z, R, f[who], (None, None, 1.), WEIGHTS, torch.tensor(a))
                got = got + score(W0[:, k] + D) / len(sets)
            if sets:
                out[f"{h}|r|pool_{n}"] = got.numpy()
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy()})
    return out


def run(kind, out, first, step):
    T = home.sums(shift.ENC)
    U = units(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in (home.IDS if kind == "hest" else new_ids())[first::step]:
        s, u = load(i)[0], U.get(i, "none")
        np.savez(Path(out) / f"{i}.npz", unit=s["study"] if u == "none" else u, patient=s["patient"] or i, **one(i, s, {j: t for j, t in T.items() if U[j] != u}))
        print(i, flush=True)


def test(out, ids):
    """Weighted least squares solved directly, gene by gene."""
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(shift.ENC).items()}
    U, c, std = units(T), lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0., lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    for i in ids:
        s, z0, worst = load(i)[0], np.load(Path(out) / f"{i}.npz"), 0
        um, Z = s["um"], s["Z"].numpy()
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws = [rng.permutation(tr)[:300] for _ in range(5)]
            for b, g in list(enumerate(z0[f"{h}|genes"]))[::7]:
                who, q, got = [t for j, t in T.items() if U[j] != U.get(i, "none") and g in t["col"]], s["col"][g], []
                y, B, C = (s[a][:, q].numpy().astype(float) for a in "yBC")
                for p in draws:
                    z = Z[p] - Z[p].mean(0)
                    w = np.linalg.solve(sum(t["gram"] for t in who) + 100 * z.T @ z + 1e6 * np.eye(512), sum(t["cross"][:, t["col"][g]] for t in who) + 100 * z.T @ std(y[p]))
                    got.append((c(Z[te] @ w, B[te]) + c(Z[te] @ w, C[te])) / 2)
                worst = max(worst, abs(np.mean(got) - z0[f"{h}|r|pool_300"][WEIGHTS.index(100), b]))
        print(i, f"{worst:.1e}")
        if not worst < 1e-6:
            raise ValueError("NumPy disagrees")


def report(hest, new, shift_hest, shift_new, result):
    H, N, SH, SN = (shift.rows(*x) for x in ((hest, home.IDS), (new, new_ids()), (shift_hest, home.IDS), (shift_new, new_ids())))
    res, arms = {}, [f"pool_{n}" for n in NS]
    pen = {a: int(np.mean([r[3][a] for r in H if a in r[3]], 0).argmax()) for a in arms}
    for kind, R, S in (("hest", H, SH), ("new", N, SN)):
        other = {a: {u: int(np.mean([r[3][a] for r in H if a in r[3] and r[0] != u], 0).argmax()) if kind == "hest" else pen[a] for u in {r[0] for r in R}} for a in arms}
        t = {a: shift.average([(u, p, i, float(v[a][other[a][u]])) for u, p, i, v in R if a in v]) for a in arms}
        scale = json.loads((Path(shift_new) / "scales.json").read_text())
        for a in ("public", "within", "ridge_300", "both_300"):
            t[a] = shift.average([(u, p, i, float(v[a][scale[a]])) for u, p, i, v in S])
        us = sorted(t["within"])
        v = {a: np.array([x[u] for u in us]) for a, x in t.items() if set(x) == set(us)}
        g = (v["within"] - v["public"]).mean()
        res[kind] = dict(closes={a: float((x - v["public"]).mean() / g) for a, x in v.items()}, wins_prior=int((v["both_300"] > v["pool_300"]).sum()), p_prior=signflip(v["both_300"] - v["pool_300"]),
                         wins_ridge=int((v["pool_300"] > v["ridge_300"]).sum()), weights={a: WEIGHTS[k] for a, k in pen.items()})
        print(kind, res[kind])
    Path(result).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(a[2], a[3], int(a[4]), int(a[5]))
    elif a[1] == "test":
        test(a[2], a[3:])
    else:
        report(*a[2:7])
