"""After H24: how strong the correction should be when the public model is stronger. Exploratory.

python scales.py run hest|new|tuned LEARNED STORED OUT PART N     tuned: STORED is GPU_OUT,H24_OUT (features and runs of finetuned.py); otherwise the runs of region.py
python scales.py test new|tuned LEARNED STORED OUT ID ...         everything again in plain NumPy, prints differences only
python scales.py report HEST NEW TUNED RESULT.json                folders of the three runs

H24 took the scale a of the correction from frozen features. Here every correction with 300 cells is scored on a longer list of scales, with zero, and the scale is also
chosen by cross-validation on the labelled cells alone: five random folds for spread cells, one region left out at a time for regions. The criterion is the squared error of the
standardized targets, summed over all genes of the panel that the public studies know. Designs of regions are the stored ones.
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
import region
import shift
from final import Scorer, average, load, new_ids, signflip
from ladder import F, centre, corr, halves, zscore
from stats import units

GRID, FOLDS, DRAWS = (0., 5e-7, 1e-6, 2e-6, 3.5e-6, 5e-6, 7e-6, 1e-5, 1.4e-5, 2e-5, 2.8e-5, 4e-5, 5.7e-5, 8e-5, 1.1e-4), 5, 5


def stored(kind, i, folder):
    if kind != "tuned":
        return np.load(Path(folder) / f"{i}.npz"), ""
    return np.load(Path(folder.split(",")[1]) / f"{i}.npz"), "region|"


def setting(kind, i, folder, T):
    """Section, public weights as a function of the genes, covariance of the public images."""
    if kind != "tuned":
        return load(i)[0], lambda g: shift.pooled_one(T, g), None
    import finetuned
    gpu = folder.split(",")[0]
    head = np.load(Path(gpu) / "head.npz")
    at = {str(g): k for k, g in enumerate(head["genes"])}
    return finetuned.section(i, gpu), lambda g: torch.tensor(head["W"][:, [at[x] for x in g]]).to(F), torch.tensor(np.load(Path(gpu) / "spread.npz")["C"])


def folds(n, rng):
    return np.array_split(rng.permutation(n), FOLDS)


def one(kind, i, s, weights, T, learned, C, old, pre):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col, f, out = weights(pub), [s["col"][g] for g in pub], shift.prior(learned, C), {}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if f"{pre}{h}|genes" not in old:
            continue
        k = torch.tensor([pub.index(str(g)) for g in old[f"{pre}{h}|genes"]])
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))

        def fit(rows, parts):
            z, y, B, G, got = centre(s["Z"][rows]), zscore(s["y"][rows][:, col].to(F)), s["B"][rows][:, col].to(F), s["C"][rows][:, col].to(F), {}
            R = y - z @ W0
            for name in ("ridge", "both"):
                g, o = shift.MIX[name]
                g, every, loss = f if g else shift.EYE, torch.arange(len(pub)), 0
                r = score(W0[:, k] + shift.correction(z, R, g, shift.genes_of(B, G, o), GRID, k))
                for v in parts:
                    t = np.setdiff1d(np.arange(len(rows)), v)
                    m = z[t].mean(0)
                    D = shift.correction(z[t] - m, R[t] - R[t].mean(0), g, shift.genes_of(B[t], G[t], o), GRID, every)
                    loss = loss + ((R[v] - R[t].mean(0) - (z[v] - m) @ D) ** 2).sum((1, 2)).numpy()
                a = int(np.argmin(loss))
                got[name] = np.concatenate([r.numpy(), r[[a]].numpy()]), a
            return got
        rng = np.random.default_rng([zlib.crc32(i.encode()), h])
        draws = [rng.permutation(tr)[:300] for _ in range(DRAWS)]
        res = {"spread": [fit(p, folds(300, np.random.default_rng([zlib.crc32(i.encode()), h, 9, q]))) for q, p in enumerate(draws)]}
        cen = np.random.default_rng([zlib.crc32(i.encode()), h, 5]).permutation(len(tr))[:region.CANDIDATES]
        um = s["um"][tr]
        for name in ("chosen", "random"):
            res[name] = []
            for ch in old[f"{pre}{h}|i|4x75|{name}"].reshape(-1, 4):
                free, rows = np.ones(len(tr), bool), []
                for c in ch:
                    n = np.argsort(((um - um[cen[c]]) ** 2).sum(1), kind="stable")
                    x = n[free[n]][:75]
                    free[x] = False
                    rows.append(x)
                res[name].append(fit(tr[np.concatenate(rows)], np.arange(300).reshape(4, 75)))
        out.update({f"{h}|genes": old[f"{pre}{h}|genes"], f"{h}|rel": old[f"{pre}{h}|rel"]})
        for a, v in res.items():
            for name in ("ridge", "both"):
                out.update({f"{h}|r|{a}|{name}": sum(x[name][0] for x in v) / len(v), f"{h}|a|{a}|{name}": np.array([x[name][1] for x in v])})
    return out


def run(kind, learned, folder, out, first, step):
    T = home.sums(shift.ENC)
    U, S = units(T), shift.spread(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in (home.IDS if kind == "hest" else new_ids())[first::step]:
        if (Path(out) / f"{i}.npz").exists():
            continue
        u = U.get(i, "none")
        P = {j: t for j, t in T.items() if U[j] != u}
        z = np.load(next(p for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == u))
        s, weights, C = setting(kind, i, folder, P)
        old, pre = stored(kind, i, folder)
        d = one(kind, i, s, weights, P, z, S if C is None else C, old, pre)
        np.savez(Path(out) / f"{i}.tmp.npz", unit=s["study"] if u == "none" else u, patient=s["patient"] or i, **d)
        (Path(out) / f"{i}.tmp.npz").rename(Path(out) / f"{i}.npz")
        print(i, flush=True)


def test(kind, learned, folder, out, ids):
    from scipy.linalg import solve_sylvester
    T = home.sums(shift.ENC)
    N = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in T.items()}
    eye, c = np.eye(512), lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    G = np.load(Path(learned) / "new.npz")["gamma"]
    w, E = np.linalg.eigh((G + G.T) / 2)
    G, done = (E * np.maximum(w, 0)) @ E.T, {}
    for i in ids:
        s, weights, C = setting(kind, i, folder, T)
        shape = sum(t["gram"] / t["n"] for t in N.values()) / len(N) if C is None else C.numpy()
        K = .5 * eye + .5 * G * np.trace(shape) / (G * shape).sum()
        z0, (old, pre) = np.load(Path(out) / f"{i}.npz"), stored(kind, i, folder)
        pub, um, worst = [g for g in s["genes"] if any(g in t["col"] for t in N.values())], s["um"], 0
        col = [s["col"][g] for g in pub]
        Z, y, B, C2 = s["Z"].numpy(), *(s[a][:, col].numpy().astype(float) for a in "yBC")
        W0 = weights(pub).numpy() if kind == "tuned" else np.stack([np.linalg.solve(sum(t["gram"] for t in q) + 1e6 * eye, sum(t["cross"][:, t["col"][g]] for t in q)) for g in pub for q in [[t for t in N.values() if g in t["col"]]]], 1)
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)

        def shifts(p, full, a, R):
            z = Z[p] - Z[p].mean(0)
            if not a:
                return np.zeros((512, len(pub)))
            S = np.eye(len(pub))
            if full:
                M = std(B[p]).T @ std(C2[p])
                w, E = np.linalg.eigh((M + M.T) / 2)
                M = (E[:, -10:] * np.maximum(w[-10:], 0)) @ E[:, -10:].T
                S = .9 * S + .1 * M * len(S) / np.trace(M)
            g = a * (K if full else eye)
            return solve_sylvester(g @ z.T @ z, np.linalg.inv(S), g @ z.T @ (R - R.mean(0)))
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if f"{h}|genes" not in z0:
                continue
            keep = [pub.index(g) for g in z0[f"{h}|genes"]]
            r = lambda W: np.array([(c(Z[te] @ W[:, k], B[te, k]) + c(Z[te] @ W[:, k], C2[te, k])) / 2 for k in keep])
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            first = rng.permutation(tr)[:300]
            cen, left, disc = np.random.default_rng([zlib.crc32(i.encode()), h, 5]).permutation(len(tr))[:100], set(range(len(tr))), []
            for a in old[f"{pre}{h}|i|4x75|chosen"]:
                near = [k for k in np.argsort(((um[tr] - um[tr][cen[a]]) ** 2).sum(1), kind="stable") if k in left][:75]
                left -= set(near)
                disc += near
            for where, p, parts in (("spread", first, np.array_split(np.random.default_rng([zlib.crc32(i.encode()), h, 9, 0]).permutation(300), 5)), ("chosen", tr[disc], [np.arange(q, q + 75) for q in range(0, 300, 75)])):
                R = std(y[p]) - (Z[p] - Z[p].mean(0)) @ W0
                for name in ("ridge", "both"):
                    a = int(z0[f"{h}|a|{where}|{name}"][0])
                    loss = {}
                    for q in {max(a - 1, 0), a, min(a + 1, len(GRID) - 1)}:
                        loss[q] = 0
                        for v in parts:
                            t = np.setdiff1d(np.arange(300), v)
                            D = shifts(p[t], name == "both", GRID[q], R[t])
                            loss[q] += ((R[v] - R[t].mean(0) - (Z[p[v]] - Z[p[t]].mean(0)) @ D) ** 2).sum()
                    if min(loss, key=loss.get) != a:
                        raise ValueError(f"{i} {where} {name}: another scale")
                    if where == "chosen":
                        x = r(W0 + shifts(p, name == "both", GRID[a], R))
                        worst = max(worst, float(np.abs(x - z0[f"{h}|r|chosen|{name}"][-1]).max()), float(np.abs(x - z0[f"{h}|r|chosen|{name}"][a]).max()))
        print(i, "same scales, scores differ by at most", worst, flush=True)
        if not worst < 1e-6:
            raise SystemExit("NumPy disagrees")
        done[i] = worst
    Path(out, "tested.json").write_text(json.dumps(done))


def report(hest, new, tuned, result):
    """Shares of the gap, with public and in-section scores of the runs that were frozen."""
    res = {}
    for kind, (folder, ends) in dict(hest=hest.split(","), new=new.split(","), tuned=tuned.split(",")).items():
        if kind != "hest":
            json.loads(Path(folder, "tested.json").read_text())
        ids = home.IDS if kind == "hest" else new_ids()
        R, old, pre = shift.rows(folder, ids), {}, "region|" if kind == "tuned" else ""
        for i in ids:
            z = np.load(Path(ends) / f"{i}.npz")
            old[i] = [{a: float((z[f"{pre}{h}|r|{a}"][0] / np.sqrt(z[f"{pre}{h}|rel"])).mean()) for a in ("public", "within")} for h in "01" if f"{pre}{h}|genes" in z]
        e = {a: average([(u, p, i, x[a]) for u, p, i, _ in {r[2]: r for r in R}.values() for x in old[i]]) for a in ("public", "within")}
        us = sorted(e["public"])
        gap, q = np.mean([e["within"][u] - e["public"][u] for u in us]), {}
        for a in R[0][3]:
            t = [average([(u, p, i, float(v[a][j])) for u, p, i, v in R]) for j in range(len(GRID) + 1)]
            d = np.array([[x[u] - e["public"][u] for u in us] for x in t])
            q[a] = dict(curve=(d[:-1].mean(1) / gap).tolist(), wins=(d[:-1] > 0).sum(1).tolist(), cv=float(d[-1].mean() / gap), cv_wins=int((d[-1] > 0).sum()), by_study=dict(zip(us, d[-1].tolist())), p=[signflip(x) if len(us) < 17 else None for x in d])
        for a in q:
            q[a]["scales"] = np.bincount(np.concatenate([np.load(Path(folder) / f"{i}.npz")[f"{h}|a|{a}"] for i in ids for h in "01" if f"{h}|a|{a}" in np.load(Path(folder) / f"{i}.npz")]), minlength=len(GRID)).tolist()
        res[kind] = q
        for a, v in q.items():
            print(kind, a, "cv", round(100 * v["cv"], 1), v["cv_wins"], round(v["p"][-1], 4), "curve", [round(100 * x) for x in v["curve"]], v["wins"], "chosen", v["scales"])
    Path(result).write_text(json.dumps(dict(grid=GRID, **res), indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(*a[2:6], int(a[6]), int(a[7]))
    elif a[1] == "test":
        test(*a[2:6], a[6:])
    else:
        report(*a[2:6])
