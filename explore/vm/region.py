"""H22: which regions of a slide to measure, chosen from its image before any RNA is seen.

python region.py run hest|new LEARNED OUT PART N     one npz per section: raw correlation of every rule, design and correction, per gene
python region.py test LEARNED OUT ID ...             the choice and the scores again in plain NumPy, prints differences only
python region.py report hest|new OUT [RESULT.json]
python region.py verdict OUT RESULT.json             H22 on the new sections

A candidate region is a disc around a random training cell that holds a fixed number of sampled cells (those of an earlier region do not count). A design takes R of 100 candidates, one after
the other, with 300 cells in total. The rule of the paper takes the candidate that lowers the expected squared error on the tissue to predict most,
under the prior of shift.py: gain(P) = tr[C K Zp' (Zp K Zp' + I)^-1 Zp K] with C the covariance of the image features of the test half and
K = GAIN ((1 - g) I + g Gamma). Rivals: random regions, the score of S2-omics (equal share of twelve image clusters), the cluster mix closest to the
whole section, k-means (one candidate per cluster centre), the candidates closest to the test half, and random regions at the distances of the chosen ones.
Test images are used by the rule, test RNA never.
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
from final import Scorer, load, new_ids
from ladder import F, centre, corr, halves, zscore
from stats import units

DESIGNS = ((1, 300), (4, 75))
CANDIDATES, RANDOM, MATCHED, K = 100, 10, 6, 12
GAIN = 1e-4                                                             # scale of the prior in the rule
SCALE = dict(both=1e-5, ridge=2e-5)                                     # scale of the prior in the correction


def kmeans(X, k, rng, steps=20):
    c = X[rng.permutation(len(X))[:k]]
    for _ in range(steps):
        a = torch.cdist(X, c).argmin(1)
        c = torch.stack([X[a == j].mean(0) if (a == j).any() else c[j] for j in range(k)])
    return torch.cdist(X, c).argmin(1).numpy(), c


def one(i, s, T, learned, C):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col = shift.pooled_one(T, pub), [s["col"][g] for g in pub]
    f, P = shift.prior(learned, pub, C)
    out = {}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h, 5])
        cen = rng.permutation(len(tr))[:CANDIDATES]
        Z, y, um = s["Z"][tr], s["y"][tr][:, col].to(F), s["um"][tr]
        near = [np.argsort(((um - um[c]) ** 2).sum(1), kind="stable") for c in cen]
        zt = centre(s["Z"][te])
        A = f.T @ (zt.T @ zt / len(te)) @ f
        lab = kmeans(torch.cat([Z[:, :64], s["Z"][te][:, :64]]), K, rng)[0]
        own, share = lab[:len(tr)], np.bincount(lab, minlength=K) / len(lab)
        ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
        edge = np.abs(um[:, ax] - (s["um"][te, ax].min() if h == 0 else s["um"][te, ax].max()))
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))

        def fit(rows):
            z, own = centre(Z[rows]), shift.own_factor(*(s[c][tr[rows]][:, col].to(F) for c in "BC"))
            R = zscore(y[rows]) - z @ W0
            return score(W0[:, k] + torch.cat([shift.correction(z, R, f, shift.genes_of(P, own, shift.PUBLIC, shift.OWN), [SCALE["both"]], k),
                                               shift.correction(z, R, shift.EYE, (None, None, 1.), [SCALE["ridge"]], k)]))          # both, ridge

        def gain(rows, base=(f, A)):
            p = centre(Z[rows]) @ base[0] * GAIN ** .5
            return float((torch.linalg.solve(p @ p.T + torch.eye(len(p), dtype=F), GAIN * p @ base[1]) * p).sum())
        plain = (shift.EYE, zt.T @ zt / len(te))
        cosine = lambda rows, to: float(np.bincount(own[rows], minlength=K) @ to / np.linalg.norm(np.bincount(own[rows], minlength=K)) / np.linalg.norm(to))
        rules = dict(chosen=gain, identity=lambda r: gain(r, plain), s2omics=lambda r: cosine(r, np.ones(K)), mix=lambda r: cosine(r, share), nearest=lambda r: -float(edge[r].mean()))
        p = np.random.default_rng([zlib.crc32(i.encode()), h]).permutation(len(tr))[:300]
        r, info = {"public": score(W0[None, :, k]).expand(2, -1), "within": score(L.fit([(s, tr)], [pub[a] for a in k]))[[4, 4]], "spread": fit(p)}, {}
        for R, m in DESIGNS:
            sets = [n[:m] for n in near]

            def join(ch):                                               # every design holds R * m different cells
                free, rows = np.ones(len(tr), bool), []
                for a in ch:
                    x = near[a][free[near[a]]][:m]
                    free[x] = False
                    rows.append(x)
                return np.concatenate(rows)
            for name, rule in rules.items():
                ch = []
                for _ in range(R):
                    left = [a for a in range(CANDIDATES) if a not in ch]
                    ch.append(left[int(np.argmax([rule(join(ch + [a])) for a in left]))])
                info[f"{R}x{m}|{name}"] = ch
            if R > 1:
                c = kmeans(Z[:, :64], R, rng)[1]
                info[f"{R}x{m}|kmeans"] = [int(torch.cdist(c[[a]], Z[cen][:, :64])[0].argmin()) for a in range(R)]
            for name, ch in [(a.split("|")[1], v) for a, v in info.items() if a.startswith(f"{R}x{m}|")]:
                r[f"{R}x{m}|{name}"] = fit(join(ch))
            dist = np.array([edge[x].mean() for x in sets])
            alike = [np.argsort(np.abs(dist - dist[c]), kind="stable")[1:9] for c in info[f"{R}x{m}|chosen"]]
            for name, tries in (("random", [rng.permutation(CANDIDATES)[:R] for _ in range(RANDOM)]), ("matched", [[rng.choice(a) for a in alike] for _ in range(MATCHED)])):
                r[f"{R}x{m}|{name}"] = sum(fit(join(ch)) for ch in tries) / len(tries)
                info[f"{R}x{m}|{name}"] = np.array(tries).ravel()
            info[f"{R}x{m}|radius"] = [float(np.median([np.linalg.norm(um[x[-1]] - um[x[0]]) for x in sets]))]
            info[f"{R}x{m}|distance"] = [float(np.mean(dist[info[f"{R}x{m}|chosen"]])), float(dist.mean())]
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy(), **{f"{h}|r|{a}": v.numpy() for a, v in r.items()}, **{f"{h}|i|{a}": np.array(v) for a, v in info.items()}})
    return out


def run(kind, learned, out, first, step):
    if kind == "new":
        shift.frozen("H22", learned)
    T = home.sums(shift.ENC)
    U, C = units(T), shift.spread(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in (home.IDS if kind == "hest" else new_ids())[first::step]:
        if (Path(out) / f"{i}.npz").exists():
            continue
        s, u = load(i)[0], U.get(i, "none")
        z = np.load(next(p for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == u))
        d = one(i, s, {j: t for j, t in T.items() if U[j] != u}, z, C)
        np.savez(Path(out) / f"{i}.tmp.npz", unit=s["study"] if u == "none" else u, patient=s["patient"] or i, **d)
        (Path(out) / f"{i}.tmp.npz").rename(Path(out) / f"{i}.npz")
        print(i, flush=True)


def test(learned, out, ids):
    """Own geometry, the gain as a drop of posterior variance, own greedy choice, scipy's Sylvester solver for the correction, np.corrcoef."""
    from scipy.linalg import solve_sylvester
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(shift.ENC).items()}
    U, eye, done = units(T), np.eye(512), {}
    c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    shape = sum(t["gram"] / t["n"] for t in T.values()) / len(T)
    clip = lambda M: (lambda w, E: E @ np.diag(np.maximum(w, 0)) @ E.T)(*np.linalg.eigh((M + M.T) / 2))
    for i in ids:
        s, me, z0, worst = load(i)[0], U.get(i, "none"), np.load(Path(out) / f"{i}.npz"), {}
        q = next(np.load(p) for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == me)
        pub = [g for g in s["genes"] if any(g in t["col"] for j, t in T.items() if U[j] != me)]
        k = [q["genes"].tolist().index(g) for g in pub]

        def lead(M, rank):
            w, E = np.linalg.eigh((M + M.T) / 2)
            M = sum(max(w[-a], 0) * np.outer(E[:, -a], E[:, -a]) for a in range(1, rank + 1))
            return M * len(M) / np.trace(M)
        G, S = clip(q["gamma"]), lead(q["sigma"][np.ix_(k, k)].astype(float), 100)
        G = .5 * eye + .5 * G * np.trace(shape) / (G * shape).sum()
        W0 = np.zeros((512, len(pub)))
        for b, g in enumerate(pub):
            who = [t for j, t in T.items() if U[j] != me and g in t["col"]]
            W0[:, b] = np.linalg.solve(sum(t["gram"] for t in who) + 1e6 * eye, sum(t["cross"][:, t["col"][g]] for t in who))
        Z, um, col = s["Z"].numpy(), s["um"], [s["col"][g] for g in pub]
        y, B, C = (s[a][:, col].numpy().astype(float) for a in "yBC")
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if f"{h}|genes" not in z0:
                continue
            keep = [pub.index(g) for g in z0[f"{h}|genes"]]
            r = lambda W: np.array([(c(Z[te] @ W[:, b], B[te, b]) + c(Z[te] @ W[:, b], C[te, b])) / 2 for b in keep])
            cen = tr[np.random.default_rng([zlib.crc32(i.encode()), h, 5]).permutation(len(tr))[:100]]
            order = [tr[np.argsort(np.hypot(*(um[tr] - um[a]).T), kind="stable")] for a in cen]
            cov = np.cov(Z[te].T, bias=True)

            def cells(ch, m):
                rows = []
                for a in ch:
                    rows += [x for x in order[a] if x not in set(rows)][:m]
                return np.array(rows)

            def gain(rows, K):
                z = Z[rows] - Z[rows].mean(0)
                return np.trace(cov @ (K - np.linalg.inv(np.linalg.inv(K) + z.T @ z)))
            for R, m in DESIGNS:
                for name, K_ in (("chosen", GAIN * G), ("identity", GAIN * eye)):
                    ch = z0[f"{h}|i|{R}x{m}|{name}"].tolist()
                    for step in range(R):
                        v = np.array([-np.inf if a in ch[:step] else gain(cells(ch[:step] + [a], m), K_) for a in range(100)])
                        if v.max() - v[ch[step]] > 1e-9 * abs(v.max()):
                            raise ValueError(f"{i} {R}x{m} {name}: another choice")
                for name in ("chosen", "s2omics", "random"):
                    ch = z0[f"{h}|i|{R}x{m}|{name}"].reshape(-1, R)
                    for j, arm in enumerate(("both", "ridge")):
                        got = 0
                        for one_ in ch:
                            x = cells(one_, m)
                            z, X = Z[x] - Z[x].mean(0), std(y[x])
                            A, N = SCALE[arm] * (G if arm == "both" else eye), .7 * np.eye(len(k)) + .2 * S + .1 * lead(std(B[x]).T @ std(C[x]) / len(x), 10)
                            got = got + r(W0 + (solve_sylvester(A @ z.T @ z, np.linalg.inv(N), A @ z.T @ (X - z @ W0)) if arm == "both" else np.linalg.solve(eye + A @ z.T @ z, A @ z.T @ (X - z @ W0)))) / len(ch)
                        worst[f"{name}|{arm}"] = max(worst.get(f"{name}|{arm}", 0), float(np.nan_to_num(np.abs(got - z0[f"{h}|r|{R}x{m}|{name}"][j]), nan=np.inf).max()))
        print(i, "same choices", {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-6:
            raise ValueError("NumPy disagrees")
        done[i] = worst
    (Path(out) / f"tested_{ids[0]}.json").write_text(json.dumps(done))


def table(folder, ids):
    """{arm: {unit: score}} for the learned and the ridge correction."""
    R = shift.rows(folder, ids)
    return {f"{a}|{c}": shift.average([(u, p, i, float(v[a][j])) for u, p, i, v in R]) for a in sorted(R[0][3]) for j, c in enumerate(("both", "ridge"))}


def verdict(folder, result):
    """H22 on the new sections, main design 4 x 75 with the learned correction."""
    if sum(len(json.loads(p.read_text())) for p in Path(folder).glob("tested_*.json")) < 2:
        raise SystemExit("not checked against NumPy yet")
    t = table(folder, new_ids())
    us = sorted(t["within|both"])
    v = {a: np.array([x[u] for u in us]) for a, x in t.items()}
    w, p = v["within|both"], v["public|both"]
    closes = {a: float((x - p).mean() / (w - p).mean()) for a, x in v.items()}
    arm = lambda n, c="both", d="4x75": v[f"{d}|{n}|{c}"]
    rivals = {n: 100 * (closes["4x75|chosen|both"] - closes[f"4x75|{n}|both"]) for n in ("random", "matched", "s2omics", "mix", "kmeans", "nearest", "identity")}
    m = dict(studies=len(us), over_random_points=rivals["random"], over_random_p=shift.signflip(arm("chosen") - arm("random")), over_matched_p=shift.signflip(arm("chosen") - arm("matched")),
             over_best_rule_points=min(rivals[n] for n in ("s2omics", "mix", "kmeans")), over=rivals, wins={n: int((arm("chosen") > arm(n)).sum()) for n in rivals},
             both_steps_points=100 * (closes["4x75|chosen|both"] - closes["4x75|random|ridge"]), closes=closes, r={a: float(x.mean()) for a, x in v.items()}, by_study={a: dict(zip(us, x.tolist())) for a, x in v.items()})
    Path(result).write_text(json.dumps(dict(metrics=m, notes="H22, see the card"), indent=1))
    print(json.dumps({k: x for k, x in m.items() if k != "by_study"}, indent=1))


def report(kind, folder, result=None):
    t = table(folder, home.IDS if kind == "hest" else new_ids())
    m = {a: float(np.mean(list(v.values()))) for a, v in t.items()}
    w, p = m["within|both"], m["public|both"]
    for a, v in m.items():
        rival = t[a.replace(a.split("|")[1], "random")] if a[1] == "x" else t["public|both"]
        d = np.array([t[a][u] - rival[u] for u in t[a]])
        print(f"{a:28s} {v:.4f} closes {(v - p) / (w - p):.3f} above {'random' if a[1] == 'x' else 'public'} in {(d > 0).sum()} of {len(d)}")
    if result:
        Path(result).write_text(json.dumps(dict(table=t, mean=m)))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(a[2], a[3], a[4], int(a[5]), int(a[6]))
    elif a[1] == "test":
        test(a[2], a[3], a[4:])
    elif a[1] == "verdict":
        verdict(a[2], a[3])
    else:
        report(*a[2:])
