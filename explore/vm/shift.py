"""H21: a prior for the correction, learned from how the link between image and RNA moved in past studies.

python shift.py halves OUT [FIRST STEP]              cross-moments of both halves of every HEST section, all genes
python shift.py learn HALVES OUT UNIT|none           shift covariances without one unit (HEST) or from all units (new sections)
python shift.py run hest|new LEARNED OUT PART N      one npz per section: raw correlation of every arm, penalty and gene
python shift.py test LEARNED OUT ID ...          one half of some sections in plain NumPy, learning included, prints differences only
python shift.py report OUT [SCALES.json]             HEST only, chooses the scale of every arm
python shift.py digest LEARNED                       checksum of code and data for the cards
python shift.py verdict OUT RESULT.json              H21 on the new sections; `run new` refuses to start unless the card is frozen on these files

The link of a new slide is the public one plus a shift, W0 + D. The ridge correction of H19 takes the entries of D as independent and equally
large. Here Cov(D) = a * Gamma x Sigma: Gamma over the 512 image components, Sigma over the genes.

Gamma: for each HEST section, public weights are fitted without its unit and the shift is estimated twice, in the two halves of the section.
Products across the halves carry no cell noise, and their average over genes gives Gamma. Every unit counts once.
Sigma: genes that vary together are taken to shift together. Co-expression comes from products of two thinned halves of the counts, which carry
no counting noise either: 100 components of the average over the public units and 10 components of the labelled cells of the slide itself.
Both matrices are mixed with the identity. The posterior mean is a ridge regression again: with Z Gamma Z' = U s U' and Sigma = V l V',
D = a Gamma Z' U [ (U' R V) * l / (a s l' + 1) ] V'.
"""
import hashlib
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import confirm
import home
import ladder as L
from final import Scorer, average, load, new_ids, signflip
from ladder import F, centre, corr, halves, zscore
from stats import units

ENC, DRAWS, NS, MU, LOW = "uni2h_56", 5, (100, 300, 1000), 1e4, .10
SCALES = (3e-6, 5e-6, 7e-6, 1e-5, 1.4e-5, 2e-5, 2.8e-5, 4e-5, 5.7e-5, 8e-5, 1.1e-4)          # a; the noise variance of a standardized gene is 1
G_MIX, PUBLIC, OWN, RANKS = .5, .2, .1, (100, 10)                                             # shares of Gamma and of the two co-expression parts, and their ranks
MIX = dict(ridge=(0, 0, 0), features=(G_MIX, 0, 0), genes=(0, PUBLIC, OWN), both=(G_MIX, PUBLIC, OWN), no_own=(G_MIX, PUBLIC, 0), no_public=(G_MIX, 0, OWN))
EYE = torch.eye(512, dtype=F)


def half_sums(out, first=0, step=1):
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in home.IDS[first::step]:
        s, d = home.section(i, ENC), {}
        for h, (tr, _) in enumerate(halves(s, "far")):
            if len(tr) >= L.MIN_TEST:
                z = centre(s["Z"][tr])
                d.update({f"gram{h}": (z.T @ z).numpy(), f"cross{h}": (z.T @ zscore(s["y"][tr].to(F))).numpy(), f"n{h}": len(tr),
                          f"rel{h}": corr(s["B"][tr].to(F), s["C"][tr].to(F)).numpy()})
        np.savez(Path(out) / f"{i}.npz", genes=s["genes"], **d)


def unit_mean(t):
    return sum(sum(v) / len(v) for v in t.values()) / len(t)


def learn(folder, out, leave):
    """Gamma and the co-expression without the unit `leave`: neither its sections nor any public model that saw them take part."""
    T = home.sums(ENC)
    U = units(T)
    new = leave == "none"
    genes = sorted({str(g) for i in new_ids() for g in np.load(confirm.NEW / f"x/{i}.cells.npz")["genes"]} if new else {g for i, t in T.items() if U[i] == leave for g in t["col"]})
    at = {g: k for k, g in enumerate(genes)}
    gam, num, cnt = {}, 0, 0
    for u in sorted(set(U.values()) - {leave}):
        S, N = torch.zeros(len(genes), len(genes), dtype=F), torch.zeros(len(genes), len(genes), dtype=F)
        for j in [j for j in T if U[j] == u]:
            s = home.section(j, ENC)
            k = [c for g, c in s["col"].items() if g in at]
            q = torch.tensor([at[s["genes"][c]] for c in k])
            m = zscore(s["B"][:, k].to(F)).T @ zscore(s["C"][:, k].to(F)) / len(s["B"])
            S[q[:, None], q] += (m + m.T) / 2
            N[q[:, None], q] += 1
            z = np.load(Path(folder) / f"{j}.npz")
            if "gram0" not in z or "gram1" not in z:
                continue
            pool = {k: t for k, t in T.items() if U[k] not in (u, leave)}
            measured = {g for t in pool.values() for g in t["col"]}
            gs = [str(g) for g in z["genes"] if g in measured]
            c, D = [T[j]["col"][g] for g in gs], []
            W0 = pooled_one(pool, gs)
            for h in "01":
                G, X = torch.tensor(z[f"gram{h}"]), torch.tensor(z[f"cross{h}"][:, c])
                D.append(torch.linalg.solve(G + MU * EYE, X - G @ W0))
            good = np.flatnonzero(np.minimum(z["rel0"][c], z["rel1"][c]) >= LOW)
            m = D[0][:, good] @ D[1][:, good].T / len(good)
            gam.setdefault(u, []).append((m + m.T) / 2)
        num, cnt = num + S / N.clamp_min(1), cnt + (N > 0)
    np.savez(out, genes=genes, gamma=unit_mean(gam).numpy(), sigma=(num / (cnt + 2)).numpy().astype(np.float32), unit=leave)


def pooled_one(pool, genes, k=5):
    """home.pooled for one penalty."""
    groups, W = {}, torch.zeros(512, len(genes), dtype=F)
    for a, g in enumerate(genes):
        groups.setdefault(tuple(j for j, t in pool.items() if g in t["col"]), []).append(a)
    for who, a in groups.items():
        if who:
            W[:, a] = torch.linalg.solve(sum(pool[j]["gram"] for j in who) + L.ALPHAS[k] * EYE, sum(pool[j]["cross"][:, [pool[j]["col"][genes[b]] for b in a]] for j in who))
    return W


def factor(M, rank):
    """The leading part of a covariance as F F', scaled to a mean variance of one."""
    w, E = torch.linalg.eigh((M + M.T) / 2)
    w, E = w[-rank:].clamp_min(0), E[:, -rank:]
    return E * (w * len(M) / w.sum()).sqrt()


def prior(learned, genes, spread):
    """Factor of the mixed Gamma, which is first scaled to the identity in the units of the public images (spread: their covariance), and of the public co-expression."""
    at = {str(g): k for k, g in enumerate(learned["genes"])}
    k = [at[g] for g in genes]
    G = torch.tensor(learned["gamma"])
    w, E = torch.linalg.eigh((G + G.T) / 2)
    G = (E * w.clamp_min(0)) @ E.T
    G = G * spread.diagonal().sum() / (G * spread).sum()
    return torch.linalg.cholesky((1 - G_MIX) * EYE + G_MIX * G), factor(torch.tensor(learned["sigma"][np.ix_(k, k)]).to(F), RANKS[0])


def spread(T):
    return sum(t["gram"] / t["n"] for t in T.values()) / len(T)


def own_factor(B, C):
    """factor() of the co-expression of a few labelled cells, through the 2n x 2n matrix that has the same leading part."""
    B, C, n = zscore(B), zscore(C), len(B)
    Q, R = torch.linalg.qr(torch.cat([B, C]).T)
    M = R[:, :n] @ R[:, n:].T
    w, E = torch.linalg.eigh((M + M.T) / 2)
    w, E = w[-RANKS[1]:].clamp_min(0), E[:, -RANKS[1]:]
    return Q @ E * (w * B.shape[1] / w.sum()).sqrt()


def genes_of(public, own, p, o):
    """Eigenvectors and eigenvalues of Sigma = (1 - p - o) I + p P P' + o O O', and the value outside of them."""
    parts = [M * w ** .5 for M, w in ((public, p), (own, o)) if w]
    if not parts:
        return None, None, 1.
    V, s, _ = torch.linalg.svd(torch.cat(parts, 1), full_matrices=False)
    return V, s.pow(2) + 1 - p - o, 1. - p - o


def correction(z, R, f, sigma, scales, k):
    """Posterior mean of the shift for the genes k, one per scale. z: centred features of the labelled cells, R: what the public model leaves."""
    B = z @ f
    if len(z) <= B.shape[1]:
        w, Q = torch.linalg.eigh(B @ B.T)
        M, X = f @ (B.T @ Q), Q.T @ R
    else:                                                               # the same through the 512 x 512 matrix
        w, Q = torch.linalg.eigh(B.T @ B)
        M, X = f @ Q, Q.T @ (B.T @ R)
    w, (V, l, d), out = w.clamp_min(0)[:, None], sigma, []
    if V is not None:
        XV = X @ V
        rest = X[:, k] - XV @ V[k].T
    for a in scales:
        part = (rest if V is not None else X[:, k]) * a * d / (a * d * w + 1)
        out.append(M @ (part + (XV * (a * l) / (a * w * l + 1)) @ V[k].T if V is not None else part))
    return torch.stack(out)


def one(i, s, T, learned, C):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]              # every gene that the public studies know, whatever its quality
    W0, col = pooled_one(T, pub), [s["col"][g] for g in pub]
    f, P = prior(learned, pub, C)
    out = {}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h])
        draws = [rng.permutation(tr) for _ in range(DRAWS)]                                # the cells of H19
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))
        r = {"public": score(W0[None, :, k]), "within": score(L.fit([(s, tr)], [pub[a] for a in k]))}
        for n in (*NS, len(tr)):
            if n > len(tr):
                continue
            got, sets = {}, [p[:n] for p in (draws if n < len(tr) else draws[:1])]
            for p in sets:
                z, B, G = centre(s["Z"][p]), s["B"][p][:, col].to(F), s["C"][p][:, col].to(F)
                R, O = zscore(s["y"][p][:, col].to(F)) - z @ W0, own_factor(B, G)
                for name, (g, a, o) in MIX.items():
                    got[name] = got.get(name, 0) + score(W0[:, k] + correction(z, R, f if g else EYE, genes_of(P, O, a, o), SCALES, k))
            r.update({f"{name}_{n if n < len(tr) else 'all'}": v / len(sets) for name, v in got.items()})
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy(), **{f"{h}|r|{a}": v.numpy() for a, v in r.items()}})
    return out


def digest(learned):
    """Code, learned covariances and every file of the new sections, in one checksum for the cards."""
    here, h = Path(__file__).parent, hashlib.sha256()
    for n in ("shift.py", "region.py", "final.py", "confirm.py", "home.py", "ladder.py", "stats.py"):
        h.update((here / n).read_bytes().replace(b"\r\n", b"\n"))
    z = np.load(Path(learned) / "new.npz")
    h.update(z["gamma"].tobytes() + z["sigma"].tobytes() + "|".join(z["genes"].tolist()).encode())
    for i in new_ids():
        for f in (f"x/{i}.json", f"x/{i}.cells.npz", f"x/{i}.counts.npz", f"features/{ENC}/{i}.npy"):
            h.update((confirm.NEW / f).read_bytes())
    for i in home.IDS:
        h.update((home.HOME / f"sums/{ENC}/{i}.npz").read_bytes())
    return h.hexdigest()


def frozen(card, learned):
    c = json.loads((home.HOME.parents[2] / f"explore/cards/{card}.json").read_text(encoding="utf-8"))
    if c["stage"] != "frozen" or digest(learned) not in c["probe"]:
        raise SystemExit(f"{card} is not frozen on these files")


def run(kind, learned, out, first, step):
    if kind == "new":
        frozen("H21", learned)
    T = home.sums(ENC)
    U, C = units(T), spread(T)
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
    """Learning and scores again in plain NumPy: own geometry, gene by gene weights, scipy's Sylvester solver for the posterior, np.corrcoef."""
    from scipy.linalg import solve_sylvester
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(ENC).items()}
    U, eye = units(T), np.eye(512)
    c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)

    def sides(um):
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        return np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)

    def public(leave, genes):
        W, inv = np.zeros((512, len(genes))), {}
        for k, g in enumerate(genes):
            who = tuple(j for j in T if U[j] not in leave and g in T[j]["col"])
            if who:
                if who not in inv:
                    inv[who] = np.linalg.inv(sum(T[j]["gram"] for j in who) + 1e6 * eye)
                W[:, k] = inv[who] @ sum(T[j]["cross"][:, T[j]["col"][g]] for j in who)
        return W

    def clip(M):
        w, E = np.linalg.eigh(M)
        return E @ np.diag(np.maximum(w, 0)) @ E.T
    done = {}
    for i in ids:
        s, me = load(i)[0], U.get(i, "none")
        pub = [g for g in s["genes"] if any(g in t["col"] for j, t in T.items() if U[j] != me)]
        gam, sig = {}, {}
        for j in T:
            u = U[j]
            if u == me:
                continue
            o = home.section(j, ENC)
            M, at = np.full((len(pub), len(pub)), np.nan), [(pub.index(g), b) for b, g in enumerate(o["genes"]) if g in set(pub)]
            a_, b_ = np.array([x for x, _ in at]), np.array([x for _, x in at])
            M[np.ix_(a_, a_)] = np.cov(std(o["B"].numpy().astype(float)[:, b_]).T, std(o["C"].numpy().astype(float)[:, b_]).T, bias=True)[:len(at), len(at):]
            sig.setdefault(u, []).append((M + M.T) / 2)
            Z, y, B, C, sd = o["Z"].numpy(), o["y"].numpy().astype(float), o["B"].numpy().astype(float), o["C"].numpy().astype(float), sides(o["um"])
            if min(map(len, sd)) < 300:
                continue
            gs = [g for g in o["genes"] if any(g in t["col"] for k, t in T.items() if U[k] not in (u, me))]
            k = [o["col"][g] for g in gs]
            W0, D = public((u, me), gs), []
            for a in sd:
                z, v = Z[a] - Z[a].mean(0), std(y[a][:, k])
                D.append(np.linalg.solve(z.T @ z + 1e4 * eye, z.T @ (v - z @ W0)))
            ok = [b for b, q in enumerate(k) if min(c(B[a, q], C[a, q]) for a in sd) >= .10]
            m = sum(np.outer(D[0][:, b], D[1][:, b]) for b in ok) / len(ok)
            gam.setdefault(u, []).append((m + m.T) / 2)
        G = np.mean([np.mean(v, 0) for v in gam.values()], 0)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            per = np.array([np.nanmean(v, 0) for v in sig.values()])
        S = np.nansum(per, 0) / (np.isfinite(per).sum(0) + 2)
        shape = sum(t["gram"] / t["n"] for t in T.values()) / len(T)

        def lead(M, rank):
            w, E = np.linalg.eigh((M + M.T) / 2)
            M = sum(max(w[-a], 0) * np.outer(E[:, -a], E[:, -a]) for a in range(1, rank + 1))
            return M * len(M) / np.trace(M)
        G = clip(G)
        G, S = G * np.trace(shape) / (G * shape).sum(), lead(S, 100)
        z0, worst = np.load(Path(out) / f"{i}.npz"), {}
        W0, sd = public((me,), pub), sides(s["um"])
        Z, y, B, C = s["Z"].numpy(), *(s[k][:, [s["col"][g] for g in pub]].numpy().astype(float) for k in "yBC")
        for h in (0, 1):
            tr, te = sd[h], sd[1 - h]
            if f"{h}|genes" not in z0:
                continue
            keep = [pub.index(g) for g in z0[f"{h}|genes"]]
            if keep != [k for k in range(len(pub)) if c(B[te, k], C[te, k]) >= .10]:
                raise ValueError("other genes")
            draws, r = (lambda q: [q.permutation(tr) for _ in range(5)])(np.random.default_rng([zlib.crc32(i.encode()), h])), lambda W: np.array([(c(Z[te] @ W[:, k], B[te, k]) + c(Z[te] @ W[:, k], C[te, k])) / 2 for k in keep])
            diff = lambda a, k, v: worst.__setitem__(a, max(worst.get(a, 0), float(np.nan_to_num(np.abs(v - z0[f"{h}|r|{a}"][k]), nan=np.inf).max())))
            diff("public", 0, r(W0))
            for name, g, q, o, n, k in (("ridge", 0, 0, 0, 300, 5), ("features", .5, 0, 0, 300, 5), ("genes", 0, .2, .1, 300, 3), ("both", .5, .2, .1, 100, 3), ("both", .5, .2, .1, 300, 3), ("both", .5, .2, .1, 1000, 3)):
                if f"{h}|r|{name}_{n}" not in z0:
                    continue
                got = 0
                for p in draws:
                    x = Z[p[:n]] - Z[p[:n]].mean(0)
                    R, g_ = std(y[p[:n]]) - x @ W0, SCALES[k] * ((1 - g) * eye + g * G)
                    own = lead(std(B[p[:n]]).T @ std(C[p[:n]]) / n, 10)
                    got = got + r(W0 + solve_sylvester(g_ @ x.T @ x, np.linalg.inv((1 - q - o) * np.eye(len(pub)) + q * S + o * own), g_ @ x.T @ R)) / 5
                diff(f"{name}_{n}", k, got)
        print(i, {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-6:
            raise ValueError("NumPy disagrees")
        done[i] = worst
    (Path(out) / f"tested_{ids[0]}.json").write_text(json.dumps(done))


def rows(folder, ids):
    out = []
    for i in ids:
        z = np.load(Path(folder) / f"{i}.npz")
        for h in "01":
            if f"{h}|genes" in z:
                out.append((str(z["unit"]), str(z["patient"]), i, {k[4:]: (z[k] / np.sqrt(z[f"{h}|rel"])).mean(1) for k in z.files if k.startswith(f"{h}|r|")}))
    return out


def means(R, arm, k):
    return average([(u, p, i, float(v[arm][k])) for u, p, i, v in R if arm in v])


def report(folder):
    R = rows(folder, home.IDS)
    arms = sorted({a for r in R for a in r[3]})
    best = {a: int(np.mean([r[3][a] for r in R if a in r[3]], 0).argmax()) for a in arms}
    m = {a: means(R, a, best[a]) for a in arms}
    w, p = (np.mean(list(m[a].values())) for a in ("within", "public"))
    print("within", round(w, 4), "public", round(p, 4))
    for a in arms:
        v = m[a]
        base = m.get(f"ridge_{a.split('_')[-1]}", v)
        d = np.array([v[u] - base[u] for u in v])
        print(f"{a:14s} scale {SCALES[best[a]] if '_' in a else best[a]} r {np.mean(list(v.values())):.4f} closes {(np.mean(list(v.values())) - p) / (w - p):.3f} better than ridge in {(d > 0).sum()} of {len(d)}")
    return best


def verdict(folder, result):
    """H21 on the new sections: scales from HEST, one number per study."""
    seen = [json.loads(p.read_text()) for p in Path(folder).glob("tested_*.json")]
    if sum(map(len, seen)) < 2:
        raise SystemExit("not checked against NumPy yet")
    pen = json.loads((Path(folder) / "scales.json").read_text())
    t = {a: means(rows(folder, new_ids()), a, k) for a, k in pen.items()}
    us = sorted(t["within"])
    v = {a: np.array([x[u] for u in us]) for a, x in t.items() if set(x) == set(us)}
    gap, closes = (v["within"] - v["public"]).mean(), {a: float((x - v["public"]).mean() / (v["within"] - v["public"]).mean()) for a, x in v.items()}
    d = {n: v[f"both_{n}"] - v[f"ridge_{n}"] for n in NS}
    m = dict(studies=len(us), gap=float(gap), gain_points=100 * (closes["both_300"] - closes["ridge_300"]), gain_p=signflip(d[300]), wins=int((d[300] > 0).sum()),
             closes=closes, r={a: float(x.mean()) for a, x in v.items()}, p={n: signflip(x) for n, x in d.items()}, by_study={a: dict(zip(us, x.tolist())) for a, x in v.items()}, scales=pen)
    Path(result).write_text(json.dumps(dict(metrics=m, notes="H21, see the card"), indent=1))
    print(json.dumps({k: x for k, x in m.items() if k not in ("by_study",)}, indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "halves":
        half_sums(a[2], *map(int, a[3:5]))
    elif a[1] == "learn":
        learn(*a[2:5])
    elif a[1] == "run":
        run(a[2], a[3], a[4], int(a[5]), int(a[6]))
    elif a[1] == "test":
        test(a[2], a[3], a[4:])
    elif a[1] == "report":
        best = report(a[2])
        if len(a) > 3:
            Path(a[3]).write_text(json.dumps(best))
    elif a[1] == "digest":
        print(digest(a[2]))
    elif a[1] == "verdict":
        verdict(a[2], a[3])
