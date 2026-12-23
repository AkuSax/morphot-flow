"""H23: what does RNA from one slide of a study buy for the other slides of that study?

python sibling.py run hest|new LEARNED OUT PART N      one npz per section that has another section of its study, from another donor as far as stated
python sibling.py test LEARNED OUT ID ...              both halves of some sections in plain NumPy, prints differences only
python sibling.py report OUT [SCALES.json]             HEST only, chooses the scale of every arm
python sibling.py digest LEARNED                       checksum for the card
python sibling.py verdict hest|new OUT RESULT.json     `run new` refuses to start unless the card is frozen on these files

The target section gives its images and nothing else. The public model is corrected with labelled cells of other sections of the same study, with the correction of
shift.py (ridge or learned prior), and scored on the cells, genes and halves of H21, so the gap is the same. Genes that the source did not measure keep their public
weights. Features are centred and targets standardized within each source section; shift.genes_of standardizes the stacked count halves once more, which matters
for genes without a count in one of the sections.
one_N: N cells of one other section (all: every sampled cell, up to 8,000), averaged over the sections that can serve as source. many_N: the same number in total,
spread over all of them. own_300: 300 cells of the target itself, as in H21. own_300+many: these and all cells of the others.
"""
import hashlib
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
import shift
from final import Scorer, average, load, new_ids, signflip
from ladder import F, centre, corr, halves, zscore
from shift import EYE, OWN, SCALES
from stats import units

METHODS = dict(ridge=(0, 0), both=(shift.G_MIX, OWN))
ARMS = ("one_300", "one_1000", "one_all", "many_300", "many_all", "own_300", "own_300+many")


def sources(i):
    """Other sections of the study, without those of the same stated donor."""
    info = {j: json.loads(((home.X if j in home.IDS else shift.confirm.NEW / "x") / f"{j}.json").read_text()) for j in (home.IDS if i in home.IDS else new_ids())}
    who = lambda j: None if info[j]["patient"] in (None, "nan", "None", "") else info[j]["patient"]
    return [j for j in info if j != i and info[j]["study"] == info[i]["study"] and (who(j) is None or who(j) != who(i))]


def order(j):
    """The cells of a source in the order in which they are labelled."""
    return lambda m: np.random.default_rng([zlib.crc32(j.encode()), 7]).permutation(m)


def labelled(parts, genes):
    """Centred features, standardized targets and count halves of cells from several sections, one below the other."""
    out = []
    for s, p in parts:
        c = [s["col"][g] for g in genes]
        out.append((centre(s["Z"][p]), *(zscore(s[k][p][:, c].to(F)) for k in "yBC")))
    return [torch.cat(x) for x in zip(*out)]


def one(i, s, S, T, learned, C):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col, at = shift.pooled_one(T, pub), [s["col"][g] for g in pub], {g: a for a, g in enumerate(pub)}
    f, out, sides = shift.prior(learned, C), {}, []
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))
        sides.append((h, tr, k, score))
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy(), f"{h}|r|public": score(W0[None, :, k]).numpy(), f"{h}|r|within": score(L.fit([(s, tr)], [pub[a] for a in k])).numpy()})

    def add(arm, parts, share, only=None):
        """Scores with these labelled cells, times share, on every half (or one)."""
        genes = [g for g in pub if all(g in q["col"] for q, _ in parts)]
        c = torch.tensor([at[g] for g in genes])
        where = torch.full((len(pub),), -1)
        where[c] = torch.arange(len(c))
        z, y, B, G = labelled(parts, genes)
        R = y - z @ W0[:, c]
        for name, (g, o) in METHODS.items():
            sigma = shift.genes_of(B, G, o)
            for h, _, k, score in sides:
                if only in (None, h):
                    known = where[k] >= 0
                    D = torch.zeros(len(SCALES), 512, len(k), dtype=F)
                    D[:, :, known] = shift.correction(z, R, f if g else EYE, sigma, SCALES, where[k][known])
                    key = f"{h}|r|{name}|{arm}"
                    out[key] = out.get(key, 0) + share * score(W0[:, k] + D).numpy()
    rows = {j: order(j)(len(q["Z"])) for j, q in S.items()}
    for n in (300, 1000, None):
        for j, q in S.items():
            add(f"one_{n or 'all'}", [(q, rows[j][:n])], 1 / len(S))
    add("many_300", [(q, rows[j][:300 // len(S)]) for j, q in S.items()], 1)
    everything = [(q, rows[j]) for j, q in S.items()]
    add("many_all", everything, 1)
    for h, tr, _, _ in sides:
        rng = np.random.default_rng([zlib.crc32(i.encode()), h])
        for _ in range(shift.DRAWS):                                                           # the cells of H19 and H21
            p = rng.permutation(tr)[:300]
            add("own_300", [(s, p)], 1 / shift.DRAWS, h)
            if _ == 0:
                add("own_300+many", [(s, p), *everything], 1, h)
    out["sources"] = np.array(list(S))
    return out


def digest(learned):
    return hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n") + shift.digest(learned).encode()).hexdigest()


def run(kind, learned, out, first, step):
    if kind == "new":
        c = json.loads((home.HOME.parents[2] / "explore/cards/H23.json").read_text(encoding="utf-8"))
        if c["stage"] != "frozen" or digest(learned) not in c["probe"]:
            raise SystemExit("H23 is not frozen on these files")
    T = home.sums(shift.ENC)
    U, C = units(T), shift.spread(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in [i for i in (home.IDS if kind == "hest" else new_ids()) if sources(i)][first::step]:
        if (Path(out) / f"{i}.npz").exists():
            continue
        s, u = load(i)[0], U.get(i, "none")
        z = np.load(next(p for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == u))
        d = one(i, s, {j: load(j)[0] for j in sources(i)}, {j: t for j, t in T.items() if U[j] != u}, z, C)
        np.savez(Path(out) / f"{i}.tmp.npz", unit=s["study"] if u == "none" else u, patient=s["patient"] or i, **d)
        (Path(out) / f"{i}.tmp.npz").rename(Path(out) / f"{i}.npz")
        print(i, flush=True)


def test(learned, out, ids):
    """Own geometry, public weights and priors; scipy's Sylvester solver for the posterior. Gamma itself is checked by shift.py test."""
    from scipy.linalg import solve_sylvester
    T, eye = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(shift.ENC).items()}, np.eye(512)
    U = units(T)
    c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    shape, done = sum(t["gram"] / t["n"] for t in T.values()) / len(T), {}

    def lead(M, rank):
        w, E = np.linalg.eigh((M + M.T) / 2)
        M = (E[:, -rank:] * np.maximum(w[-rank:], 0)) @ E[:, -rank:].T
        return M * len(M) / np.trace(M)
    for i in ids:
        s, me, z0, worst = load(i)[0], U.get(i, "none"), np.load(Path(out) / f"{i}.npz"), {}
        G = np.load(next(p for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == me))["gamma"]
        w, E = np.linalg.eigh((G + G.T) / 2)
        G = (E * np.maximum(w, 0)) @ E.T
        G = .5 * eye + .5 * G * np.trace(shape) / (G * shape).sum()
        pub = [g for g in s["genes"] if any(g in t["col"] for j, t in T.items() if U[j] != me)]
        W0 = np.zeros((512, len(pub)))
        for k, g in enumerate(pub):
            who = [t for j, t in T.items() if U[j] != me and g in t["col"]]
            W0[:, k] = np.linalg.solve(sum(t["gram"] for t in who) + 1e6 * eye, sum(t["cross"][:, t["col"][g]] for t in who))
        um, S = s["um"], {str(j): load(str(j))[0] for j in z0["sources"]}
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        rows = {j: np.random.default_rng([zlib.crc32(j.encode()), 7]).permutation(len(q["Z"])) for j, q in S.items()}

        def weights(parts, method, a):
            genes = [k for k, g in enumerate(pub) if all(g in q["genes"] for q, _ in parts)]
            get = lambda q, p, k: std(q[k].numpy()[p][:, [q["genes"].index(pub[g]) for g in genes]].astype(float))
            z, y, B, C_ = (np.vstack(x) for x in zip(*((q["Z"].numpy()[p] - q["Z"].numpy()[p].mean(0), *(get(q, p, k) for k in "yBC")) for q, p in parts)))
            g_, si = (a * G, .9 * np.eye(len(genes)) + .1 * lead(std(B).T @ std(C_), 10)) if method == "both" else (a * eye, np.eye(len(genes)))
            W = W0.copy()
            W[:, genes] += solve_sylvester(g_ @ z.T @ z, np.linalg.inv(si), g_ @ z.T @ (y - z @ W0[:, genes]))
            return W
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if f"{h}|genes" not in z0:
                continue
            keep, Z = [pub.index(g) for g in z0[f"{h}|genes"]], s["Z"].numpy()[te]
            B, C_ = (s[k].numpy()[te][:, [s["col"][pub[a]] for a in keep]].astype(float) for k in "BC")
            r = lambda W: np.array([(c(Z @ W[:, a], B[:, b]) + c(Z @ W[:, a], C_[:, b])) / 2 for b, a in enumerate(keep)])
            p = np.random.default_rng([zlib.crc32(i.encode()), h]).permutation(tr)[:300]
            every = [(q, rows[j]) for j, q in S.items()]
            for arm, sets in (("one_300", [[(q, rows[j][:300])] for j, q in S.items()]), ("one_all", [[e] for e in every]), ("many_300", [[(q, rows[j][:300 // len(S)]) for j, q in S.items()]]),
                              ("many_all", [every]), ("own_300+many", [[(s, p), *every]])):
                for method in METHODS:
                    got = np.mean([r(weights(x, method, SCALES[4])) for x in sets], 0)
                    worst[f"{method}|{arm}"] = max(worst.get(f"{method}|{arm}", 0), float(np.abs(got - z0[f"{h}|r|{method}|{arm}"][4]).max()))
        print(i, {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-6:
            raise ValueError("NumPy disagrees")
        done[i] = worst
    (Path(out) / f"tested_{ids[0]}.json").write_text(json.dumps(done))


def tested(folder):
    if sum(len(json.loads(p.read_text())) for p in Path(folder).glob("tested_*.json")) < 2:
        raise SystemExit("not checked against NumPy yet")


def table(kind, folder, pen=None):
    """{arm: {unit: score}}. HEST: every unit gets the scales that are best on the others; new: those of HEST."""
    R = shift.rows(folder, [i for i in (home.IDS if kind == "hest" else new_ids()) if (Path(folder) / f"{i}.npz").exists()])
    t = {}
    for a in sorted({a for r in R for a in r[3]}):
        k = {u: pen[a] if pen else int(np.mean([r[3][a] for r in R if r[0] != u], 0).argmax()) for u in {r[0] for r in R}}
        t[a] = average([(u, p, i, float(v[a][k[u]])) for u, p, i, v in R])
    return t


def report(folder, scales=None):
    tested(folder)
    R = shift.rows(folder, [i for i in home.IDS if (Path(folder) / f"{i}.npz").exists()])
    if scales:
        Path(scales).write_text(json.dumps({a: int(np.mean([r[3][a] for r in R], 0).argmax()) for a in R[0][3]}))
    summary("hest", table("hest", folder))


def summary(kind, t):
    us = sorted(t["within"])
    v = {a: np.array([x[u] for u in us]) for a, x in t.items()}
    gap = (v["within"] - v["public"]).mean()
    m = dict(studies=len(us), gap=float(gap), ratio=float(v["within"].mean() / v["public"].mean()), closes={a: float((x - v["public"]).mean() / gap) for a, x in v.items()},
             p={a: signflip(x - v["public"]) for a, x in v.items()}, wins={a: int((x > v["public"]).sum()) for a, x in v.items()}, by_study={a: dict(zip(us, x.tolist())) for a, x in v.items()})
    for a in v:
        print(f"{a:20s} closes {100 * m['closes'][a]:5.0f}%  wins {m['wins'][a]} of {len(us)}  p {m['p'][a]:.4f}")
    return m


def verdict(kind, folder, result):
    tested(folder)
    m = summary(kind, table(kind, folder, json.loads((Path(folder) / "scales.json").read_text()) if kind == "new" else None))
    m.update(one_slide_closes=m["closes"]["both|one_all"], one_slide_p=m["p"]["both|one_all"])
    Path(result).write_text(json.dumps(dict(metrics=m, notes=f"sibling.py verdict {kind}"), indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(a[2], a[3], a[4], int(a[5]), int(a[6]))
    elif a[1] == "test":
        test(a[2], a[3], a[4:])
    elif a[1] == "report":
        report(*a[2:4])
    elif a[1] == "digest":
        print(digest(a[2]))
    else:
        verdict(*a[2:5])
