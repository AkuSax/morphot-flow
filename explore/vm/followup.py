"""Analyses after H21 to H23 were read, suggested by reviewers. None of them is a test.

python followup.py pairs OUT SCALES PART N          H23 for every pair of sections: which pairs share a glass slide?
python followup.py sigma hest|new LEARNED OUT PART N   other scalings of the gene covariance, 300 cells
python followup.py rules hest|new LEARNED OUT PART N   cluster mix of the test half as target, and regions that may not overlap
python followup.py test W LEARNED ID                 against the stored frozen runs, and one variant of sigma in plain NumPy. W: folder with all outputs
python followup.py report W RESULT.json              needs the test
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
import sibling
from final import Scorer, average, load, new_ids, signflip
from ladder import F, centre, corr, halves, zscore
from shift import EYE, OWN, RANK, SCALES
from stats import units

HERE = Path(__file__).resolve().parent


# ---------- pairs ----------
def slide(i):
    """Glass slide or scan of a new section, from the file name of its image."""
    m = next(m for m in json.loads((HERE / "new_manifest.json").read_text()) if m["id"] == i)
    n = json.dumps(m["he"]).split("/")[-1]
    return n.split("_")[-1] if "SSc" in n else n


def pairs(out, scales, first, step):
    T = home.sums(shift.ENC)
    U, C, k = units(T), shift.spread(T), json.loads(Path(scales).read_text())
    Path(out).mkdir(parents=True, exist_ok=True)
    learned = np.load(next(Path(out).parent.glob("ln_new/new.npz")))
    todo = [(i, j) for i in new_ids() for j in sibling.sources(i)]
    for i, j in todo[first::step]:
        if (Path(out) / f"{i}_{j}.npz").exists():
            continue
        s, q = load(i)[0], load(j)[0]
        d = sibling_one(i, s, j, q, T, learned, C)
        np.savez(Path(out) / f"{i}_{j}.npz", target=i, source=j, same=slide(i) == slide(j), study=s["study"], patient=s["patient"] or i, **{a: v[k[f"{m}|one_all"]] if v.ndim > 1 else v for a, v, m in d})
        print(i, j, flush=True)


def sibling_one(i, s, j, q, T, learned, C):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col = shift.pooled_one(T, pub), [s["col"][g] for g in pub]
    both = [a for a, g in enumerate(pub) if g in q["col"]]
    z, y, B, G = sibling.labelled([(q, np.arange(len(q["Z"])))], [pub[a] for a in both])
    R, f, out, where = y - z @ W0[:, both], shift.prior(learned, C), [], torch.full((len(pub),), -1)
    where[both] = torch.arange(len(both))
    for h, (tr, te) in enumerate(halves(s, "far")):
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if min(len(te), len(tr)) < L.MIN_TEST or (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score, known = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F)), where[k] >= 0
        out.append((f"{h}|rel", rel[k].numpy(), "both"))
        for m, (g, o) in sibling.METHODS.items():
            D = torch.zeros(len(SCALES), 512, len(k), dtype=F)
            D[:, :, known] = shift.correction(z, R, f if g else EYE, shift.genes_of(B, G, o), SCALES, where[k][known])
            out.append((f"{h}|{m}", score(W0[:, k] + D).numpy(), m))
    return out


# ---------- gene covariance ----------
def sigma_variants(B, C):
    """Sigma of shift.py and others with the same ten directions or fewer genes: {name: (V, l, d)}.

    share: the ten components keep the part of the total co-expression that they explain. sqrt: a size between that and shift.py.
    reliable: shift.py, but genes whose halves correlate below LOW in the labelled cells take no part in the ten directions."""
    B, C, n = zscore(B), zscore(C), len(B)

    def lead(use):
        b, c = B * use, C * use
        Q, R = torch.linalg.qr(torch.cat([b, c]).T)
        M = R[:, :n] @ R[:, n:].T
        w, E = torch.linalg.eigh((M + M.T) / 2)
        return Q @ E[:, -RANK:], w[-RANK:].clamp_min(0)
    G, one = B.shape[1], torch.ones(B.shape[1], dtype=F)
    V, w = lead(one)
    rel = (B * C).mean(0)
    part = (w.sum() / (n * rel.clamp_min(0).sum())).clamp(0, 1)
    good = (rel >= shift.LOW).to(F)
    V2, w2 = lead(good) if good.sum() >= 2 * RANK else (V, w)
    size = lambda w, total: OWN * w * total / w.sum() + 1 - OWN
    return dict(frozen=(V, size(w, G), 1 - OWN), share=(V, size(w, G * part), 1 - OWN), sqrt=(V, size(w, G * part ** .5), 1 - OWN), reliable=(V2, size(w2, good.sum() if good.sum() >= 2 * RANK else G), 1 - OWN),
                capped=(V, size(w, min(G, 400)), 1 - OWN))


def sigma_one(i, s, T, learned, C):
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col, f, out = shift.pooled_one(T, pub), [s["col"][g] for g in pub], shift.prior(learned, C), {}
    for h, (tr, te) in enumerate(halves(s, "far")):
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if min(len(te), len(tr)) < L.MIN_TEST or (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))
        rng, got = np.random.default_rng([zlib.crc32(i.encode()), h]), {}
        for _ in range(shift.DRAWS):
            p = rng.permutation(tr)[:300]
            z = centre(s["Z"][p])
            R = zscore(s["y"][p][:, col].to(F)) - z @ W0
            for name, sig in sigma_variants(s["B"][p][:, col].to(F), s["C"][p][:, col].to(F)).items():
                got[name] = got.get(name, 0) + score(W0[:, k] + shift.correction(z, R, f, sig, SCALES, k)) / shift.DRAWS
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy(), **{f"{h}|r|{a}": v.numpy() for a, v in got.items()}})
    return out


# ---------- rules for regions ----------
def rules_one(i, s, T, learned, C):
    """The four discs of region.py again, with the candidates, cells and correction of H22, for a fairer cluster rule and for discs that do not overlap."""
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col, f, out = shift.pooled_one(T, pub), [s["col"][g] for g in pub], shift.prior(learned, C), {}
    m, R, K = 75, 4, region.K
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h, 5])
        cen = rng.permutation(len(tr))[:region.CANDIDATES]
        Z, y, um = s["Z"][tr], s["y"][tr][:, col].to(F), s["um"][tr]
        near = [np.argsort(((um - um[c]) ** 2).sum(1), kind="stable") for c in cen]
        zt = centre(s["Z"][te])
        A = f.T @ (zt.T @ zt / len(te)) @ f
        lab = region.kmeans(torch.cat([Z[:, :64], s["Z"][te][:, :64]]), K, rng)[0]
        own, share, target = lab[:len(tr)], np.bincount(lab, minlength=K) / len(lab), np.bincount(lab[len(tr):], minlength=K) / len(te)
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))

        def fit(rows):
            z, sigma = centre(Z[rows]), shift.genes_of(*(s[c][tr[rows]][:, col].to(F) for c in "BC"))
            return score(W0[:, k] + shift.correction(z, zscore(y[rows]) - z @ W0, f, sigma, [region.SCALE["both"]], k))

        def gain(rows):
            p = centre(Z[rows]) @ f * region.GAIN ** .5
            return float((torch.linalg.solve(p @ p.T + torch.eye(len(p), dtype=F), region.GAIN * p @ A) * p).sum())
        cosine = lambda rows, to: float(np.bincount(own[rows], minlength=K) @ to / np.linalg.norm(np.bincount(own[rows], minlength=K)) / np.linalg.norm(to))
        radius = np.array([np.linalg.norm(um[n[m - 1]] - um[n[0]]) for n in near])
        apart = lambda a, ch: all(np.linalg.norm(um[cen[a]] - um[cen[b]]) > radius[a] + radius[b] for b in ch)

        def join(ch):
            free, rows = np.ones(len(tr), bool), []
            for a in ch:
                x = near[a][free[near[a]]][:m]
                free[x] = False
                rows.append(x)
            return np.concatenate(rows)

        def greedy(rule, strict=False):
            ch = []
            for _ in range(R):
                left = [a for a in range(region.CANDIDATES) if a not in ch and (not strict or apart(a, ch))]
                if not left:
                    return None
                ch.append(left[int(np.argmax([rule(join(ch + [a])) for a in left]))])
            return ch
        plan = dict(chosen=greedy(gain), mix=greedy(lambda r: cosine(r, share)), mix_target=greedy(lambda r: cosine(r, target)), s2omics=greedy(lambda r: cosine(r, np.ones(K))),
                    chosen_apart=greedy(gain, True), mix_target_apart=greedy(lambda r: cosine(r, target), True), s2omics_apart=greedy(lambda r: cosine(r, np.ones(K)), True))
        r = {a: fit(join(ch)) for a, ch in plan.items() if ch}
        more, tries = np.random.default_rng([zlib.crc32(i.encode()), h, 6]), []
        for _ in range(200):
            ch = []
            for a in more.permutation(region.CANDIDATES):
                if apart(a, ch):
                    ch.append(int(a))
                if len(ch) == R:
                    tries.append(ch)
                    break
            if len(tries) == region.RANDOM:
                break
        if tries:
            r["random_apart"] = sum(fit(join(ch)) for ch in tries) / len(tries)
        out.update({f"{h}|genes": np.array([pub[a] for a in k]), f"{h}|rel": rel[k].numpy(), **{f"{h}|r|{a}": v.numpy() for a, v in r.items()},
                    f"{h}|overlap": np.array(sum(not apart(a, plan["chosen"][:b]) for b, a in enumerate(plan["chosen"]) if b)), f"{h}|radius": np.array(np.median(radius))})
    return out


def run(what, kind, learned, out, first, step):
    T = home.sums(shift.ENC)
    U, C, one = units(T), shift.spread(T), dict(sigma=sigma_one, rules=rules_one)[what]
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in (home.IDS if kind == "hest" else new_ids())[first::step]:
        if (Path(out) / f"{i}.npz").exists():
            continue
        s, u = load(i)[0], U.get(i, "none")
        z = np.load(next(p for p in Path(learned).glob("*.npz") if str(np.load(p)["unit"]) == u))
        np.savez(Path(out) / f"{i}.npz", unit=s["study"] if u == "none" else u, patient=s["patient"] or i, **one(i, s, {j: t for j, t in T.items() if U[j] != u}, z, C))
        print(i, flush=True)


def same_as(folder, stored, names, ids):
    """Largest difference of the arms that repeat a frozen run from its stored numbers. names: (arm here, arm there, row there)."""
    worst = 0
    for i in ids:
        a, b = np.load(Path(folder) / f"{i}.npz"), np.load(Path(stored) / f"{i}.npz")
        for h in "01":
            for x, y, k in names if f"{h}|genes" in a else ():
                v, w = a[f"{h}|r|{x}"], b[f"{h}|r|{y}"]
                worst = max(worst, float(np.abs(v[0] - w[k]).max() if len(v) == 1 else np.abs(v - w).max()))
    return worst


def test(W, learned, i):
    from scipy.linalg import solve_sylvester
    W, d = Path(W), {}
    for kind, ids in (("hest", home.IDS), ("new", new_ids())):
        d[f"sigma {kind}"] = same_as(W / f"sigma_{kind}", W / dict(hest="o6", new="o_new")[kind], [("frozen", "both_300", None)], ids)
        d[f"rules {kind}"] = same_as(W / f"rules_{kind}", W / dict(hest="r6", new="r_new")[kind], [(a, f"4x75|{a}", 0) for a in ("chosen", "mix", "s2omics")], ids)
    k = json.loads((W / "sib/new/scales.json").read_text())
    for t in new_ids():
        f, z = sorted((W / "pairs").glob(f"{t}_*.npz")), np.load(W / f"sib/new/{t}.npz")
        for h in "01":
            for m in sibling.METHODS if f"{h}|genes" in z else ():
                d["pairs"] = max(d.get("pairs", 0), float(np.abs(np.mean([np.load(p)[f"{h}|{m}"] for p in f], 0) - z[f"{h}|r|{m}|one_all"][k[f"{m}|one_all"]]).max()))
    # the variant `share` by hand, first half, first draw of one new section
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(shift.ENC).items()}
    s, std, eye = load(i)[0], lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6), np.eye(512)
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0 = np.stack([np.linalg.solve(sum(t["gram"] for t in w) + 1e6 * eye, sum(t["cross"][:, t["col"][g]] for t in w)) for g in pub for w in [[t for t in T.values() if g in t["col"]]]], 1)
    tr = halves(s, "far")[0][0]
    p = np.random.default_rng([zlib.crc32(i.encode()), 0]).permutation(tr)[:300]
    y, B, C = (s[c].numpy()[p][:, [s["col"][g] for g in pub]].astype(float) for c in "yBC")
    z, M = s["Z"].numpy()[p], std(B).T @ std(C) / 300
    z, M = z - z.mean(0), (M + M.T) / 2
    w, E = np.linalg.eigh(M)
    S = .9 * np.eye(len(pub)) + .1 * (E[:, -10:] * w[-10:]) @ E[:, -10:].T * len(pub) / np.maximum(np.diag(M), 0).sum()
    G = np.load(Path(learned) / "new.npz")["gamma"]
    w, E = np.linalg.eigh((G + G.T) / 2)
    G, shape = (E * np.maximum(w, 0)) @ E.T, sum(t["gram"] / t["n"] for t in T.values()) / len(T)
    g = SCALES[4] * (.5 * eye + .5 * G * np.trace(shape) / (G * shape).sum())
    hand = solve_sylvester(g @ z.T @ z, np.linalg.inv(S), g @ z.T @ (std(y) - z @ W0))
    tz, col = torch.tensor(z), [s["col"][q] for q in pub]
    mine = shift.correction(tz, torch.tensor(std(y) - z @ W0), shift.prior(np.load(Path(learned) / "new.npz"), shift.spread(home.sums(shift.ENC))), sigma_variants(s["B"][p][:, col].to(F), s["C"][p][:, col].to(F))["share"], [SCALES[4]], torch.arange(len(pub)))[0]
    d["share by hand"] = float(np.abs(mine.numpy() - hand).max())
    print(d)
    if not max(d.values()) < 1e-6:
        raise SystemExit("does not agree")
    (W / "followup_tested.json").write_text(json.dumps(d))


def report(W, result):
    W, res = Path(W), {}
    json.loads((W / "followup_tested.json").read_text())
    pen = json.loads((W / "o_new/scales.json").read_text())
    for kind, ids in (("hest", home.IDS), ("new", new_ids())):
        base = shift.rows(W / dict(hest="o6", new="o_new")[kind], ids)
        t = {a: average([(u, p, i, float(v[a][pen[a]])) for u, p, i, v in base]) for a in ("public", "within", "ridge_300")}
        S, S0 = shift.rows(W / f"sigma_{kind}", ids), shift.rows(W / "sigma_hest", home.IDS)
        for a in S[0][3]:
            k = {u: int(np.mean([r[3][a] for r in S0 if r[0] != u], 0).argmax()) for u in {r[0] for r in S}}                  # on the other HEST units, or on all for new studies
            t[f"sigma {a}"] = average([(u, p, i, float(v[a][k[u]])) for u, p, i, v in S])
        for a in {a for r in shift.rows(W / f"rules_{kind}", ids) for a in r[3]}:
            t[f"rules {a}"] = average([(u, p, i, float(v[a][0])) for u, p, i, v in shift.rows(W / f"rules_{kind}", ids) if a in v])
        us = sorted(t["within"])
        gap = np.mean([t["within"][u] - t["public"][u] for u in us])
        res[kind] = dict(closes={a: float(np.mean([v[u] - t["public"][u] for u in us]) / gap) for a, v in t.items() if set(v) == set(us)}, by_study=t, short={a: sorted(set(us) - set(v)) for a, v in t.items() if set(v) != set(us)},
                         overlap=float(np.mean([np.load(p)[f"{h}|overlap"] for p in (W / f"rules_{kind}").glob("*.npz") for h in "01" if f"{h}|overlap" in np.load(p)])))
        print(kind, {a: round(100 * v, 1) for a, v in sorted(res[kind]["closes"].items())}, res[kind]["short"], res[kind]["overlap"])
    z = {i: np.load(W / f"o_new/{i}.npz") for i in new_ids()}
    score = lambda i, a: float(np.mean([(z[i][f"{h}|r|{a}"][pen[a]] / np.sqrt(z[i][f"{h}|rel"])).mean() for h in "01" if f"{h}|rel" in z[i]]))
    base = {i: (score(i, "public"), score(i, "within"), score(i, "both_300")) for i in new_ids()}
    rows = []
    for p in sorted((W / "pairs").glob("*.npz")):
        v = np.load(p)
        rows.append(dict(study=str(v["study"]), target=str(v["target"]), source=str(v["source"]), same_slide=bool(v["same"]), **{m: float(np.mean([(v[f"{h}|{m}"] / np.sqrt(v[f"{h}|rel"])).mean() for h in "01" if f"{h}|{m}" in v])) for m in sibling.METHODS},
                         public=base[str(v["target"])][0], within=base[str(v["target"])][1], own=base[str(v["target"])][2]))
    res["pairs"] = {}
    for st in sorted({r["study"] for r in rows}):
        for same in (True, False):
            q = [r for r in rows if r["study"] == st and r["same_slide"] == same]
            if q:
                m = {a: float(np.mean([np.mean([r[a] for r in q if r["target"] == t]) for t in {r["target"] for r in q}])) for a in ("public", "ridge", "both", "own", "within")}
                res["pairs"][f"{st}|{'same' if same else 'other'} slide"] = dict(m, pairs=len(q), closes=(m["both"] - m["public"]) / (m["within"] - m["public"]))
                print(st, "same slide" if same else "other slide", len(q), {a: round(x, 3) for a, x in m.items()}, round(100 * res["pairs"][f"{st}|{'same' if same else 'other'} slide"]["closes"]))
    Path(result).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "pairs":
        pairs(a[2], a[3], int(a[4]), int(a[5]))
    elif a[1] in ("sigma", "rules"):
        run(a[1], a[2], a[3], a[4], int(a[5]), int(a[6]))
    elif a[1] == "test":
        test(*a[2:5])
    else:
        report(a[2], a[3])
