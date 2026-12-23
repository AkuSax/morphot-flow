"""One protocol for every ridge number of the paper, gene by gene. Written after H19 was read; the frozen verdicts stay as they are.

python final.py run hest|new OUT_DIR PART N     one npz per section: raw correlation of every arm, penalty and gene, and the reliabilities
python final.py test OUT_DIR ID ...             both halves of some sections in plain NumPy, prints differences only
python final.py repeat OUT_DIR                  must repeat the stored rows of H19 (new sections) and of encoders.py (HEST)
python final.py report OUT_DIR RESULT.json      needs tested.json from both checks

Protocol, the one of H19: public models from whole sections of other units; 300 cells correct the public model with penalty index 5, five draws
seeded by the section name; the residual penalty and all others are chosen on the other units (HEST) or on HEST (new sections).
Arms with cells of one place: patch = nearest neighbours in the contiguous block of 2,000 cells; band = random cells at the distances of that
block; spots = the nearest sampled cells around 8 centres, random or one per cluster of the image features (kspots, no RNA).
wide = public model from the HEST sections with more than 1,000 genes only. outer = training and test cells in opposite outer thirds.
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import confirm
import home
import ladder as L
from confirm import aligned
from ladder import F, centre, corr, halves, solver, zscore
from skeptic import outer
from stats import units
from surface import patch_cells

ENC, START, DRAWS, WIDE = "uni2h_56", 5, 5, 1000
SPREAD, SPOT, PATCH = (30, 100, 300, 1000, 3000), (300, 1000, 2000), (300, 1000, 2000)


def clusters(Z, rng, k=8, steps=30):
    """Row nearest to each centre of a k-means on the first 64 components."""
    X = Z[:, :64]
    c = X[[int(rng.integers(len(X)))]]
    for _ in range(k - 1):
        d = torch.cdist(X, c).min(1).values.pow(2).numpy()
        c = torch.cat([c, X[[int(rng.choice(len(X), p=d / d.sum()))]]])
    for _ in range(steps):
        a = torch.cdist(X, c).argmin(1)
        c = torch.stack([X[a == j].mean(0) if (a == j).any() else c[j] for j in range(k)])
    return torch.cdist(c, X).argmin(1).numpy()


def spots(p, n, centres):
    """n cells in equal clumps of nearest sampled cells around the centres, none used twice."""
    left, out = np.ones(len(p), bool), []
    for c in p[centres]:
        d = np.where(left, ((p - c) ** 2).sum(1), np.inf)
        k = np.argsort(d)[:n // len(centres)]
        left[k] = False
        out.append(k)
    return np.concatenate(out)


class Scorer:
    """Mean of the two raw correlations with the count halves, from second moments of the test cells."""

    def __init__(self, Z, B, C):
        Z, self.B, self.C = centre(Z), centre(B), centre(C)
        self.G, self.t = Z.T @ Z, [(Z.T @ v, v.pow(2).sum(0)) for v in (self.B, self.C)]

    def __call__(self, W):
        q = (W * (self.G @ W)).sum(-2).clamp_min(0)
        out = 0
        for x, v in self.t:
            d = (q * v).sqrt()
            out = out + torch.where(d > 1e-9, (W * x).sum(-2) / d.clamp_min(1e-9), torch.zeros_like(d))
        return out / 2


def one(i, s, T, U, me, cells):
    """T: sums of all HEST sections, U: their units, me: unit of this section (None when it is new), cells: its contiguous block."""
    Zp, yp, up = cells
    merged = {j: t for j, t in T.items() if U[j] != me}
    title = {j: t for j, t in T.items() if t["study"] != s["study"]}
    wide = {j: t for j, t in merged.items() if len(t["col"]) > WIDE} if len(s["genes"]) > WIDE else {}
    where = lambda pool, name: {g: len({name(j) for j, t in pool.items() if g in t["col"]}) for g in s["genes"]}
    n_title, n_unit, n_wide = where(merged, lambda j: T[j]["study"]), where(merged, lambda j: U[j]), where(wide, lambda j: T[j]["study"])
    out = {}
    for split, pairs in (("far", halves(s, "far")), ("outer", outer(s, "far"))):
        for h, (tr, te) in enumerate(pairs):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws = [rng.permutation(tr) for _ in range(DRAWS)]
            rel, own = corr(s["B"][te].to(F), s["C"][te].to(F)), corr(s["B"][tr].to(F), s["C"][tr].to(F))
            use = [k for k, g in enumerate(s["genes"]) if n_title[g] and (rel[k] >= .05 or own[k] >= .10)]
            genes = [s["genes"][k] for k in use]
            if (rel[use] >= .10).sum() < L.MIN_GENES:
                continue
            y, score = s["y"][:, use].to(F), Scorer(s["Z"][te], s["B"][te][:, use].to(F), s["C"][te][:, use].to(F))
            W0 = home.pooled(merged, list(merged), genes)
            r = {"within": score(L.fit([(s, tr)], genes)), "all_public": score(W0)}

            def local(name, sets, w0=W0[START]):
                got = 0
                for z, v in sets:
                    z, v = centre(z), zscore(v)
                    got = got + score(w0 + solver(z.T @ z, z.T @ (v - z @ w0)))
                r[name] = got / len(sets)
            pick = lambda rows: (s["Z"][rows], y[rows])
            if split == "outer":
                local("adapted_300", [pick(p[:300]) for p in draws])
            else:
                for n in SPREAD:
                    if n <= len(tr):
                        local(f"adapted_{n}", [pick(p[:n]) for p in draws])
                local("alone_300", [pick(p[:300]) for p in draws], torch.zeros_like(W0[0]))
                for kind in ("diag", "coral"):
                    r[kind] = score(home.pooled(aligned(merged, s, kind), list(merged), genes))
                if title.keys() != merged.keys():
                    W1 = home.pooled(title, list(title), genes)
                    r["public_titles"] = score(W1)
                    local("titles_300", [pick(p[:300]) for p in draws], W1[START])
                if wide:
                    r["wide"] = score(home.pooled(wide, list(wide), genes))
                more = np.random.default_rng([zlib.crc32(i.encode()), h, 1])
                p, size = s["um"][tr], []
                for name, centres in (("spots", [more.permutation(len(tr))[:8] for _ in range(DRAWS)]), ("kspots", [clusters(s["Z"][tr], more) for _ in range(DRAWS)])):
                    for n in SPOT:
                        if n <= len(tr):
                            sets = [spots(p, n, c) for c in centres]
                            local(f"{name}_{n}", [pick(tr[k]) for k in sets])
                            size.append([name, n, float(np.median([np.linalg.norm(p[k[a:a + n // 8]] - p[c[j]], axis=1).max() for k, c in zip(sets, centres) for j, a in enumerate(range(0, len(k), n // 8))]))])
                ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
                side = s["um"][tr, ax]
                q = np.flatnonzero((up[:, ax] >= side.min()) & (up[:, ax] <= side.max()))
                if len(q) >= 1500:
                    band = tr[(side >= up[q, ax].min()) & (side <= up[q, ax].max())]
                    near = [q[np.argsort(((up[q] - up[c]) ** 2).sum(1))] for c in more.choice(q, DRAWS)]
                    for n in PATCH:
                        local(f"patch_{n}", [(Zp[k[:n]], yp[k[:n]][:, use].to(F)) for k in near])
                    if len(band) >= 300:
                        local("band_300", [pick(more.permutation(band)[:300]) for _ in range(DRAWS)])
                out[f"far{h}|size"] = np.array([f"{a}_{n}:{v:.1f}" for a, n, v in size])
            key = f"{split}{h}|"
            out.update({key + "genes": np.array(genes), key + "rel": rel[use].numpy(), key + "own": own[use].numpy(), key + "titles": np.array([n_title[g] for g in genes]),
                        key + "units": np.array([n_unit[g] for g in genes]), key + "wide_titles": np.array([n_wide[g] for g in genes])})
            out.update({f"{key}r|{a}": v.numpy() for a, v in r.items()})
    return out


def load(i):
    new = i not in home.IDS
    return (confirm.new_section(i), patch_cells(i, ENC, confirm.NEW)) if new else (home.section(i, ENC), patch_cells(i, ENC))


def new_ids():
    return json.loads((confirm.NEW / "gate.json").read_text())["keep"]


def run(kind, out, first, step):
    T = home.sums(ENC)
    U = units(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in (home.IDS if kind == "hest" else new_ids())[first::step]:
        if (Path(out) / f"{i}.npz").exists():
            continue
        s, cells = load(i)
        d = one(i, s, T, U, U.get(i), cells)
        np.savez(Path(out) / f"{i}.tmp.npz", unit=U.get(i, s["study"]), study=s["study"], patient=s["patient"] or i, n_genes=len(s["genes"]), **d)
        (Path(out) / f"{i}.tmp.npz").rename(Path(out) / f"{i}.npz")
        print(i, flush=True)


# ---------- checks ----------
def repeat(out):
    """Mean over the genes of the frozen analyses, every penalty, against rows made by other code."""
    old = {(r["id"], r["half"]): r for r in json.loads((confirm.NEW / "H19.rows.json").read_text())["rows"]}
    old.update({(r["id"], r["half"]): r for p in Path("/data/enc").glob("uni2h_56_hest_*.json") for r in json.loads(p.read_text())})
    worst, n = {}, 0
    for (i, h), o in old.items():
        z = np.load(Path(out) / f"{i}.npz")
        k = z[f"far{h}|rel"] >= .10
        if z[f"far{h}|genes"][k].tolist() != o["genes"]:
            raise ValueError(f"{i}: other genes")
        for a, v in o["r"].items():
            mine = (z[f"far{h}|r|{a}"][:, k] / np.sqrt(z[f"far{h}|rel"][k])).mean(1)
            worst[a], n = max(worst.get(a, 0), float(np.abs(mine - v).max())), n + 1
    print("rows repeated", len(old), "of", 2 * len(home.IDS + new_ids()), {a: f"{v:.1e}" for a, v in worst.items()})
    if len(old) != 2 * len(home.IDS + new_ids()) or not max(worst.values()) < 1e-8:
        raise ValueError("does not repeat")
    (Path(out) / "repeated.json").write_text(json.dumps(worst))


def test(out, ids):
    """The arms that no other code has: outer thirds, wide pool, titles pool, alone, patch, band. Own geometry, own normal equations, np.corrcoef."""
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(ENC).items()}
    U, eye = units(T), np.eye(512)
    c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() * y.std() > 0 else 0.
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    done = {}
    for i in ids:
        s, (Zp, yp, up) = load(i)
        z = np.load(Path(out) / f"{i}.npz")
        Z, B, C, y, um, Zp, yp = s["Z"].numpy(), *(s[k].numpy().astype(float) for k in "BCy"), s["um"], Zp.numpy(), yp.numpy().astype(float)
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        a1, a2 = np.quantile(um[:, ax], [1 / 3, 2 / 3])
        cut, x = np.median(um[:, ax]), um[:, ax]
        low, high, lo3, hi3 = (np.flatnonzero(m) for m in (x < cut - 100, x > cut + 100, x < a1, x > a2))
        some = lambda n: np.random.default_rng(1).permutation(n)[:60]          # 60 genes per half are enough and keep this short
        worst = {}
        for name, tr, te in (("far0", low, high), ("far1", high, low), ("outer0", lo3, hi3), ("outer1", hi3, lo3)):
            if f"{name}|genes" not in z:
                continue
            h, genes = int(name[-1]), z[f"{name}|genes"]
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws = [rng.permutation(tr)[:300] for _ in range(5)]
            pools = dict(all_public=[t for j, t in T.items() if U[j] != U.get(i)])
            if name[:3] == "far":
                pools.update(public_titles=[t for t in T.values() if t["study"] != s["study"]], wide=[t for t in pools["all_public"] if len(t["col"]) > 1000])
            for k in some(len(genes)):
                g = s["col"][genes[k]]
                r = lambda p: (c(p, B[te, g]) + c(p, C[te, g])) / 2
                diff = lambda arm, a, v: worst.__setitem__(arm, max(worst.get(arm, 0), abs(v - z[f"{name}|r|{arm}"][a, k])))
                diff_rel = max(abs(c(B[te, g], C[te, g]) - z[f"{name}|rel"][k]), abs(c(B[tr, g], C[tr, g]) - z[f"{name}|own"][k]))
                worst["rel"] = max(worst.get("rel", 0), diff_rel)
                w0 = None
                for arm, pool in pools.items():
                    who = [t for t in pool if genes[k] in t["col"]]
                    if f"{name}|r|{arm}" in z and who:
                        G, X = sum(t["gram"] for t in who), sum(t["cross"][:, t["col"][genes[k]]] for t in who)
                        diff(arm, 5, r(Z[te] @ np.linalg.solve(G + 1e6 * eye, X)))
                        if arm == "all_public":
                            w0 = np.linalg.solve(G + 1e6 * eye, X)
                zt = Z[tr] - Z[tr].mean(0)
                diff("within", 4, r(Z[te] @ np.linalg.solve(zt.T @ zt + 1e5 * eye, zt.T @ std(y[tr, g]))))

                def local(cells, a=4, w=None, X=Z, V=y):
                    w, zz = w0 if w is None else w, X[cells] - X[cells].mean(0)
                    return r(Z[te] @ (w + np.linalg.solve(zz.T @ zz + 10. ** (a + 1) * eye, zz.T @ (std(V[cells, g]) - zz @ w))))
                diff("adapted_300", 4, np.mean([local(d) for d in draws]))
                if name[:3] == "far":
                    diff("alone_300", 4, np.mean([local(d, w=np.zeros(512)) for d in draws]))
                    if f"{name}|r|patch_300" in z:
                        if k == some(len(genes))[0]:                            # geometry once per half; the generator is replayed in the order of one()
                            more = np.random.default_rng([zlib.crc32(i.encode()), h, 1])
                            centres = [more.permutation(len(tr))[:8] for _ in range(5)]
                            groups = [clusters(s["Z"][tr], more) for _ in range(5)]
                            q = np.array([j for j in range(len(up)) if x[tr].min() <= up[j, ax] <= x[tr].max()])
                            near = [sorted(q, key=lambda j: (float(((up[j] - up[p]) ** 2).sum()), np.searchsorted(q, j))) for p in more.choice(q, 5)]
                            band = np.array([j for j in tr if up[q, ax].min() <= x[j] <= up[q, ax].max()])
                            bands = [more.permutation(band)[:300] for _ in range(5)] if len(band) >= 300 else []

                            def clump(cs, n):
                                taken = []
                                for p in cs:
                                    order = np.argsort(np.linalg.norm(um[tr] - um[tr][p], axis=1), kind="stable")
                                    taken += [j for j in order if j not in set(taken)][:n // 8]
                                return tr[np.array(taken)]
                            sp, ks = [clump(cs, 300) for cs in centres], [clump(cs, 300) for cs in groups]
                        diff("patch_300", 4, np.mean([local(np.array(p[:300]), X=Zp, V=yp) for p in near]))
                        diff("patch_2000", 4, np.mean([local(np.array(p[:2000]), X=Zp, V=yp) for p in near]))
                        diff("spots_300", 4, np.mean([local(p) for p in sp]))
                        diff("kspots_300", 4, np.mean([local(p) for p in ks]))
                        if bands:
                            diff("band_300", 4, np.mean([local(p) for p in bands]))
        print(i, {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not max(worst.values()) < 1e-6:
            raise ValueError("NumPy disagrees")
        done[i] = worst
    (Path(out) / f"tested_{ids[0]}.json").write_text(json.dumps(done))


# ---------- report ----------
def average(items):
    """Halves, sections, patients, units: [(unit, patient, id, value)]."""
    tree = {}
    for u, p, i, v in items:
        tree.setdefault(u, {}).setdefault(p, {}).setdefault(i, []).append(v)
    return {u: float(np.mean([np.mean([np.mean(h) for h in s.values()]) for s in ps.values()])) for u, ps in tree.items()}


def signflip(d):
    d = np.asarray(d, float)
    if len(d) <= 16:
        return confirm.signflip(d)
    s = np.random.default_rng(0).choice([-1, 1], size=(1_000_000, len(d)))
    return float(((s @ d >= d.sum() - 1e-12).sum() + 1) / 1_000_001)


def boot(w, p, a=None):
    i = np.random.default_rng(0).integers(len(w), size=(10_000, len(w)))
    q = lambda x: np.percentile(x, [2.5, 97.5]).tolist()
    W, P = w[i].mean(1), p[i].mean(1)
    return dict(ratio=q(W / P), **({"closes": q((a[i].mean(1) - P) / (W - P))} if a is not None else {}))


class Table:
    def __init__(self, folder):
        self.rows = []
        for i in home.IDS + new_ids():
            z = np.load(Path(folder) / f"{i}.npz")
            for k in ("far0", "far1", "outer0", "outer1"):
                if f"{k}|genes" in z:
                    x = {f.split("|", 1)[1]: z[f] for f in z.files if f.startswith(k + "|")}
                    self.rows.append(dict(id=i, new=i not in home.IDS, split=k[:-1], unit=str(z["unit"]), study=str(z["study"]), patient=str(z["patient"]), n_genes=int(z["n_genes"]), x=x,
                                          r={a[2:]: v for a, v in x.items() if a.startswith("r|")}))
        self.pen = {}
        for a in sorted({a for r in self.rows for a in r["r"]}):               # one penalty per arm, from the main split, genes and score
            v = [(r["unit"], self.value(r, a, slice(None), .10, "corrected")) for r in self.rows if not r["new"] and r["split"] == "far" and a in r["r"]]
            self.pen[a] = {None: int(np.nanmean([x for _, x in v], 0).argmax()), **{u: int(np.nanmean([x for w, x in v if w != u], 0).argmax()) for u in {u for u, _ in v}}}

    @staticmethod
    def value(r, a, k, cut, kind, pick=None):
        x = r["x"]
        rel = x["own"] if kind == "train" else x["rel"]
        ok = rel >= cut if pick is None else (rel >= cut) & pick(r)
        if ok.sum() < (5 if pick else L.MIN_GENES):
            return np.nan if isinstance(k, int) else np.full(8, np.nan)
        v = r["r"][a][k][..., ok]
        return (v if kind == "raw" else v / np.sqrt(rel[ok])).mean(-1)

    def score(self, new, arms, cut=.10, kind="corrected", pick=None, split="far", only=None, by="unit"):
        """{arm: {unit: score}} over the halves where every arm exists and enough genes are left."""
        t, n = {a: [] for a in arms}, []
        for r in self.rows:
            if r["new"] != new or r["split"] != split or (only and not only(r)) or not all(a in r["r"] for a in arms):
                continue
            pen = lambda a: self.pen[a][None if new else r["unit"]] if (None if new else r["unit"]) in self.pen[a] else self.pen[a][None]
            v = {a: self.value(r, a, pen(a), cut, kind, pick) for a in arms}
            if np.isfinite(list(v.values())).all():
                n.append(int((((r["x"]["own"] if kind == "train" else r["x"]["rel"]) >= cut) & (pick(r) if pick else True)).sum()))
                for a in arms:
                    t[a].append((r[by], r["patient"], r["id"], v[a]))
        return {a: average(v) for a, v in t.items()}, n

    def numbers(self, new, same="within", public="all_public", local="adapted_300", more=(), **q):
        arms = [a for a in (same, public, local, *more) if a]
        t, n = self.score(new, arms, **q)
        us = sorted(t[same])
        if not us:
            return None
        v = {a: np.array([t[a][u] for u in us]) for a in arms}
        w, p = v[same], v[public]
        d = dict(units=len(us), genes=float(np.median(n)), r={a: float(x.mean()) for a, x in v.items()}, gap=float((w - p).mean()), ratio=float(w.mean() / p.mean()), wins_same=int((w > p).sum()), p_same=signflip(w - p),
                 ci=boot(w, p, v.get(local)), by_unit={a: dict(zip(us, x.tolist())) for a, x in v.items()}, closes={a: float((x - p).mean() / (w - p).mean()) for a, x in v.items() if a not in (same, public)})
        if local:
            d.update(closes_300=d["closes"][local], wins_300=int((v[local] > p).sum()), p_300=signflip(v[local] - p))
        return d


def report(folder, result):
    rep, tests = Path(folder) / "repeated.json", [json.loads(p.read_text()) for p in Path(folder).glob("tested_*.json")]
    seen = {i for t in tests for i in t}
    if not rep.exists() or len(seen & set(home.IDS)) < 2 or len(seen & set(new_ids())) < 2:
        raise SystemExit("not checked yet")
    T, out = Table(folder), {}
    T.pen["titles_300"] = T.pen.get("titles_300", T.pen["adapted_300"])
    for r in T.rows:                                     # a section whose title is a whole unit has one pool only
        if not r["new"] and r["split"] == "far":
            r["r"].setdefault("public_titles", r["r"]["all_public"]), r["r"].setdefault("titles_300", r["r"]["adapted_300"])
    span = lambda f, lo, hi: (lambda r: (r["x"][f] >= lo) & (r["x"][f] <= hi))
    wide = lambda r: r["n_genes"] > WIDE
    for name, new in (("hest", False), ("new", True)):
        o = out[name] = {}
        o["main"] = T.numbers(new, more=("diag", "coral", *(f"adapted_{n}" for n in SPREAD if n != 300 and n < 3000), "alone_300"))
        o["cells_3000"] = T.numbers(new, more=("adapted_1000", "adapted_3000"))
        if not new:
            o["titles"] = T.numbers(new, public="public_titles", local="titles_300", by="study")
        for c in (.05, .15, .20, .25, .30):
            o[f"cut {c:.2f}"] = T.numbers(new, cut=c)
        o["raw"], o["train"] = T.numbers(new, kind="raw"), T.numbers(new, kind="train")
        o["outer"] = T.numbers(new, split="outer")
        for b, (lo, hi) in {"1-2": (1, 2), "3-5": (3, 5), "6-10": (6, 10), "11-15": (11, 15), "16+": (16, 99)}.items():
            o[f"titles {b}"] = T.numbers(new, pick=span("titles", lo, hi))
        for b, (lo, hi) in {"1-2": (1, 2), "3-5": (3, 5), "6-8": (6, 8), "9-11": (9, 11), "12+": (12, 15)}.items():
            o[f"units {b}"] = T.numbers(new, pick=span("units", lo, hi))
        for b, lo, hi in (("1-10", 1, 10), ("11+", 11, 99), ("16+", 16, 99)):
            o[f"wide panels, {b}"] = T.numbers(new, pick=span("titles", lo, hi), only=wide)
        o["small panels, 16+"] = T.numbers(new, pick=span("titles", 16, 99), only=lambda r: not wide(r))
        # the same few public sections for both groups of genes
        alone = lambda r: (r["x"]["wide_titles"] == r["x"]["titles"]) & (r["x"]["wide_titles"] > 0)
        common = lambda r: (r["x"]["titles"] >= 16) & (r["x"]["wide_titles"] > 0)
        o["wide pool, genes of wide panels only"] = T.numbers(new, public="wide", local=None, pick=alone, only=wide)
        o["wide pool, genes with 16+ titles"] = T.numbers(new, public="wide", local=None, more=("all_public",), pick=common, only=wide)
        o["wide pool, titles per gene"] = [float(np.median(np.concatenate([r["x"]["wide_titles"][f(r) & (r["x"]["rel"] >= .10)] for r in T.rows if r["new"] == new and r["split"] == "far" and wide(r)]))) for f in (alone, common)]
        o["place"] = T.numbers(new, more=("alone_300", *(f"{a}_{n}" for a in ("spots", "kspots") for n in SPOT[:2]), "band_300", *(f"patch_{n}" for n in PATCH), "adapted_1000"))
        o["reliability"] = [float(np.median(np.concatenate([r["x"]["rel"][r["x"]["rel"] >= .10] for r in T.rows if r["new"] == new and r["split"] == "far"])))]
        size = {}
        for r in T.rows:
            for v in r["x"].get("size", []) if r["new"] == new else []:
                a, b = str(v).split(":")
                size.setdefault(a, []).append(float(b))
        o["spot radius um"] = {a: float(np.median(v)) for a, v in size.items()}
        n = [len(r["x"]["rel"]) for r in T.rows if r["new"] == new]
        o["halves"] = len(n)
    out["penalties"] = {a: v[None] for a, v in T.pen.items()}
    Path(result).write_text(json.dumps(out, indent=1))
    for name in ("hest", "new"):
        for k, v in out[name].items():
            print(name, "|", k, "|", {a: (np.round(v[a], 3).tolist() if not isinstance(v[a], dict) else {b: np.round(c, 2).tolist() for b, c in v[a].items()}) for a in ("units", "genes", "ratio", "wins_same", "p_same", "closes_300", "wins_300", "ci", "closes") if a in v} if isinstance(v, dict) and "units" in v else v)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(a[2], a[3], int(a[4]), int(a[5]))
    elif a[1] == "test":
        test(a[2], a[3:])
    else:
        {"repeat": repeat, "report": report}[a[1]](*a[2:])
