"""Regions chosen from the H&E image alone: a reviewer pointed out that region.py works on cells which RNA had located. Exploratory, after H22.

python grid.py tiles CELLS_DIR OUT ID            tissue tiles of 56 um on a regular grid inside the rectangle of the assay; new sections, needs /tmp/manifest.json
python grid.py embed TILES CELL_CROPS BASIS CELL_FEATURES OUT     GPU: UNI2-h features of the tiles in the HEST components; first repeats the stored features of some cells
python grid.py run LEARNED FEATS TILES OUT PART N   choice of four regions from tiles only, then labels, correction and scores of H22
python grid.py test LEARNED FEATS TILES OUT ID ...  own geometry, own greedy choice and own scores in NumPy
python grid.py report OUT R_NEW RESULT.json

A tile is tissue if at least half of its 7 x 7 blocks differ by more than 15 between the largest and the smallest colour channel. Candidates are 100 random tiles of the training half.
A region is the 30 tiles nearest to a candidate, 0.09 mm2 of tissue or a disc of 0.17 mm, the median of H22. Each tile stands for 75 / 30 cells in the gain. The covariance of the
tissue to predict comes from the tiles of the other half. No position, count or gene of the section enters the choice. The labels are then the 75 sampled cells nearest to the candidate.
The division of the section into halves is the one of the evaluation.
"""
import json
import sys
import threading
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

SIDE, UM, MOST, BLOCKS, TILES, CELLS, R, CANDIDATES, RANDOM = 448, .25, 8000, 7, 30, 75, 4, 100, 10


def tiles(cells, out, i):
    import openslide
    from PIL import Image

    import recrop
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if (out / f"{i}.npz").exists():
        return
    z, px = np.load(Path(cells) / f"{i}.cells.npz"), json.loads((Path(cells) / f"{i}.json").read_text())["px"]
    he, um, wsi, local = z["he"], z["um"], str(recrop.image(i)), threading.local()
    A = np.linalg.lstsq(np.c_[he, np.ones(len(he))], um, rcond=None)[0]                                   # pixels to the frame in which the halves are cut
    w, big = SIDE / 2 * UM / px, SIDE * UM / px
    W, H = openslide.OpenSlide(wsi).dimensions
    x, y = np.meshgrid(np.arange(big, W - big, w), np.arange(big, H - big, w))
    c = np.c_[x.ravel(), y.ravel()]
    p = c @ A[:2] + A[2]
    ok = ((p >= um.min(0)) & (p <= um.max(0))).all(1)
    c, p = c[ok], p[ok]

    def read(k):
        if not hasattr(local, "s"):
            local.s = openslide.OpenSlide(wsi)
        a, b = c[k]
        return local.s.read_region((int(round(a - big / 2)), int(round(b - big / 2))), 0, (int(round(big)),) * 2).convert("RGB")

    def tissue(k):
        q = np.asarray(read(k).resize((224, 224), Image.BILINEAR))[56:168, 56:168].astype(np.float32).reshape(BLOCKS, 16, BLOCKS, 16, 3).mean((1, 3))
        return float((np.ptp(q, -1) > 15).mean())
    crop = lambda k: np.asarray(read(k).resize((SIDE, SIDE), Image.BICUBIC))[112:336, 112:336]
    with ThreadPoolExecutor(8) as ex:
        t = np.array(list(ex.map(tissue, range(len(c)))))
        use = np.random.default_rng([zlib.crc32(i.encode()), 7]).permutation(np.flatnonzero(t >= .5))[:MOST]
        a = np.stack(list(ex.map(crop, use)))
    np.save(out / f"{i}.tmp.npy", a)
    (out / f"{i}.tmp.npy").rename(out / f"{i}.npy")
    np.savez(out / f"{i}.npz", um=p[use], he=c[use], grid=len(c), tissue=int((t >= .5).sum()))
    print(i, "tiles", len(c), "tissue", int((t >= .5).sum()), "kept", len(use), flush=True)


def embed(tile, crops, basis, feats, out):
    import torch

    import embed as E
    b, out = np.load(basis), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    net, run = E.setup("uni2h")

    @torch.inference_mode()
    def go(a):
        with torch.autocast("cuda", torch.bfloat16):
            f = torch.cat([run(x).half() for x in E.batches(a, 256)]).cpu().numpy()
        return (f.astype(np.float64) - b["mean"]) / b["sd"] @ b["V"]
    ids = sorted(p.stem for p in Path(tile).glob("*.npz"))
    for i in ids[:2]:
        f, old = go(np.load(Path(crops) / f"{i}.56.npy", mmap_mode="r")[:512]), np.load(Path(feats) / f"{i}.npy")[:512].astype(np.float64)
        d = np.abs(f - old).max() / old.std()
        print(i, "stored cell features repeat to", d, flush=True)
        if d > .05:
            raise SystemExit("other features than before")
    for i in ids:
        if not (out / f"{i}.npy").exists():
            np.save(out / f"{i}.npy", go(np.load(Path(tile) / f"{i}.npy", mmap_mode="r")).astype(np.float32))
    print("TILES DONE", flush=True)


def geometry(s, um):
    """For each half: tiles of the training and of the test half, cut like the cells (200 um band at the median cell of the longer axis)."""
    p = s["um"]
    ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
    cut = np.median(p[:, ax])
    a, b = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
    return [(a, b), (b, a)]


def one(i, s, T, learned, C, V, um):
    import torch

    import ladder as L
    import region
    import shift
    from final import Scorer
    from ladder import F, centre, corr, halves, zscore
    pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
    W0, col, f, V, out = shift.pooled_one(T, pub), [s["col"][g] for g in pub], shift.prior(learned, C), torch.tensor(V).to(F), {}
    for h, ((tr, te), (a, b)) in enumerate(zip(halves(s, "far"), geometry(s, um))):
        rel = corr(s["B"][te][:, col].to(F), s["C"][te][:, col].to(F))
        if min(len(te), len(tr)) < L.MIN_TEST or (rel >= L.MIN_REL).sum() < L.MIN_GENES:
            continue
        rng = np.random.default_rng([zlib.crc32(i.encode()), h, 8])
        cen = rng.permutation(a)[:CANDIDATES]
        near = [a[np.argsort(((um[a] - um[c]) ** 2).sum(1), kind="stable")] for c in cen]
        cells = [np.argsort(((s["um"][tr] - um[c]) ** 2).sum(1), kind="stable") for c in cen]
        zt = centre(V[b])
        cov = zt.T @ zt / len(b)

        def join(order, ch, m, n):
            free, rows = np.ones(n, bool), []
            for c in ch:
                x = order[c][free[order[c]]][:m]
                free[x] = False
                rows.append(x)
            return np.concatenate(rows)

        def gain(ch, K, A):
            p = centre(V[join(near, ch, TILES, len(V))]) @ K * (region.GAIN * CELLS / TILES) ** .5
            return float((torch.linalg.solve(p @ p.T + torch.eye(len(p), dtype=F), region.GAIN * CELLS / TILES * p @ A) * p).sum()) * TILES / CELLS
        plan = {}
        for name, K, A in (("chosen", f, f.T @ cov @ f), ("identity", shift.EYE, cov)):
            ch = []
            for _ in range(R):
                left = [c for c in range(len(cen)) if c not in ch]
                ch.append(left[int(np.argmax([gain(ch + [c], K, A) for c in left]))])
            plan[name] = [ch]
        plan["random"] = [rng.permutation(len(cen))[:R].tolist() for _ in range(RANDOM)]
        k = torch.nonzero(rel >= L.MIN_REL)[:, 0]
        score = Scorer(s["Z"][te], s["B"][te][:, col][:, k].to(F), s["C"][te][:, col][:, k].to(F))

        def fit(ch):
            rows = tr[join(cells, ch, CELLS, len(tr))]
            z, sigma = centre(s["Z"][rows]), shift.genes_of(*(s[c][rows][:, col].to(F) for c in "BC"))
            Q = zscore(s["y"][rows][:, col].to(F)) - z @ W0
            return score(W0[:, k] + torch.cat([shift.correction(z, Q, f, sigma, [region.SCALE["both"]], k), shift.correction(z, Q, shift.EYE, (None, None, 1.), [region.SCALE["ridge"]], k)]))
        reach = [float(np.linalg.norm(s["um"][tr][cells[c][CELLS - 1]] - um[cen[c]])) for c in range(len(cen))]
        out.update({f"{h}|genes": np.array([pub[c] for c in k]), f"{h}|rel": rel[k].numpy(), f"{h}|reach": np.array(reach), **{f"{h}|r|{a}": (sum(fit(c) for c in v) / len(v)).numpy() for a, v in plan.items()}, **{f"{h}|i|{a}": np.array(v) for a, v in plan.items()}})
    return out


def run(learned, feats, tile, out, first, step):
    import home
    import shift
    from final import load, new_ids
    if shift.digest(learned) not in json.loads((home.HOME.parents[2] / "explore/cards/H22.json").read_text(encoding="utf-8"))["probe"]:
        raise SystemExit("not the files of H22")
    T, z = home.sums(shift.ENC), np.load(next(Path(learned).glob("new.npz")))
    C = shift.spread(T)
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in new_ids()[first::step]:
        if not (Path(out) / f"{i}.npz").exists():
            s = load(i)[0]
            np.savez(Path(out) / f"{i}.npz", unit=s["study"], patient=s["patient"] or i, **one(i, s, T, z, C, np.load(Path(feats) / f"{i}.npy"), np.load(Path(tile) / f"{i}.npz")["um"]))
            print(i, flush=True)


def test(learned, feats, tile, out, ids):
    from scipy.linalg import solve_sylvester

    import home
    import shift
    from final import load
    from stats import units
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in home.sums(shift.ENC).items()}
    eye, shape, done = np.eye(512), sum(t["gram"] / t["n"] for t in T.values()) / len(T), {}
    c, std = (lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.), lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    w, E = np.linalg.eigh((lambda M: (M + M.T) / 2)(np.load(Path(learned) / "new.npz")["gamma"]))
    G = (E * np.maximum(w, 0)) @ E.T
    G = .5 * eye + .5 * G * np.trace(shape) / (G * shape).sum()
    for i in ids:
        s, z0, V, um, worst = load(i)[0], np.load(Path(out) / f"{i}.npz"), np.load(Path(feats) / f"{i}.npy").astype(float), np.load(Path(tile) / f"{i}.npz")["um"], 0
        pub = [g for g in s["genes"] if any(g in t["col"] for t in T.values())]
        W0 = np.stack([np.linalg.solve(sum(t["gram"] for t in q) + 1e6 * eye, sum(t["cross"][:, t["col"][g]] for t in q)) for g in pub for q in [[t for t in T.values() if g in t["col"]]]], 1)
        Z, p, col = s["Z"].numpy(), s["um"], [s["col"][g] for g in pub]
        y, B, C = (s[a][:, col].numpy().astype(float) for a in "yBC")
        ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
        m = np.median(p[:, ax])
        side = lambda q: (np.flatnonzero(q[:, ax] < m - 100), np.flatnonzero(q[:, ax] > m + 100))
        for h in (0, 1):
            if f"{h}|genes" not in z0:
                continue
            tr, te, a, b = side(p)[h], side(p)[1 - h], side(um)[h], side(um)[1 - h]
            cen, cov = np.random.default_rng([zlib.crc32(i.encode()), h, 8]).permutation(a)[:CANDIDATES], np.cov(V[b].T, bias=True)

            def take(where, rows, ch, n):
                got = []
                for x in ch:
                    order = rows[np.argsort(np.hypot(*(where[rows] - um[cen[x]]).T), kind="stable")]
                    got += [r for r in order if r not in set(got)][:n]
                return np.array(got)

            def drop(ch, K):
                v = V[take(um, a, ch, TILES)]
                v = v - v.mean(0)
                return np.trace(cov @ (K - np.linalg.inv(np.linalg.inv(K) + CELLS / TILES * v.T @ v)))
            for name, K in (("chosen", 1e-4 * G), ("identity", 1e-4 * eye)):
                ch = z0[f"{h}|i|{name}"][0].tolist()
                for step in range(R):
                    v = np.array([-np.inf if x in ch[:step] else drop(ch[:step] + [x], K) for x in range(len(cen))])
                    if v.max() - v[ch[step]] > 1e-9 * abs(v.max()):
                        raise ValueError(f"{i} {name}: another choice")
            keep = [pub.index(g) for g in z0[f"{h}|genes"]]
            for name in ("chosen", "random"):
                got = 0
                for ch in z0[f"{h}|i|{name}"]:
                    x = take(p, tr, ch, CELLS)
                    z, Q, M = Z[x] - Z[x].mean(0), std(y[x]), std(B[x]).T @ std(C[x]) / len(x)
                    w, E = np.linalg.eigh((M + M.T) / 2)
                    S = (E[:, -10:] * np.maximum(w[-10:], 0)) @ E[:, -10:].T
                    S = .9 * np.eye(len(pub)) + .1 * S * len(pub) / np.trace(S)
                    W = W0 + solve_sylvester(1.4e-5 * G @ z.T @ z, np.linalg.inv(S), 1.4e-5 * G @ z.T @ (Q - z @ W0))
                    got = got + np.array([(c(Z[te] @ W[:, k], B[te, k]) + c(Z[te] @ W[:, k], C[te, k])) / 2 for k in keep]) / len(z0[f"{h}|i|{name}"])
                worst = max(worst, float(np.abs(got - z0[f"{h}|r|{name}"][0]).max()))
        print(i, "same choices, scores differ by at most", worst, flush=True)
        if not worst < 1e-6:
            raise SystemExit("NumPy disagrees")
        done[i] = worst
    Path(out, "tested.json").write_text(json.dumps(done))


def report(out, r_new, result):
    import shift
    from final import average, new_ids, signflip
    json.loads(Path(out, "tested.json").read_text())
    mine, old = shift.rows(out, new_ids()), shift.rows(r_new, new_ids())
    t = {f"tiles {a}|{m}": average([(u, p, i, float(v[a][j])) for u, p, i, v in mine]) for a in mine[0][3] for j, m in enumerate(("both", "ridge"))}
    t.update({a: average([(u, p, i, float(v[a][0])) for u, p, i, v in old]) for a in ("public", "within", "4x75|chosen", "4x75|random")})
    us = sorted(t["within"])
    gap = np.mean([t["within"][u] - t["public"][u] for u in us])
    d = np.array([t["tiles chosen|both"][u] - t["tiles random|both"][u] for u in us])
    res = dict(closes={a: float(np.mean([v[u] - t["public"][u] for u in us]) / gap) for a, v in t.items()}, wins=int((d > 0).sum()), p=signflip(d), by_study=t, reach_um=float(np.median([np.load(Path(out) / f"{i}.npz")[f"{h}|reach"] for i in new_ids() for h in "01" if f"{h}|reach" in np.load(Path(out) / f"{i}.npz")])))
    Path(result).write_text(json.dumps(res, indent=1))
    print({a: round(100 * v, 1) for a, v in res["closes"].items()}, res["wins"], res["p"], res["reach_um"])


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "tiles":
        tiles(*a[2:5])
    elif a[1] == "embed":
        embed(*a[2:7])
    elif a[1] == "run":
        run(*a[2:6], int(a[6]), int(a[7]))
    elif a[1] == "test":
        test(*a[2:6], a[6:])
    else:
        report(*a[2:5])
