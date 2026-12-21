"""Build the blinded s06 overlay challenge from genuine Xenium crops.

    python -m phase2.s06.challenge.build [--jobs 2]

Needs ``extract`` first. Writes, under local/phase2/s06/challenge (git-ignored):
  blinded/shard_NN.npz   codes, left, right (uint8 panel interiors), shuffled across samples
  blinded/manifest.json  um_per_pixel, shard hashes; nothing about truth
  key_private.json       per-case truth (sample, slide, category, transform, class, ...)
and a count-only receipt phase2/s06/challenge/BUILD.json. Criteria were frozen first
(FREEZE.json); the build refuses to run if CRITERIA.json no longer matches that hash.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import secrets

import numpy as np

from phase2.b1.overlays import crops_from_tiff, window_px
from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s06.challenge import cases as C
from phase2.s06.challenge import panels

HERE = Path(__file__).parent
OUT = Path("local/phase2/s06/challenge")
SEED = 20261220
PX = 0.2125
MIN_TX, EDGE_UM, OVERLAY_EXCL_UM, SPACING_UM = 20, 60.0, 20.0, 60.0
N_GENERAL, N_LEGACY, N_ADJ, N_DENSE, N_EMPTY, N_LOWINFO = 30, 6, 6, 6, 4, 4
JITTER_UM = 6.0
SHARD = 200


def check_frozen():
    frz = json.loads((HERE / "FREEZE.json").read_text())
    h = hashlib.sha256((HERE / "CRITERIA.json").read_bytes()).hexdigest()
    if h != frz["criteria_sha256"]:
        raise RuntimeError("CRITERIA.json changed after freezing")
    return h


def overlay_centres():
    """Existing review overlay centres by sample (to keep the challenge independent of them)."""
    out = {}
    for f in (Path("local/phase2/b1-s01/vm/overlay_key.json"), Path("local/phase2/s05/tma5_review/overlay_key.json")):
        for v in json.loads(f.read_text()).values():
            if isinstance(v, dict) and "centre_um" in v:
                out.setdefault(v["sample"], []).append(v["centre_um"])
    return {k: np.asarray(v, float) for k, v in out.items()}


def extent_um(he):
    with gzip.open(he, "rb") as f:
        hdr = ss.parse_tiff_header(f.read(1 << 16))
    return np.array([hdr["width"], hdr["height"]]) * PX


def centroids(xy, cell):
    ok = cell >= 0
    n = np.bincount(cell[ok])
    sx = np.bincount(cell[ok], weights=xy[ok, 0])
    sy = np.bincount(cell[ok], weights=xy[ok, 1])
    m = n > 0
    return np.stack([sx[m] / n[m], sy[m] / n[m]], 1), n[m]


def select(src, xy, cell, excl, rng):
    """Landmarks by role, with >= SPACING_UM between all chosen windows."""
    from scipy.spatial import cKDTree
    ext = extent_um(src["he"])
    cen, n = centroids(xy, cell)
    any_ = cen[n >= 5]
    tree = cKDTree(any_)
    big = cen[n >= MIN_TX]
    inside = ((big >= EDGE_UM) & (big <= ext - EDGE_UM)).all(1)
    if len(excl):
        inside &= cKDTree(excl).query(big)[0] >= OVERLAY_EXCL_UM
    big = big[inside]
    dd, ii = tree.query(big, k=2)
    nn_d, nn_i = dd[:, 1], ii[:, 1]
    dense_n = np.array([len(v) - 1 for v in tree.query_ball_point(big, 15.0)])
    chosen = []

    def take(pool, k):
        got = []
        for i in rng.permutation(pool):
            p = big[i]
            if all(np.hypot(*(p - q)) >= SPACING_UM for q in chosen):
                chosen.append(p)
                got.append(int(i))
                if len(got) == k:
                    break
        return got

    nbig = cKDTree(cen[n >= MIN_TX])
    adj_ok = (nn_d >= 5) & (nn_d < 12) & (nbig.query(any_[nn_i])[0] < 1e-6)
    roles = {"adjacent": take(np.flatnonzero(adj_ok), N_ADJ),
             "dense": take(np.flatnonzero(dense_n >= 5), N_DENSE)}
    n_deg = len(C.STAINS) + len(C.ARTIFACTS) + len(C.SPARSE)
    roles["general"] = take(np.arange(len(big)), N_GENERAL)
    roles["degrade"] = take(np.arange(len(big)), n_deg)
    lm = {r: [dict(c=big[i].tolist(), nn=(any_[nn_i[i]] - big[i]).tolist(), dense=int(dense_n[i])) for i in v]
          for r, v in roles.items()}
    # windows without nuclei (<=3 nuclear transcripts) near tissue, and low-information windows
    edges = [np.arange(0, e + 10, 10.0) for e in ext]
    h, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=edges)
    from scipy import ndimage
    box = ndimage.uniform_filter(h, 3, mode="constant") * 9
    gx, gy = np.meshgrid((edges[0][:-1] + 5), (edges[1][:-1] + 5), indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel()], 1)
    cnt = box.ravel().round()
    ok = ((pts >= EDGE_UM) & (pts <= ext - EDGE_UM)).all(1)
    dnear = tree.query(pts)[0]
    for role, mask, k in (("empty", ok & (cnt <= 3) & (dnear >= 20) & (dnear <= 100), N_EMPTY),
                          ("lowinfo", ok & (cnt >= 20) & (cnt <= 60), N_LOWINFO)):
        got = []
        for i in rng.permutation(np.flatnonzero(mask)):
            if all(np.hypot(*(pts[i] - q)) >= SPACING_UM for q in chosen):
                chosen.append(pts[i])
                got.append(dict(c=pts[i].tolist()))
                if len(got) == k:
                    break
        lm[role] = got
    return lm, ext, big


def plan(src, lm, big, others, rng):
    """List of case specs for one sample."""
    specs = []

    def jit():
        r, t = JITTER_UM * np.sqrt(rng.uniform()), rng.uniform(0, 2 * np.pi)
        return np.array([r * np.cos(t), r * np.sin(t)])

    def add(lid, c, w, category, kind="identity", params=None, ref=None, **extra):
        specs.append(dict(code=secrets.token_hex(5), slide=src["slide"], sample=src["sample"],
                          landmark=lid, c=list(map(float, c)), w=list(map(float, w)),
                          category=category, kind=kind, params=params or {}, ref=ref, **extra))
        return specs[-1]["code"]

    def rdir():
        return str(rng.choice(list(C.DIRECTIONS)))

    gen = lm["general"]
    zero = {}
    for k, L in enumerate(gen):
        c = np.array(L["c"])
        w = c if k < N_LEGACY else c + jit()
        L["w"] = w
        zero[k] = add(f"g{k}", c, w, "legacy_zero" if k < N_LEGACY else "zero", legacy=k < N_LEGACY)
    for k in range(N_LEGACY):
        for m in (3, 8, 15):
            dr = rdir()
            add(f"g{k}", gen[k]["c"], gen[k]["w"], "legacy_translation", "translate",
                dict(d=C.vector(m, dr).tolist(), magnitude=m, direction=dr), ref=zero[k], legacy=True)
    jittered = list(range(N_LEGACY, len(gen)))
    grid = [(m, d) for m in C.MAGNITUDES for d in C.DIRECTIONS]
    order = [jittered[i % len(jittered)] for i in rng.permutation(len(grid) + 40)]
    it = iter(order)
    for m, dr in grid:
        k = next(it)
        add(f"g{k}", gen[k]["c"], gen[k]["w"], "translation", "translate",
            dict(d=C.vector(m, dr).tolist(), magnitude=m, direction=dr), ref=zero[k])
    geo = [("rotation", "rotate", dict(deg=float(a * rng.choice([-1, 1])))) for a in (5, 15, 30, 90, 180)]
    geo += [("scale", "scale", dict(s=s)) for s in (0.8, 0.9, 1.1, 1.25, 1.5)]
    geo += [("flip_x", "flip_x", {})] * 2 + [("flip_y", "flip_y", {})] * 2 + [("transpose", "transpose", {})] * 2
    geo += [("warp", "warp", dict(amp=a, wavelength=25.0, phase=rng.uniform(0, 2 * np.pi, 2).tolist()))
            for a in (2.0, 2.0, 6.0, 6.0)]
    # Mismatches: "shifted" = other window jittered independently; "aligned" = centre-preserving,
    # the other nucleus sits where the H&E landmark sits, defeating centre-based shortcuts.
    geo += [("partial", "identity", {})] * 3
    geo += [(f"mismatch_{w}_{a}", "identity", {}) for w in ("same", "cross") for a in ("shifted", "aligned")
            for _ in range(3)]
    geo += [("spatial_empty", "identity", {})] * 2
    for cat, kind, p in geo:
        k = next(it)
        extra = {}
        rel = np.array(gen[k]["w"]) - np.array(gen[k]["c"])
        off = (lambda: rel) if cat.endswith("aligned") else jit
        if cat == "partial" or cat.startswith("mismatch_same"):
            far = big[np.hypot(*(big - np.array(gen[k]["c"])).T) >= 300]
            o = far[rng.integers(len(far))]
            extra["other"] = dict(sample=src["sample"], slide=src["slide"], w=(o + off()).tolist())
            if cat == "partial":
                ax = int(rng.integers(2))
                side = 1 if gen[k]["c"][ax] <= gen[k]["w"][ax] else -1  # replace the half without c
                extra["partial"] = dict(axis=ax, side=side)
        if cat.startswith("mismatch_cross"):
            cands = [o for o in others if o["slide"] != src["slide"]]
            o = cands[rng.integers(len(cands))]
            extra["other"] = dict(sample=o["sample"], slide=o["slide"],
                                  w=(np.array(o["big"][rng.integers(len(o["big"]))]) + off()).tolist())
        add(f"g{k}", gen[k]["c"], gen[k]["w"], cat, kind, dict(p), ref=zero[k], **extra)
    for k, L in enumerate(lm["adjacent"]):
        w = np.array(L["c"]) + jit()
        z = add(f"a{k}", L["c"], w, "adjacent_zero")
        add(f"a{k}", L["c"], w, "adjacent", "translate", dict(d=L["nn"], magnitude=float(np.hypot(*L["nn"])),
            direction="to_neighbour"), ref=z)
    for k, L in enumerate(lm["dense"]):
        w = np.array(L["c"]) + jit()
        z = add(f"d{k}", L["c"], w, "dense_zero")
        for m in (3, 8):
            dr = rdir()
            add(f"d{k}", L["c"], w, "dense", "translate", dict(d=C.vector(m, dr).tolist(), magnitude=m, direction=dr), ref=z)
    degs = [("stain", s) for s in C.STAINS] + [("artifact", a) for a in C.ARTIFACTS] + [("sparse", f) for f in C.SPARSE]
    for k, ((fam, name), L) in enumerate(zip(degs, lm["degrade"])):
        w = np.array(L["c"]) + jit()
        tag = f"{fam}:{name}"
        ex = dict(degrade=dict(family=fam, name=name, seed=int(rng.integers(1 << 31))))
        z = add(f"x{k}", L["c"], w, tag + ":zero", **ex)
        for m in (3, 8):
            dr = rdir()
            add(f"x{k}", L["c"], w, tag, "translate", dict(d=C.vector(m, dr).tolist(), magnitude=m, direction=dr), ref=z, **ex)
    for k, L in enumerate(lm["empty"]):
        add(f"e{k}", L["c"], L["c"], "empty_window")
    for k, L in enumerate(lm["lowinfo"]):
        z = add(f"l{k}", L["c"], L["c"], "lowinfo_zero", lowinfo=True)
        dr = rdir()
        add(f"l{k}", L["c"], L["c"], "lowinfo", "translate", dict(d=C.vector(8, dr).tolist(), magnitude=8, direction=dr),
            ref=z, lowinfo=True)
    return specs


def classify(s):
    if s["category"] in ("empty_window", "spatial_empty"):
        return "no_signal"
    if s["category"].startswith("mismatch"):
        return "incorrect_clear"
    if s["category"] == "partial":
        return "partial"
    tm = s["truth_max_um"]
    eps = 1e-6  # float tolerance only: a 3 um diagonal evaluates to 3.0000000000000004
    degraded = bool(s.get("degrade") or s.get("lowinfo"))
    if tm <= 3 + eps:
        return "acceptable_degraded" if degraded else "acceptable_clean"
    return "incorrect_clear" if tm >= 8 - eps else "borderline"


def _window_points(xy, w, half):
    m = (np.abs(xy[:, 0] - w[0]) <= half) & (np.abs(xy[:, 1] - w[1]) <= half)
    return xy[m].astype(np.float64)


def spatial_points(s, xy, geoms, rng):
    w = np.array(s["w"])
    if s["category"] == "spatial_empty":
        return np.empty((0, 2))
    if s["category"].startswith("mismatch") or s["category"] == "partial":
        o = s["other"]
        oxy = geoms[o["sample"]] if o["sample"] != s["sample"] else xy
        other = _window_points(oxy, o["w"], C.HALF) - np.array(o["w"]) + w
        if s["category"] != "partial":
            return other
        own = _window_points(xy, w, C.HALF)
        ax, side = s["partial"]["axis"], s["partial"]["side"]
        keep = lambda P: (P[:, ax] - w[ax]) * side < 0  # noqa: E731  (side marks the replaced half)
        return np.concatenate([own[keep(own)], other[~keep(other)]])
    p = C.apply(s["kind"], s["params"], _window_points(xy, w, C.HALF + 40), w)
    p = p[(np.abs(p - w) <= C.HALF).all(1)]
    deg = s.get("degrade")
    if deg and deg["family"] == "sparse":
        p = p[np.random.default_rng(deg["seed"]).uniform(size=len(p)) < deg["name"]]
    if deg and deg["name"] == "spatial_noise":
        p = np.concatenate([p, w + np.random.default_rng(deg["seed"]).uniform(-C.HALF, C.HALF, (150, 2))])
    return p


def build_sample(args):
    src, others, seed = args
    rng = np.random.default_rng(seed)
    geom = lambda r: np.load(r["geometry"])  # noqa: E731
    with geom(src) as d:
        xy, cell = d["xy"], d["cell"]
    lm, ext, big = select(src, xy, cell, overlay_centres().get(src["sample"], np.empty((0, 2))), rng)
    specs = plan(src, lm, big, others, rng)
    geoms = {}
    for s in specs:
        o = s.get("other")
        if o and o["sample"] != src["sample"] and o["sample"] not in geoms:
            with geom(next(r for r in others if r["sample"] == o["sample"])) as d:
                geoms[o["sample"]] = d["xy"]
    boxes = {s["code"]: window_px(s["w"], PX) for s in specs}
    crops = crops_from_tiff(src["he"], boxes)
    left, right, key = [], [], []
    for s in specs:
        if s["kind"] != "identity" or s["category"] in ("zero", "legacy_zero") or s["category"].endswith("zero") \
                or s["category"] in ("empty_window",):
            d_c, d_max = C.truth(s["kind"], s["params"], s["c"], s["w"])
        else:
            d_c, d_max = np.array([np.nan, np.nan]), np.nan
        s["truth_dxdy_um"] = [float(v) for v in d_c]
        s["truth_max_um"] = float(d_max)
        s["render_offset_um"] = C.render_offset(s["w"], PX).tolist()
        s["class"] = classify(s)
        crop = crops[s["code"]]
        deg = s.get("degrade")
        if deg and deg["family"] in ("stain", "artifact") and deg["name"] != "spatial_noise":
            crop = C.degrade(crop, deg["name"], np.random.default_rng(deg["seed"]))
        pts = spatial_points(s, xy, geoms, rng)
        s["n_points"] = int(len(pts))
        L, R, upp = panels.interiors(panels.figure(crop, pts if len(pts) else np.empty((0, 2)), s["w"], PX))
        left.append(L)
        right.append(R)
        key.append(s)
    tmp = OUT / "tmp" / f"{src['slide']}_{src['sample']}.npz"
    np.savez(tmp, codes=np.array([s["code"] for s in key]), left=np.stack(left), right=np.stack(right))
    return dict(tmp=str(tmp), key=key, um_per_pixel=float(upp), extent_um=ext.tolist(),
                n_landmarks={r: len(v) for r, v in lm.items()})


def reclassify():
    """Re-apply ``classify`` to the built key (before any scoring) and refresh BUILD.json counts."""
    from collections import Counter
    kf = OUT / "key_private.json"
    key = json.loads(kf.read_text())
    changed = 0
    for s in key["cases"]:
        c = classify(s)
        changed += c != s["class"]
        s["class"] = c
    kf.write_text(json.dumps(key, indent=0))
    rec = json.loads((HERE / "BUILD.json").read_text())
    rec["key_sha256"] = hashlib.sha256(kf.read_bytes()).hexdigest()
    rec["by_class"] = dict(Counter(s["class"] for s in key["cases"]))
    rec["reclassified"] = dict(changed=int(changed), reason="float tolerance at the 3/8 um class bounds; before scoring")
    (HERE / "BUILD.json").write_text(json.dumps(rec, indent=1) + "\n")
    return changed


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--reclassify", action="store_true")
    a = p.parse_args(argv)
    if a.reclassify:
        print(json.dumps(dict(changed=reclassify())))
        return
    crit = check_frozen()
    if (OUT / "key_private.json").exists():
        raise FileExistsError("challenge already built; keep the frozen set")
    sources = json.loads((OUT / "sources.json").read_text())
    (OUT / "tmp").mkdir(parents=True, exist_ok=True)
    others = []
    rng = np.random.default_rng(SEED)
    for src in sources:  # candidate centres for cross-slide mismatches (seeded, any cell)
        with np.load(src["geometry"]) as d:
            cen, n = centroids(d["xy"], d["cell"])
        ext = extent_um(src["he"])
        ok = cen[(n >= MIN_TX) & ((cen >= EDGE_UM) & (cen <= ext - EDGE_UM)).all(1)]
        others.append(dict(src, big=ok[rng.choice(len(ok), min(200, len(ok)), replace=False)].tolist()))
    seeds = rng.integers(1 << 31, size=len(sources))
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(build_sample, [(s, others, int(z)) for s, z in zip(sources, seeds)]))
    upp = {r["um_per_pixel"] for r in res}
    assert len(upp) == 1
    codes, left, right, key = [], [], [], []
    for r in res:
        with np.load(r["tmp"]) as d:
            codes += list(d["codes"])
            left.append(d["left"])
            right.append(d["right"])
        key += r["key"]
    left, right = np.concatenate(left), np.concatenate(right)
    perm = np.random.default_rng(SEED + 1).permutation(len(codes))
    bdir = OUT / "blinded"
    bdir.mkdir(exist_ok=True)
    shards = []
    for j, s in enumerate(range(0, len(perm), SHARD)):
        idx = perm[s:s + SHARD]
        f = bdir / f"shard_{j:02d}.npz"
        np.savez_compressed(f, codes=np.array([codes[i] for i in idx]), left=left[idx], right=right[idx])
        shards.append(dict(file=f.name, n=int(len(idx)), sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    man = dict(um_per_pixel=upp.pop(), n_cases=len(codes), panel_shape=list(left.shape[1:]), shards=shards,
               note="Blinded. Truth lives only in key_private.json.")
    (bdir / "manifest.json").write_text(json.dumps(man, indent=1))
    kf = OUT / "key_private.json"
    kf.write_text(json.dumps(dict(criteria_sha256=crit, sources=[{k: v for k, v in s.items() if k != "big"}
                  for s in others], samples={r["key"][0]["sample"]: dict(extent_um=r["extent_um"],
                  n_landmarks=r["n_landmarks"]) for r in res}, cases=key), indent=0))
    for r in res:
        Path(r["tmp"]).unlink()
    from collections import Counter
    receipt = dict(criteria_sha256=crit, n_cases=len(key), um_per_pixel=man["um_per_pixel"],
                   panel_shape=man["panel_shape"], key_sha256=hashlib.sha256(kf.read_bytes()).hexdigest(),
                   manifest_sha256=hashlib.sha256((bdir / "manifest.json").read_bytes()).hexdigest(),
                   by_class=dict(Counter(s["class"] for s in key)),
                   by_slide=dict(Counter(s["slide"] for s in key)),
                   by_category=dict(sorted(Counter(s["category"].split(":zero")[0] for s in key).items())),
                   sources=[dict(slide=s["slide"], n_nuclear=s["n_nuclear"],
                                 geometry_sha256=s["geometry_sha256"]) for s in others])
    (HERE / "BUILD.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: receipt[k] for k in ("n_cases", "by_class", "by_slide")}))


if __name__ == "__main__":
    main()

