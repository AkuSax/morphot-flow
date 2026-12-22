"""New sections (W2) -> the HEST layout, then the unchanged prep.py.

python newsec.py tx ID        transcripts in one table, nuclei positions
python newsec.py align ID     H&E as a tiled image and the map from Xenium um to its pixels
python newsec.py prep ID OUT  he_x, he_y for every transcript, then prep.main exactly as for HEST
python newsec.py test ID      hide a published alignment, find it again, report the distance
python newsec.py verify ID    windows that the fit did not use, measured against the map that will cut the crops

Published alignments are used where they exist. Otherwise nuclei positions are matched to the haematoxylin image:
a search over rotation, mirror and scale at 20 um, then block matching from 8 to 2 um and one affine map.
"""
import gzip
import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "/tmp")
M = {m["id"]: m for m in json.loads(Path("/tmp/manifest.json").read_text())}
N, PX = Path("/raw/new"), 0.2125                          # PX: um per pixel of Xenium images
HEMA = np.array([0.65, 0.70, 0.29], np.float32)
LUT = -np.log((np.arange(256, dtype=np.float32) + 1) / 256)


def src(u):
    from fetch import D, name
    p = D / name(u)
    if not p.exists():
        raise SystemExit(f"missing {p}")
    if p.suffix == ".gz":
        q = p.with_suffix("")
        if not q.exists():
            t = q.with_name(q.name + f".{sys.argv[2]}")
            with gzip.open(p, "rb") as a, open(t, "wb") as b:
                shutil.copyfileobj(a, b, 16 << 20)
            t.rename(q)
        return q
    return p


def tx(i):
    import polars as pl
    (N / i).mkdir(parents=True, exist_ok=True)
    p = src(M[i]["tx"])
    cols = ["cell_id", "feature_name", "overlaps_nucleus", "qv", "x_location", "y_location"]
    if p.name.endswith(".zarr.zip"):
        t = from_zarr(p)
    else:
        t = pl.scan_parquet(p) if p.suffix == ".parquet" else pl.scan_csv(p, schema_overrides={"cell_id": pl.String})
    b = {k: v for k, v in t.collect_schema().items()}
    text = lambda k: (pl.col(k).cast(pl.String) if b[k] != pl.Binary else pl.col(k).cast(pl.String)).alias(k)
    t = t.select(text("cell_id"), text("feature_name"), pl.col("overlaps_nucleus").cast(pl.Int8), pl.col("qv").cast(pl.Float32),
                 pl.col("x_location").cast(pl.Float32), pl.col("y_location").cast(pl.Float32)).select(cols)
    t.collect(engine="streaming").write_parquet(N / i / "tx.parquet")
    t = pl.scan_parquet(N / i / "tx.parquet").filter((pl.col("overlaps_nucleus") == 1) & (pl.col("qv") >= 20) & ~pl.col("cell_id").is_in(["UNASSIGNED", "-1", "0"]))
    c = t.group_by("cell_id").agg(pl.len().alias("n"), pl.col("x_location").mean(), pl.col("y_location").mean()).filter(pl.col("n") >= 8).collect(engine="streaming")
    um = c.select("x_location", "y_location").to_numpy()
    np.save(N / i / "nuclei.npy", um)
    print(i, "nuclei", len(um), "extent um", np.ptp(um, 0).round(), flush=True)


def from_zarr(p):
    """Transcript zarr of Xenium Explorer: chunks at full resolution are under grids/0."""
    import polars as pl
    import zarr
    g = zarr.open(zarr.storage.ZipStore(p, mode="r"), mode="r")
    names = np.array(g.attrs["gene_names"])
    out = []
    for k in g["grids"]["0"]:
        o = g["grids"]["0"][k]
        a = {q: o[q][:] for q in ("location", "gene_identity", "quality_score", "cell_id", "overlaps_nucleus", "valid")}
        w = a["valid"].reshape(-1) > 0
        gi, cid = a["gene_identity"].reshape(len(w), -1)[:, 0], a["cell_id"].reshape(len(w), -1)
        w &= gi < len(names)
        cell = np.char.add(np.char.add(cid[w, 0].astype(str), "-"), cid[w, -1].astype(str))
        cell[(cid[w, 0] == 0) | (cid[w, 0] == 0xFFFFFFFF)] = "UNASSIGNED"
        out.append(pl.DataFrame(dict(cell_id=cell, feature_name=names[gi[w]], overlaps_nucleus=a["overlaps_nucleus"].reshape(-1)[w].astype(np.int8),
                                     qv=a["quality_score"].reshape(-1)[w].astype(np.float32), x_location=a["location"][w, 0].astype(np.float32),
                                     y_location=a["location"][w, 1].astype(np.float32))))
    return pl.concat(out).lazy()


def image(i):
    """A path openslide can read. Plain TIFFs are rewritten once as tiles, without loss."""
    p = src(M[i]["he"])
    if p.suffix == ".ndpi":
        return p
    q = N / "img" / (p.name.split(".")[0] + ".tif")
    if not q.exists():
        import tifffile
        q.parent.mkdir(parents=True, exist_ok=True)
        a = tifffile.imread(p, series=0, level=0)
        a = np.moveaxis(a, 0, -1) if a.shape[0] in (3, 4) else a
        t = q.with_name(f"{q.name}.{sys.argv[2]}")
        tifffile.imwrite(t, a[..., :3], tile=(512, 512), photometric="rgb", compression="deflate", bigtiff=True, maxworkers=16)
        t.rename(q)
    return q


def low(path, step):
    """Mean RGB of step x step pixel blocks."""
    import openslide
    from concurrent.futures import ThreadPoolExecutor
    s = openslide.OpenSlide(str(path))
    W, H = s.dimensions
    lv = max((k for k in range(s.level_count) if s.level_downsamples[k] <= step + .01), key=lambda k: s.level_downsamples[k])
    d = s.level_downsamples[lv]
    w, h = W // step, H // step
    out, B = np.zeros((h, w, 3), np.float32), max(1, 2048 // step)

    def row(y):
        import cv2
        z = openslide.OpenSlide(str(path))
        for x in range(0, w, B):
            n, m = min(B, w - x), min(B, h - y)
            a = np.asarray(z.read_region((x * step, y * step), lv, (int(round(n * step / d)), int(round(m * step / d)))))
            rgb = np.where(a[..., 3:] > 0, a[..., :3], 255).astype(np.uint8)
            out[y:y + m, x:x + n] = cv2.resize(rgb, (n, m), interpolation=cv2.INTER_AREA)
    with ThreadPoolExecutor(16) as ex:
        list(ex.map(row, range(0, h, B)))
    return out


def hema(rgb):
    black = rgb.max(-1) < 12
    od = np.where(black[..., None], 0, -np.log((np.clip(rgb, 0, 255) + 1) / 256))
    return np.clip(od @ HEMA, 0, 3).astype(np.float32)


def nuclei_map(um, lo, shape, res, sigma):
    from scipy.ndimage import gaussian_filter
    k = ((um - lo) / res).astype(int)
    ok = (k >= 0).all(1) & (k[:, 0] < shape[1]) & (k[:, 1] < shape[0])
    m = np.zeros(shape, np.float32)
    np.add.at(m, (k[ok, 1], k[ok, 0]), 1)
    return gaussian_filter(m, sigma)


def rot(a, flip):
    c, s = np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))
    return np.array([[c, -s], [s, c]]) @ np.diag([1, -1 if flip else 1])


def search(um, path, mpps):
    """Best similarity transform. Scores are normalised cross-correlations of nuclei density and haematoxylin."""
    import cv2
    from scipy.ndimage import gaussian_filter
    best = []
    mid = um.mean(0)
    for mpp in mpps:
        step = max(1, int(round(20 / mpp)))
        res = step * mpp
        h = gaussian_filter(hema(low(path, step)), 1)

        def score(a, f, g=1.0):
            q = (um - mid) @ rot(a, f).T * g
            lo = q.min(0) - 2 * res
            t = nuclei_map(q, lo, tuple(int(v) for v in np.ceil((q.max(0) - lo) / res + 3)[::-1]), res, 1)
            pad = [max(0, (t.shape[k] - h.shape[k]) // 2 + t.shape[k] // 4 + 1) for k in (0, 1)]
            H = np.pad(h, [(pad[0],) * 2, (pad[1],) * 2])
            c = cv2.matchTemplate(H, np.sqrt(t), cv2.TM_CCOEFF_NORMED)
            c = np.where(np.abs(c) < .999, c, -1)       # OpenCV gives 1 where the image is blank
            y, x = np.unravel_index(c.argmax(), c.shape)
            return float(c.max()), a, f, g, mpp, ((np.array([x - pad[1], y - pad[0]]) * res - lo) / mpp).tolist()
        r = sorted((score(a, f) for f in (0, 1) for a in range(0, 360, 8)), reverse=True)[:4]
        for s in r:
            best += [score(s[1] + d, s[2], g) for d in range(-6, 7, 2) for g in (.98, 1, 1.02)]
        top = max(best)
        if top[4] == mpp:                               # 2 degrees are 100 um at 3 mm: go down to a quarter
            for da, dg in ((.5, .005), (.25, .0025)):
                top = max(best)
                best += [score(top[1] + da * a, top[2], top[3] + dg * b) for a in range(-3, 4) for b in range(-3, 4)]
    best.sort(reverse=True)
    out = []
    for c, a, f, g, mpp, shift in best:
        if all(abs((o[1] - a + 180) % 360 - 180) > 10 or o[2] != f or o[4] != mpp for o in out):
            out.append((c, a, f, g, mpp, shift))
    maps = []
    for c, a, f, g, mpp, shift in out[:8]:
        A = rot(a, f) * g / mpp
        maps.append((c, np.c_[A, np.array(shift) - A @ mid]))
    return maps


def register(um, path, mpps):
    """Refine the best starts and keep the one whose blocks agree most often."""
    best = None
    for c, T0 in search(um, path, mpps):
        T, ev = refine(um, path, T0)
        if best is None or ev["agree"] * ev["blocks"] > best[1]["agree"] * best[1]["blocks"]:
            best = T, dict(ev, coarse=c, moved=spread(T0, T, um))
        if best[1]["agree"] > .8:
            break
    return best


def refine(um, path, T, levels=((8, 800, 240, 25), (4, 600, 60, 10), (2, 400, 24, 4), (2, 400, 12, 3))):
    """Match square blocks of nuclei to the haematoxylin image, then fit one affine map through the blocks that agree.

    Levels: um per pixel, block side, search radius and agreement threshold in um. Returns the map and its evidence.
    """
    import cv2
    from scipy.ndimage import gaussian_filter
    mpp0 = 1 / np.sqrt(abs(np.linalg.det(T[:, :2])))
    ev, cache = dict(blocks=0, agree=0.0, error=None), {}
    for res, side, reach, tol in levels:
        step = max(1, int(round(res / mpp0)))
        if step not in cache:
            h = hema(low(path, step))
            cache = {step: gaussian_filter(h, 1) - gaussian_filter(h, 40 / res)}         # nuclei, not regional colour
        lo = um.min(0) - reach - side / 2
        shape = tuple(int(v) for v in np.ceil((um.max(0) + reach + side / 2 - lo) / res)[::-1])
        # the image seen in Xenium coordinates under the present map
        A = T[:, :2] * res / step
        W = np.c_[A, (T[:, :2] @ (lo + res / 2) + T[:, 2]) / step - 0.5]
        h = cv2.warpAffine(cache[step], W, shape[::-1], flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP, borderMode=cv2.BORDER_REPLICATE)
        t = np.sqrt(nuclei_map(um, lo, shape, res, max(1, 2.5 / res)))
        k, r = int(side / res), int(reach / res)
        src_, dst = [], []
        cell = ((um - lo) / side * 2).astype(int)                                       # block centres every half block
        for cx, cy in {tuple(c) for c in cell}:
            x0, y0 = int(cx * k / 2), int(cy * k / 2)
            y1, x1 = y0 + k, x0 + k
            if x0 < r or y0 < r or y1 + r > shape[0] or x1 + r > shape[1]:
                continue
            u = t[y0:y1, x0:x1]
            if (u > 0).mean() < .02 or u.std() == 0 or h[y0:y1, x0:x1].std() < 1e-4:
                continue
            c = cv2.matchTemplate(h[y0 - r:y1 + r, x0 - r:x1 + r], u, cv2.TM_CCOEFF_NORMED)
            y, x = np.unravel_index(c.argmax(), c.shape)
            if c[y, x] < .1 or x in (0, 2 * r) or y in (0, 2 * r):
                continue
            q = lambda v, j: 0.0 if not 0 < j < len(v) - 1 else 0.5 * (v[j - 1] - v[j + 1]) / (v[j - 1] - 2 * v[j] + v[j + 1] - 1e-12)
            m = np.array([x0, y0]) * res + lo + side / 2
            src_.append(m)
            dst.append(m + (np.array([x + q(c[y], x), y + q(c[:, x], y)]) - r) * res)
        if len(src_) < 8:
            return T, dict(ev, blocks=len(src_), failed=res)
        a, b = np.array(src_), np.array(dst)
        cv2.setRNGSeed(0)
        M_, ok = cv2.estimateAffine2D(a, b, method=cv2.RANSAC, ransacReprojThreshold=tol, maxIters=20000, confidence=.9999, refineIters=50)
        if M_ is None or ok.sum() < 6:
            return T, dict(ev, blocks=len(src_), failed=res)
        ok = ok.ravel() > 0
        e = np.linalg.norm(a @ M_[:, :2].T + M_[:, 2] - b, axis=1)
        T = np.c_[T[:, :2] @ M_[:, :2], T[:, :2] @ M_[:, 2] + T[:, 2]]
        ev = dict(blocks=len(a), agree=float(ok.mean()), error=float(np.median(e)))
    return T, ev


def published(i):
    m = M[i]
    X = np.vstack([np.loadtxt(src(m["align"]), delimiter=",").reshape(-1, 3)])[:3]
    X = np.vstack([X, [0, 0, 1]])[:3]
    I = np.linalg.inv(X)                                                              # Xenium pixel -> image pixel
    return np.c_[I[:2, :2] / PX, I[:2, 2]]


def guess_mpp(i, path):
    import openslide
    v = M[i].get("mpp") or openslide.OpenSlide(str(path)).properties.get("openslide.mpp-x")
    return v if isinstance(v, list) else [float(v)] if v else [0.2125, 0.25, 0.35, 0.5, 0.75]


def spread(T, U, um):
    """Median distance in um between two maps over the nuclei."""
    mpp = 1 / np.sqrt(abs(np.linalg.det(T[:, :2])))
    p = um[:: max(1, len(um) // 5000)]
    return float(np.median(np.linalg.norm(p @ T[:, :2].T + T[:, 2] - p @ U[:, :2].T - U[:, 2], axis=1)) * mpp)


def align(i):
    um, path = np.load(N / i / "nuclei.npy"), image(i)
    out = dict(id=i, image=str(path))
    if M[i]["align"] != "auto":
        T, out["how"] = published(i), "published"
    else:
        T, ev = register(um, path, guess_mpp(i, path))
        out.update(how="auto", **ev)
    out.update(T=T.tolist(), mpp=float(1 / np.sqrt(abs(np.linalg.det(T[:, :2])))))
    (N / i / "align.json").write_text(json.dumps(out))
    print({k: round(v, 3) if isinstance(v, float) else v for k, v in out.items() if k not in ("T", "image")}, flush=True)


def verify(i, side=300, reach=20, res=2):
    """Displacement of the image against the final map in separate windows, for published and automatic maps alike. No refit.

    A window is attempted if it holds at least 20 nuclei. It is matched if the best correlation is at least 0.1 and inside the search square.
    """
    import cv2
    from scipy.ndimage import gaussian_filter
    a = json.loads((N / i / "align.json").read_text())
    T, um = np.array(a["T"]), np.load(N / i / "nuclei.npy")
    step = max(1, int(round(res / a["mpp"])))
    h = hema(low(a["image"], step))
    h = gaussian_filter(h, 1) - gaussian_filter(h, 40 / res)
    lo = um.min(0) - reach - side * 0.37                                                   # another grid than the fit
    shape = tuple(int(v) for v in np.ceil((um.max(0) + reach + side - lo) / res)[::-1])
    W = np.c_[T[:, :2] * res / step, (T[:, :2] @ (lo + res / 2) + T[:, 2]) / step - 0.5]
    h = cv2.warpAffine(h, W, shape[::-1], flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP, borderMode=cv2.BORDER_REPLICATE)
    t = np.sqrt(nuclei_map(um, lo, shape, res, 1.25))
    k, r = side // res, reach // res
    cell, count = np.unique(((um - lo) / side).astype(int), axis=0, return_counts=True)
    rows = []
    for (cx, cy), n in zip(cell, count):
        x0, y0 = cx * k, cy * k
        if n < 20 or x0 < r or y0 < r or y0 + k + r > shape[0] or x0 + k + r > shape[1]:
            continue
        c = cv2.matchTemplate(h[y0 - r:y0 + k + r, x0 - r:x0 + k + r], t[y0:y0 + k, x0:x0 + k], cv2.TM_CCOEFF_NORMED)
        y, x = np.unravel_index(c.argmax(), c.shape)
        ok = bool(c[y, x] >= .1 and 0 < x < 2 * r and 0 < y < 2 * r)
        rows.append((ok, float(np.hypot(x - r, y - r) * res), float(c[y, x])))
    d = np.array([v[1] for v in rows if v[0]])
    out = dict(id=i, attempted=len(rows), matched=len(d), within_3um=float((d <= 3).mean()) if len(d) else 0.0,
               median_um=float(np.median(d)) if len(d) else None, score=float(np.median([v[2] for v in rows])) if rows else None)
    (N / i / "verify.json").write_text(json.dumps(out))
    print("VERIFY", json.dumps(out), flush=True)


def test(i):
    um, path, P = np.load(N / i / "nuclei.npy"), image(i), published(i)
    mpp = float(1 / np.sqrt(abs(np.linalg.det(P[:, :2]))))
    T, ev = register(um, path, [mpp])
    print("TEST", i, "um from the published map", round(spread(P, T, um), 2), ev, flush=True)


def prep_one(i, out):
    import polars as pl
    import prep
    if (Path(out) / f"{i}.done").exists():
        return
    a, m = json.loads((N / i / "align.json").read_text()), M[i]
    T, d = np.array(a["T"]), N / i
    x, y = pl.col("x_location"), pl.col("y_location")
    t = pl.scan_parquet(d / "tx.parquet").with_columns((x * T[0, 0] + y * T[0, 1] + T[0, 2]).alias("he_x"), (x * T[1, 0] + y * T[1, 1] + T[1, 2]).alias("he_y"))
    t.collect(engine="streaming").write_parquet(d / "he.parquet")
    link = d / ("wsi" + Path(a["image"]).suffix)
    link.unlink(missing_ok=True)
    link.symlink_to(a["image"])
    (d / "meta.json").write_text(json.dumps(dict(dataset_title=m["study"], patient=m["donor"], organ=m["organ"], disease_state=m["disease"],
                                                 pixel_size_um_estimated=a["mpp"], panel_name=m["note"])))
    prep.fetch = lambda i, raw: [d / "meta.json", d / "he.parquet", link]
    prep.main(i, out, N)


if __name__ == "__main__":
    dict(tx=tx, align=align, test=test, verify=verify, prep=prep_one)[sys.argv[1]](*sys.argv[2:])
