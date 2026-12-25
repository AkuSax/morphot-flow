"""Spots of one section: regular 100 um lattice in H&E pixels, 112 um patches at 0.50 um/px, H&E nuclear density, full-panel counts.

python vm_build.py ID [ID ...]      writes /ssd/p1/spots/ID.npz, ID.counts.npz, ID.json and /ssd/p1/patches/ID.npy

The lattice is anchored at pixel (0, 0) of the H&E image; a spot is kept if its patch lies in the image, at least half of its 14 x 14 blocks are
coloured after the glass is set to white (max - min channel > 15, the rule of vm/grid.py) and its 100 um square lies inside the assay rectangle. The rectangle is the only thing taken
from the transcript table: its outer limits say where the instrument looked. No count, cell or gene decides whether a spot is used.
Transcripts: every gene transcript with Q >= 20, inside or outside cells. Controls are removed by the rule of vm/prep.py.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

R, STORED, OUT = Path("/ssd/raw"), Path("/ssd/stored"), Path("/ssd/p1")
PATCH, STEP, SIDE = 112.0, 100.0, 224
NOT_GENE = r"(?i)^(negcontrol|unassigned|blank|antisense|deprecated|intergenic|bms_)|control"
HED = np.array([[.65, .70, .29], [.07, .99, .11], [.27, .57, .78]])            # Ruifrok and Johnston
INV = np.linalg.inv(HED / np.linalg.norm(HED, axis=1, keepdims=True)).astype(np.float32)
_s = {}


def slide(p):
    import openslide
    if p not in _s:
        _s[p] = openslide.OpenSlide(p)
    return _s[p]


def patch(p, x, y, w):
    """Square of w pixels around (x, y), white outside, resampled to 224 x 224 by area."""
    import cv2
    n = int(round(w))
    a = np.asarray(slide(p).read_region((int(round(x - w / 2)), int(round(y - w / 2))), 0, (n, n)))
    rgb = np.where(a[..., 3:] > 0, a[..., :3], 255).astype(np.uint8)
    return rgb if n == SIDE else cv2.resize(rgb, (SIDE, SIDE), interpolation=cv2.INTER_AREA if n > SIDE else cv2.INTER_LINEAR)


def white_point(p):
    """Colour of empty glass, from the image alone: the median colour of the brightest 2% of 32 x 32 pixel blocks at 4,000 random places of the slide.
    Pure white or black blocks are padding. Some scanners give beige glass, which the colour rule and the stain model would take for tissue."""
    s = slide(p)
    W, H = s.dimensions
    r, b = np.random.default_rng(0), []
    for x, y in zip(r.integers(0, W - 64, 4000), r.integers(0, H - 64, 4000)):
        a = np.asarray(s.read_region((int(x), int(y)), 0, (32, 32)))
        if a[..., 3].min() > 0:
            b.append(a[..., :3].reshape(-1, 3).mean(0))
    return glass_reference(b)


def glass_reference(samples):
    b = np.asarray(samples, float).reshape(-1, 3)
    b = b[(b.min(1) < 254.5) & (b.max(1) > 12)]
    if len(b) < 50:
        raise ValueError("insufficient non-padding blocks for upper 2 percent")
    white = np.median(b[b.sum(1) >= np.quantile(b.sum(1), .98)], 0)
    if white.min() < 100:
        raise ValueError("no plausible bright glass reference")
    return white


def balance(rgb, white):
    """Glass becomes white. For the mask and the stain only; the encoder gets the original pixels."""
    return np.clip(rgb.astype(np.float32) * (255 / np.asarray(white, np.float32)), 0, 255)


def tissue(rgb):
    q = rgb.astype(np.float32).reshape(14, 16, 14, 16, 3).mean((1, 3))
    return float((np.ptp(q, -1) > 15).mean())


def row(a):
    p, xs, y, w, white = a
    out = [(x, r, t) for x in xs for r in [patch(p, x, y, w)] for t in [tissue(balance(r, white))] if t >= .5]
    return y, [o[0] for o in out], np.array([o[2] for o in out], np.float32), np.stack([o[1] for o in out]) if out else np.zeros((0, SIDE, SIDE, 3), np.uint8)


def hematoxylin(rgb):
    import cv2
    od = -np.log((rgb.astype(np.float32) + 1) / 256)
    return cv2.GaussianBlur(np.clip(od @ INV[:, 0], 0, 4), (0, 0), 1.0)


def otsu(v):
    h, e = np.histogram(v, 256)
    c, m = np.cumsum(h), np.cumsum(h * (e[1:] + e[:-1]) / 2)
    b = (m[-1] * c / c[-1] - m) ** 2 / np.maximum(c * (c[-1] - c), 1)
    return float(e[1 + int(b.argmax())])


def density(a):
    """Nuclear pixel fraction, nuclei (maxima of the smoothed stain at least 3 um apart) and mean stain. Input: the image and one threshold per section."""
    import cv2
    f, lo, hi, cut, white = a
    P = np.load(f, mmap_mode="r")[lo:hi]
    out = np.empty((len(P), 3), np.float32)
    for k, r in enumerate(P):
        h = hematoxylin(balance(r, white))
        g = cv2.GaussianBlur(h, (0, 0), 3.0)
        top = (g >= cv2.dilate(g, np.ones((13, 13), np.uint8)) - 1e-7) & (g > cut)
        out[k] = (h > cut).mean(), cv2.connectedComponents(top.astype(np.uint8))[0] - 1, h.mean()
    return out


def nuclear_density(f, n, ex, white):
    P = np.load(f, mmap_mode="r")
    pick = np.sort(np.random.default_rng(0).permutation(n)[:400])
    cut = otsu(np.concatenate([hematoxylin(balance(P[k], white))[::4, ::4].ravel() for k in pick]))
    return cut, np.concatenate(list(ex.map(density, [(f, lo, min(lo + 200, n), cut, white) for lo in range(0, n, 200)])))


def section(i):
    import polars as pl
    from scipy import sparse
    t0 = time.time()
    a = json.loads((STORED / f"align/{i}.align.json").read_text())
    T, px, img = np.array(a["T"]), float(a["mpp"]), str(R / a["image"][5:])
    src = R / f"new/{i}/tx.parquet"
    q = pl.scan_parquet(src)
    q = q.select(pl.col("cell_id").cast(pl.String), pl.col("feature_name").cast(pl.String), pl.col("overlaps_nucleus").cast(pl.Int8), pl.col("qv").cast(pl.Float32),
                 pl.col("x_location").cast(pl.Float64).alias("x"), pl.col("y_location").cast(pl.Float64).alias("y"))
    b = q.select(pl.col("x").min().alias("a"), pl.col("x").max().alias("b"), pl.col("y").min().alias("c"), pl.col("y").max().alias("d"), pl.len().alias("n")).collect(engine="streaming").row(0)
    lo, hi = np.array([b[0], b[2]]), np.array([b[1], b[3]])

    W, H = slide(img).dimensions
    s, w = STEP / px, PATCH / px
    kx, ky = np.arange(int(np.ceil(w / 2 / s - .5)), int((W - w / 2) / s - .5) + 1), np.arange(int(np.ceil(w / 2 / s - .5)), int((H - w / 2) / s - .5) + 1)
    gx, gy = np.meshgrid(kx, ky)
    A = np.linalg.inv(np.vstack([T, [0, 0, 1]]))
    ok = np.ones(gx.shape, bool)
    for dx in (0, 1):
        for dy in (0, 1):
            u = np.stack([(gx + dx) * s, (gy + dy) * s], -1) @ A[:2, :2].T + A[:2, 2]
            ok &= ((u >= lo) & (u <= hi)).all(-1)
    white = white_point(img)
    jobs = [(img, (gx[k][ok[k]] + .5) * s, (ky[k] + .5) * s, w, white) for k in range(len(ky)) if ok[k].any()]
    (OUT / "patches").mkdir(parents=True, exist_ok=True), (OUT / "spots").mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(os.cpu_count(), mp_context=get_context("spawn")) as ex:
        res = list(ex.map(row, jobs, chunksize=1))
        he = np.array([(x, y) for y, xs, _, _ in res for x in xs])
        frac = np.concatenate([r[2] for r in res])
        f = str(OUT / f"patches/{i}.npy")
        np.save(f, np.concatenate([r[3] for r in res]))
        del res
        t1 = time.time()
        cut, dens = nuclear_density(f, len(he), ex, white)
    t2 = time.time()
    ij = np.floor(he / s).astype(np.int64)
    key = pl.DataFrame(dict(cx=ij[:, 0], cy=ij[:, 1], spot=np.arange(len(ij)))).lazy()

    hx, hy = pl.col("x") * T[0, 0] + pl.col("y") * T[0, 1] + T[0, 2], pl.col("x") * T[1, 0] + pl.col("y") * T[1, 1] + T[1, 2]
    at = lambda e: (e / s).floor().cast(pl.Int64)
    g = q.filter((pl.col("qv") >= 20) & ~pl.col("feature_name").str.contains(NOT_GENE))
    genes = np.array(sorted(g.select(pl.col("feature_name").unique()).collect(engine="streaming")["feature_name"].to_list()))
    c = g.select(at(hx).alias("cx"), at(hy).alias("cy"), "feature_name").group_by("cx", "cy", "feature_name").agg(pl.len().alias("n")).join(key, on=["cx", "cy"]).collect(engine="streaming")
    X = sparse.csr_matrix((c["n"].to_numpy().astype(np.int32), (c["spot"].to_numpy(), np.searchsorted(genes, c["feature_name"].to_numpy().astype(str)))), (len(he), len(genes)))
    X.sort_indices()
    # segmented cells by the mean position of their transcripts; "eligible" repeats the historical filter (20 transcripts, 8 in the nucleus)
    nuc = pl.col("overlaps_nucleus") == 1
    cc = (g.filter(pl.col("cell_id").is_not_null() & ~pl.col("cell_id").is_in(["UNASSIGNED", "-1", "0"])).group_by("cell_id")
          .agg(pl.len().alias("n"), nuc.sum().alias("nuc"), pl.col("x").mean(), pl.col("y").mean())
          .select(at(hx).alias("cx"), at(hy).alias("cy"), ((pl.col("n") >= 20) & (pl.col("nuc") >= 8)).alias("e")).group_by("cx", "cy")
          .agg(pl.len().alias("cells"), pl.col("e").sum().alias("eligible")).join(key, on=["cx", "cy"]).collect(engine="streaming"))
    cells, elig = np.zeros(len(he), np.int32), np.zeros(len(he), np.int32)
    cells[cc["spot"].to_numpy()], elig[cc["spot"].to_numpy()] = cc["cells"].to_numpy(), cc["eligible"].to_numpy()
    sparse.save_npz(OUT / f"spots/{i}.counts.npz", X)
    np.savez(OUT / f"spots/{i}.npz", he=he, um=he * px, grid=ij, tissue=frac, nuc_frac=dens[:, 0], nuc_count=dens[:, 1], h_mean=dens[:, 2], n_cells=cells, n_eligible=elig,
             total=np.asarray(X.sum(1)).ravel().astype(np.int64), genes=genes)
    tot = np.asarray(X.sum(1)).ravel()
    m = dict(id=i, spots=len(he), lattice_in_assay=int(ok.sum()), genes=len(genes), px=px, patch_px=w, h_threshold=cut, white_point=[round(float(v), 1) for v in white], transcripts_all=int(b[4]), transcripts_in_spots=int(tot.sum()),
             zero_total=float((tot == 0).mean()), median_total=float(np.median(tot)), median_cells=float(np.median(cells)),
             corr_nucfrac_cells=float(np.corrcoef(dens[:, 0], np.log1p(cells))[0, 1]), corr_nuccount_cells=float(np.corrcoef(np.log1p(dens[:, 1]), np.log1p(cells))[0, 1]),
             corr_nucfrac_total=float(np.corrcoef(dens[:, 0], np.log1p(tot))[0, 1]), seconds=dict(patches=round(t1 - t0), density=round(t2 - t1), counts=round(time.time() - t2)))
    # registration check: the stain map against the cell map displaced by whole spots
    look = {tuple(k): j for j, k in enumerate(ij.tolist())}
    sh = {}
    for dx in (-2, -1, 0, 1, 2):
        for dy in (-2, -1, 0, 1, 2):
            pr = np.array([(j, look[k[0] + dx, k[1] + dy]) for k, j in look.items() if (k[0] + dx, k[1] + dy) in look])
            sh[f"{dx},{dy}"] = float(np.corrcoef(dens[pr[:, 0], 0], np.log1p(cells[pr[:, 1]]))[0, 1])
    m["shift_corr"], m["shift_best"] = sh, max(sh, key=sh.get)
    (OUT / f"spots/{i}.json").write_text(json.dumps(m))
    print({k: v for k, v in m.items() if k != "shift_corr"}, flush=True)


if __name__ == "__main__":
    for i in sys.argv[1:]:
        if not (OUT / f"spots/{i}.json").exists():
            section(i)
