"""CPU stages of the rebuild.

python cpu.py download               every source file of the 39 sections (vm/fetch.get)
python cpu.py pipeline [ID ...]      image -> transcripts -> cells and counts -> tiles -> GPU jobs, several sections at once
python cpu.py one STAGE ID           one stage of one section: image, tx, cells, tiles
"""
import fcntl
import json
import os
import subprocess
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

import common as C

M, A = C.manifest()
FIRST = ["NE08", "NG01"]
CHUNK = 40000                                     # cells or tiles per GPU job


def lock(name):
    (C.WORK / "locks").mkdir(parents=True, exist_ok=True)
    f = open(C.WORK / "locks" / name, "w")
    fcntl.flock(f, fcntl.LOCK_EX)
    return f


def get(u):
    import fetch
    fetch.D.mkdir(parents=True, exist_ok=True)
    with lock("dl_" + fetch.name(u)):
        p = fetch.get(u)
    if p is None:
        raise SystemExit(f"download failed: {u}")
    return p


def download(ids):
    urls = {}
    for i in ids:
        for k in ("he", "tx"):
            urls.setdefault(json.dumps(M[i][k]), M[i][k])
    bad = []

    def one(u):
        try:
            get(u)
        except BaseException as e:
            bad.append((u, repr(e)))
    with ThreadPoolExecutor(10) as ex:
        list(ex.map(one, urls.values()))
    print("DOWNLOADS", len(urls), "failed", bad, flush=True)


def image_path(i):
    """The converted image of the stored registration (newsec.image makes it, once per file)."""
    import newsec
    sys.argv = ["", "", i]                       # newsec.py names its temporary files after the third word
    p = newsec.image(i)
    if Path(C.align(i)["image"]).name != p.name:
        raise SystemExit(f"{i}: other image name, {p.name} against {C.align(i)['image']}")
    return p


def image(i):
    get(M[i]["he"])
    import fetch
    with lock("img_" + fetch.name(M[i]["he"])):
        print(i, "image", image_path(i), flush=True)


def tx(i):
    import newsec
    get(M[i]["tx"])
    d = newsec.N / i
    if (d / "tx.done").exists():
        return
    with lock("tx_" + i):
        sys.argv = ["", "", i]
        newsec.tx(i)
        (d / "tx.done").write_text("ok")


def dims(path):
    import openslide
    return openslide.OpenSlide(str(path)).dimensions


def cells(i):
    """Every eligible cell: vm/prep.py's filter and crop rule, without its sampling."""
    if (C.PB / f"meta/{i}.cells.json").exists():
        return
    import polars as pl
    import prep
    from scipy import sparse
    from scipy.spatial import cKDTree
    import newsec
    t0 = time.time()
    a, (z, info) = C.align(i), C.stored(i)
    T, d = np.array(a["T"]), newsec.N / i
    img = image_path(i)
    x, y = pl.col("x_location"), pl.col("y_location")
    q = pl.scan_parquet(d / "tx.parquet").with_columns((x * T[0, 0] + y * T[0, 1] + T[0, 2]).alias("he_x"), (x * T[1, 0] + y * T[1, 1] + T[1, 2]).alias("he_y"))
    q.sink_parquet(d / "he.parquet")             # as newsec.prep_one
    lazy, c, _ = prep.cells(d / "he.parquet")
    px = float(a["mpp"])
    he, um = c.select("he_x", "he_y").to_numpy(), c.select("x_location", "y_location").to_numpy()
    W, H = dims(img)
    w = prep.SIDE * prep.UM / px
    ok = np.flatnonzero((he[:, 0] > w) & (he[:, 1] > w) & (he[:, 0] < W - w) & (he[:, 1] < H - w))
    ids = c["cell_id"].to_numpy().astype(str)

    # the 10,000 rows of the stored cache: the same draw as prep.main, then checked by position and count
    rng = np.random.default_rng(0)
    tree = cKDTree(um[ok])
    centre = ok[rng.permutation(len(ok))[:50]]
    centre = centre[np.argmin(tree.query(um[centre], k=min(prep.N_DENSE, len(ok)))[0][:, -1])]
    dense = ok[np.atleast_1d(tree.query(um[centre], k=min(prep.N_DENSE, len(ok)))[1])]
    rest = np.setdiff1d(ok, dense)
    sel = np.concatenate([dense, rng.permutation(rest)[:prep.N_RANDOM]])
    total = c["n"].to_numpy()
    how = "same draw"
    if len(sel) != len(z["um"]) or np.abs(um[sel] - z["um"]).max() > 1e-2 or (total[sel] != z["total"]).any():
        how = "matched by position"
        dist, k = cKDTree(um[ok]).query(z["um"])
        sel = ok[k]
        print(i, "stored cells matched by position, largest distance", float(dist.max()), flush=True)
    old = np.full(len(ok), -1, np.int64)
    at = np.searchsorted(ok, sel)
    hit = (at < len(ok)) & (ok[np.minimum(at, len(ok) - 1)] == sel)
    old[at[hit]] = np.flatnonzero(hit)

    key = pl.DataFrame({"cell_id": ids[ok], "row": np.arange(len(ok), dtype=np.int64)}).lazy()
    cnt = lazy.join(key, on="cell_id").group_by("row", "feature_name").agg(pl.len().alias("n")).collect(engine="streaming")
    genes = np.array(sorted(cnt["feature_name"].unique().to_list()))
    col = np.searchsorted(genes, cnt["feature_name"].to_numpy().astype(str))
    X = sparse.csr_matrix((cnt["n"].to_numpy().astype(np.int32), (cnt["row"].to_numpy(), col)), (len(ok), len(genes)), dtype=np.int32)
    X.sum_duplicates(), X.sort_indices()
    (C.PB / "counts").mkdir(parents=True, exist_ok=True)
    sparse.save_npz(C.PB / f"counts/.{i}.tmp.npz", X)
    (C.PB / f"counts/.{i}.tmp.npz").rename(C.PB / f"counts/{i}.npz")
    C.savez(C.PB / f"cells/{i}.npz", um=um[ok].astype(np.float64), he=he[ok].astype(np.float64), cell_id=ids[ok], total=total[ok].astype(np.int64),
            nuc=c["nuc"].to_numpy()[ok].astype(np.int64), genes=genes, old_row=old)
    C.write(C.PB / f"meta/{i}.cells.json", json.dumps(dict(n_cells=len(c), eligible=int(len(ok)), genes=len(genes), stored_inside=info["inside"], stored_found=int(hit.sum()),
                                                        old_rows=how, image=str(img), width=W, height=H, px=px, seconds=round(time.time() - t0))))
    (d / "he.parquet").unlink()
    print(i, "cells", len(ok), "stored", info["inside"], "old rows", int(hit.sum()), how, round(time.time() - t0), "s", flush=True)


# ---------- tiles ----------
_slide = {}


def slide(path):
    import openslide
    if path not in _slide:
        _slide[path] = openslide.OpenSlide(path)
    return _slide[path]


def tissue_row(args):
    """Tissue fraction of the tiles of one lattice row: vm/grid.py's rule."""
    from PIL import Image
    path, big, xs, b = args
    out = np.empty(len(xs), np.float32)
    for k, a in enumerate(xs):
        r = slide(path).read_region((int(round(a - big / 2)), int(round(b - big / 2))), 0, (int(round(big)),) * 2).convert("RGB")
        q = np.asarray(r.resize((224, 224), Image.BILINEAR))[56:168, 56:168].astype(np.float32).reshape(C.BLOCKS, 16, C.BLOCKS, 16, 3).mean((1, 3))
        out[k] = float((np.ptp(q, -1) > 15).mean())
    return out


def tiles(i):
    """Every tissue tile of the whole image ('wide'), and which of them lie in the assay rectangle. Nuclei are added by the GPU job."""
    if (C.WORK / f"tiles/{i}.npz").exists():
        return
    from scipy import ndimage
    t0 = time.time()
    a, (z, _) = C.align(i), C.stored(i)
    meta = json.loads((C.PB / f"meta/{i}.cells.json").read_text())
    img, px, W, H = meta["image"], meta["px"], meta["width"], meta["height"]
    he, um = z["he"], z["um"]
    T = np.linalg.lstsq(np.c_[he, np.ones(len(he))], um, rcond=None)[0]              # pixels to um, the registration map as in grid.py
    w, big, xs, ys = C.lattice(px, W, H)
    with ProcessPoolExecutor(min(32, len(ys))) as ex:
        frac = np.stack(list(ex.map(tissue_row, [(img, big, xs, b) for b in ys])))
    x, y = np.meshgrid(xs, ys)
    c = np.c_[x.ravel(), y.ravel()]
    p = c @ T[:2] + T[2]
    inside = ((p >= um.min(0)) & (p <= um.max(0))).all(1)
    f = frac.ravel()
    label = ndimage.label(frac >= .5, structure=np.ones((3, 3)))[0].ravel()
    # assay tiles in the order of grid.py: a fixed shuffle of the tissue tiles of the rectangle (its first 8,000 are the stored ones)
    cand = np.flatnonzero(inside)
    use = np.random.default_rng([zlib.crc32(i.encode()), 7]).permutation(np.flatnonzero(f[cand] >= .5))
    assay = cand[use]
    keep = np.flatnonzero(f >= .5)
    pos = np.full(len(f), -1)
    pos[keep] = np.arange(len(keep))
    C.savez(C.WORK / f"tiles/{i}.npz", he=c[keep], um=p[keep], frac=f[keep], component=label[keep].astype(np.int32), in_assay=inside[keep],
            assay_rows=pos[assay], grid_wide=len(f), grid_assay=len(cand), box_um=np.stack([um.min(0), um.max(0)]).astype(np.float64))
    print(i, "tiles lattice", len(f), "tissue", len(keep), "in assay", len(assay), round(time.time() - t0), "s", flush=True)


def jobs(i):
    """One GPU job for every chunk of cells and of tiles, and one for the nuclei."""
    meta = json.loads((C.PB / f"meta/{i}.cells.json").read_text())
    n = dict(cells=meta["eligible"], wide=len(np.load(C.WORK / f"tiles/{i}.npz")["he"]))
    pre = "0" if i in FIRST else "1"
    for kind, m in n.items():
        for k, lo in enumerate(range(0, m, CHUNK)):
            C.write(C.Q / f"jobs/{pre}_{i}_{kind}_{k:03d}.json", json.dumps(dict(id=i, kind=kind, lo=lo, hi=min(lo + CHUNK, m), image=meta["image"], px=meta["px"])))
    C.write(C.Q / f"jobs/{pre}_{i}_nuclei.json", json.dumps(dict(id=i, kind="nuclei", image=meta["image"], px=meta["px"])))
    print(i, "jobs queued", n, flush=True)


STAGES = dict(image=image, tx=tx, cells=cells, tiles=tiles, jobs=jobs)


def section(i):
    log = C.WORK / f"log/{i}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    for s in STAGES:
        with open(log, "a") as f:
            r = subprocess.run([sys.executable, __file__, "one", s, i], stdout=f, stderr=subprocess.STDOUT)
        if r.returncode:
            raise RuntimeError(f"{i} failed at {s}, see {log}")


def pipeline(ids):
    ids = ids or sorted(M, key=lambda i: (i not in FIRST, i))
    with ThreadPoolExecutor(int(os.environ.get("PB_PARALLEL", 6))) as ex:
        fs = {ex.submit(section, i): i for i in ids}
        for f in as_completed(fs):
            try:
                f.result()
                print("OK", fs[f], flush=True)
            except Exception as e:
                print("FAILED", fs[f], e, flush=True)
    print("PIPELINE DONE", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "download":
        download(a[1:] or list(M))
    elif a[0] == "pipeline":
        pipeline(a[1:])
    else:
        STAGES[a[1]](a[2])
