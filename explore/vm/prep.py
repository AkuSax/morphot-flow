"""One HEST Xenium sample -> cells, counts and H&E crops. Raw files are deleted afterwards.

python prep.py ID OUT RAW        needs HF_TOKEN_FILE. See ../README.md for the excluded lung study.
"""
import json
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

N_RANDOM, N_DENSE, UM, SIDE = 8000, 2000, 0.25, 448   # crops are 112 um wide at 0.25 um per pixel
MIN_TOTAL, MIN_NUC, QV = 20, 8, 20
NOT_GENE = r"(?i)^(negcontrol|unassigned|blank|antisense|deprecated|intergenic|bms_)|control"


def fetch(i, raw):
    from huggingface_hub import hf_hub_download
    tok = Path(os.environ["HF_TOKEN_FILE"]).read_text().strip()
    return [Path(hf_hub_download("MahmoodLab/hest", f, repo_type="dataset", token=tok, local_dir=raw))
            for f in (f"metadata/{i}.json", f"transcripts/{i}_transcripts.parquet", f"wsis/{i}.tif")]


def cells(path):
    import polars as pl
    t = pl.scan_parquet(path)
    names = t.collect_schema().names()
    t = t.select("cell_id", "feature_name", "overlaps_nucleus", "qv", "he_x", "he_y", "x_location", "y_location")
    t = t.with_columns(pl.col("cell_id").cast(pl.String), pl.col("feature_name").cast(pl.String))
    t = t.filter((pl.col("qv") >= QV) & pl.col("cell_id").is_not_null()
                 & ~pl.col("cell_id").is_in(["UNASSIGNED", "-1", "0"]) & ~pl.col("feature_name").str.contains(NOT_GENE))
    nuc = pl.col("overlaps_nucleus") == 1
    c = t.group_by("cell_id").agg(
        pl.len().alias("n"), nuc.sum().alias("nuc"),
        *[pl.col(k).filter(nuc).mean().alias(k) for k in ("he_x", "he_y", "x_location", "y_location")],
    ).filter((pl.col("n") >= MIN_TOTAL) & (pl.col("nuc") >= MIN_NUC)).collect(engine="streaming").sort("cell_id")
    return t, c, names


def main(i, out, raw):
    import openslide
    import polars as pl
    from PIL import Image
    from scipy import sparse
    from scipy.spatial import cKDTree
    out, raw, t0 = Path(out), Path(raw) / i, time.time()
    if (out / f"{i}.done").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    meta_p, tx, wsi = fetch(i, raw)
    meta = json.loads(meta_p.read_text())
    if "distal lung remodeling" in str(meta["dataset_title"]):
        raise SystemExit("sealed study")
    t1 = time.time()
    lazy, c, names = cells(tx)
    px = float(meta["pixel_size_um_estimated"])
    he, um = c.select("he_x", "he_y").to_numpy(), c.select("x_location", "y_location").to_numpy()
    slide = openslide.OpenSlide(str(wsi))
    W, H = slide.dimensions
    w = SIDE * UM / px
    ok = np.flatnonzero((he[:, 0] > w) & (he[:, 1] > w) & (he[:, 0] < W - w) & (he[:, 1] < H - w))
    rng = np.random.default_rng(0)
    tree = cKDTree(um[ok])
    centre = ok[rng.permutation(len(ok))[:50]]         # densest of 50 random spots, so the patch is tissue
    centre = centre[np.argmin(tree.query(um[centre], k=min(N_DENSE, len(ok)))[0][:, -1])]
    dense = ok[np.atleast_1d(tree.query(um[centre], k=min(N_DENSE, len(ok)))[1])]
    rest = np.setdiff1d(ok, dense)
    sel = np.concatenate([dense, rng.permutation(rest)[:N_RANDOM]])
    ids = c["cell_id"].to_numpy()[sel]
    key = pl.DataFrame({"cell_id": ids, "row": np.arange(len(sel), dtype=np.int64)}).lazy()
    cnt = lazy.join(key, on="cell_id").group_by("row", "feature_name").agg(
        pl.len().alias("n"), (pl.col("overlaps_nucleus") == 1).sum().alias("nuc")).collect(engine="streaming")
    genes = np.array(sorted(cnt["feature_name"].unique().to_list()))
    col = np.searchsorted(genes, cnt["feature_name"].to_numpy().astype(str))
    mk = lambda k: sparse.csr_matrix((cnt[k].to_numpy().astype(np.int32), (cnt["row"].to_numpy(), col)), (len(sel), len(genes)))
    sparse.save_npz(out / f"{i}.counts.npz", mk("n"))
    sparse.save_npz(out / f"{i}.nuc.npz", mk("nuc"))
    t2 = time.time()
    f56 = np.lib.format.open_memmap(out / f"{i}.56.npy", "w+", np.uint8, (len(sel), 224, 224, 3))
    f112 = np.lib.format.open_memmap(out / f"{i}.112.npy", "w+", np.uint8, (len(sel), 224, 224, 3))
    local = threading.local()

    def crop(k):
        if not hasattr(local, "s"):
            local.s = openslide.OpenSlide(str(wsi))
        x, y = he[sel[k]]
        r = local.s.read_region((int(round(x - w / 2)), int(round(y - w / 2))), 0, (int(round(w)),) * 2).convert("RGB")
        r = np.asarray(r.resize((SIDE, SIDE), Image.BICUBIC))
        f56[k] = r[112:336, 112:336]
        f112[k] = (r.reshape(224, 2, 224, 2, 3).astype(np.uint16).sum((1, 3)) + 2) // 4
        od = -np.log((r.astype(np.float32) + 1) / 256)
        return od @ np.array([0.65, 0.70, 0.29], np.float32)   # haematoxylin direction

    mean = np.zeros((SIDE, SIDE))
    with ThreadPoolExecutor(6) as ex:
        for j in range(0, len(sel), 500):
            for o in ex.map(crop, range(j, min(j + 500, len(sel)))):
                mean += o
    mean /= len(sel)
    f56.flush(), f112.flush()
    np.savez_compressed(out / f"{i}.cells.npz", um=um[sel], he=he[sel], dense=np.arange(len(sel)) < len(dense), genes=genes,
                        mean_h=mean.astype(np.float32), total=c["n"].to_numpy()[sel], nuc=c["nuc"].to_numpy()[sel])
    info = dict(id=i, n_cells=len(c), inside=len(ok), sampled=len(sel), genes=len(genes), px=px, study=meta["dataset_title"],
                patient=str(meta["patient"]), organ=meta["organ"], disease=meta["disease_state"], panel=str(meta.get("panel_name")),
                median_counts=float(np.median(c["n"].to_numpy()[sel])), odd_genes=[g for g in genes if re.search("(?i)neg|blank", g)][:5],
                sec=[round(v) for v in (t1 - t0, t2 - t1, time.time() - t2)])
    (out / f"{i}.json").write_text(json.dumps(info))
    for p in (tx, wsi):
        p.unlink()
    (out / f"{i}.done").write_text("ok")
    print(json.dumps(info), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
