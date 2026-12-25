"""s09: nuclei, crops and per-cell counts for the nine well-aligned samples. See PROTOCOL.md.

python -B -m phase2.s09.prepare geometry CODE | counts CODE | embed CODE
"""
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s06.geometry import core, run

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "local/phase2/s09"
CLEAN = ("B04", "B18", "B20", "B23", "extra0", "extra1", "extra2", "extra3", "extra5")
MATCH_UM, N_NUCLEI, HALF = 5.0, 1500, 112


def row(code):
    if code not in CLEAN:
        raise ValueError(f"{code}: RNA not authorized")
    return {r["code"]: r for r in run.inventory()}[code]


def tx_path(r):
    if r["cohort"] == "B1":
        return Path(r["coords"]["path"])
    prov = json.loads((run.PROBE / "provenance.json").read_text(encoding="utf-8"))
    acc = next(e["accession"] for e in prov["entries"] if e["code"] == r["code"])
    return next((OUT / "tx").glob(f"{acc}_*_transcripts.csv.gz"))


def counts(code):
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    gene, nuc, tally = [], [], dict(raw=0, kept=0)
    for ch in pd.read_csv(tx_path(row(code)), usecols=cols, chunksize=500_000,
                          dtype={"cell_id": str, "feature_name": str}):
        tally["raw"] += len(ch)
        ok = (ch["qv"].to_numpy(float) >= 20) & ~ch["feature_name"].map(ss.is_control).to_numpy(bool) \
            & ch["cell_id"].notna().to_numpy() & ~ch["cell_id"].fillna("").str.endswith("UNASSIGNED").to_numpy()
        k = ch[ok]
        tally["kept"] += len(k)
        gene.append(k.groupby(["cell_id", "feature_name"]).size())
        q = k[k["overlaps_nucleus"] == 1]
        nuc.append(q.groupby("cell_id").agg(sx=("x_location", "sum"), sy=("y_location", "sum"),
                                            n=("x_location", "size")))
    g = pd.concat(gene).groupby(level=[0, 1]).sum()
    n = pd.concat(nuc).groupby(level=0).sum()
    tot = g.groupby(level=0).sum()
    n = n[(n["n"] >= 8) & (tot.reindex(n.index).fillna(0) >= 20)]
    g = g[g.index.get_level_values(0).isin(n.index)]
    m = g.unstack(fill_value=0).reindex(n.index).fillna(0)
    np.savez_compressed(OUT / f"{code}.counts.npz", xy=np.stack([n.sx / n.n, n.sy / n.n], 1),
                        Y=m.to_numpy(np.uint16), genes=np.array(m.columns, dtype=str))
    print(code, tally, "cells", len(n), "genes", m.shape[1], flush=True)


def geometry(code):
    r = row(code)
    o = np.asarray(r["origin_um"], float)
    img = run.scan_image(r["he"]["path"], o)
    if img["sha256"] != r["he"]["sha256"]:
        raise ValueError("H&E hash mismatch")
    c = img["candidates"]
    xy = core.detections_to_um(c, o)
    P, t = core.PARAMS, img["tissue"]
    b = np.floor((xy - o) / P["tissue_bin_um"]).astype(int)
    on = t[np.clip(b[:, 1], 0, t.shape[0] - 1), np.clip(b[:, 0], 0, t.shape[1] - 1)]
    thr = core.otsu(np.log10(c[on, 2]))
    xy = xy[on & (np.log10(np.maximum(c[:, 2], 1e-12)) > thr)]
    np.savez_compressed(OUT / f"{code}.he.npz", xy=xy, origin=o,
                        wh=[img["header"]["width"], img["header"]["height"]])
    print(code, "H&E nuclei", len(xy), flush=True)


def pair(he, xe, radius=MATCH_UM):
    """Label index per H&E nucleus under mutual nearest neighbours, or -1."""
    from scipy.spatial import cKDTree
    d, j = cKDTree(xe).query(he)
    i = cKDTree(he).query(xe)[1]
    return np.where((d <= radius) & (i[j] == np.arange(len(he))), j, -1)


def embed(code, batch=16):
    import torch
    from transformers import ViTModel
    from streams.vision import phikon
    g = np.load(OUT / f"{code}.he.npz")
    he, o, (w, h) = g["xy"], g["origin"], g["wh"]
    px = np.round((he - o) / core.PX_UM).astype(int)
    inside = (px >= HALF).all(1) & (px[:, 0] < w - HALF) & (px[:, 1] < h - HALF)
    ok = np.flatnonzero((pair(he, np.load(OUT / f"{code}.counts.npz")["xy"]) >= 0) & inside)
    sel = np.sort(np.random.default_rng(0).permutation(ok)[:N_NUCLEI])
    order = sel[np.argsort(px[sel, 1], kind="stable")]
    crops = np.zeros((len(order), 2 * HALF, 2 * HALF, 3), np.uint8)
    top = px[order, 1] - HALF
    with gzip.open(row(code)["he"]["path"], "rb") as gz:
        head = gz.read(1 << 16)
        hdr = ss.parse_tiff_header(head)
        off = hdr["strip_offset"]
        inline = off < len(head)
        st = run.PrefixStream(head[off:], gz) if inline else gz
        for r0, band in ss.iter_bands(st, hdr, 128, consumed=off if inline else len(head)):
            for k in np.flatnonzero((top < r0 + len(band)) & (top + 2 * HALF > r0)):
                a, z = max(top[k], r0), min(top[k] + 2 * HALF, r0 + len(band))
                x = px[order[k], 0] - HALF
                crops[k, a - top[k]:z - top[k]] = band[a - r0:z - r0, x:x + 2 * HALF]
    wd = ROOT / "local/vision/weights/phikon"
    phikon.verify_dir(wd)
    torch.set_num_threads(8)
    model = ViTModel.from_pretrained(str(wd), local_files_only=True, add_pooling_layer=False).eval()
    mean, std = (torch.tensor(phikon.PINNED[k]).view(1, 3, 1, 1) for k in ("mean", "std"))
    grid = torch.arange(196).view(14, 14)[5:9, 5:9].reshape(-1) + 1
    out = []
    with torch.inference_mode():
        for i in range(0, len(crops), batch):
            x = torch.from_numpy(crops[i:i + batch]).permute(0, 3, 1, 2).float() / 255
            z = model(pixel_values=(x - mean) / std).last_hidden_state
            out.append(torch.cat([z[:, 0], z[:, grid].mean(1)], 1).numpy())
    np.savez(OUT / f"{code}.feat.npz", X=np.concatenate(out).astype(np.float32), idx=order)
    np.save(OUT / f"{code}.crops8.npy", crops[:8])
    print(code, "embedded", len(order), "of", len(ok), flush=True)


if __name__ == "__main__":
    {"geometry": geometry, "counts": counts, "embed": embed}[sys.argv[1]](sys.argv[2])
