"""CellViT nuclei on the Orion regions: the authors' watershed, then HEST's own cleaning.

The post-processing is exactly the one Step 0 reproduced (`streams/vision/cellvit/retest.py`); only
the tile geometry differs. Our Orion tiles start at the region origin and step 750 source pixels,
which is 960 model pixels, so model-pixel coordinates are global with no reflect-pad offset.

    python -m streams.vision.orion.cells PATIENT CKPT
"""
from __future__ import annotations

import json
import logging
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from streams.vision.cellvit import retest as rt
from streams.vision.cellvit import step0 as s0
from streams.vision.orion import build as bd

RUN = Path("local/stage2a/unico4/outdir/out")


def tile_cells(path):
    """One tile's nuclei in global model pixels, as HEST's per-tile record."""
    import scipy.ndimage as nd
    for old in ("measurements", "morphology"):
        sys.modules.setdefault(f"scipy.ndimage.{old}", nd); setattr(nd, old, nd)
    sys.path.insert(0, str(s0.CODE))
    from cell_segmentation.utils.post_proc_cellvit import DetectionCellPostProcessor
    z = np.load(path); c, r = (int(v[1:]) for v in Path(path).stem.split("_")[-2:])
    m = np.concatenate([z["type"][..., None], z["binary"][..., None], z["hv"].transpose(1, 2, 0)], -1).astype("f4")
    _, d = DetectionCellPostProcessor(nr_types=6, magnification=40).post_process_cell_segmentation(m)
    H = rt.light(); off = np.array([960 * r, 960 * c]); out = []
    for v in d.values():
        if v["type"] == 0:
            continue
        e = {"bbox": (v["bbox"] + off).tolist(), "centroid": (v["centroid"] + off[::-1]).tolist(),
             "contour": (v["contour"] + off[::-1]).tolist(), "type_prob": v["type_prob"], "type": v["type"],
             "patch_coordinates": [r, c], "offset_global": off.tolist(),
             "cell_status": H["get_cell_position_marging"](v["bbox"], 1024, 64), "edge_position": False}
        if np.max(v["bbox"]) == 1024 or np.min(v["bbox"]) == 0:
            pos = H["get_cell_position"](v["bbox"], 1024)
            e.update(edge_position=True, edge_information={"position": pos, "edge_patches": H["get_edge_patch"](pos, r, c)})
        out.append(e)
    return out


def files(patient, ckpt, run=RUN):
    d = Path(run) / f"{patient}_{ckpt}"
    return sorted(d.glob(f"{patient}_c*_r*.npz"), key=lambda p: tuple(int(v[1:]) for v in p.stem.split("_")[-2:]))


def nuclei(patient, ckpt, run=RUN, workers=6, cache=True):
    """Cleaned nuclei: centroids in micrometres on the slide, and CellViT classes."""
    out = Path(run) / f"{patient}_{ckpt}" / "nuclei.npz"
    if cache and out.is_file():
        z = np.load(out, allow_pickle=True)
        return z["xy_um"], z["kind"].astype(object)
    fs = files(patient, ckpt, run)
    if not fs:
        raise FileNotFoundError(f"no tiles for {patient} {ckpt} under {run}")
    with ProcessPoolExecutor(workers) as ex:
        cells = [e for t in ex.map(tile_cells, fs) for e in t]
    df = rt.light()["CellPostProcessor"](cells, logging.getLogger("hest")).post_process_cells()
    xy = np.array(df["centroid"].tolist(), float)
    reg = json.loads((bd.LOCAL / patient / "region.json").read_text())
    xy_um = (np.array([reg["x"], reg["y"]]) + xy * bd.STEP / 32) * bd.SRC_UM
    kind = np.array([s0.TYPES[t] for t in df["type"]], dtype=object)
    np.savez_compressed(out, xy_um=xy_um, kind=kind.astype("U12"), tiles=len(fs))
    return xy_um, kind


if __name__ == "__main__":
    xy, k = nuclei(sys.argv[1], sys.argv[2])
    print(sys.argv[1], sys.argv[2], len(xy), {c: int((k == c).sum()) for c in sorted(set(k))})
