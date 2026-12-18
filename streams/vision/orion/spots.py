"""Virtual spots on the Orion regions, and the image embeddings the primary endpoint needs.

Spots sit on the protocol's 100 um grid. Each patch covers 112 um, the same tissue width as the
HEST patches the Stage 1 embeddings were built from, and is resized to 224 px. Spots whose patch
would leave the fetched tiles are dropped and counted.

    python -m streams.vision.orion.spots PATIENT [phikon|imagenet]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from streams.vision.orion import build as bd
from streams.vision.orion import reader as rd

PITCH_UM = 100.0
PATCH_UM = 112.0
OUT_PX = 224


def grid(patient):
    """Spot centres in source pixels, with their patch boxes, inside the fetched area."""
    r = json.loads((bd.LOCAL / patient / "region.json").read_text())
    x0, y0, side = r["x"], r["y"], r["side_px"]
    half = PATCH_UM / bd.SRC_UM / 2
    step = PITCH_UM / bd.SRC_UM
    n = int(side // step)
    cx = x0 + (np.arange(n) + 0.5) * step
    cy = y0 + (np.arange(n) + 0.5) * step
    pts = np.array([(a, b) for b in cy for a in cx])
    lo_x, lo_y = x0, y0                                     # the tile grid starts exactly here
    hi_x = x0 + (int(np.ceil((side - bd.TILE_SRC) / bd.STRIDE_SRC))) * bd.STRIDE_SRC + bd.TILE_SRC
    keep = ((pts[:, 0] - half >= lo_x) & (pts[:, 1] - half >= lo_y) &
            (pts[:, 0] + half <= hi_x) & (pts[:, 1] + half <= hi_y(y0, side)))
    return pts, keep, half


def hi_y(y0, side):
    return y0 + (int(np.ceil((side - bd.TILE_SRC) / bd.STRIDE_SRC))) * bd.STRIDE_SRC + bd.TILE_SRC


def patches(patient):
    from PIL import Image
    pts, keep, half = grid(patient)
    loc = rd.Local(bd.LOCAL / patient / "scan")
    out, xy = [], []
    n = int(round(2 * half))
    for (x, y), ok in zip(pts, keep):
        if not ok:
            continue
        a = loc.region(int(round(x - half)), int(round(y - half)), n)
        out.append(np.asarray(Image.fromarray(a).resize((OUT_PX, OUT_PX), Image.BICUBIC)))
        xy.append((x, y))
    return np.stack(out), np.array(xy), int((~keep).sum())


def embed(patient, which, batch=8):
    from streams.vision import extract as ex
    ims, xy, dropped = patches(patient)
    if which == "phikon":
        from streams.vision.phikon import PhikonBackend
        back = PhikonBackend(ex.OUT_ROOT / "weights" / "phikon"); t = ex.Transform(224)
    else:
        from streams.vision.imagenet_dino import DinoBackend, WEIGHTS, make_spec
        back = DinoBackend(WEIGHTS); t = make_spec().transform
    vecs = []
    for i in range(0, len(ims), batch):
        vecs.append(back.embed(ex.preprocess(ims[i:i + batch], t)))
    E = np.vstack(vecs).astype("f4")
    d = bd.LOCAL / patient; np.savez_compressed(d / f"emb_{which}.npz", E=E, xy=xy, dropped=dropped)
    return E.shape, dropped


if __name__ == "__main__":
    print(sys.argv[1], sys.argv[2], *embed(sys.argv[1], sys.argv[2]))
