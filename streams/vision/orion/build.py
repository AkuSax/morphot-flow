"""Fetch the Orion pieces we need and build CellViT input tiles. Protocol: docs/STAGE2A_PROTOCOL.md v4.

One pass over each patient's single-cell table keeps only the columns the protocol uses, so the
11.5 GB of tables is streamed and discarded rather than stored. Regions are chosen from cell
density in that table alone; no CellViT output exists when they are drawn. Tiles follow HEST's
convention: the resize factor is rounded to 1/32, tiles of 1024 px every 960 px.

    python -m streams.vision.orion.build table   PATIENT
    python -m streams.vision.orion.build region  PATIENT
    python -m streams.vision.orion.build tiles   PATIENT
"""
from __future__ import annotations

import csv
import io
import json
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np

from streams.vision.orion import reader as rd

ROOT = Path(__file__).resolve().parents[3]
LOCAL = ROOT / "local" / "stage2a" / "orion"
BUCKET = "https://lin-2023-orion-crc.s3.amazonaws.com/"
PATIENTS = ("CRC02", "CRC08", "CRC17", "CRC22", "CRC23", "CRC27", "CRC29", "CRC31", "CRC35", "CRC37", "CRC38", "CRC39")
KEEP = ("CellID", "X_centroid", "Y_centroid", "Area", "Pan-CK", "E-cadherin", "CD45", "CD3e", "CD4",
        "CD8a", "CD20", "CD68", "CD163", "SMA", "CD31")
SRC_UM = 0.325
STEP = 25                      # round(32 * 0.25 / 0.325): HEST's 1/32 rounding
TILE_SRC = 1024 * STEP // 32   # 800 source pixels per 1024 px model tile
STRIDE_SRC = 960 * STEP // 32  # 750
REGION_UM = 2000.0
SEED = 48317
MIN_DENSITY = 0.70             # of the slide's median occupied square


def listing():
    x = urllib.request.urlopen(BUCKET + "?list-type=2&max-keys=1000", timeout=120).read().decode()
    rows = re.findall(r"<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>", x)
    out = {}
    for k, s in rows:
        p = k.split("/")[1] if "/" in k else ""
        kind = "he" if "registered" in k else "table" if k.endswith(".csv") and "markers" not in k else None
        if kind:
            out.setdefault(p, {})[kind] = (BUCKET + k.replace(" ", "%20"), int(s))
    return out


def stream_table(patient, url, out):
    """One pass: keep the protocol's columns, drop everything else as it arrives."""
    keep_idx, rows, chunks, n = None, [], [], 0
    with urllib.request.urlopen(url, timeout=900) as f:
        for line in io.TextIOWrapper(f, encoding="utf-8", newline=""):
            if keep_idx is None:
                head = next(csv.reader([line])); keep_idx = [head.index(c) for c in KEEP]
                continue
            v = line.rstrip("\n").split(",")
            rows.append([v[i] for i in keep_idx]); n += 1
            if len(rows) >= 200_000:                     # fold into float32 so the text never piles up
                chunks.append(np.array(rows, dtype="f4")); rows.clear()
    if rows:
        chunks.append(np.array(rows, dtype="f4"))
    a = np.vstack(chunks) if chunks else np.zeros((0, len(KEEP)), "f4")
    np.savez_compressed(out, values=a, columns=np.array(KEEP))
    return n


def choose_region(xy_px, seed=SEED, size_um=REGION_UM, px_um=SRC_UM):
    """A square of tissue picked from cell density alone, with the locked seed."""
    side = size_um / px_um
    lo = xy_px.min(0)
    g = ((xy_px - lo) // side).astype(int)
    key = g[:, 0] * 100000 + g[:, 1]
    uniq, counts = np.unique(key, return_counts=True)
    good = uniq[counts >= MIN_DENSITY * np.median(counts)]
    if not len(good):
        raise RuntimeError("no square passes the density rule")
    pick = int(np.random.default_rng([seed, int(abs(key.sum())) % 2 ** 31]).choice(good))
    x = lo[0] + (pick // 100000) * side; y = lo[1] + (pick % 100000) * side
    return float(x), float(y), float(side)


def tile_origins(x0, y0, side):
    """Model-tile origins in source pixels, on HEST's 960-pixel stride."""
    n = int(np.ceil((side - TILE_SRC) / STRIDE_SRC)) + 1
    return [(int(round(x0 + i * STRIDE_SRC)), int(round(y0 + j * STRIDE_SRC))) for j in range(n) for i in range(n)], n


def build(patient, info):
    from PIL import Image
    d = LOCAL / patient; d.mkdir(parents=True, exist_ok=True)
    z = np.load(d / "table.npz"); xy = z["values"][:, [1, 2]].astype(float)
    x0, y0, side = choose_region(xy)
    boxes, n = tile_origins(x0, y0, side)
    url, size = info["he"]
    got = rd.fetch(url, [(x, y, TILE_SRC) for x, y in boxes], d / "scan", expect_bytes=size)
    loc = rd.Local(d / "scan")
    ims = [np.asarray(Image.fromarray(loc.region(x, y, TILE_SRC)).resize((1024, 1024), Image.LANCZOS))
           for x, y in boxes]
    names = [f"{patient}_c{i % n}_r{i // n}" for i in range(len(boxes))]
    np.savez_compressed(d / "tiles.npz", images=np.stack(ims), names=np.array(names),
                        origin=np.array(boxes), step=STEP, px_um=SRC_UM)
    inside = ((xy >= (x0, y0)) & (xy < (x0 + side, y0 + side))).all(1)
    np.savez_compressed(d / "region_cells.npz", values=z["values"][inside], columns=z["columns"],
                        region=np.array([x0, y0, side]))
    (d / "region.json").write_text(json.dumps({"patient": patient, "x": x0, "y": y0, "side_px": side,
                                               "tiles": len(boxes), "grid": n, "cells_in_region": int(inside.sum()),
                                               "cells_total": int(len(xy)), "fetched_bytes": got}))
    return len(boxes), int(inside.sum()), got


def main(argv):
    cmd, patient = argv[0], argv[1]
    info = listing()[patient]
    d = LOCAL / patient; d.mkdir(parents=True, exist_ok=True)
    if cmd == "table":
        print(patient, "cells", stream_table(patient, info["table"][0], d / "table.npz"))
    elif cmd == "region":
        z = np.load(d / "table.npz"); print(patient, choose_region(z["values"][:, [1, 2]].astype(float)))
    elif cmd == "tiles":
        tiles, cells, got = build(patient, info)
        print(f"{patient} tiles {tiles}, cells in region {cells}, fetched {got / 1e6:.0f} MB")
    else:
        raise SystemExit("unknown command")


if __name__ == "__main__":
    main(sys.argv[1:])
