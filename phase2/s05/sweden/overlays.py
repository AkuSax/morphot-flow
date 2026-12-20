"""Blinded landmark overlays for the S-BSST1410 Visium cohort (s05). Prepares material; marks nothing.

    python -B -W error phase2/s05/sweden/overlays.py [--seed 0] [--fetch]

For each of the 25 sections, six landmark crops are chosen: the in-tissue bounding box is split
into a 3 x 2 grid and one in-tissue spot per cell is drawn with a seeded generator. Each crop is
cut at native H&E resolution and the recorded in-tissue spot centres and circles
(Space Ranger ``tissue_positions_list.csv``, ``spot_diameter_fullres``) are drawn on top.

Only spot positions, the in-tissue flag and scale factors are read from the spatial archive. No
matrix, count or expression file is opened. H&E JPEGs are read from ``local/phase2/s05/sweden/he``.
With ``--fetch``, missing JPEGs are read by HTTP range requests on single ZIP members.

Outputs (local only) go to ``local/phase2/s05/sweden_review``: ``overlays/<code>.png`` with random
opaque codes, ``review.csv`` (code, usable(y/n), offset_note; shuffled order) and the private
``overlay_key.json``. Existing PNGs are skipped on rerun. An existing ``review.csv`` is never
rewritten, so human marks survive a rerun.
"""
import argparse
import csv
import io
import json
import os
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from phase2.s05.sweden import resolve_sbsst1410 as rs  # noqa: E402

HE_DIR = ROOT / "local/phase2/s05/sweden/he"
REVIEW = ROOT / "local/phase2/s05/sweden_review"
GRID = (3, 2)       # one landmark per cell: six landmarks per section
HALF_PX = 400       # 800 full-resolution pixels, about 8.6 spot diameters across
COLOUR = (0, 255, 0)
CSV_HEADER = ["code", "usable(y/n)", "offset_note"]


def parse_positions(text):
    """Return (xy, in_tissue) from tissue_positions_list.csv, with or without a header row.

    x is pxl_col_in_fullres (column 5) and y is pxl_row_in_fullres (column 4).
    """
    rows = list(csv.reader(io.StringIO(text)))
    if rows and rows[0][0] == "barcode":
        rows = rows[1:]
    in_tissue = np.array([r[1] == "1" for r in rows], dtype=bool)
    xy = np.array([[float(r[5]), float(r[4])] for r in rows], dtype=float).reshape(-1, 2)
    return xy, in_tissue


def choose_landmarks(xy, seed, ordinal):
    """Indices of one in-tissue spot per grid cell over the tissue bounding box, seeded per section.

    An empty cell is filled by the spot farthest from those already chosen (ties: lowest index).
    """
    if len(xy) < GRID[0] * GRID[1]:
        raise ValueError("Too few in-tissue spots for the landmark grid")
    rng = np.random.default_rng([seed, ordinal])
    lo = xy.min(axis=0)
    span = np.maximum(xy.max(axis=0) - lo, 1e-9)
    gx, gy = GRID
    col = np.minimum(((xy[:, 0] - lo[0]) / span[0] * gx).astype(int), gx - 1)
    row = np.minimum(((xy[:, 1] - lo[1]) / span[1] * gy).astype(int), gy - 1)
    cell = row * gx + col
    picks = []
    for c in range(gx * gy):
        members = np.flatnonzero(cell == c)
        if len(members):
            picks.append(int(rng.choice(members)))
    while len(picks) < gx * gy:
        dist = np.linalg.norm(xy[:, None, :] - xy[picks][None, :, :], axis=2).min(axis=1)
        dist[picks] = -1.0
        picks.append(int(np.argmax(dist)))
    return picks


def crop_box(cx, cy, width, height, half=HALF_PX):
    """Full-resolution box (x0, y0, x1, y1) of side 2*half, shifted inside the image if needed."""
    if width < 2 * half or height < 2 * half:
        raise ValueError("Image is smaller than the crop")
    x0 = min(max(int(round(cx)) - half, 0), width - 2 * half)
    y0 = min(max(int(round(cy)) - half, 0), height - 2 * half)
    return x0, y0, x0 + 2 * half, y0 + 2 * half


def render_crop(image, box, xy, diameter):
    """Crop at native resolution; draw each in-window spot as a circle with a centre mark.

    A spot centre at full-resolution (x, y) lands at pixel (round(x - x0), round(y - y0)).
    """
    x0, y0, x1, y1 = box
    radius = int(round(diameter / 2))
    crop = image.crop(box).convert("RGB")
    draw = ImageDraw.Draw(crop)
    near = (xy[:, 0] >= x0 - radius) & (xy[:, 0] < x1 + radius) & \
        (xy[:, 1] >= y0 - radius) & (xy[:, 1] < y1 + radius)
    for x, y in xy[near]:
        lx, ly = int(round(x - x0)), int(round(y - y0))
        draw.ellipse([lx - radius, ly - radius, lx + radius, ly + radius], outline=COLOUR, width=2)
        draw.rectangle([lx - 1, ly - 1, lx + 1, ly + 1], fill=COLOUR)
    return crop


def _codes(seed, n):
    """n distinct opaque 10-hex codes, deterministic for a seed."""
    rng = np.random.default_rng([seed, 1])
    codes, seen = [], set()
    while len(codes) < n:
        c = f"{int(rng.integers(0, 16 ** 10)):010x}"
        if c not in seen:
            seen.add(c)
            codes.append(c)
    return codes


def _write_atomic(path, text=None, image=None):
    part = path.parent / (path.name + ".part")
    if image is not None:
        image.save(part, format="PNG")
    else:
        part.write_text(text, encoding="utf-8", newline="\n")
    os.replace(part, path)


def build(sections, out, seed, half=HALF_PX):
    """Build the blinded set. Each section: dict(ordinal, name, jpeg, xy (in-tissue), diameter)."""
    out = Path(out)
    ov = out / "overlays"
    ov.mkdir(parents=True, exist_ok=True)
    plans = []
    for sec in sections:
        xy = sec["xy"]
        with Image.open(sec["jpeg"]) as im:
            width, height = im.size
        if len(xy) and (xy.min() < 0 or xy[:, 0].max() >= width or xy[:, 1].max() >= height):
            raise ValueError("Spot centres fall outside the H&E image")
        for j, idx in enumerate(choose_landmarks(xy, seed, sec["ordinal"])):
            cx, cy = xy[idx]
            plans.append(dict(sec=sec, crop=j, centre=[float(cx), float(cy)],
                              box=crop_box(cx, cy, width, height, half)))
    codes = _codes(seed, len(plans))
    for code, p in zip(codes, plans):
        p["code"] = code

    key = dict(seed=seed, half_px=half, grid=list(GRID), colour=list(COLOUR), entries={})
    for p in plans:
        key["entries"][p["code"]] = dict(
            section=p["sec"]["name"], ordinal=p["sec"]["ordinal"], crop=p["crop"],
            box=list(p["box"]), centre_px=p["centre"], diameter_px=p["sec"]["diameter"])
    key_text = json.dumps(key, indent=1, sort_keys=True) + "\n"
    key_path = out / "overlay_key.json"
    if key_path.exists():
        if key_path.read_text(encoding="utf-8") != key_text:
            raise FileExistsError("overlay_key.json differs for this seed; move it aside first")
    else:
        _write_atomic(key_path, text=key_text)

    written = kept = 0
    for sec in sections:
        todo = [p for p in plans if p["sec"]["ordinal"] == sec["ordinal"]
                and not (ov / f"{p['code']}.png").exists()]
        kept += sum(p["sec"]["ordinal"] == sec["ordinal"] for p in plans) - len(todo)
        if not todo:
            continue
        with Image.open(sec["jpeg"]) as im:
            im.load()
            for p in todo:
                _write_atomic(ov / f"{p['code']}.png",
                              image=render_crop(im, p["box"], sec["xy"], sec["diameter"]))
                written += 1

    order = np.random.default_rng([seed, 2]).permutation(len(codes))
    csv_path = out / "review.csv"
    if csv_path.exists():
        with csv_path.open(newline="", encoding="utf-8") as f:
            existing = [r["code"] for r in csv.DictReader(f)]
        if sorted(existing) != sorted(codes):
            raise FileExistsError("review.csv has different codes; move it aside first")
    else:
        buf = io.StringIO(newline="")
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(CSV_HEADER)
        for i in order:
            w.writerow([codes[i], "", ""])
        _write_atomic(csv_path, text=buf.getvalue())
    return dict(sections=len(sections), overlays=len(plans), written=written, kept=kept,
                review_rows=len(codes))


def _archive_members():
    with open(rs.DONOR / "hs_he_fullrers_images.zip.tail", "rb") as f:
        img_tail = f.read()
    with open(rs.DONOR / "hs_visium_spaceranger_output.zip.tail", "rb") as f:
        sp_tail = f.read()
    with ZipFile(io.BytesIO(img_tail)) as z:
        images = {Path(i.filename).stem: i for i in z.infolist()
                  if i.filename.endswith(".jpg") and not i.filename.startswith("__MACOSX/")}
    with ZipFile(io.BytesIO(sp_tail)) as z:
        spatial = {}
        for info in z.infolist():
            if info.filename.startswith("__MACOSX/") or info.filename.endswith("/"):
                continue
            key, _, rest = info.filename.partition("/")
            spatial.setdefault(key, {})[rest] = info
    keys = sorted(spatial)
    if len(keys) != 25 or set(keys) != set(images):
        raise ValueError("Image and spatial records do not match")
    return img_tail, images, sp_tail, spatial, keys


def fetch_he(keys, images, img_tail):
    """Range-read each H&E JPEG member into HE_DIR. Existing files are kept. Returns bytes read."""
    HE_DIR.mkdir(parents=True, exist_ok=True)
    total = 0
    for i, key in enumerate(keys):
        dest = HE_DIR / f"{i:02}.jpg"
        if dest.exists():
            continue
        data = rs.read_member(rs.IMAGES[0], rs.IMAGES[1], images[key], img_tail)
        rs.jpeg_dims(data)
        part = dest.parent / (dest.name + ".part")
        part.write_bytes(data)
        os.replace(part, dest)
        total += len(data)
        print(f"fetched {i:02} {len(data)} bytes", flush=True)
    return total


def sections_from_cache(keys, spatial, sp_tail):
    out = []
    for i, key in enumerate(keys):
        members = spatial[key]
        text = rs.read_member(rs.SPATIAL[0], rs.SPATIAL[1], members["spatial/tissue_positions_list.csv"],
                              sp_tail).decode("utf-8-sig")
        scale = json.loads(rs.read_member(rs.SPATIAL[0], rs.SPATIAL[1],
                                          members["spatial/scalefactors_json.json"], sp_tail))
        xy, in_tissue = parse_positions(text)
        out.append(dict(ordinal=i, name=key, jpeg=HE_DIR / f"{i:02}.jpg", xy=xy[in_tissue],
                        diameter=float(scale["spot_diameter_fullres"])))
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--fetch", action="store_true", help="range-read missing H&E JPEGs (about 757 MB in all)")
    a = p.parse_args(argv)
    # Only trusted local archive JPEGs are decoded; allow the large full-resolution H&E images.
    Image.MAX_IMAGE_PIXELS = None
    img_tail, images, sp_tail, spatial, keys = _archive_members()
    fetched = fetch_he(keys, images, img_tail) if a.fetch else 0
    missing = [i for i in range(len(keys)) if not (HE_DIR / f"{i:02}.jpg").exists()]
    if missing:
        raise SystemExit(f"{len(missing)} H&E JPEGs are not cached; rerun with --fetch")
    sections = sections_from_cache(keys, spatial, sp_tail)
    summary = build(sections, REVIEW, a.seed)
    summary["bytes_fetched"] = fetched
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
