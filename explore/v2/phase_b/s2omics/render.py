"""H&E of one acquisition side, drawn in the assay um frame at 0.5 um per pixel, as input of the released S2-omics.

python render.py TILES.npz IMAGE OUT ID      writes OUT/ID_h{0,1}/he-raw.png, pixel-size-raw.txt, geom.json

The split, the 200 um guard and the section box are those of ../windows.py. Only tile positions are read (`um`, `he`). The map um -> image
pixel is the affine of the tiles (residual recorded). The image holds the acquisition box only, so the software cannot see the other side.
Image pixel (column, row) covers um = box_lo + 0.5 * (column, row) .. + 0.5: axis-aligned squares of the software are axis-aligned in um.
Outside the slide the picture is white.
"""
import json
import sys
from pathlib import Path

import cv2
import numpy as np
import openslide
from PIL import Image

from selector import TILE, cut

OUT_PX, GAP, CHUNK = 0.5, 200, 2048


def region(slide, x, y, w, h):
    r = slide.read_region((x, y), 0, (w, h))
    white = Image.new("RGB", r.size, (255, 255, 255))
    white.paste(r, mask=r.getchannel("A"))
    return np.asarray(white)


def render(slide, A, lo, width, height, n):
    """A: 3 x 2, he = [um, 1] @ A. n: samples per output pixel and axis, block-averaged."""
    out = np.full((height, width, 3), 255, np.uint8)
    W, H = slide.dimensions
    step = OUT_PX / n
    for r0 in range(0, height, CHUNK):
        for c0 in range(0, width, CHUNK):
            w, h = min(CHUNK, width - c0), min(CHUNK, height - r0)
            origin = lo + OUT_PX * np.array([c0, r0]) + step / 2
            corners = origin + np.array([[0, 0], [w, 0], [0, h], [w, h]]) * OUT_PX
            p = np.c_[corners, np.ones(4)] @ A
            x0, y0 = np.maximum(np.floor(p.min(0)).astype(int) - 4, 0)
            x1, y1 = np.minimum(np.ceil(p.max(0)).astype(int) + 4, [W, H])
            if x1 <= x0 or y1 <= y0:
                continue
            src = region(slide, int(x0), int(y0), int(x1 - x0), int(y1 - y0))
            # destination sample (u, v) -> um = origin + step * (u, v) -> pixel index of the source (centres at +0.5)
            M = np.c_[A[:2].T * step, origin @ A[:2] + A[2] - [x0 + 0.5, y0 + 0.5]]
            big = cv2.warpAffine(src, M, (w * n, h * n), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP,
                                 borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255))
            out[r0:r0 + h, c0:c0 + w] = cv2.resize(big, (w, h), interpolation=cv2.INTER_AREA) if n > 1 else big
    return out


def main(tiles, image, out, i):
    z = np.load(tiles)
    um, he = z["um"], z["he"]
    if int(z["tissue"]) != len(um):
        raise SystemExit(f"{i}: tiles are a sample ({len(um)} of {int(z['tissue'])}), need the rebuilt full set")
    X = np.c_[um, np.ones(len(um))]
    A = np.linalg.lstsq(X, he, rcond=None)[0]
    residual = float(np.abs(X @ A - he).max())
    if residual > 0.5:
        raise SystemExit(f"{i}: um -> pixel is not affine, {residual}")
    px = 1 / np.linalg.svd(A[:2], compute_uv=False)
    n = max(1, int(round(OUT_PX / px.mean())))
    slide = openslide.OpenSlide(str(image))

    # the frame check: the image at the stored tile positions must be tissue by the rule of vm/grid.py
    frac = []
    for k in np.random.default_rng(0).choice(len(um), min(200, len(um)), replace=False):
        half = 56 / px.mean() / 2
        r = region(slide, *(int(round(v - half)) for v in he[k]), int(round(2 * half)), int(round(2 * half)))
        q = cv2.resize(r, (112, 112), interpolation=cv2.INTER_LINEAR).astype(np.float32).reshape(7, 16, 7, 16, 3).mean((1, 3))
        frac.append(float((np.ptp(q, -1) > 15).mean()))
    check = float((np.array(frac) >= .5).mean())
    if check < .9:
        raise SystemExit(f"{i}: only {check:.0%} of stored tiles are tissue in this image: wrong frame or file")

    axis, at, low, high = cut(um, gap=GAP)
    box = np.array([um.min(0) - TILE / 2, um.max(0) + TILE / 2])
    for half in (0, 1):
        a = box.copy()
        a[1 - half, axis] = at + (half - 0.5) * GAP
        width, height = (int(round(v)) for v in (a[1] - a[0]) / OUT_PX)
        d = Path(out) / f"{i}_h{half}"
        d.mkdir(parents=True, exist_ok=True)
        Image.fromarray(render(slide, A, a[0], width, height, n)).save(d / "he-raw.png")
        (d / "pixel-size-raw.txt").write_text(str(OUT_PX))
        (d / "geom.json").write_text(json.dumps(dict(
            id=i, half=half, axis=int(axis), cut_um=float(at), box_um=box.tolist(), acquisition_box_um=a.tolist(),
            width=width, height=height, um_to_he=A.tolist(), affine_residual_px=residual, image_um_per_px=px.tolist(),
            supersample=n, tile_frame_check=check)))
        print(i, half, width, height, "residual", residual, "tissue at tiles", check, flush=True)


if __name__ == "__main__":
    Image.MAX_IMAGE_PIXELS = None
    main(*sys.argv[1:5])
