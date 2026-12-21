"""Overlay figure -> equal-shape panel interiors, matching phase2.b1.overlays.render exactly.

``figure(crop, pts, centre_um, pixel_um)`` draws with the same code as the B1 renderer and
returns the RGB figure array (identical pixels to the saved PNG). ``interiors(fig)`` cuts the two
axes interiors (spines and ticks removed) at a fixed geometry. ``split_overlay(png)`` applies
the same cut to an existing B1/TMA5 overlay PNG, so a verifier sees challenge and real panels
in one format.
"""
from functools import lru_cache
import io

import numpy as np

from phase2.b1.overlays import WINDOW_UM

INSET = 2  # pixels trimmed inside each axes box (spine width at 110 dpi is ~1.2 px)


def _draw(crop, pts, centre_um, pixel_um):
    # Body copied verbatim from phase2.b1.overlays.render (minus savefig/close).
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    half = WINDOW_UM / 2
    x0, y0 = centre_um[0] - half, centre_um[1] - half
    fig, ax = plt.subplots(1, 2, figsize=(8, 4), dpi=110)
    ext = (0, crop.shape[1] * pixel_um, crop.shape[0] * pixel_um, 0)
    ax[0].imshow(crop, extent=ext)
    ax[1].scatter(pts[:, 0] - x0, pts[:, 1] - y0, s=3, c="k")
    for a, t in zip(ax, ("H&E", "nuclear transcripts")):
        a.set_xlim(0, WINDOW_UM)
        a.set_ylim(WINDOW_UM, 0)
        a.set_aspect("equal")
        a.set_xticks(range(0, 31, 5))
        a.set_yticks(range(0, 31, 5))
        a.grid(alpha=0.3)
        a.set_title(t + " (µm)", fontsize=9)
    fig.tight_layout()
    return fig, ax


def figure(crop, pts, centre_um, pixel_um):
    """RGB uint8 array of the figure as phase2.b1.overlays.render would save it."""
    import matplotlib.pyplot as plt
    from PIL import Image
    fig, _ = _draw(crop, pts, centre_um, pixel_um)
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    buf.seek(0)
    return np.asarray(Image.open(buf).convert("RGB"))


@lru_cache(maxsize=1)
def geometry():
    """Fixed pixel boxes of both axes and the µm scale, from a reference draw."""
    import matplotlib.pyplot as plt
    crop = np.full((143, 143, 3), 255, np.uint8)
    fig, ax = _draw(crop, np.zeros((1, 2)), (0.0, 0.0), 0.2125)
    fig.canvas.draw()
    H = int(round(fig.get_size_inches()[1] * fig.dpi))
    boxes = []
    for a in ax:
        b = a.get_window_extent()
        boxes.append((b.x0, b.x1, H - b.y1, H - b.y0))  # x0, x1, top, bottom (float px)
    plt.close(fig)
    upp = WINDOW_UM / (boxes[0][1] - boxes[0][0])
    upp_y = WINDOW_UM / (boxes[0][3] - boxes[0][2])
    cuts = []
    for x0, x1, t, b in boxes:
        c0, r0 = int(np.ceil(x0)) + INSET, int(np.ceil(t)) + INSET
        cuts.append((r0, c0))
    size = min(int(np.floor(x1)) - INSET - c for (x0, x1, t, b), (r, c) in zip(boxes, cuts))
    size_r = min(int(np.floor(b)) - INSET - r for (x0, x1, t, b), (r, c) in zip(boxes, cuts))
    # Font metrics can change one axis by one pixel. Preserve the common square.
    size = size_r = min(size, size_r)
    return dict(boxes=boxes, cuts=cuts, width=size, height=size_r, um_per_pixel=upp,
                um_per_pixel_y=upp_y, fig_shape=(H, int(round(fig.get_size_inches()[0] * fig.dpi))))


def interiors(fig_rgb):
    g = geometry()
    if fig_rgb.shape[:2] != tuple(g["fig_shape"]):
        raise ValueError(f"unexpected overlay size {fig_rgb.shape[:2]}")
    out = []
    for r0, c0 in g["cuts"]:
        out.append(np.ascontiguousarray(fig_rgb[r0:r0 + g["height"], c0:c0 + g["width"], :3]))
    return out[0], out[1], g["um_per_pixel"]


def pixel_to_um(col, row, panel=0):
    """Panel-interior pixel centre -> window µm (0..30), for diagnostics and baselines."""
    g = geometry()
    x0, _, t, _ = g["boxes"][panel]
    r0, c0 = g["cuts"][panel]
    return ((c0 + col + 0.5 - x0) * g["um_per_pixel"], (r0 + row + 0.5 - t) * g["um_per_pixel_y"])


def split_overlay(png_path):
    from PIL import Image
    return interiors(np.asarray(Image.open(png_path).convert("RGB")))

