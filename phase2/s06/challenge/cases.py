"""Perturbation catalogue: spatial transforms, truth, H&E degradations. Pure functions.

Coordinates are absolute µm in the H&E frame (x right, y down). A transform T acts on the
spatial points; the truth displacement at q is T(q) - q (spatial minus histology).
"""
import io

import numpy as np

from phase2.b1.overlays import WINDOW_UM
from phase2.feasibility.reconstruction.single_sample import HED_FROM_RGB, RGB_FROM_HED

HALF = WINDOW_UM / 2
MAGNITUDES = (1, 2, 3, 4, 5, 6, 8, 10, 15, 20)
DIRECTIONS = {"+x": (1, 0), "-x": (-1, 0), "+y": (0, 1), "-y": (0, -1),
              "+x+y": (1, 1), "+x-y": (1, -1), "-x+y": (-1, 1), "-x-y": (-1, -1)}
STAINS = ("fade", "weak_haematoxylin", "blur", "low_contrast", "uneven_illumination")
ARTIFACTS = ("fold", "bubble", "pen", "debris", "jpeg", "spatial_noise")
SPARSE = (0.25, 0.10)


def vector(magnitude, direction):
    v = np.asarray(DIRECTIONS[direction], float)
    return magnitude * v / np.linalg.norm(v)


def apply(kind, p, q, w):
    """Apply transform ``kind`` with params ``p`` to points q (N,2) about window centre w."""
    q = np.asarray(q, float).reshape(-1, 2)
    w = np.asarray(w, float)
    r = q - w
    if kind == "identity":
        return q.copy()
    if kind == "translate":
        return q + np.asarray(p["d"], float)
    if kind == "rotate":
        t = np.deg2rad(p["deg"])
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        return w + r @ R.T
    if kind == "scale":
        return w + p["s"] * r
    if kind == "flip_x":
        return np.stack([w[0] - r[:, 0], q[:, 1]], 1)
    if kind == "flip_y":
        return np.stack([q[:, 0], w[1] - r[:, 1]], 1)
    if kind == "transpose":
        return w + r[:, ::-1]
    if kind == "warp":
        A, lam, ph = p["amp"], p["wavelength"], p["phase"]
        u = np.stack([np.sin(2 * np.pi * r[:, 1] / lam + ph[0]),
                      np.sin(2 * np.pi * r[:, 0] / lam + ph[1])], 1)
        return q + A * u
    raise ValueError(kind)


def truth(kind, p, c, w, n=61):
    """(landmark displacement at c, max |displacement| over the panel square)."""
    d_c = apply(kind, p, [c], w)[0] - np.asarray(c, float)
    g = np.linspace(-HALF, HALF, n)
    gx, gy = np.meshgrid(g, g)
    q = np.stack([gx.ravel(), gy.ravel()], 1) + np.asarray(w, float)
    dm = float(np.max(np.hypot(*(apply(kind, p, q, w) - q).T)))
    return d_c, dm


def render_offset(w, pixel_um):
    """Spatial-minus-H&E offset the B1 renderer itself adds (H&E crop origin is pixel-snapped)."""
    h = int(np.ceil(HALF / pixel_um))
    c0 = np.floor(np.asarray(w, float) / pixel_um) - h
    return c0 * pixel_um - (np.asarray(w, float) - HALF)


# ------------------------------------------------------------------ H&E degradations
def _od(img):
    return -np.log((img.astype(np.float64) + 1.0) / 256.0)


def _rgb(od):
    return np.clip(256.0 * np.exp(-od) - 1.0, 0, 255).astype(np.uint8)


def _disc(shape, cx, cy, r):
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    return (xx - cx) ** 2 + (yy - cy) ** 2 <= r * r


def degrade(img, name, rng):
    """Return a degraded copy of an H&E crop (uint8 HxWx3). ``rng`` fixes random geometry."""
    from scipy import ndimage
    img = np.asarray(img, np.uint8)
    H, W = img.shape[:2]
    f = img.astype(np.float64)
    if name == "fade":
        return np.clip(255 - (255 - f) * 0.4, 0, 255).astype(np.uint8)
    if name == "weak_haematoxylin":
        hed = _od(img) @ HED_FROM_RGB
        hed[..., 0] *= 0.3
        return _rgb(hed @ RGB_FROM_HED)
    if name == "blur":
        return np.stack([ndimage.gaussian_filter(f[..., k], 3.0) for k in range(3)], -1).round().astype(np.uint8)
    if name == "low_contrast":
        m = f.mean(axis=(0, 1), keepdims=True)
        return np.clip(m + 0.35 * (f - m), 0, 255).astype(np.uint8)
    if name == "uneven_illumination":
        t = rng.uniform(0, 2 * np.pi)
        yy, xx = np.mgrid[:H, :W]
        s = (np.cos(t) * (xx - W / 2) + np.sin(t) * (yy - H / 2)) / (0.5 * np.hypot(H, W))
        gain = 0.725 + 0.275 * s  # 0.45 .. 1.0
        return np.clip(f * gain[..., None], 0, 255).astype(np.uint8)
    if name == "fold":
        t = rng.uniform(0, np.pi)
        off = rng.uniform(-0.25, 0.25) * W
        yy, xx = np.mgrid[:H, :W]
        dist = np.abs(-np.sin(t) * (xx - W / 2) + np.cos(t) * (yy - H / 2) - off)
        band = dist <= 12.5
        od = _od(img)
        od[band] *= 2.5
        return _rgb(od)
    if name == "bubble":
        cx, cy, r = rng.uniform(0.25, 0.75) * W, rng.uniform(0.25, 0.75) * H, 30
        inside, rim = _disc(img.shape, cx, cy, r), _disc(img.shape, cx, cy, r + 3)
        out = f.copy()
        out[inside] = 0.3 * out[inside] + 0.7 * 250
        out[rim & ~inside] = 90
        return out.astype(np.uint8)
    if name == "pen":
        from PIL import Image, ImageDraw
        pil = Image.fromarray(img)
        ov = Image.new("RGBA", pil.size, (0, 0, 0, 0))
        pts = [tuple(rng.uniform(0, 1, 2) * (W, H)) for _ in range(4)]
        ImageDraw.Draw(ov).line(pts, fill=(40, 140, 60, 180), width=6)
        return np.asarray(Image.alpha_composite(pil.convert("RGBA"), ov).convert("RGB"))
    if name == "debris":
        out = f.copy()
        for _ in range(6):
            m = _disc(img.shape, rng.uniform(0, W), rng.uniform(0, H), rng.uniform(3, 6))
            out[m] = (70, 40, 110)
        return out.astype(np.uint8)
    if name == "jpeg":
        from PIL import Image
        buf = io.BytesIO()
        Image.fromarray(img).save(buf, format="JPEG", quality=8)
        buf.seek(0)
        return np.asarray(Image.open(buf).convert("RGB"))
    raise ValueError(name)
