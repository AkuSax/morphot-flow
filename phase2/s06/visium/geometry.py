"""Pure geometry and stain-contrast functions for the Swedish Visium (S-BSST1410) checks (s06).

Everything here works on in-memory arrays: no file, network, matrix or expression access.
Coordinates are full-resolution H&E pixels, x = column, y = row. ``scale`` maps full-resolution
pixels to the working image (working = full * scale).
"""
import numpy as np
from scipy.ndimage import binary_fill_holes, gaussian_filter, map_coordinates, uniform_filter
from scipy.spatial import cKDTree
from scipy.stats import rankdata

VISIUM_PITCH_UM = 100.0   # centre-to-centre spot distance on the capture area
VISIUM_SPOT_UM = 55.0     # capture-spot diameter (physical)
SR_SPOT_DIA_UM = 65.0     # Space Ranger spot_diameter_fullres convention (v2; v1 wrongly used 55)

# Pre-declared thresholds (fixed before the s06 run; see SWEDEN_VALIDATION.md).
THRESHOLDS = dict(
    native_auc_min=0.80,          # in/out-tissue separation by stain at the recorded spots
    gross_margin_min=0.05,        # native AUC minus each gross control AUC
    global_shift_max_pitch=0.25,  # best global shift, in spot pitches (25 um)
    local_shift_max_pitch=0.50,   # best regional shift, in spot pitches (50 um)
    mask_agree_min=0.90,          # fraction of spots whose flag agrees with the image tissue mask
    lattice_resid_max_px=2.0,     # affine (col,row)->(x,y) residual
    pitch_dia_rel_max=0.02,       # um/px from pitch versus um/px from spot diameter
    fid_affine_resid_max_px=2.0,  # fiducial slide->image affine residual
    fid_vs_oligo_max_px=2.0,      # fiducial-fitted affine applied to oligo spots versus recorded
    fid_contrast_z_min=3.0,       # fiducial darkness contrast versus half-pitch-shifted controls
    region_min_class=15,          # spots of each class needed for a regional shift estimate
)
FINE_CONTROLS = ("shift_0.5", "scale_0.95", "scale_1.05")
# v2 amendment (declared after the section-00 trial, before the 25-section run): flag maps are
# smooth at one-pitch scale and lung is porous, so a one-pitch shift is not a gross error signal.
FINE_CONTROLS_V2 = FINE_CONTROLS + ("shift_1",)
THRESHOLDS_V2 = dict(
    THRESHOLDS,
    mask_cov_auc_min=0.80,        # AUC of unfilled-mask coverage, in- versus out-of-tissue spots
    fid_min_clean=50,             # clean (glass-background) fiducials needed for displacement
    fid_global_max_um=10.0,       # |median refined-minus-recorded fiducial offset|
    fid_local_p95_max_um=20.0,    # 95th percentile |offset - median offset|
    fid_scale_rel_max=0.005,      # refined-vs-recorded affine scale deviation
)


def auc(flags, values):
    """Mann-Whitney AUC that ``values`` rank flagged above unflagged (ties count one half)."""
    flags = np.asarray(flags, dtype=bool)
    n1 = int(flags.sum())
    n0 = len(flags) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = rankdata(values)
    return float((r[flags].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def darkness(rgb, sigma):
    """Smoothed absorbance proxy: 255 minus the green channel (H and E both absorb green)."""
    g = np.asarray(rgb)[..., 1].astype(np.float32)
    np.subtract(255.0, g, out=g)
    return gaussian_filter(g, sigma) if sigma > 0 else g


def sample(img, xy, scale):
    """Bilinear sample of ``img`` at full-resolution ``xy``; outside the image reads 0 (glass)."""
    xy = np.asarray(xy, dtype=float) * scale
    return map_coordinates(img, [xy[:, 1], xy[:, 0]], order=1, mode="constant", cval=0.0)


# --- coordinate transforms (all on full-resolution xy) -------------------------------------
def shift(xy, dx, dy):
    return np.asarray(xy, dtype=float) + [dx, dy]


def scale_about(xy, s, centre):
    xy = np.asarray(xy, dtype=float)
    return (xy - centre) * s + centre


def flip_h(xy, width):
    xy = np.array(xy, dtype=float)
    xy[:, 0] = width - 1 - xy[:, 0]
    return xy


def flip_v(xy, height):
    xy = np.array(xy, dtype=float)
    xy[:, 1] = height - 1 - xy[:, 1]
    return xy


def rot180(xy, width, height):
    return flip_v(flip_h(xy, width), height)


def transpose(xy):
    return np.asarray(xy, dtype=float)[:, ::-1].copy()


def controls(xy, width, height, pitch_px, shifts=(0.5, 1, 2, 5), scales=(0.9, 0.95, 1.05, 1.1)):
    """Geometric negative controls: (name, xy') pairs. Flag-mismatch controls are separate."""
    xy = np.asarray(xy, dtype=float)
    centre = xy.mean(axis=0)
    out = []
    for k in shifts:
        d = k * pitch_px
        for tag, (dx, dy) in (("+x", (d, 0)), ("-x", (-d, 0)), ("+y", (0, d)), ("-y", (0, -d))):
            out.append((f"shift_{k}{tag}", shift(xy, dx, dy)))
    for s in scales:
        out.append((f"scale_{s}", scale_about(xy, s, centre)))
    out += [("flip_h", flip_h(xy, width)), ("flip_v", flip_v(xy, height)),
            ("rot180", rot180(xy, width, height)), ("transpose", transpose(xy))]
    return out


def is_fine(name, fine=FINE_CONTROLS):
    return any(name == f or name.startswith(f + "+") or name.startswith(f + "-") for f in fine)


def mismatch_flags(rowcol, flags_by_rc, own_rowcol):
    """Flags of another section re-indexed onto this section's (row, col) order."""
    lut = {(int(r), int(c)): bool(f) for (r, c), f in zip(own_rowcol, flags_by_rc)}
    return np.array([lut[(int(r), int(c))] for r, c in rowcol], dtype=bool)


def control_table(img, scale, xy, flags, width, height, pitch_px, other_flags=()):
    """AUC of the native geometry and every control. ``other_flags``: [(name, flags)] mismatches."""
    native = auc(flags, sample(img, xy, scale))
    rows = [dict(name=n, auc=auc(flags, sample(img, c, scale)), kind="fine" if is_fine(n) else "gross")
            for n, c in controls(xy, width, height, pitch_px)]
    v = sample(img, xy, scale)
    rows += [dict(name=n, auc=auc(f, v), kind="gross") for n, f in other_flags]
    return native, rows


def control_verdict(native, rows, margin=THRESHOLDS["gross_margin_min"], fine_set=None):
    """pass: native beats every fine control and every gross control by ``margin``.
    ``fine_set`` re-classifies controls (v2); default keeps each row's own kind."""
    if fine_set is not None:
        rows = [dict(r, kind="fine" if is_fine(r["name"], fine_set) else "gross") for r in rows]
    fine = [r["auc"] for r in rows if r["kind"] == "fine" and np.isfinite(r["auc"])]
    gross = [r["auc"] for r in rows if r["kind"] == "gross" and np.isfinite(r["auc"])]
    beats_fine = all(native > a for a in fine)
    gross_margin = native - max(gross) if gross else float("nan")
    return dict(beats_fine=bool(beats_fine), gross_margin=float(gross_margin),
                worst_gross=max(rows, key=lambda r: r["auc"] if r["kind"] == "gross" else -1)["name"],
                passed=bool(beats_fine and gross_margin >= margin))


def best_shift(img, scale, xy, flags, max_px, step_px):
    """Grid search of a global translation maximising AUC. Returns (dx, dy, auc, native_auc)."""
    steps = np.arange(-max_px, max_px + step_px / 2, step_px)
    best = (0.0, 0.0, -1.0)
    for dx in steps:
        for dy in steps:
            a = auc(flags, sample(img, shift(xy, dx, dy), scale))
            # Prefer the smaller displacement on exact ties.
            if a > best[2] + 1e-12 or (abs(a - best[2]) <= 1e-12 and np.hypot(dx, dy) < np.hypot(*best[:2])):
                best = (float(dx), float(dy), a)
    return best[0], best[1], best[2], auc(flags, sample(img, xy, scale))


def regions(xy, grid=(3, 2)):
    """Region index (row * gx + col) of each point over the bounding box of ``xy``."""
    xy = np.asarray(xy, dtype=float)
    lo = xy.min(axis=0)
    span = np.maximum(xy.max(axis=0) - lo, 1e-9)
    gx, gy = grid
    col = np.minimum(((xy[:, 0] - lo[0]) / span[0] * gx).astype(int), gx - 1)
    row = np.minimum(((xy[:, 1] - lo[1]) / span[1] * gy).astype(int), gy - 1)
    return row * gx + col


def local_shifts(img, scale, xy, flags, pitch_px, grid=(3, 2), max_pitch=1.0, step_pitch=0.1,
                 min_class=THRESHOLDS["region_min_class"]):
    """Per-region best translation over the in-tissue bounding box. Regions lacking either class
    (interior or empty) report ``None``: only the tissue boundary carries registration signal."""
    xy = np.asarray(xy, dtype=float)
    flags = np.asarray(flags, dtype=bool)
    reg = np.full(len(xy), -1)
    reg[flags] = regions(xy[flags], grid)
    # Assign out-of-tissue spots to the nearest in-tissue spot's region (boundary context).
    if flags.any() and (~flags).any():
        _, nn = cKDTree(xy[flags]).query(xy[~flags])
        out_reg = reg[flags][nn]
        d, _ = cKDTree(xy[flags]).query(xy[~flags])
        out_reg[d > 1.5 * pitch_px] = -1
        reg[~flags] = out_reg
    res = []
    for r in range(grid[0] * grid[1]):
        m = reg == r
        n_in, n_out = int((m & flags).sum()), int((m & ~flags).sum())
        if n_in < min_class or n_out < min_class:
            res.append(dict(region=r, n_in=n_in, n_out=n_out, dx_pitch=None, dy_pitch=None, auc=None))
            continue
        dx, dy, a, a0 = best_shift(img, scale, xy[m], flags[m], max_pitch * pitch_px, step_pitch * pitch_px)
        res.append(dict(region=r, n_in=n_in, n_out=n_out, dx_pitch=dx / pitch_px, dy_pitch=dy / pitch_px,
                        auc=a, native_auc=a0))
    return res


def otsu(values, bins=256):
    v = np.asarray(values, dtype=float).ravel()
    hist, edges = np.histogram(v, bins=bins)
    mids = (edges[:-1] + edges[1:]) / 2
    w0 = np.cumsum(hist)
    w1 = w0[-1] - w0
    s0 = np.cumsum(hist * mids)
    m0 = s0 / np.maximum(w0, 1)
    m1 = (s0[-1] - s0) / np.maximum(w1, 1)
    between = w0 * w1 * (m0 - m1) ** 2
    return float(mids[int(np.argmax(between))])


def tissue_mask(dark, min_frac=1e-4, fill=True):
    """Image-only tissue mask: Otsu on smoothed darkness, holes optionally filled, specks removed."""
    from scipy.ndimage import label
    thr = otsu(dark)
    mask = dark > thr
    if fill:
        mask = binary_fill_holes(mask)
    lab, n = label(mask)
    if n:
        sizes = np.bincount(lab.ravel())
        keep = sizes >= max(1, min_frac * mask.size)
        keep[0] = False
        mask = keep[lab]
    return mask, thr


def spot_coverage(mask, xy, scale, diameter_px):
    """Approximate fraction of each spot disk covered by ``mask`` (box mean of side = diameter)."""
    size = max(1, int(round(diameter_px * scale)))
    frac = uniform_filter(mask.astype(np.float32), size=size, mode="constant")
    return sample(frac, xy, scale)


def mask_agreement(cov, flags, cut=0.5):
    flags = np.asarray(flags, dtype=bool)
    on = np.asarray(cov) >= cut
    return dict(in_on_mask=float(on[flags].mean()) if flags.any() else float("nan"),
                out_off_mask=float((~on[~flags]).mean()) if (~flags).any() else float("nan"),
                in_empty=int((flags & (np.asarray(cov) < 0.1)).sum()),
                out_full=int((~flags & (np.asarray(cov) > 0.9)).sum()))


def hex_neighbours(rowcol):
    """Visium neighbour index lists: (r, c +- 2) and (r +- 1, c +- 1)."""
    idx = {(int(r), int(c)): i for i, (r, c) in enumerate(rowcol)}
    offs = ((0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1))
    return [[idx[(int(r) + a, int(c) + b)] for a, b in offs if (int(r) + a, int(c) + b) in idx]
            for r, c in rowcol]


def boundary_masks(rowcol, flags):
    """(in-tissue spots touching out-of-tissue, out-of-tissue spots touching in-tissue)."""
    flags = np.asarray(flags, dtype=bool)
    nb = hex_neighbours(rowcol)
    b_in = np.array([f and any(not flags[j] for j in n) for f, n in zip(flags, nb)], dtype=bool)
    b_out = np.array([(not f) and any(flags[j] for j in n) for f, n in zip(flags, nb)], dtype=bool)
    return b_in, b_out


def fit_affine(src, dst):
    """Least-squares affine dst ~ [src, 1] @ A. Returns (A (3x2), residual norms)."""
    src = np.asarray(src, dtype=float)
    dst = np.asarray(dst, dtype=float)
    X = np.c_[src, np.ones(len(src))]
    A, *_ = np.linalg.lstsq(X, dst, rcond=None)
    return A, np.linalg.norm(X @ A - dst, axis=1)


def apply_affine(A, src):
    src = np.asarray(src, dtype=float)
    return np.c_[src, np.ones(len(src))] @ A


def lattice(rowcol, xy, spot_dia_px, spot_um=VISIUM_SPOT_UM):
    """Spot lattice regularity and scale consistency."""
    A, resid = fit_affine(np.asarray(rowcol, dtype=float)[:, ::-1], xy)  # (col, row) -> (x, y)
    d, _ = cKDTree(xy).query(xy, k=2)
    pitch = float(np.median(d[:, 1]))
    um_px_pitch = VISIUM_PITCH_UM / pitch
    um_px_dia = spot_um / spot_dia_px
    return dict(resid_max_px=float(resid.max()), resid_p95_px=float(np.percentile(resid, 95)),
                pitch_px=pitch, pitch_cv=float(np.std(d[:, 1]) / np.mean(d[:, 1])),
                um_per_px_pitch=um_px_pitch, um_per_px_dia=um_px_dia,
                pitch_dia_rel=float(abs(um_px_pitch - um_px_dia) / um_px_dia))


def orientation_from_affine(A):
    """Rotation (degrees) and mirror flag of a 2D affine's linear part (3x2 layout)."""
    L = A[:2, :].T  # 2x2 mapping src -> dst
    det = float(np.linalg.det(L))
    ang = float(np.degrees(np.arctan2(L[1, 0], L[0, 0])))
    return dict(det=det, mirrored=bool(det < 0), rotation_deg=ang,
                scale=float(np.sqrt(abs(det))))


def ring_contrast(img, scale, xy, dia_px, n=16):
    """Darkness at each centre minus the mean of a ring at 1.0 diameter radius (per point)."""
    xy = np.asarray(xy, dtype=float)
    centre = sample(img, xy, scale)
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ring = np.zeros(len(xy))
    for a in ang:
        ring += sample(img, xy + dia_px * np.array([np.cos(a), np.sin(a)]), scale)
    return centre - ring / n


def fiducial_visibility(img, scale, fid_xy, dia_px, pitch_px):
    """Median ring contrast at the recorded fiducials versus the same frame shifted by half a
    fiducial pitch in 4 directions (controls). z = (true - mean(ctrl)) / sd(ctrl per-point pooled)."""
    true = ring_contrast(img, scale, fid_xy, dia_px)
    ctrls = [ring_contrast(img, scale, shift(fid_xy, dx, dy), dia_px)
             for dx, dy in ((pitch_px / 2, 0), (-pitch_px / 2, 0), (0, pitch_px / 2), (0, -pitch_px / 2))]
    pooled = np.concatenate(ctrls)
    sd = float(np.std(pooled)) or 1e-9
    return dict(median_true=float(np.median(true)), median_ctrl=float(np.median(pooled)),
                z=float((np.median(true) - np.median(pooled)) / (sd / np.sqrt(len(true)))),
                frac_true_positive=float((true > 0).mean()), frac_ctrl_positive=float((pooled > 0).mean()))


def corner_quadrants(fid_xy, names, width, height):
    """Image quadrant (TL/TR/BL/BR) of each named corner fiducial group's centroid."""
    out = {}
    names = np.asarray(names, dtype=object)
    for nm in sorted({n for n in names if n}):
        c = np.asarray(fid_xy, dtype=float)[names == nm].mean(axis=0)
        out[nm] = ("T" if c[1] < height / 2 else "B") + ("L" if c[0] < width / 2 else "R")
    return out


def fiducial_centroids(img, scale, fid_xy, dia_px, iters=2, glass=None):
    """Refine each recorded fiducial centre by a background-subtracted darkness centroid.

    Window radius 0.65 diameter (neighbouring fiducials start beyond ~0.93 diameter at the
    Visium frame pitch). Background is the median of a ring at 0.75 diameter, which lies in the
    gap between frame dots. A fiducial is *clean* when that ring reads as glass (< 25) and the
    disk centre is moderately dark (25-120): tissue-covered or debris-covered dots are excluded.
    v3 (``glass`` given, the image's 5th-percentile darkness): the clean rule is relative to the
    section's own glass level, ring < glass + 15 and 15 < centre - ring < 100, because the absolute
    v2 rule rejected every fiducial in sections whose glass reads 40-50.
    Returns (offset full-res px (n, 2) as refined - recorded, clean bool (n,)).
    """
    fid_xy = np.asarray(fid_xy, dtype=float)
    H, W = img.shape
    r_win = 0.65 * dia_px * scale
    ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    ring = np.stack([sample(img, fid_xy + 0.75 * dia_px * np.c_[np.cos(a), np.sin(a)], scale) for a in ang], 1)
    bg = np.median(ring, axis=1)
    centre = sample(img, fid_xy, scale)
    if glass is None:
        clean = (bg < 25) & (centre > 25) & (centre < 120)
    else:
        clean = (bg < glass + 15) & (centre - bg > 15) & (centre - bg < 100)
    off = np.full(fid_xy.shape, np.nan)
    R = int(np.ceil(r_win)) + 2
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    for i, (x, y) in enumerate(fid_xy * scale):
        cx, cy = x, y
        ok = True
        for _ in range(iters):
            ix, iy = int(round(cx)), int(round(cy))
            if ix - R < 0 or iy - R < 0 or ix + R >= W or iy + R >= H:
                ok = False
                break
            win = img[iy - R:iy + R + 1, ix - R:ix + R + 1]
            d = np.hypot(xx + ix - cx, yy + iy - cy)
            w = np.clip(win - bg[i], 0, None) * (d <= r_win)
            if w.sum() <= 0:
                ok = False
                break
            cx = float((w * (xx + ix)).sum() / w.sum())
            cy = float((w * (yy + iy)).sum() / w.sum())
        if ok:
            off[i] = [cx / scale - fid_xy[i, 0], cy / scale - fid_xy[i, 1]]
    clean &= np.isfinite(off).all(axis=1)
    return off, clean


def fiducial_displacement(off, clean, fid_xy, um_per_px):
    """Global offset, local spread and scale deviation from refined fiducial centres (in um)."""
    o = np.asarray(off)[clean]
    xy = np.asarray(fid_xy, dtype=float)[clean]
    if len(o) < 3:
        return dict(n_clean=int(len(o)))
    med = np.median(o, axis=0)
    dev = np.linalg.norm(o - med, axis=1)
    A, resid = fit_affine(xy, xy + o)
    ori = orientation_from_affine(A)
    return dict(n_clean=int(len(o)), global_um=float(np.linalg.norm(med) * um_per_px),
                global_dx_um=float(med[0] * um_per_px), global_dy_um=float(med[1] * um_per_px),
                local_p95_um=float(np.percentile(dev, 95) * um_per_px), local_max_um=float(dev.max() * um_per_px),
                scale_rel=float(abs(ori["scale"] - 1)), rotation_deg=ori["rotation_deg"],
                affine_resid_p95_um=float(np.percentile(resid, 95) * um_per_px))
