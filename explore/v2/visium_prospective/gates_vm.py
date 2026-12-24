"""Pre-freeze gates G1, G2, G3, G5 (metadata + image pixels only).  Runs on the ephemeral CPU VM.

HARD RULE: no RNA count array of any cohort is opened.  The ONLY matrix-file access is `read_feature_names`, which
opens an HDF5 file and reads exactly the three datasets /matrix/features/{name,id,feature_type} (or a
features.tsv.gz).  `H5_ACCESS_LOG` records every dataset path ever touched; the run asserts that no path outside the
allow-list was opened and writes the log into the result JSON.

Usage:  python gates_vm.py COHORT WORKDIR OUTDIR     COHORT in {lung, brca, liver}

Pre-freeze recovery R1 (24 Dec 2026): GSE359140 patient3 / patient5 / patient6 have a deposited HE.tif that is a 2x-downsampled
CROP of the Space Ranger frame (not the frame itself).  Their frame is recovered by recover_frames_vm.py (alignment.json chain,
fullres = A @ he + t, A and t stored per section in gates_results.json -> frame_recovery) and gated here with
`image_gates_recovered`; downstream patch extraction must map full-res Space Ranger coordinates into HE.tif pixels with
he = inv(A) @ (fullres - t) and use the HE.tif pixel size (0.3445 um/px), never the full-res 0.172 um/px.
"""
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import zipfile
from pathlib import Path

import numpy as np

BUCKET = "gs://agrosbio-morphot-data/staging"
MASK_UM_PER_PX = 4.0           # frozen G2/G3 mask resolution
PATCH_UM = 112.0
SPOT_UM = 55.0
ERODE_UM = 56.0
H5_ALLOWED = {"/matrix/features/name", "/matrix/features/id", "/matrix/features/feature_type"}
H5_ACCESS_LOG = []

MASK_SPEC = {
    "resolution_um_per_px": MASK_UM_PER_PX,
    "downsample": "cv2.INTER_AREA from full resolution using the pitch-derived mpp",
    "white_point": "per-channel median of the pixels in the brightest 20% of luminance (Rec.601); image divided by white point, clipped to [0,255]",
    "statistic": "saturation S = 1 - min(R,G,B)/max(R,G,B) on the white-balanced image",
    "threshold": "Otsu on S over non-padding pixels (pixels with all channels in {0,255} identically 0 or 255 are padding), clipped to [0.04, 0.30]",
    "cleanup": "binary opening with a 3x3 square, then removal of connected components < 2000 um^2",
    "erosion": f"binary erosion by a disc of radius {ERODE_UM} um for the interior-eroded sensitivity",
}

ORIENT = ["identity", "flipud", "fliplr", "rot180", "transpose", "rot90", "rot270", "antitranspose"]


PARTIAL = {"path": None}


def flush(cohort, secs):
    if PARTIAL["path"]:
        json.dump({"cohort": cohort, "partial": True, "sections": secs}, open(PARTIAL["path"], "w"), default=float)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sh(cmd):
    log("$", cmd)
    subprocess.run(cmd, shell=True, check=True)


# ----------------------------------------------------------------------------------------------------------
# feature names only (the single, explicit metadata-only exception for G5)
def read_feature_names(path_or_bytes, kind):
    """Return dict(name=[...], id=[...], feature_type=[...]).  kind: 'h5' or 'tsv_gz'."""
    if kind == "tsv_gz":
        rows = [l.rstrip("\n").split("\t") for l in gzip.open(path_or_bytes, "rt", encoding="utf-8")]
        return {"id": [r[0] for r in rows], "name": [r[1] for r in rows],
                "feature_type": [r[2] if len(r) > 2 else "Gene Expression" for r in rows]}
    import h5py
    out = {}
    with h5py.File(path_or_bytes, "r") as f:
        for key in ("name", "id", "feature_type"):
            p = f"/matrix/features/{key}"
            assert p in H5_ALLOWED
            H5_ACCESS_LOG.append(p)
            out[key] = [x.decode() if isinstance(x, bytes) else str(x) for x in f[p][()]]
    return out


def feature_summary(ft, molf):
    names = [n.strip() for n, t in zip(ft["name"], ft["feature_type"]) if t == "Gene Expression"]
    cnt = {}
    for n in names:
        cnt[n.upper()] = cnt.get(n.upper(), 0) + 1
    dup = sorted(k for k, v in cnt.items() if v > 1)
    h = hashlib.sha256("\n".join(f"{i}\t{n}\t{t}" for i, n, t in zip(ft["id"], ft["name"], ft["feature_type"])).encode()).hexdigest()
    return {"n_features": len(ft["name"]), "n_gene_expression": len(names), "feature_types": sorted(set(ft["feature_type"])),
            "n_unique_symbols": len(cnt), "duplicated_symbols": dup, "feature_table_sha256": h,
            "n_molf_in_table": len({n for n in cnt} & molf), "symbols": sorted(cnt)}


# ----------------------------------------------------------------------------------------------------------
# G1: lattice geometry
def read_positions(raw, name):
    """raw: bytes of csv or parquet (decompressed).  Columns are located by NAME (header present) or by position (10x list)."""
    import pandas as pd
    if name.endswith(".parquet"):
        df = pd.read_parquet(io.BytesIO(raw))
    else:
        txt = raw.decode("utf-8")
        first = txt.split("\n", 1)[0].lower()
        if "in_tissue" in first:
            df = pd.read_csv(io.StringIO(txt), low_memory=False)
        else:
            df = pd.read_csv(io.StringIO(txt), header=None, low_memory=False,
                             names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"])
    df.columns = [str(c).lower() for c in df.columns]
    if "barcode" not in df.columns:
        df = df.rename(columns={df.columns[0]: "barcode"})
    for c in ("in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"])
    return {"barcode": df["barcode"].astype(str).to_numpy(), "in_tissue": df["in_tissue"].to_numpy().astype(int),
            "arow": df["array_row"].to_numpy().astype(float), "acol": df["array_col"].to_numpy().astype(float),
            "py": df["pxl_row_in_fullres"].to_numpy().astype(float), "px": df["pxl_col_in_fullres"].to_numpy().astype(float)}


def lattice_fit(pos, hd, pitch_um):
    """Affine fit (pixels from physical lattice coordinates, over the COMPLETE lattice, both axes)."""
    if hd:
        x_um, y_um = pos["acol"] * pitch_um, pos["arow"] * pitch_um
    else:
        x_um, y_um = pos["acol"] * (pitch_um / 2.0), pos["arow"] * (pitch_um / 2.0) * math.sqrt(3.0)
    n = len(x_um)
    idx = np.arange(n)
    if n > 400000:
        idx = np.random.default_rng(0).choice(n, 400000, replace=False)
    A = np.c_[x_um[idx], y_um[idx], np.ones(len(idx))]
    cx, *_ = np.linalg.lstsq(A, pos["px"][idx], rcond=None)
    cy, *_ = np.linalg.lstsq(A, pos["py"][idx], rcond=None)
    M = np.array([[cx[0], cx[1]], [cy[0], cy[1]]])          # [px,py]^T = M [x_um,y_um]^T + t
    res = np.c_[A @ cx - pos["px"][idx], A @ cy - pos["py"][idx]]
    sv = np.linalg.svd(M, compute_uv=False)
    sx, sy = float(np.linalg.norm(M[:, 0])), float(np.linalg.norm(M[:, 1]))
    ang = math.degrees(math.atan2(M[1, 0], M[0, 0]))
    out = {"mpp_x": 1.0 / sx, "mpp_y": 1.0 / sy, "mpp_svd": [1.0 / float(sv[0]), 1.0 / float(sv[1])],
           "axis_ratio_mpp_x_over_y": sy / sx, "det_sign": int(np.sign(np.linalg.det(M))), "rotation_deg": ang,
           "residual_rms_px": float(np.sqrt((res ** 2).sum(1).mean())), "n_lattice": int(n),
           "mpp_lattice": float(1.0 / math.sqrt(abs(np.linalg.det(M))))}
    # nearest-neighbour pitch (median over a subsample of the lattice)
    from scipy.spatial import cKDTree
    sub = idx if len(idx) < 60000 else np.random.default_rng(1).choice(idx, 60000, replace=False)
    pts = np.c_[pos["px"], pos["py"]]
    d, _ = cKDTree(pts).query(pts[sub], k=2)
    out["median_nn_px"] = float(np.median(d[:, 1]))
    out["mpp_nn"] = pitch_um / out["median_nn_px"] if not hd else pitch_um / out["median_nn_px"]
    return out


def g1_record(pos, sf, hd, img_hw, hires_hw, aperio_mpp=None):
    pitch = 8.0 if hd else 100.0
    fit = lattice_fit(pos, hd, pitch)
    rec = {"pitch_um": pitch, "lattice": fit, "n_positions": int(len(pos["px"])), "n_in_tissue": int(pos["in_tissue"].sum())}
    spot_d = sf.get("spot_diameter_fullres")
    if spot_d:
        rec["mpp_spot_diameter"] = (8.0 if hd else SPOT_UM) / spot_d       # 55 / spot_diameter_fullres  (Visium), 8 / bin diameter (HD)
    if sf.get("microns_per_pixel"):
        rec["mpp_scalefactors_field"] = sf["microns_per_pixel"]
    if aperio_mpp:
        rec["mpp_aperio_header"] = aperio_mpp
    rec["mpp_pitch"] = fit["mpp_lattice"]
    if img_hw:
        rec["image_hw_px"] = list(img_hw)
    if hires_hw and sf.get("tissue_hires_scalef"):
        exp = [hires_hw[0] / sf["tissue_hires_scalef"], hires_hw[1] / sf["tissue_hires_scalef"]]
        rec["hires_hw_px"] = list(hires_hw)
        rec["expected_fullres_hw_from_hires"] = exp
        if img_hw:
            rec["dim_rel_err_vs_expected"] = [abs(img_hw[0] - exp[0]) / exp[0], abs(img_hw[1] - exp[1]) / exp[1]]
    extent_x = (pos["px"].max() - pos["px"].min()) * fit["mpp_pitch"] if "mpp_pitch" in fit else None
    rec["lattice_extent_um"] = [float((pos["px"].max() - pos["px"].min()) * rec["mpp_pitch"]),
                                float((pos["py"].max() - pos["py"].min()) * rec["mpp_pitch"])]
    return rec


# ----------------------------------------------------------------------------------------------------------
# images
def tiff_dims(path):
    import tifffile
    with tifffile.TiffFile(path) as t:
        p = t.pages[0]
        desc = p.description or ""
        m = re.search(r"MPP\s*=\s*([0-9.]+)", desc)
        return list(p.shape[:2]), (float(m.group(1)) if m else None), int(p.shape[2]) if len(p.shape) > 2 else 1


def load_rgb(path):
    import tifffile
    a = tifffile.imread(path, key=0)
    if a.ndim == 2:
        a = np.stack([a] * 3, -1)
    if a.shape[2] == 4:
        a = a[:, :, :3]
    if a.dtype != np.uint8:
        a = (a.astype(np.float32) / (65535.0 if a.dtype == np.uint16 else 1.0)).clip(0, 255).astype(np.uint8)
    return a


def otsu(v, bins=256):
    h, e = np.histogram(v, bins=bins, range=(0, 1))
    h = h.astype(float)
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    var = w0 * w1 * (m0 - m1) ** 2
    return float(c[int(np.argmax(var))])


def _clean(m, ndi):
    m = ndi.binary_opening(m, structure=np.ones((3, 3), bool))
    lab, n = ndi.label(m)
    if n:
        sizes = ndi.sum(m, lab, range(1, n + 1))
        keep = np.zeros(n + 1, bool)
        keep[1:] = sizes * MASK_UM_PER_PX ** 2 >= 2000.0
        m = keep[lab]
    return m


def tissue_mask_and_gray(rgb, mpp):
    """Frozen G2/G3 masks (see MASK_SPEC) at 4 um/px.  Returns ({'sat': mask, 'min': mask}, gray uint8, stats).
    'sat': saturation of the white-balanced image, Otsu clipped to [0.04, 0.30].
    'min': 1 - min(R,G,B)/255 of the white-balanced image (separates pale/dark tissue from glass), Otsu clipped to [0.05, 0.40]."""
    import cv2
    from scipy import ndimage as ndi
    f = mpp / MASK_UM_PER_PX
    small = cv2.resize(rgb, (max(1, int(round(rgb.shape[1] * f))), max(1, int(round(rgb.shape[0] * f)))), interpolation=cv2.INTER_AREA)
    x = small.astype(np.float32)
    lum = 0.299 * x[..., 0] + 0.587 * x[..., 1] + 0.114 * x[..., 2]
    pad = (small.min(2) == small.max(2)) & ((small[..., 0] == 0) | (small[..., 0] == 255))
    valid = ~pad
    if valid.sum() < 100:
        valid = np.ones_like(valid)
    thr = np.percentile(lum[valid], 80)
    sel = valid & (lum >= thr)
    white = np.maximum(np.array([np.median(x[..., c][sel]) for c in range(3)]), 1.0)
    bal = np.clip(x / white * 255.0, 0, 255)
    mx, mn = bal.max(2), bal.min(2)
    S = 1.0 - mn / np.maximum(mx, 1.0)
    M = 1.0 - mn / 255.0
    masks, st = {}, {"white_point": white.tolist(), "padding_fraction": float(pad.mean()), "mask_hw": list(small.shape[:2])}
    for name, feat, lo, hi in (("sat", S, 0.04, 0.30), ("min", M, 0.05, 0.40)):
        t = float(np.clip(otsu(np.clip(feat[valid], 0, 1)), lo, hi))
        m = _clean((feat >= t) & valid, ndi)
        masks[name] = m
        st[name] = {"otsu_threshold": t, "tissue_fraction_of_image": float(m.mean())}
    gray = lum.clip(0, 255).astype(np.uint8)
    return masks, gray, st


def image_gates(rgb, pos, mpp, hd, hires, sf):
    """G2 + G3 for both mask variants, and the image-to-image NCC against 10x's hires image.  The transform that decides
    the orientation (NCC first, Dice tie-broken second) is applied to the mask BEFORE the G3 coverage counts."""
    masks, gray, st = tissue_mask_and_gray(rgb, mpp)
    ncc = hires_ncc(gray, hires, mpp, sf["tissue_hires_scalef"])
    prefer = ncc["best_transform"] if (ncc["best_ncc"] >= 0.90 and ncc["best_ncc"] - ncc["identity_ncc"] >= 0.05) else None
    out = {"mask_stats": st, "hires_ncc": ncc, "ncc_preferred_transform": prefer, "variants": {}}
    for v, m in masks.items():
        g2 = g2_orientation(m, pos, mpp, 8.0 if hd else SPOT_UM, prefer)
        g2["action"], g2["reason"] = g2_rule(g2, hd)
        final = g2["chosen_transform"] or g2["best_transform"]
        mt = transform_mask(m, ORIENT.index(final))
        rec = {"G2": g2, "G3_transform_applied": final, "G3": g3_coverage(mt, pos, mpp, hd)}
        if hd:
            rec["G3_hd_tiles"] = hd_tiles(pos, mt, mpp)
        out["variants"][v] = rec
    return out


def image_gates_recovered(rgb, pos, mpp, hd, ncc_rec):
    """G2 + G3 for a section whose HE.tif frame was RECOVERED by an explicit affine (recover_frames_vm.py): `pos` holds the
    positions already expressed in HE.tif pixels and `ncc_rec` is the image-to-image NCC of HE.tif rendered through that
    affine into the Space Ranger hires frame.  The recovered affine is the (verified) frame, so G2 runs with the identity
    transform as `prefer`; no dihedral search can override it."""
    masks, gray, st = tissue_mask_and_gray(rgb, mpp)
    out = {"mask_stats": st, "hires_ncc": ncc_rec, "ncc_preferred_transform": "identity", "variants": {}}
    for v, m in masks.items():
        g2 = g2_orientation(m, pos, mpp, 8.0 if hd else SPOT_UM, "identity")
        g2["action"], g2["reason"] = g2_rule(g2, hd)
        rec = {"G2": g2, "G3_transform_applied": "identity", "G3": g3_coverage(m, pos, mpp, hd)}
        out["variants"][v] = rec
    return out


def integral(m):
    return np.pad(np.cumsum(np.cumsum(m.astype(np.float64), 0), 1), ((1, 0), (1, 0)))


def box_mean(ii, cy, cx, half, H, W):
    """Mean of mask in box (clipped to image); returns (mean over in-image pixels, fraction of box inside image)."""
    y0, y1 = np.round(cy - half).astype(int), np.round(cy + half).astype(int)
    x0, x1 = np.round(cx - half).astype(int), np.round(cx + half).astype(int)
    full = np.maximum(y1 - y0, 1) * np.maximum(x1 - x0, 1)
    y0c, y1c, x0c, x1c = np.clip(y0, 0, H), np.clip(y1, 0, H), np.clip(x0, 0, W), np.clip(x1, 0, W)
    s = ii[y1c, x1c] - ii[y0c, x1c] - ii[y1c, x0c] + ii[y0c, x0c]
    area = np.maximum((y1c - y0c) * (x1c - x0c), 1)
    inside = (y1c - y0c) * (x1c - x0c) / full
    return s / area, inside, s / full


def transform_mask(m, k):
    return [m, m[::-1], m[:, ::-1], m[::-1, ::-1], m.T, np.rot90(m, -1), np.rot90(m, 1), m.T[::-1, ::-1]][k]


def dice(a, b):
    s = a.sum() + b.sum()
    return float(2.0 * (a & b).sum() / s) if s else 1.0


def g2_orientation(mask, pos, mpp, unit_um, prefer=None):
    """Dice(in_tissue, mask-at-spot) for the 8 dihedral transforms, plus a (scale, shift) search at the best transform.
    Coordinates (pxl_*) are kept as deposited; the TRANSFORM is applied to the image mask."""
    px = pos["px"] * mpp / MASK_UM_PER_PX
    py = pos["py"] * mpp / MASK_UM_PER_PX
    n = len(px)
    rng = np.random.default_rng(0)
    sub = np.arange(n) if n <= 6000 else np.sort(rng.choice(n, 6000, replace=False))
    it = pos["in_tissue"] == 1
    half = (unit_um / 2.0) / MASK_UM_PER_PX
    res = {}
    for k, name in enumerate(ORIENT):
        mk = transform_mask(mask, k)
        ii = integral(mk)
        frac, inside, _ = box_mean(ii, py, px, half, mk.shape[0], mk.shape[1])
        res[name] = dice(it, (frac >= 0.5) & (inside > 0.5))
        if name == "identity":
            mp = (frac >= 0.5) & (inside > 0.5)
            ident_pr = {"frac_in_tissue_spots_with_mask": float((mp & it).sum() / max(it.sum(), 1)),
                        "frac_masked_spots_in_tissue": float((mp & it).sum() / max(mp.sum(), 1)), "n_in_tissue": int(it.sum())}
    ranked = sorted(res.items(), key=lambda kv: -kv[1])
    best, second = ranked[0], ranked[1]
    out = {"identity_precision_recall": ident_pr, "dice_by_transform": res, "best_transform": best[0], "best_dice": best[1], "second_transform": second[0],
           "second_dice": second[1], "identity_dice": res["identity"]}
    # frozen tie-breaker: identity wins if within 0.02 of the best; else tie (<0.02 gap) between non-identity transforms is ambiguous
    if prefer is not None:
        chosen, tie = prefer, False                      # image-to-image NCC against the Space Ranger hires image decides
    elif res["identity"] >= best[1] - 0.02:
        chosen, tie = "identity", False
    elif best[1] - second[1] < 0.02:
        chosen, tie = None, True
    else:
        chosen, tie = best[0], False
    out["chosen_transform"] = chosen
    out["chosen_by"] = "hires_ncc" if prefer is not None else "dice"
    out["dice_at_chosen"] = res[chosen] if chosen else None
    out["ambiguous_tie"] = tie
    # translation / scale search at the chosen (or best) transform
    k = ORIENT.index(chosen or best[0])
    mk = transform_mask(mask, k)
    ii = integral(mk)
    H, W = mk.shape
    pitch_px = (100.0 if unit_um > 20 else 8.0) / MASK_UM_PER_PX
    cy0, cx0 = py[it].mean() if it.any() else py.mean(), px[it].mean() if it.any() else px.mean()
    best_s = (-1, None)
    for sc in np.arange(0.85, 1.1501, 0.025):
        for dy in np.arange(-3, 3.01, 0.5):
            for dx in np.arange(-3, 3.01, 0.5):
                yy = cy0 + (py[sub] - cy0) * sc + dy * pitch_px
                xx = cx0 + (px[sub] - cx0) * sc + dx * pitch_px
                fr, ins, _ = box_mean(ii, yy, xx, half, H, W)
                d = dice(it[sub], (fr >= 0.5) & (ins > 0.5))
                if d > best_s[0]:
                    best_s = (d, (float(sc), float(dy), float(dx)))
    fr, ins, _ = box_mean(ii, py[sub], px[sub], half, H, W)
    d0 = dice(it[sub], (fr >= 0.5) & (ins > 0.5))
    out["search"] = {"subsample": int(len(sub)), "dice_at_zero_shift_unit_scale": d0, "best_dice": best_s[0],
                     "best_scale": best_s[1][0], "best_shift_pitches_y": best_s[1][1], "best_shift_pitches_x": best_s[1][2],
                     "best_shift_um_y": best_s[1][1] * (100.0 if unit_um > 20 else 8.0),
                     "best_shift_um_x": best_s[1][2] * (100.0 if unit_um > 20 else 8.0)}
    return out


def g2_rule(o, hd):
    """Frozen action rule.  Returns (action, reason)."""
    bd = o["best_dice"]
    if o["ambiguous_tie"]:
        return "exclude", "tied non-identity transforms (gap < 0.02) with identity more than 0.02 worse"
    chosen = o["chosen_transform"]
    cd = o["dice_by_transform"][chosen]
    s = o["search"]
    shift_ok = (abs(s["best_shift_pitches_y"]) <= 0.5 and abs(s["best_shift_pitches_x"]) <= 0.5 and abs(s["best_scale"] - 1) <= 0.025)
    if cd < 0.70:
        return "drop", "Dice < 0.70"
    if cd < 0.80:
        if shift_ok:
            return "keep_flagged", "Dice in [0.70,0.80) and best (scale,shift) within 0.5 pitch / 2.5% of unit: keep, flag"
        return "drop", "Dice in [0.70,0.80) and the shift/scale search wants a displacement > 0.5 pitch or a scale off by > 2.5%"
    if not shift_ok:
        return "drop", "Dice >= 0.80 but shift/scale search finds displacement > 0.5 pitch or scale error > 2.5% (coordinate-frame mismatch)"
    return "keep" if chosen == "identity" else "keep_apply_transform", f"Dice {cd:.3f} with {chosen}"


def hires_ncc(gray_small, hires_png_bytes, mpp, scalef):
    """Image-to-image orientation check of the deposited full-res image against 10x's own hires PNG (the image Space
    Ranger saw): NCC under the 8 dihedral transforms.  Independent of spot positions."""
    import cv2
    from PIL import Image
    h = np.array(Image.open(io.BytesIO(hires_png_bytes)).convert("L"), dtype=np.float32)
    out = {}
    for k, name in enumerate(ORIENT):
        g = transform_mask(gray_small, k).astype(np.float32)
        g = cv2.resize(np.ascontiguousarray(g), (h.shape[1], h.shape[0]), interpolation=cv2.INTER_AREA)
        a, b = g - g.mean(), h - h.mean()
        out[name] = float((a * b).sum() / (np.sqrt((a * a).sum() * (b * b).sum()) + 1e-9))
    best = max(out, key=out.get)
    return {"ncc_by_transform": out, "best_transform": best, "best_ncc": out[best], "identity_ncc": out["identity"]}


def g3_coverage(mask, pos, mpp, hd):
    """Tissue coverage of the 112 um patch, thresholds 0.50 / 0.90 / 0.95, 55 um footprint coverage, eroded interior."""
    from scipy import ndimage as ndi
    H, W = mask.shape
    px = pos["px"] * mpp / MASK_UM_PER_PX
    py = pos["py"] * mpp / MASK_UM_PER_PX
    it = pos["in_tissue"] == 1
    ii = integral(mask)
    r = int(round(ERODE_UM / MASK_UM_PER_PX))
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    er = ndi.binary_erosion(mask, structure=(yy ** 2 + xx ** 2 <= r * r), border_value=0)
    ci = np.clip(np.round(py).astype(int), 0, H - 1)
    cj = np.clip(np.round(px).astype(int), 0, W - 1)
    interior = er[ci, cj] & (py >= 0) & (py < H) & (px >= 0) & (px < W)

    def stats(sel, half_um, label):
        fr, ins, _ = box_mean(ii, py[sel], px[sel], half_um / MASK_UM_PER_PX, H, W)
        return fr, ins

    def one_unit(centres_sel, tag):
        fr, ins = stats(centres_sel, PATCH_UM / 2, tag)
        full_in = ins >= 0.999
        o = {"n_units": int(centres_sel.sum()), "patch_inside_image": int(full_in.sum())}
        for t in (0.50, 0.90, 0.95):
            o[f"tissue_fraction_ge_{t:.2f}"] = int((full_in & (fr >= t)).sum())
        o["interior_eroded_56um"] = int((full_in & interior[centres_sel]).sum())
        o["interior_eroded_and_ge_0.90"] = int((full_in & interior[centres_sel] & (fr >= 0.90)).sum())
        return o, fr

    out, fr = one_unit(it, "spots")
    out["mean_patch_tissue_fraction"] = float(fr.mean()) if len(fr) else None
    # tissue fraction inside the 55 um footprint (area-equal square of side 48.7 um)
    ffr, fins = stats(it, 48.7 / 2, "foot")
    out["footprint_fraction_ge_0.95"] = int(((fins >= 0.999) & (ffr >= 0.95)).sum())
    return out


# ----------------------------------------------------------------------------------------------------------
def png_hw(b):
    from PIL import Image
    im = Image.open(io.BytesIO(b))
    return [im.size[1], im.size[0]]


def gunzip_to(src_fileobj, dst):
    with gzip.GzipFile(fileobj=src_fileobj) as g, open(dst, "wb") as o:
        shutil.copyfileobj(g, o, 1 << 24)


def tar_members(tf):
    return {Path(m.name).name: m for m in tf.getmembers() if m.isfile()}


def hd_tiles(pos, mask, mpp):
    """HD 96 um tiles: 12x12 lattice of 8 um bins, origin at array index (0,0) of the deposited lattice."""
    ar = pos["arow"].astype(int)
    ac = pos["acol"].astype(int)
    tr, tc = ar // 12, ac // 12
    key = tr.astype(np.int64) * 100000 + tc
    import pandas as pd
    df = pd.DataFrame({"k": key, "it": pos["in_tissue"], "py": pos["py"], "px": pos["px"], "ar": ar, "ac": ac})
    g = df.groupby("k")
    agg = g.agg(n_bins=("it", "size"), n_in=("it", "sum"), py=("py", "mean"), px=("px", "mean"))
    # centre of the footprint = mean of bin centres; central 6x6 sub-square (48 um) shares the tile centre
    comp = agg[agg.n_bins == 144]
    res = {"tiles_total": int(len(agg)), "tiles_complete_144_bins_present": int(len(comp)),
           "tiles_incomplete_bins_absent_from_positions": int(len(agg) - len(comp)),
           "tiles_ge75pct_in_tissue": int((comp.n_in >= 108).sum()), "tiles_100pct_in_tissue": int((comp.n_in == 144).sum())}
    H, W = mask.shape
    ii = integral(mask)
    sel = comp[comp.n_in >= 108]
    if len(sel):
        py = sel.py.to_numpy() * mpp / MASK_UM_PER_PX
        px = sel.px.to_numpy() * mpp / MASK_UM_PER_PX
        fr, ins, _ = box_mean(ii, py, px, PATCH_UM / 2 / MASK_UM_PER_PX, H, W)
        for t in (0.50, 0.90, 0.95):
            res[f"tiles_ge75pct_and_patch_tissue_ge_{t:.2f}"] = int(((ins >= 0.999) & (fr >= t)).sum())
        res["tiles_100pct_and_patch_tissue_ge_0.50"] = int(((ins >= 0.999) & (fr >= 0.5) & (sel.n_in.to_numpy() == 144)).sum())
    return res


# ----------------------------------------------------------------------------------------------------------
def run_lung(work, out, molf):
    d = Path(work)
    sh(f"gcloud storage cp {BUCKET}/visium_ffpe_lung_gse273378/geo/GSE273378_RAW.tar {d}/RAW.tar")
    (d / "zen").mkdir(parents=True, exist_ok=True)
    sh(f"gcloud storage cp '{BUCKET}/visium_ffpe_lung_gse273378/zenodo_21842070/*' {d}/zen/")
    mapping = {r["GSM_ID"]: r["Filename"] for r in csv.DictReader(open(d / "zen" / "HE_image_GSM_mapping.csv", encoding="utf-8-sig"))}
    tf = tarfile.open(d / "RAW.tar")
    mem = tar_members(tf)
    secs = {}
    for gsm in sorted(mapping):
        pre = [n for n in mem if n.startswith(gsm + "_")]
        get = lambda suf: tf.extractfile(mem[[n for n in pre if n.endswith(suf)][0]]).read()
        pos_raw = gzip.decompress(get("tissue_positions_list.csv.gz"))
        sf = json.loads(gzip.decompress(get("scalefactors_json.json.gz")))
        hires = gzip.decompress(get("tissue_hires_image.png.gz"))
        tmp = d / f"{gsm}_features.tsv.gz"
        tmp.write_bytes(get("features.tsv.gz"))
        ft = read_feature_names(tmp, "tsv_gz")
        pos = read_positions(pos_raw, "x.csv")
        tif = d / "zen" / mapping[gsm]
        hw, aperio, spp = tiff_dims(tif)
        g1 = g1_record(pos, sf, False, hw, png_hw(hires), aperio)
        mpp = g1["mpp_pitch"]
        rgb = load_rgb(tif)
        ig = image_gates(rgb, pos, mpp, False, hires, sf)
        del rgb
        secs[gsm] = {"image_file": mapping[gsm], "flipped_in_name": "flipped" in mapping[gsm], "samples_per_pixel": spp,
                     "G1": g1, "image_gates": ig, "features": feature_summary(ft, molf)}
        log(gsm, mapping[gsm], "mpp_pitch", round(mpp, 5), {v: round(r["G2"]["best_dice"], 3) for v, r in ig["variants"].items()}, ig["hires_ncc"]["best_transform"])
        tmp.unlink()
        flush("lung", secs)
    return {"sections": secs}


def run_brca(work, out, molf):
    d = Path(work)
    sh(f"gcloud storage cp {BUCKET}/visium_hd_breast_prostate_gse359140/geo/GSE359140_RAW.tar {d}/RAW.tar")
    tf = tarfile.open(d / "RAW.tar")
    mem = tar_members(tf)
    gsms = sorted({n.split("_")[0] for n in mem if "_SIMPlex_vis" in n and n.endswith("_HE.tif.gz")})
    secs = {}
    for gsm in gsms:
        he_name = [n for n in mem if n.startswith(gsm + "_") and n.endswith("_HE.tif.gz")][0]
        hd = "visHD" in he_name
        lab = re.search(r"vis(?:HD)?(BC|PC)_([A-Za-z0-9_]+?)_HE", he_name)
        label = f"{lab.group(1)}:{lab.group(2)}"
        pre = [n for n in mem if n.startswith(gsm + "_") and "SIMPlex" not in n or n.startswith(gsm + "_") and n.endswith("alignment.json.gz")]
        sub = lambda suf: [n for n in mem if n.startswith(gsm + "_") and n.endswith(suf) and "SIMPlex" not in n]
        pos_n = (sub("tissue_positions.parquet.gz") or sub("tissue_positions.csv.gz"))[0]
        pos = read_positions(gzip.decompress(tf.extractfile(mem[pos_n]).read()), pos_n[:-3])
        sf = json.loads(gzip.decompress(tf.extractfile(mem[sub("scalefactors_json.json.gz")[0]]).read()))
        hires = gzip.decompress(tf.extractfile(mem[sub("tissue_hires_image.png.gz")[0]]).read())
        al_l = [n for n in mem if n.startswith(gsm + "_") and n.endswith("alignment.json.gz")]
        al = json.loads(gzip.decompress(tf.extractfile(mem[al_l[0]]).read())) if al_l else {"_alignment_json_absent": True}
        h5 = d / f"{gsm}.h5"
        h5.write_bytes(tf.extractfile(mem[sub("filtered_feature_bc_matrix.h5")[0]]).read())
        ft = read_feature_names(h5, "h5")
        h5.unlink()
        al_keys = {k: (type(v).__name__ if not isinstance(v, (int, float, str)) else v) for k, v in al.items()}
        rec = {"label": label, "assay": "HD 8um" if hd else "CytAssist 55um", "alignment_json_keys": al_keys,
               "alignment_json_bytes": len(json.dumps(al)), "features": feature_summary(ft, molf), "images": {}}
        cyt_n = he_name.replace("_HE.tif.gz", "_CytAssist.tif.gz")
        for nm, member in (("HE", he_name), ("CytAssist", cyt_n)):
            tif = d / f"{gsm}_{nm}.tif"
            gunzip_to(tf.extractfile(mem[member]), tif)
            hw, aperio, spp = tiff_dims(tif)
            rec["images"][nm] = {"hw": hw, "samples_per_pixel": spp, "aperio_mpp": aperio, "bytes": tif.stat().st_size}
            g1 = g1_record(pos, sf, hd, hw, png_hw(hires))
            rec["images"][nm]["G1_if_this_image_owns_coordinates"] = g1
            mpp = g1["mpp_pitch"]
            if nm == "CytAssist" and rec["images"]["HE"]["G1_if_this_image_owns_coordinates"].get("dim_rel_err_vs_expected"):
                pass
            rgb = load_rgb(tif)
            rec["images"][nm]["image_gates"] = image_gates(rgb, pos, mpp, hd, hires, sf)
            del rgb
            tif.unlink()
        rec["scalefactors"] = sf
        # frame owner = the image whose full-res dims match hires/hires_scalef (and whose Dice is higher)
        def err(nm):
            e = rec["images"][nm]["G1_if_this_image_owns_coordinates"].get("dim_rel_err_vs_expected", [9, 9])
            return max(e)
        he_e, cy_e = err("HE"), err("CytAssist")
        he_d = {v: r["G2"]["best_dice"] for v, r in rec["images"]["HE"]["image_gates"]["variants"].items()}
        cy_d = {v: r["G2"]["best_dice"] for v, r in rec["images"]["CytAssist"]["image_gates"]["variants"].items()}
        rec["coordinate_frame_owner"] = {"HE_dim_rel_err": he_e, "CytAssist_dim_rel_err": cy_e, "HE_best_dice": he_d,
                                         "CytAssist_best_dice": cy_d,
                                         "owner": "HE" if (he_e < cy_e) else "CytAssist"}
        secs[gsm] = rec
        flush("brca", secs)
        log(gsm, label, "owner", rec["coordinate_frame_owner"]["owner"], "dice HE/Cyt", he_d, cy_d)
    return {"sections": secs}


def run_liver(work, out, molf):
    d = Path(work)
    sh(f"gcloud storage cp {BUCKET}/visium_hd_liver_zenodo24721402/zenodo_24721402/VisiumHD.zip {d}/VisiumHD.zip")
    z = zipfile.ZipFile(d / "VisiumHD.zip")
    names = {i.filename: i for i in z.infolist()}
    secs = {}
    units = {"M1": "VisiumHD_updated/M1/", "M2": "VisiumHD_updated/M2/", "M6_M2": "VisiumHD_updated/M6_M2/"}
    posdf = {}
    for u, pre in units.items():
        pos_n = [n for n in (pre + "tissue_positions_8um.csv", pre + "tissue_positions_orig.csv") if n in names][0]
        pos = read_positions(z.read(pos_n), pos_n)
        sf = json.loads(z.read(pre + "scalefactors_json.json"))
        hires = z.read(pre + "tissue_hires_image.png")
        h5 = d / f"{u}.h5"
        h5.write_bytes(z.read(pre + "filtered_feature_bc_matrix_8um.h5"))
        ft = read_feature_names(h5, "h5")
        h5.unlink()
        tif = d / f"{u}.tif"
        with z.open(pre + "fullres_image.tif") as src, open(tif, "wb") as o:
            shutil.copyfileobj(src, o, 1 << 24)
        hw, aperio, spp = tiff_dims(tif)
        g1 = g1_record(pos, sf, True, hw, png_hw(hires))
        mpp = g1["mpp_pitch"]
        rgb = load_rgb(tif)
        ig = image_gates(rgb, pos, mpp, True, hires, sf)
        del rgb
        secs[u] = {"positions_file": pos_n, "scalefactors": sf, "G1": g1, "image_gates": ig, "features": feature_summary(ft, molf)}
        posdf[u] = pos
        tif.unlink()
        flush("liver", secs)
        log(u, "mpp_pitch", round(mpp, 5), {v: round(r["G2"]["best_dice"], 3) for v, r in ig["variants"].items()}, ig["hires_ncc"]["best_transform"])
    # M6 crop -> barcode mapping and M2-in-M6_M2 geometry (metadata + mask only)
    try:
        pre = "VisiumHD_updated/M6_M2/"
        full = posdf["M6_M2"]
        crop = read_positions(z.read(pre + "M6 only/8um/human_liver_M6_tissue_positions.csv"), "x.csv")
        sfc = json.loads(z.read(pre + "M6 only/8um/human_liver_M6_scalefactors_json.json"))
        bins = [l.strip().split(",")[0].strip('"') for l in z.read(pre + "M6_bins_8um.csv").decode().splitlines()]
        bins = [b for b in bins if b and b.lower() not in ("barcode", "bin", "")]
        idx = {b: i for i, b in enumerate(full["barcode"])}
        common = [i for i, b in enumerate(crop["barcode"]) if b in idx]
        j = np.array([idx[crop["barcode"][i]] for i in common])
        ci = np.array(common)
        dx = crop["px"][ci] - full["px"][j]
        dy = crop["py"][ci] - full["py"][j]
        slope = float(np.polyfit(full["px"][j], crop["px"][ci], 1)[0]) if len(j) > 10 else None
        secs["M6_crop_mapping"] = {
            "crop_positions_rows": int(len(crop["barcode"])), "crop_in_tissue": int(crop["in_tissue"].sum()),
            "crop_barcodes_found_in_M6_M2_positions": int(len(common)),
            "M6_bins_8um_csv_rows": int(len(bins)), "M6_bins_in_M6_M2_positions": int(sum(b in idx for b in bins)),
            "M6_bins_in_crop_positions": int(len(set(bins) & set(crop["barcode"]))),
            "pixel_offset_px_dx_median": float(np.median(dx)) if len(dx) else None, "pixel_offset_px_dy_median": float(np.median(dy)) if len(dy) else None,
            "pixel_offset_px_dx_mad": float(np.median(np.abs(dx - np.median(dx)))) if len(dx) else None,
            "pixel_offset_px_dy_mad": float(np.median(np.abs(dy - np.median(dy)))) if len(dy) else None,
            "px_scale_slope_crop_vs_full": slope, "crop_mpp": sfc.get("microns_per_pixel"),
            "crop_array_origin_equals_full": bool(np.all(crop["arow"][ci] == full["arow"][j]) and np.all(crop["acol"][ci] == full["acol"][j]))}
        # which of the M6_M2 bins lie in M2 tissue vs M6 tissue: in-tissue bins of M6_M2 not in M6_bins file
        m6set = set(bins)
        inm = full["in_tissue"] == 1
        is_m6 = np.array([b in m6set for b in full["barcode"]])
        secs["M6_crop_mapping"]["M6_M2_in_tissue_bins"] = int(inm.sum())
        secs["M6_crop_mapping"]["M6_M2_in_tissue_bins_in_M6_list"] = int((inm & is_m6).sum())
        secs["M6_crop_mapping"]["M6_M2_in_tissue_bins_not_in_M6_list_M2_tissue"] = int((inm & ~is_m6).sum())
        # shape comparison: M2 tissue region of M6_M2 vs standalone M2 section (in_tissue bin maps, dihedral + translation)
        def bin_map(p, sel):
            r = (p["arow"][sel] - p["arow"][sel].min()).astype(int)
            c = (p["acol"][sel] - p["acol"][sel].min()).astype(int)
            m = np.zeros((r.max() + 1, c.max() + 1), bool)
            m[r, c] = True
            return m
        a = bin_map(full, inm & ~is_m6)
        b = bin_map(posdf["M2"], posdf["M2"]["in_tissue"] == 1)
        from scipy.signal import fftconvolve
        from scipy.ndimage import zoom
        def shrink(m, f=8):
            h, w = (m.shape[0] // f) * f, (m.shape[1] // f) * f
            return m[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3)) > 0.3
        A, B = shrink(a), shrink(b)
        best = (0, None)
        for k, nm in enumerate(ORIENT):
            Bk = transform_mask(B, k).astype(float)
            cc = fftconvolve(A.astype(float), Bk[::-1, ::-1], mode="full")
            iou = cc.max() / (A.sum() + Bk.sum() - cc.max() + 1e-9)
            if iou > best[0]:
                best = (float(iou), nm)
        secs["M6_crop_mapping"]["M2_tissue_shape_best_iou_vs_standalone_M2"] = {"iou": best[0], "transform": best[1],
                                                                             "area_ratio_M6M2_M2tissue_over_standalone_M2": float(A.sum() / max(B.sum(), 1))}
    except Exception as e:  # noqa
        secs["M6_crop_mapping"] = {"error": repr(e)}
    return {"sections": secs}


def main():
    cohort, work, out = sys.argv[1], sys.argv[2], sys.argv[3]
    Path(work).mkdir(parents=True, exist_ok=True)
    Path(out).mkdir(parents=True, exist_ok=True)
    PARTIAL["path"] = str(Path(out) / f"partial_{cohort}.json")
    import yaml
    g = yaml.safe_load(open(Path(__file__).parent / "molf_genes.yaml"))
    genes = g if isinstance(g, list) else (g.get("genes") or list(g.values())[0])
    molf = {str(x).strip().upper() for x in genes}
    log("MoLF genes", len(molf))
    res = {"cohort": cohort, "mask_spec": MASK_SPEC, "molf_genes_n": len(molf), "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    res.update({"lung": run_lung, "brca": run_brca, "liver": run_liver}[cohort](work, out, molf))
    assert set(H5_ACCESS_LOG) <= H5_ALLOWED, H5_ACCESS_LOG
    res["h5_dataset_paths_accessed"] = sorted(set(H5_ACCESS_LOG))
    res["h5_open_calls"] = len(H5_ACCESS_LOG)
    res["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    json.dump(res, open(Path(out) / f"raw_gates_{cohort}.json", "w"), indent=1, default=float)
    log("done", cohort)


if __name__ == "__main__":
    main()
