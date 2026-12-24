"""Pre-freeze frame recovery for the GSE359140 CytAssist sections whose deposited HE.tif is a CROP of the Space Ranger frame.
Runs on the ephemeral CPU VM.  Metadata + image pixels only.

HARD RULE: no RNA count array is opened.  This script never opens any .h5 / matrix file (it never even lists one); the
extraction step that precedes it excludes every member whose name contains 'matrix' or ends in .h5.

Usage:  python recover_frames_vm.py XDIR OUTDIR GSM [GSM ...]
XDIR holds, per GSM: *_HE.tif, *_alignment.json, *_tissue_positions.csv, *_tissue_hires_image.png, *_scalefactors_json.json

Method (all steps are fixed before looking at any NCC):
 1. oligo (array row/col -> slide x,y -> CytAssist imageX,imageY) from alignment.json; verified: transform @ (x,y) == imageX,imageY.
 2. HE.tif pixel of each spot  h = inv(cytAssistInfo.transformImages) @ (imageX, imageY, 1).
 3. Space Ranger full-res pixel of each spot (tissue_positions.csv, pxl_col/pxl_row) p ~= A h + t : full 2x2 affine least
    squares over ALL spots of the lattice, residual reported.  This IS the frame: fullres = A @ HE + t.
 4. Independent check: render HE.tif through hires = tissue_hires_scalef * (A h + t) into the Space Ranger hires PNG and
    compute NCC (grayscale, over the valid footprint), plus wrong-orientation / shifted / rescaled nulls and a free
    cv2.matchTemplate search of the rendered image over the whole hires PNG (peak position vs the chain's position).
 5. G1 in HE.tif pixel units (lattice fit of the positions pushed through inv(A, t)); G2/G3 via gates_vm.image_gates_recovered.
"""
import glob
import gzip
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import gates_vm as G  # noqa: E402  (no h5 import happens at module import time)

SHRINK = 32          # integer area-average shrink of HE.tif before warping into the hires frame
NCC_PASS = 0.90


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load_section(X, g):
    import pandas as pd
    al = json.load(open(glob.glob(f"{X}/{g}_*alignment.json")[0]))
    pf = glob.glob(f"{X}/{g}_*tissue_positions.csv")[0]
    head = open(pf).readline().lower()
    if "in_tissue" in head:
        pos = pd.read_csv(pf)
    else:
        pos = pd.read_csv(pf, header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"])
    ol = pd.DataFrame(al["oligo"])
    m = pos.merge(ol, left_on=["array_row", "array_col"], right_on=["row", "col"], how="inner")
    sf = json.load(open(glob.glob(f"{X}/{g}_*scalefactors_json.json")[0]))
    hires = open(glob.glob(f"{X}/{g}_*tissue_hires_image.png")[0], "rb").read()
    he = glob.glob(f"{X}/{g}_*_HE.tif")[0]
    return al, pos, m, sf, hires, he


def chain_fit(al, m):
    T = np.array(al["transform"])
    TI = np.array(al["cytAssistInfo"]["transformImages"])
    xy1 = np.c_[m.x, m.y, np.ones(len(m))]
    cyt = (T @ xy1.T).T[:, :2]
    chk = float(np.abs(cyt - m[["imageX", "imageY"]].values).max())
    c = np.c_[m.imageX, m.imageY, np.ones(len(m))]
    h = (np.linalg.inv(TI) @ c.T).T[:, :2]                                   # HE.tif pixels (x, y)
    P = np.c_[m.pxl_col_in_fullres, m.pxl_row_in_fullres]                     # Space Ranger full-res (x, y)
    Amat = np.c_[h, np.ones(len(h))]
    sol, *_ = np.linalg.lstsq(Amat, P, rcond=None)
    A, t = sol[:2].T, sol[2]
    res = Amat @ sol - P
    sv = np.linalg.svd(A, compute_uv=False)
    return {"slide_to_cytassist_max_abs_diff_px": chk, "A": A.tolist(), "t": t.tolist(),
            "fit_rms_fullres_px": float(np.sqrt((res ** 2).sum(1).mean())), "fit_max_fullres_px": float(np.sqrt((res ** 2).sum(1)).max()),
            "scale_x": float(np.linalg.norm(A[:, 0])), "scale_y": float(np.linalg.norm(A[:, 1])),
            "scale_ratio_xy": float(np.linalg.norm(A[:, 1]) / np.linalg.norm(A[:, 0])),
            "rotation_deg": float(math.degrees(math.atan2(A[1, 0], A[0, 0]))), "det": float(np.linalg.det(A)),
            "svd": sv.tolist(), "transformImages": TI.tolist(), "transform_slide_to_cytassist": T.tolist(),
            "n_spots": int(len(m)), "he_px_x_range": [float(h[:, 0].min()), float(h[:, 0].max())],
            "he_px_y_range": [float(h[:, 1].min()), float(h[:, 1].max())]}, A, t, h


def ncc_valid(a, b, valid):
    a, b = a[valid].astype(np.float64), b[valid].astype(np.float64)
    a, b = a - a.mean(), b - b.mean()
    return float((a * b).sum() / (np.sqrt((a * a).sum() * (b * b).sum()) + 1e-12))


def shrunk_to_hires(M_he_to_hires, he_hw, small_hw):
    """3x3 map from shrunk-image pixel INDEX (cv2 convention, centres at integers) to hires pixel INDEX.  Positions and M are
    in corner-based image coordinates (hires = scalef * fullres), so indices are converted with +-0.5."""
    fy, fx = he_hw[0] / small_hw[0], he_hw[1] / small_hw[1]
    to_corner = np.array([[fx, 0, 0.5 * fx], [0, fy, 0.5 * fy], [0, 0, 1.0]])      # shrunk idx -> HE corner coords
    from_corner = np.array([[1, 0, -0.5], [0, 1, -0.5], [0, 0, 1.0]])                # hires corner -> hires idx
    return from_corner @ np.vstack([M_he_to_hires, [0, 0, 1]]) @ to_corner


def render_ncc(small_gray, he_hw, M_he_to_hires, hires_gray, extra=None):
    """small_gray = HE.tif area-shrunk.  M maps HE.tif corner coords (x,y) -> hires corner coords."""
    import cv2
    Hh, Wh = hires_gray.shape
    Ms = shrunk_to_hires(M_he_to_hires, he_hw, small_gray.shape)
    if extra is not None:
        Ms = extra @ Ms
    w = cv2.warpAffine(small_gray, Ms[:2], (Wh, Hh), flags=cv2.INTER_LINEAR, borderValue=0)
    v = cv2.warpAffine(np.ones_like(small_gray, np.uint8), Ms[:2], (Wh, Hh), flags=cv2.INTER_NEAREST, borderValue=0) > 0
    v = cv2.erode(v.astype(np.uint8), np.ones((3, 3), np.uint8)).astype(bool)
    return (ncc_valid(w, hires_gray, v) if v.sum() > 50 else float("nan")), w, v


def main():
    import cv2
    from PIL import Image
    import io
    X, O = sys.argv[1], sys.argv[2]
    Path(O).mkdir(parents=True, exist_ok=True)
    out = {"method": __doc__, "shrink": "adaptive: floor(1/(hires px per HE px))", "ncc_pass": NCC_PASS, "sections": {}}
    for g in sys.argv[3:]:
        al, pos, m, sf, hires_b, he_path = load_section(X, g)
        log(g, "spots", len(pos), "merged", len(m))
        fit, A, t, h = chain_fit(al, m)
        log(g, "fit", {k: fit[k] for k in ("scale_x", "scale_y", "rotation_deg", "fit_rms_fullres_px")}, "t", fit["t"])
        hires = np.array(Image.open(io.BytesIO(hires_b)).convert("L"), dtype=np.uint8)
        Hh, Wh = hires.shape
        s = sf["tissue_hires_scalef"]
        M = s * np.c_[A, t]                                                    # HE.tif px -> hires px  (2x3)
        rgb = G.load_rgb(he_path)
        Hh_he, Wh_he = rgb.shape[:2]
        hires_per_he = s * float(np.sqrt(abs(np.linalg.det(A))))
        f = max(1, int(math.floor(1.0 / hires_per_he)))        # adaptive integer-ish shrink: shrunk resolution >= hires resolution
        small = cv2.resize(rgb, (int(round(Wh_he / f)), int(round(Hh_he / f))), interpolation=cv2.INTER_AREA)
        he_hw = (Hh_he, Wh_he)
        gray_small = cv2.cvtColor(small, cv2.COLOR_RGB2GRAY)
        rec = {"shrink_factor": f, "image_hw_px": [Hh_he, Wh_he], "hires_hw_px": [Hh, Wh], "tissue_hires_scalef": s, "chain": fit}
        # --- NCC at the recovered affine
        ncc, w, v = render_ncc(gray_small, he_hw, M, hires)
        # tissue-region NCC: valid footprint intersect the hull of the in-tissue spots (+3 hires px)
        P = np.c_[m.pxl_col_in_fullres, m.pxl_row_in_fullres] * s
        it = (m.in_tissue.values == 1)
        x0, x1 = int(P[it, 0].min()) - 3, int(P[it, 0].max()) + 3
        y0, y1 = int(P[it, 1].min()) - 3, int(P[it, 1].max()) + 3
        box = np.zeros_like(v)
        box[max(y0, 0):y1, max(x0, 0):x1] = True
        ncc_box = ncc_valid(w, hires, v & box)
        rec["ncc_recovered_affine"] = ncc
        rec["ncc_recovered_affine_lattice_bbox"] = ncc_box
        rec["valid_footprint_hires_px"] = int(v.sum())
        # --- nulls: 8 dihedral wrong orientations of HE.tif about its centre (same affine), +-k hires px shifts, scale sweep
        nulls = {}
        n = gray_small.shape[0]
        for k, name in enumerate(G.ORIENT):
            if k == 0:
                continue
            gk = np.ascontiguousarray(G.transform_mask(gray_small, k))
            nulls[name] = render_ncc(gk, he_hw, M, hires)[0] if gk.shape == gray_small.shape else render_ncc(gk, he_hw, M, hires)[0]
        rec["ncc_dihedral_nulls"] = nulls
        shifts = {}
        for dx, dy in ((-8, 0), (8, 0), (0, -8), (0, 8), (-4, 0), (4, 0), (0, -4), (0, 4), (-2, 0), (2, 0), (0, -2), (0, 2), (-1, 0), (1, 0), (0, -1), (0, 1)):
            E = np.array([[1, 0, dx], [0, 1, dy], [0, 0, 1.0]])
            shifts[f"{dx},{dy}"] = render_ncc(gray_small, he_hw, M, hires, E)[0]
        rec["ncc_shift_hires_px"] = shifts
        cx, cy = np.array([Wh_he / 2, Hh_he / 2]) @ M[:, :2].T + M[:, 2]
        sc = {}
        for k in (0.96, 0.98, 0.99, 1.0, 1.01, 1.02, 1.04):
            E = np.array([[k, 0, cx * (1 - k)], [0, k, cy * (1 - k)], [0, 0, 1.0]])
            sc[f"{k}"] = render_ncc(gray_small, he_hw, M, hires, E)[0]
        rec["ncc_scale_sweep"] = sc
        # --- free template search: where does the rendered HE.tif land in the hires PNG, with NO knowledge of t?
        corners = np.array([[0, 0], [Wh_he, 0], [0, Hh_he], [Wh_he, Hh_he]], float) @ M[:, :2].T + M[:, 2]
        bx0, by0 = np.floor(corners.min(0)).astype(int)
        bx1, by1 = np.ceil(corners.max(0)).astype(int)
        Mt = M.copy()
        Mt[:, 2] -= [bx0, by0]
        tmpl_w = cv2.warpAffine(gray_small, shrunk_to_hires(Mt, he_hw, gray_small.shape)[:2], (bx1 - bx0, by1 - by0), flags=cv2.INTER_LINEAR)
        tm = cv2.matchTemplate(hires, tmpl_w, cv2.TM_CCOEFF_NORMED)
        py_, px_ = np.unravel_index(int(np.argmax(tm)), tm.shape)
        pk = float(tm[py_, px_])
        tm2 = tm.copy()
        r = 12
        tm2[max(py_ - r, 0):py_ + r + 1, max(px_ - r, 0):px_ + r + 1] = -1
        second = float(tm2.max())
        rec["template_search"] = {"template_hw": list(tmpl_w.shape), "peak_ncc": pk, "peak_xy": [int(px_), int(py_)], "expected_xy": [int(bx0), int(by0)],
                                  "peak_minus_expected_hires_px": [int(px_ - bx0), int(py_ - by0)], 
                                  "second_peak_ncc_outside_12px": second, "n_candidate_positions": int(tm.size)}
        # --- physical frame in HE.tif pixel units: positions pushed back through the recovered affine
        Ainv = np.linalg.inv(A)
        pf = np.c_[pos.pxl_col_in_fullres.values, pos.pxl_row_in_fullres.values]
        he_xy = (pf - t) @ Ainv.T
        posd = {"barcode": pos.barcode.astype(str).to_numpy(), "in_tissue": pos.in_tissue.to_numpy().astype(int),
                "arow": pos.array_row.to_numpy().astype(float), "acol": pos.array_col.to_numpy().astype(float),
                "py": he_xy[:, 1], "px": he_xy[:, 0]}
        g1 = G.lattice_fit(posd, False, 100.0)
        rec["G1_he_tif_frame"] = {"lattice": g1, "mpp_pitch": g1["mpp_lattice"], "mpp_header_xres": None}
        # header resolution (ImageJ: px per unit, unit = um)
        import tifffile
        with tifffile.TiffFile(he_path) as tf_:
            pg = tf_.pages[0]
            xr = pg.tags["XResolution"].value
            rec["tiff_header"] = {"XResolution": list(xr), "mpp_from_header": float(xr[1]) / float(xr[0]),
                                  "ImageDescription": pg.description, "n_pages": len(tf_.pages)}
        rec["G1_he_tif_frame"]["mpp_header_xres"] = rec["tiff_header"]["mpp_from_header"]
        rec["G1_he_tif_frame"]["mpp_header_vs_pitch_rel_diff"] = abs(rec["tiff_header"]["mpp_from_header"] - g1["mpp_lattice"]) / g1["mpp_lattice"]
        rec["G1_he_tif_frame"]["axis_ratio_within_2pct"] = bool(abs(g1["axis_ratio_mpp_x_over_y"] - 1.0) <= 0.02)
        rec["G1_he_tif_frame"]["spots_inside_image"] = int(((he_xy[:, 0] >= 0) & (he_xy[:, 0] < Wh_he) & (he_xy[:, 1] >= 0) & (he_xy[:, 1] < Hh_he)).sum())
        # --- G2 / G3 with the recovered frame
        ncc_rec = {"best_transform": "recovered_affine", "best_ncc": ncc, "identity_ncc": ncc, "ncc_by_transform": {"recovered_affine": ncc, **nulls}}
        ig = G.image_gates_recovered(rgb, posd, g1["mpp_lattice"], False, ncc_rec)
        rec["image_gates"] = ig
        rec["verification"] = {
            "ncc_ge_0.90": bool(ncc >= NCC_PASS), "template_peak_matches_chain_within_2_hires_px": bool(max(abs(px_ - bx0), abs(py_ - by0)) <= 2),
            "template_peak_ncc": pk, "all_nulls_below_pass": bool(max(list(nulls.values()) + [v_ for k_, v_ in shifts.items() if k_ in ("-8,0", "8,0", "0,-8", "0,8")]) < NCC_PASS),
            "axis_ratio_within_2pct": rec["G1_he_tif_frame"]["axis_ratio_within_2pct"]}
        # overlay figure (hires crop of the lattice bbox): hires | rendered HE.tif | |diff|
        pad = 15
        yy0, yy1, xx0, xx1 = max(y0 - pad, 0), min(y1 + pad, Hh), max(x0 - pad, 0), min(x1 + pad, Wh)
        a_ = hires[yy0:yy1, xx0:xx1]
        b_ = w[yy0:yy1, xx0:xx1]
        d_ = np.abs(a_.astype(np.int16) - b_.astype(np.int16)).astype(np.uint8)
        fig = np.concatenate([a_, b_, d_], 1)
        fig = cv2.resize(fig, None, fx=2, fy=2, interpolation=cv2.INTER_NEAREST)
        Image.fromarray(fig).save(f"{O}/overlay_{g}.png")
        out["sections"][g] = rec
        del rgb, small
        log(g, "NCC", round(ncc, 4), "bbox", round(ncc_box, 4), "tmpl", round(pk, 4), "d", [px_ - bx0, py_ - by0], "nulls max", round(max(nulls.values()), 3),
            "mpp", round(g1["mpp_lattice"], 5), "hdr", round(rec["tiff_header"]["mpp_from_header"], 5), "axis", round(g1["axis_ratio_mpp_x_over_y"], 4))
        json.dump(out, open(f"{O}/recover_partial.json", "w"), default=float)
    json.dump(out, open(f"{O}/raw_recover_brca.json", "w"), indent=1, default=float)
    log("done")


if __name__ == "__main__":
    main()
