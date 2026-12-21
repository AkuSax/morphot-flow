"""Swedish Visium (S-BSST1410) geometry, tissue-mask and overlay checks (s06). Offline only.

    local\\stage2a\\venv\\Scripts\\python.exe -B -W error -m phase2.s06.visium.run_checks [--only 00,01] [--force]

Inputs (all already cached locally by s05; nothing is fetched):
  local/phase2/s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip  (spot + fiducial geometry)
  local/phase2/s05/sweden/he/NN.jpg                                    (H&E, full resolution)
  local/phase2/s05/sweden/private/ord_key.json                         (ordinal -> section key)
  local/phase2/s05/sweden_review/overlay_key.json + overlays/*.png     (150 blinded overlays)
No count matrix, expression, H5 or review mark is read. review.csv is never opened.

Outputs: per-section detail (private, overlay codes included) in local/phase2/s06/visium/sections/;
the aggregate summary.json and provenance.json in phase2/s06/visium/ (ordinals only, no keys or codes);
a private blinded review subset in local/phase2/s06/visium/private/.
One section is held in memory at a time (full-resolution decode only for the overlay crops).
"""
import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import psutil
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from phase2.s06.visium import geometry as g  # noqa: E402

S05 = ROOT / "local/phase2/s05"
ALIGN_ZIP = S05 / "cache/sweden_sbsst1410/hs_image_alignment_jsons.zip"
HE_DIR = S05 / "sweden/he"
ORD_KEY = S05 / "sweden/private/ord_key.json"
OV_DIR = S05 / "sweden_review"
OUT_LOCAL = ROOT / "local/phase2/s06/visium"
OUT_PUBLIC = Path(__file__).resolve().parent
GREEN = (0, 255, 0)
MISMATCH_OFFSETS = (1, 5, 12)
OV_SHIFTS = (0.5, 1.0)


def sha256(path, block=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(block):
            h.update(chunk)
    return h.hexdigest()


def peak_mb():
    mi = psutil.Process().memory_info()
    return round(getattr(mi, "peak_wset", mi.rss) / 2**20, 1)


def load_alignment(archive, key):
    d = json.loads(archive.read(f"image_alignment_jsons/{key}.json"))
    o, f = d["oligo"], d["fiducial"]
    return dict(
        xy=np.array([[s["imageX"], s["imageY"]] for s in o]),
        slide=np.array([[s["x"], s["y"]] for s in o], dtype=float),
        rowcol=np.array([[s["row"], s["col"]] for s in o], dtype=int),
        tissue=np.array([bool(s.get("tissue")) for s in o]),
        dia=float(np.median([s["dia"] for s in o])),
        fid_xy=np.array([[s["imageX"], s["imageY"]] for s in f]),
        fid_slide=np.array([[s["x"], s["y"]] for s in f], dtype=float),
        fid_names=[s.get("fidName") or "" for s in f],
        fid_dia=float(np.median([s["dia"] for s in f])),
        transform=np.array(d["transform"], dtype=float),
    )


# --- overlay audit -----------------------------------------------------------------------
def expected_green(box, xy, dia):
    """Re-draw the s05 overlay marks (same rules as phase2/s05/sweden/overlays.render_crop)."""
    x0, y0, x1, y1 = box
    r = int(round(dia / 2))
    im = Image.new("L", (x1 - x0, y1 - y0), 0)
    dr = ImageDraw.Draw(im)
    near = (xy[:, 0] >= x0 - r) & (xy[:, 0] < x1 + r) & (xy[:, 1] >= y0 - r) & (xy[:, 1] < y1 + r)
    for x, y in xy[near]:
        lx, ly = int(round(x - x0)), int(round(y - y0))
        dr.ellipse([lx - r, ly - r, lx + r, ly + r], outline=255, width=2)
        dr.rectangle([lx - 1, ly - 1, lx + 1, ly + 1], fill=255)
    return np.asarray(im) > 0


def audit_png(png, he_crop, box, xy_in, dia):
    """Render fidelity: background equals the H&E crop at ``box``; marks sit where geometry says."""
    from scipy.ndimage import binary_dilation
    arr = np.asarray(Image.open(png).convert("RGB"))
    he = np.asarray(he_crop)
    green = np.all(arr == GREEN, axis=-1)
    bg = ~green
    bg_equal = float(np.mean(np.all(arr[bg] == he[bg], axis=-1))) if bg.any() else float("nan")
    exp = expected_green(box, xy_in, dia)
    exp_d = binary_dilation(exp, iterations=1)
    got_d = binary_dilation(green, iterations=1)
    # A natural pure-green H&E pixel is implausible; count it anyway as an unexplained mark.
    return dict(size_ok=arr.shape[:2] == (box[3] - box[1], box[2] - box[0]),
                bg_equal=bg_equal,
                marks_explained=float(exp_d[green].mean()) if green.any() else float("nan"),
                marks_recalled=float(got_d[exp].mean()) if exp.any() else float("nan"),
                green_px=int(green.sum()))


def crop_metrics(dark, scale, box, xy, flags, other_flags, cov, pitch, dia):
    """Local stain checks inside one overlay window (all spots, both classes)."""
    x0, y0, x1, y1 = box
    m = (xy[:, 0] >= x0) & (xy[:, 0] < x1) & (xy[:, 1] >= y0) & (xy[:, 1] < y1)
    sub, f = xy[m], flags[m]
    res = dict(n_in=int(f.sum()), n_out=int((~f).sum()),
               in_on_mask=float((cov[m][f] >= 0.5).mean()) if f.any() else None,
               out_off_mask=float((cov[m][~f] < 0.5).mean()) if (~f).any() else None)
    if f.sum() < 5 or (~f).sum() < 5:
        res.update(evaluable=False)
        return res
    v = g.sample(dark, sub, scale)
    native = g.auc(f, v)
    c = np.array([(x0 + x1) / 2, (y0 + y1) / 2])
    ctrl = {}
    for k in OV_SHIFTS:
        for tag, d in (("+x", (k * pitch, 0)), ("-x", (-k * pitch, 0)), ("+y", (0, k * pitch)), ("-y", (0, -k * pitch))):
            ctrl[f"shift_{k}{tag}"] = g.auc(f, g.sample(dark, g.shift(sub, *d), scale))
    for s in (0.9, 1.1):
        ctrl[f"scale_{s}"] = g.auc(f, g.sample(dark, g.scale_about(sub, s, c), scale))
    ctrl["flip_h"] = g.auc(f, g.sample(dark, np.c_[2 * c[0] - sub[:, 0], sub[:, 1]], scale))
    ctrl["flip_v"] = g.auc(f, g.sample(dark, np.c_[sub[:, 0], 2 * c[1] - sub[:, 1]], scale))
    ctrl["transpose"] = g.auc(f, g.sample(dark, (sub - c)[:, ::-1] + c, scale))
    for name, of in other_flags:
        ctrl[name] = g.auc(of[m], v) if 0 < of[m].sum() < m.sum() else float("nan")
    fin = {k: a for k, a in ctrl.items() if np.isfinite(a)}
    dx, dy, best, _ = g.best_shift(dark, scale, sub, f, 0.5 * pitch, 0.1 * pitch)
    res.update(evaluable=True, auc=native, max_ctrl=max(fin.values()), worst_ctrl=max(fin, key=fin.get),
               margin=native - max(fin.values()), shift_pitch=float(np.hypot(dx, dy) / pitch))
    return res


def overlay_flags(o):
    """Reasons a crop should go to a human first (empty list: no automated concern)."""
    a, c = o["audit"], o["local"]
    why = []
    if not a["size_ok"] or a["bg_equal"] < 0.999:
        why.append("background_mismatch")
    if not (a["marks_explained"] >= 0.99 and a["marks_recalled"] >= 0.99):
        why.append("marks_mismatch")
    if c["in_on_mask"] is not None and c["in_on_mask"] < 0.8:
        why.append("in_tissue_spots_off_mask")
    if c.get("evaluable"):
        if c["auc"] < 0.75 or c["margin"] <= 0:
            why.append("local_contrast_weak")
        if c["shift_pitch"] > g.THRESHOLDS["local_shift_max_pitch"] - 1e-9:
            why.append("local_shift_at_search_edge")
        elif c["shift_pitch"] > 0.25:
            why.append("local_shift_gt_25um")
    return why


# --- one section -------------------------------------------------------------------------
def run_section(i, key, al, all_al, keys, ov_entries):
    t0 = time.time()
    T = g.THRESHOLDS
    xy, flags, rowcol = al["xy"], al["tissue"], al["rowcol"]
    jpeg = HE_DIR / f"{i:02}.jpg"
    Image.MAX_IMAGE_PIXELS = 200_000_000  # trusted local archive JPEGs (12000 px square)

    # 1. Overlay crops at full resolution (one decode, then released).
    crops = {}
    with Image.open(jpeg) as im:
        W, H = im.size
        if max(W, H) > 13000:
            raise ValueError("Unexpected JPEG size")
        if ov_entries:
            im.load()
            for code, e in ov_entries.items():
                crops[code] = im.crop(tuple(e["box"])).convert("RGB")
    # 2. Half-resolution working image.
    with Image.open(jpeg) as im:
        im.draft("RGB", (W // 2, H // 2))
        rgb = np.asarray(im.convert("RGB"))
    scale = rgb.shape[1] / W
    lat = g.lattice(rowcol, xy, al["dia"])
    pitch = lat["pitch_px"]
    dark = g.darkness(rgb, sigma=al["dia"] * scale / 4)
    del rgb

    # Geometry controls.
    others = [((i + k) % len(keys)) for k in MISMATCH_OFFSETS]
    other_flags = [(f"mismatch_{k}", g.mismatch_flags(rowcol, all_al[o]["tissue"], all_al[o]["rowcol"]))
                   for k, o in zip(MISMATCH_OFFSETS, others)]
    native, rows = g.control_table(dark, scale, xy, flags, W, H, pitch, other_flags)
    verdict = g.control_verdict(native, rows)
    dx, dy, a_best, _ = g.best_shift(dark, scale, xy, flags, pitch, 0.05 * pitch)
    loc = g.local_shifts(dark, scale, xy, flags, pitch)
    loc_d = [np.hypot(r["dx_pitch"], r["dy_pitch"]) for r in loc if r["dx_pitch"] is not None]

    # Tissue mask (quarter resolution) and boundaries.
    q = dark[::2, ::2]
    mask, thr = g.tissue_mask(q)
    cov = g.spot_coverage(mask, xy, scale / 2, al["dia"])
    agree = g.mask_agreement(cov, flags)
    mask_open, _ = g.tissue_mask(q, fill=False)
    cov_open = g.spot_coverage(mask_open, xy, scale / 2, al["dia"])
    agree["coverage_auc_unfilled"] = g.auc(flags, cov_open)
    agree["open_in_on_mask"] = float((cov_open[flags] >= 0.5).mean())
    agree["open_out_off_mask"] = float((cov_open[~flags] < 0.5).mean())
    del mask_open
    b_in, b_out = g.boundary_masks(rowcol, flags)
    bsel = b_in | b_out
    boundary = dict(n_in=int(b_in.sum()), n_out=int(b_out.sum()),
                    auc=g.auc(flags[bsel], g.sample(dark, xy[bsel], scale)),
                    in_on_mask=float((cov[b_in] >= 0.5).mean()) if b_in.any() else None,
                    out_off_mask=float((cov[b_out] < 0.5).mean()) if b_out.any() else None)
    mask_frac = float(mask.mean())

    # Fiducials and transform consistency.
    A_f, r_f = g.fit_affine(al["fid_slide"], al["fid_xy"])
    oligo_pred = g.apply_affine(A_f, al["slide"])
    Tm = al["transform"]
    json_pred = (np.c_[al["slide"], np.ones(len(xy))] @ Tm.T)[:, :2]
    fd, _ = g.cKDTree(al["fid_xy"]).query(al["fid_xy"], k=2)
    fid_pitch = float(np.median(fd[:, 1]))
    inside = ((al["fid_xy"][:, 0] >= 0) & (al["fid_xy"][:, 0] < W) & (al["fid_xy"][:, 1] >= 0) &
              (al["fid_xy"][:, 1] < H))
    vis = g.fiducial_visibility(dark, scale, al["fid_xy"][inside], al["fid_dia"], fid_pitch)
    lat_v2 = g.lattice(rowcol, xy, al["dia"], g.SR_SPOT_DIA_UM)
    um_px = lat_v2["um_per_px_pitch"]
    off2, clean2 = g.fiducial_centroids(dark, scale, al["fid_xy"], al["fid_dia"])
    disp_v2 = g.fiducial_displacement(off2, clean2, al["fid_xy"], um_px)
    glass = float(np.percentile(dark[::8, ::8], 5))
    off, clean = g.fiducial_centroids(dark, scale, al["fid_xy"], al["fid_dia"], glass=glass)
    disp = g.fiducial_displacement(off, clean, al["fid_xy"], um_px)
    disp["glass_level"] = glass
    # Side of the frame for each fiducial (relative to the oligo grid bounding box).
    lo, hi = xy.min(0), xy.max(0)
    side = np.where(al["fid_xy"][:, 1] < lo[1], "top", np.where(al["fid_xy"][:, 1] > hi[1], "bottom",
                    np.where(al["fid_xy"][:, 0] < lo[0], "left", "right")))
    disp["by_side"] = {sd: dict(n_clean=int((clean & (side == sd)).sum()),
                                median_um=None if not (clean & (side == sd)).any() else
                                float(np.linalg.norm(np.median(off[clean & (side == sd)], 0)) * um_px))
                       for sd in ("top", "bottom", "left", "right")}
    fid = dict(n=len(al["fid_xy"]), inside=int(inside.sum()), affine_resid_max_px=float(r_f.max()),
               oligo_vs_fid_affine_max_px=float(np.linalg.norm(oligo_pred - xy, axis=1).max()),
               json_transform_max_px=float(np.linalg.norm(json_pred - xy, axis=1).max()),
               orientation=g.orientation_from_affine(A_f),
               corners=g.corner_quadrants(al["fid_xy"], al["fid_names"], W, H),
               grid_inside_frame=bool((xy.min(0) > al["fid_xy"].min(0)).all() and (xy.max(0) < al["fid_xy"].max(0)).all()),
               visibility=vis, displacement=disp, displacement_v2_absolute=disp_v2)
    del q, mask

    # Overlays.
    ovs = {}
    for code, e in ov_entries.items():
        box = tuple(e["box"])
        cen = np.array(e["centre_px"])
        dmin = float(np.linalg.norm(xy[flags] - cen, axis=1).min())
        o = dict(crop=e["crop"], centre_to_nearest_in_spot_px=dmin,
                 audit=audit_png(OV_DIR / "overlays" / f"{code}.png", crops.pop(code), box, xy[flags], e["diameter_px"]),
                 local=crop_metrics(dark, scale, box, xy, flags, other_flags, cov, pitch, al["dia"]))
        if dmin > 1.0:
            o.setdefault("extra", []).append("centre_not_on_in_tissue_spot")
        o["flags"] = overlay_flags(o) + o.get("extra", [])
        ovs[code] = o
    del dark

    checks = dict(
        native_auc=native >= T["native_auc_min"],
        controls=verdict["passed"],
        global_shift=float(np.hypot(dx, dy) / pitch) <= T["global_shift_max_pitch"],
        local_shift=all(d <= T["local_shift_max_pitch"] for d in loc_d),
        mask_agreement=min(agree["in_on_mask"], agree["out_off_mask"]) >= T["mask_agree_min"],
        lattice=lat["resid_max_px"] <= T["lattice_resid_max_px"] and lat["pitch_dia_rel"] <= T["pitch_dia_rel_max"],
        fiducial_affine=fid["affine_resid_max_px"] <= T["fid_affine_resid_max_px"]
        and fid["oligo_vs_fid_affine_max_px"] <= T["fid_vs_oligo_max_px"],
        fiducial_visible=vis["z"] >= T["fid_contrast_z_min"],
        overlays_render=all(not ({"background_mismatch", "marks_mismatch"} & set(o["flags"])) for o in ovs.values()),
    )
    T2 = g.THRESHOLDS_V2
    v2_verdict = g.control_verdict(native, rows, fine_set=g.FINE_CONTROLS_V2)
    fid_ok = disp.get("n_clean", 0) >= T2["fid_min_clean"]
    checks_v2 = dict(
        native_auc=checks["native_auc"],
        controls=v2_verdict["passed"],
        mask_agreement=agree["in_on_mask"] >= T2["mask_agree_min"] and agree["coverage_auc_unfilled"] >= T2["mask_cov_auc_min"],
        lattice=lat_v2["resid_max_px"] <= T2["lattice_resid_max_px"] and lat_v2["pitch_dia_rel"] <= T2["pitch_dia_rel_max"],
        fiducial_affine=checks["fiducial_affine"],
        fiducial_visible=checks["fiducial_visible"],
        fiducial_global_v2abs=disp_v2.get("n_clean", 0) >= T2["fid_min_clean"] and disp_v2["global_um"] <= T2["fid_global_max_um"],
        fiducial_global=fid_ok and disp["global_um"] <= T2["fid_global_max_um"],
        fiducial_local=fid_ok and disp["local_p95_um"] <= T2["fid_local_p95_max_um"],
        fiducial_scale=fid_ok and disp["scale_rel"] <= T2["fid_scale_rel_max"],
        overlays_render=checks["overlays_render"],
    )
    return dict(
        checks_v2=checks_v2, passed_v2=all(checks_v2.values()), control_verdict_v2=v2_verdict, lattice_v2=lat_v2,
        ordinal=i, jpeg_wh=[W, H], work_scale=scale, n_spots=len(xy), n_in=int(flags.sum()),
        native_auc=native, controls=rows, control_verdict=verdict,
        global_shift=dict(dx_px=dx, dy_px=dy, dist_pitch=float(np.hypot(dx, dy) / pitch),
                          dist_um=float(np.hypot(dx, dy) * lat["um_per_px_pitch"]), auc=a_best),
        local_shifts=loc, local_max_pitch=max(loc_d) if loc_d else None, local_evaluable=len(loc_d),
        mask=dict(threshold=thr, tissue_frac=mask_frac, **agree), boundary=boundary,
        lattice=lat, fiducials=fid, overlays=ovs, checks=checks,
        passed=all(checks.values()), seconds=round(time.time() - t0, 1), peak_mb=peak_mb())


def public_section(r):
    """Strip overlay codes: per-overlay results stay private."""
    p = {k: v for k, v in r.items() if k != "overlays"}
    p["overlay_counts"] = dict(n=len(r["overlays"]),
                               flagged=sum(bool(o["flags"]) for o in r["overlays"].values()),
                               evaluable=sum(bool(o["local"].get("evaluable")) for o in r["overlays"].values()))
    return p


def aggregate(results):
    T = g.THRESHOLDS
    ck = list(results[0]["checks"])
    ovs = [o for r in results for o in r["overlays"].values()]
    flag_counts = {}
    for o in ovs:
        for f in o["flags"]:
            flag_counts[f] = flag_counts.get(f, 0) + 1
    ev = [o["local"] for o in ovs if o["local"].get("evaluable")]
    ctrl_names = [c["name"] for c in results[0]["controls"]]
    beaten = {n: sum(r["native_auc"] > next(c["auc"] for c in r["controls"] if c["name"] == n) for r in results)
              for n in ctrl_names}

    def rng(vals):
        vals = [v for v in vals if v is not None and np.isfinite(v)]
        return [float(min(vals)), float(np.median(vals)), float(max(vals))] if vals else None
    orient = {}
    for r in results:
        o = r["fiducials"]["orientation"]
        k = f"mirrored={o['mirrored']},rot={round(o['rotation_deg'])}"
        orient[k] = orient.get(k, 0) + 1
    corners = {}
    for r in results:
        k = json.dumps(r["fiducials"]["corners"], sort_keys=True)
        corners[k] = corners.get(k, 0) + 1
    ck2 = list(results[0]["checks_v2"])
    gross_classes = dict(orientation=("flip_h", "flip_v", "rot180", "transpose"),
                         mismatch=tuple(f"mismatch_{k}" for k in MISMATCH_OFFSETS),
                         shift_5=("shift_5+x", "shift_5-x", "shift_5+y", "shift_5-y"),
                         shift_2=("shift_2+x", "shift_2-x", "shift_2+y", "shift_2-y"),
                         scale_10pct=("scale_0.9", "scale_1.1"))

    def margin(r, names):
        return r["native_auc"] - max(c["auc"] for c in r["controls"] if c["name"] in names)
    class_margins = {k: dict(sections_margin_ge_0_05=sum(margin(r, v) >= T["gross_margin_min"] for r in results),
                             sections_beaten=sum(margin(r, v) > 0 for r in results),
                             min_med_max=rng([margin(r, v) for r in results])) for k, v in gross_classes.items()}
    disp = [r["fiducials"]["displacement"] for r in results]
    meas = [d for d in disp if d.get("n_clean", 0) >= g.THRESHOLDS_V2["fid_min_clean"]]
    v2 = dict(sections_passed=sum(r["passed_v2"] for r in results),
              check_pass_counts={c: sum(r["checks_v2"][c] for r in results) for c in ck2},
              thresholds=g.THRESHOLDS_V2, fine_controls=list(g.FINE_CONTROLS_V2))
    fid_disp = dict(sections_measurable=len(meas), n_clean_min_med_max=rng([d.get("n_clean", 0) for d in disp]),
                    global_um_min_med_max=rng([d["global_um"] for d in meas]),
                    local_p95_um_min_med_max=rng([d["local_p95_um"] for d in meas]),
                    local_max_um_min_med_max=rng([d["local_max_um"] for d in meas]),
                    scale_rel_min_med_max=rng([d["scale_rel"] for d in meas]),
                    rotation_deg_min_med_max=rng([d["rotation_deg"] for d in meas]),
                    v2_absolute_sections_measurable=sum(r["fiducials"]["displacement_v2_absolute"].get("n_clean", 0)
                                                        >= g.THRESHOLDS_V2["fid_min_clean"] for r in results))
    return dict(
        v2=v2, control_class_margins=class_margins, fiducial_displacement=fid_disp,
        rotation_deg_min_med_max=rng([r["fiducials"]["orientation"]["rotation_deg"] for r in results]),
        sections=len(results), sections_passed=sum(r["passed"] for r in results),
        check_pass_counts={c: sum(r["checks"][c] for r in results) for c in ck},
        thresholds=T,
        native_auc_min_med_max=rng([r["native_auc"] for r in results]),
        gross_margin_min_med_max=rng([r["control_verdict"]["gross_margin"] for r in results]),
        sections_beating_each_control=beaten,
        global_shift_um_min_med_max=rng([r["global_shift"]["dist_um"] for r in results]),
        local_shift_pitch_max_per_section_min_med_max=rng([r["local_max_pitch"] for r in results]),
        local_regions_evaluable=sum(r["local_evaluable"] for r in results),
        mask_in_on_min_med_max=rng([r["mask"]["in_on_mask"] for r in results]),
        mask_out_off_min_med_max=rng([r["mask"]["out_off_mask"] for r in results]),
        boundary_auc_min_med_max=rng([r["boundary"]["auc"] for r in results]),
        lattice_resid_max_px=rng([r["lattice"]["resid_max_px"] for r in results]),
        pitch_dia_rel_min_med_max=rng([r["lattice"]["pitch_dia_rel"] for r in results]),
        um_per_px_min_med_max=rng([r["lattice"]["um_per_px_pitch"] for r in results]),
        fid_affine_resid_max_px=rng([r["fiducials"]["affine_resid_max_px"] for r in results]),
        fid_vs_oligo_max_px=rng([r["fiducials"]["oligo_vs_fid_affine_max_px"] for r in results]),
        json_transform_max_px=rng([r["fiducials"]["json_transform_max_px"] for r in results]),
        fid_inside_image=[sum(r["fiducials"]["inside"] for r in results), sum(r["fiducials"]["n"] for r in results)],
        fid_visibility_z_min_med_max=rng([r["fiducials"]["visibility"]["z"] for r in results]),
        grid_inside_frame=sum(r["fiducials"]["grid_inside_frame"] for r in results),
        orientation_classes=orient, corner_layouts=corners,
        overlays=dict(n=len(ovs), flagged=sum(bool(o["flags"]) for o in ovs), flag_counts=flag_counts,
                      evaluable_local=len(ev),
                      bg_equal_min=rng([o["audit"]["bg_equal"] for o in ovs]),
                      marks_explained_min_med_max=rng([o["audit"]["marks_explained"] for o in ovs]),
                      marks_recalled_min_med_max=rng([o["audit"]["marks_recalled"] for o in ovs]),
                      local_auc_min_med_max=rng([c["auc"] for c in ev]),
                      local_margin_min_med_max=rng([c["margin"] for c in ev]),
                      local_shift_pitch_min_med_max=rng([c["shift_pitch"] for c in ev]),
                      in_on_mask_min_med_max=rng([o["local"]["in_on_mask"] for o in ovs])),
        peak_mb_max=max(r["peak_mb"] for r in results),
        per_section=[dict(ordinal=r["ordinal"], passed=r["passed"],
                          failed=[c for c, v in r["checks"].items() if not v],
                          native_auc=round(r["native_auc"], 4),
                          gross_margin=round(r["control_verdict"]["gross_margin"], 4),
                          worst_gross=r["control_verdict"]["worst_gross"],
                          global_shift_um=round(r["global_shift"]["dist_um"], 1),
                          local_max_pitch=None if r["local_max_pitch"] is None else round(r["local_max_pitch"], 2),
                          mask_in_on=round(r["mask"]["in_on_mask"], 3), mask_out_off=round(r["mask"]["out_off_mask"], 3),
                          fid_z=round(r["fiducials"]["visibility"]["z"], 1),
                          overlays_flagged=public_section(r)["overlay_counts"]["flagged"],
                          failed_v2=[c for c, v in r["checks_v2"].items() if not v],
                          fid_clean=r["fiducials"]["displacement"].get("n_clean", 0),
                          fid_global_um=None if "global_um" not in r["fiducials"]["displacement"] else round(r["fiducials"]["displacement"]["global_um"], 1),
                          fid_local_p95_um=None if "local_p95_um" not in r["fiducials"]["displacement"] else round(r["fiducials"]["displacement"]["local_p95_um"], 1),
                          mask_cov_auc=round(r["mask"]["coverage_auc_unfilled"], 3)) for r in results],
    )


def review_subset(results, seed=6):
    """Blinded human-review subset: every flagged overlay plus one unflagged crop per section
    (boundary crops preferred). Only codes, shuffled; reasons kept in a separate private file."""
    rng = np.random.default_rng(seed)
    pick, reasons = [], {}
    for r in results:
        ov = r["overlays"]
        flagged = [c for c, o in ov.items() if o["flags"]]
        for c in flagged:
            reasons[c] = ov[c]["flags"]
        rest = sorted(c for c in ov if c not in flagged)
        bnd = [c for c in rest if ov[c]["local"].get("evaluable")]
        pool = bnd or rest
        extra = [pool[int(rng.integers(len(pool)))]] if pool else []
        for c in extra:
            reasons[c] = ["sentinel_" + ("boundary" if bnd else "interior")]
        pick += flagged + extra
    pick = sorted(set(pick))
    rng.shuffle(pick)
    return pick, reasons


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--only", help="comma-separated ordinals, e.g. 00,03")
    p.add_argument("--force", action="store_true", help="recompute cached sections")
    a = p.parse_args(argv)
    started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    code_hash = {f.name: sha256(f) for f in sorted(OUT_PUBLIC.glob("*.py")) if not f.name.startswith("test_")}
    ord_key = json.loads(ORD_KEY.read_text(encoding="utf-8"))
    keys = [ord_key[k] for k in sorted(ord_key)]
    if len(keys) != 25:
        raise SystemExit("Expected 25 sections")
    ov_key = json.loads((OV_DIR / "overlay_key.json").read_text(encoding="utf-8"))
    by_ord = {}
    for code, e in ov_key["entries"].items():
        by_ord.setdefault(e["ordinal"], {})[code] = e
    with ZipFile(ALIGN_ZIP) as z:
        all_al = [load_alignment(z, k) for k in keys]
    for i, k in enumerate(keys):
        for code, e in by_ord.get(i, {}).items():
            if e["section"] != k:
                raise SystemExit("Overlay key and ordinal key disagree")
    sec_dir = OUT_LOCAL / "sections"
    sec_dir.mkdir(parents=True, exist_ok=True)
    todo = range(25) if not a.only else [int(x) for x in a.only.split(",")]
    tag = hashlib.sha256(json.dumps(code_hash, sort_keys=True).encode()).hexdigest()[:12]
    for i in todo:
        path = sec_dir / f"{i:02}.json"
        if path.exists() and not a.force and json.loads(path.read_text())["code_tag"] == tag:
            continue
        r = run_section(i, keys[i], all_al[i], all_al, keys, by_ord.get(i, {}))
        r["code_tag"] = tag
        part = path.with_suffix(".part")
        part.write_text(json.dumps(r, indent=1, default=float), encoding="utf-8")
        os.replace(part, path)
        print(f"{i:02} passed={r['passed']} auc={r['native_auc']:.3f} "
              f"margin={r['control_verdict']['gross_margin']:.3f} fid_z={r['fiducials']['visibility']['z']:.1f} "
              f"ov_flagged={sum(bool(o['flags']) for o in r['overlays'].values())} "
              f"{r['seconds']}s peak={r['peak_mb']}MB", flush=True)
    results = [json.loads((sec_dir / f"{i:02}.json").read_text()) for i in range(25)
               if (sec_dir / f"{i:02}.json").exists()]
    if len(results) < 25 or any(r["code_tag"] != tag for r in results):
        print(f"{len(results)}/25 sections current; aggregate not written")
        return
    agg = aggregate(results)
    (OUT_PUBLIC / "summary.json").write_text(json.dumps(agg, indent=1, default=float) + "\n", encoding="utf-8")
    pick, reasons = review_subset(results)
    priv = OUT_LOCAL / "private"
    priv.mkdir(parents=True, exist_ok=True)
    (priv / "review_subset.csv").write_text("code,usable(y/n),offset_note\n" + "".join(f"{c},,\n" for c in pick),
                                            encoding="utf-8", newline="\n")
    (priv / "review_reasons.json").write_text(json.dumps(reasons, indent=1, sort_keys=True), encoding="utf-8")
    prov = dict(
        started=started, finished=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        command="local\\stage2a\\venv\\Scripts\\python.exe -B -W error -m phase2.s06.visium.run_checks",
        python=sys.version.split()[0], platform=platform.platform(),
        packages={m: __import__(m).__version__ for m in ("numpy", "scipy", "PIL", "psutil")},
        code_sha256=code_hash, code_tag=tag,
        inputs=dict(alignment_zip=sha256(ALIGN_ZIP), overlay_key=sha256(OV_DIR / "overlay_key.json"),
                    he_jpegs=hashlib.sha256("".join(sha256(HE_DIR / f"{i:02}.jpg") for i in range(25)).encode()).hexdigest(),
                    overlay_pngs=hashlib.sha256("".join(sha256(f) for f in sorted((OV_DIR / "overlays").glob("*.png"))).encode()).hexdigest()),
        not_read=["count matrices", "expression", "H5", "review.csv marks", "network"],
        review_subset_size=len(pick), peak_mb_max=agg["peak_mb_max"],
    )
    (OUT_PUBLIC / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: agg[k] for k in ("sections", "sections_passed", "check_pass_counts")}))
    print(f"review subset: {len(pick)} codes; peak {agg['peak_mb_max']} MB")


if __name__ == "__main__":
    main()
