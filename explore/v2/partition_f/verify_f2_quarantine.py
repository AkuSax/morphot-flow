"""Recheck the three F2 images. Run with --scratch PATH and optionally --download."""
from __future__ import annotations

import argparse
import gzip
import io
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

if __package__:
    from . import stage_and_gate_f as gate
else:
    import stage_and_gate_f as gate

HERE = Path(__file__).resolve().parent
BASE = "gs://agrosbio-morphot-data/staging_f/visium_hnscc_gse268014/samples"
MASK_CASE = "GSM8283912"
TRANSPOSE = ("GSM8283917", "GSM8283919")
TARGETS = (MASK_CASE, *TRANSPOSE)
ROLES = {"scalefactors_file": "scalefactors_json.json.gz",
         "positions_file": "tissue_positions_list.csv.gz",
         "hires_file": "tissue_hires_image.png.gz", "he_file": "fullres.tif.gz"}
MANIFEST = HERE / "manifests/gse268014.json"
V1 = HERE / "eligibility_amendment.json"
GATES = HERE / "gates_f_results.json"
is_opaque_matrix_file = gate.is_opaque_matrix_file


sha = gate.sha256_file


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def inputs():
    if sha(GATES) != read_json(V1)["source_sha256"]:
        raise ValueError("Gate report changed")
    if sha(MANIFEST) != "bb7e00df6cb29ac2024f98e944d12e0f592ccf743735b8ad7b4e4aac9cfc2216":
        raise ValueError("F2 manifest changed")
    sections = read_json(GATES)["cohorts"]["F2"]["sections"]
    files = read_json(MANIFEST)["files"]
    return {(gsm, role): next(f for f in files if f["gsm"] == gsm
                              and f["filename"] == sections[gsm][role])
            for gsm in TARGETS for role in ROLES}


def validate(gsm, role, entry):
    name = entry["filename"]
    if is_opaque_matrix_file(name) or entry["opaque_rna_file"] is not False:
        raise ValueError("Opaque input")
    if (gsm not in TARGETS or role not in ROLES or entry["gsm"] != gsm
            or name != read_json(GATES)["cohorts"]["F2"]["sections"][gsm][role]
            or entry["gcs_uri"] != f"{BASE}/{gsm}/{name}"):
        raise ValueError("Unexpected object")
    gate.assert_inspectable(name)


def acquire(scratch, download):
    entries = inputs()
    for key, entry in entries.items():
        validate(*key, entry)
    scratch.mkdir(parents=True, exist_ok=True)
    paths = {}
    for (gsm, role), entry in entries.items():
        path = scratch / f"{gsm}_{ROLES[role]}"
        validate(gsm, role, entry)
        gate.assert_inspectable(path.name)
        if path.resolve() != path or path.is_symlink():
            raise ValueError("Unexpected local path")
        if not path.exists() and download:
            cli = shutil.which("gcloud.cmd") or shutil.which("gcloud") or "gcloud"
            subprocess.run([cli, "storage", "cp", entry["gcs_uri"], path.name],
                           cwd=scratch, check=True)
        if path.stat().st_size != entry["size_bytes"] or sha(path) != entry["sha256"]:
            raise ValueError(f"Failed input verification for {path.name}")
        paths.setdefault(gsm, {})[role] = path
        print("Verified", entry["filename"], flush=True)
    return paths



def measure_mask(small, stats, mask, pos, mpp, diagnose):
    """Use the G2 spot square for Dice and the G3 patch for eligibility."""
    y, x = (pos[k] * mpp / gate.MASK_UM_PER_PX for k in ("py", "px"))
    it = pos["in_tissue"] == 1

    def sample(field, um=gate.SPOT_UM):
        return gate.box_mean(gate.integral(field), y, x, um / (2 * gate.MASK_UM_PER_PX),
                             *mask.shape)[:2]

    frac, inside = sample(mask)
    predicted = (frac >= .5) & (inside > .5)
    tf, patch_inside = sample(mask, gate.PATCH_UM)
    valid = it & (patch_inside >= .999)
    fn, fp = it & ~predicted, ~it & predicted
    metrics = dict(dice=gate.dice(it, predicted), in_tissue=int(it.sum()),
                   outside=int((~it).sum()), tp=int((it & predicted).sum()),
                   tn=int((~it & ~predicted).sum()), fn=int(fn.sum()), fp=int(fp.sum()),
                   fn_rate_inside=float(fn.sum() / it.sum()),
                   fp_rate_outside=float(fp.sum() / (~it).sum()),
                   complete_inside=int(valid.sum()),
                   tf_ge_0_50=int((valid & (tf >= .5)).sum()),
                   tf_ge_0_95=int((valid & (tf >= .95)).sum()))
    if diagnose:
        white = np.asarray(stats["white_point"], dtype=np.float32)
        balanced = np.clip(small.astype(np.float32) / white * 255, 0, 255)
        strength = 1 - balanced.min(axis=2) / 255
        if stats["padding_fraction"] != 0:
            raise ValueError("Expected no padding in the mask case")
        raw = strength >= stats["min"]["otsu_threshold"]
        pre = sample(raw)[0] >= .5
        means = sample(strength)[0]
        outside95 = float(np.percentile(means[~it], 95))
        metrics["diagnosis"] = {
            "fn_before_cleanup": int((it & ~pre).sum()),
            "fn_added_by_cleanup": int((fn & pre).sum()),
            "fp_before_cleanup": int((~it & pre).sum()),
            "median_mean_min_signal": {
                name: float(np.median(means[sel])) for name, sel in
                (("tp", it & predicted), ("fn", fn), ("outside", ~it))},
            "outside_p95_mean_min_signal": outside95,
            "fn_above_outside_p95": int((fn & (means > outside95)).sum()),
            "fn_zero_raw_mask_pixels": int((fn & (sample(raw)[0] == 0)).sum()),
            "fn_with_tf_ge_0_50": int((fn & valid & (tf >= .5)).sum()),
        }
    return metrics, predicted


def corners(pos, scale, wh, tiff, hires):
    """Compare four unshifted crops around the capture lattice bounding box."""
    w, h = hires.size
    points = np.stack((pos["px"], pos["py"]), axis=1)
    lo, hi = points.min(axis=0), points.max(axis=0)
    a, b = (np.asarray(im.convert("L"), dtype=float) for im in (tiff, hires))
    results = {}
    for key, x, y in (("TL", lo[0], lo[1]), ("TR", hi[0], lo[1]),
                      ("BL", lo[0], hi[1]), ("BR", hi[0], hi[1])):
        xy = np.array([x, y])
        proj = xy * scale
        resampled = xy * (np.array([w, h]) / wh)
        u, v = np.rint(proj).astype(int)
        rect = (max(0, u-200), max(0, v-200), min(w, u+200), min(h, v+200))
        l, t, r, d = rect
        ncc = np.corrcoef(a[t:d, l:r].ravel(), b[t:d, l:r].ravel())[0, 1]
        results[key] = dict(xy_fullres=xy.tolist(), xy_hires=proj.tolist(),
                            inside=bool(np.all((xy >= 0) & (xy < wh)) and
                                        np.all((proj >= 0) & (proj < [w, h]))),
                            scale_residual_px=float(np.linalg.norm(proj - resampled)),
                            crop_ltrb=list(map(int, rect)), ncc=float(ncc))
    return results


def d4_scores(gray, png, transpose):
    """Name every orientation relative to the raw TIFF after one image correction."""
    post = gate.hires_ncc(gray, png)["ncc_by_transform"]
    if not transpose:
        return post
    # Compose D4 with the applied transpose on a small asymmetric index grid.
    grid = np.arange(6).reshape(2, 3)
    keys = {gate.transform_mask(grid, k).tobytes(): name
            for k, name in enumerate(gate.ORIENT)}
    return {keys[gate.transform_mask(grid.T, k).tobytes()]: post[name]
            for k, name in enumerate(gate.ORIENT)}


def review(gsm, paths, tif, out):
    import cv2
    import tifffile
    from PIL import Image

    def unpack(role):
        path = paths[role]
        gate.assert_inspectable(path.name)
        return gzip.decompress(path.read_bytes())

    sf = json.loads(unpack("scalefactors_file"))
    pos = gate.read_positions_bytes(unpack("positions_file"), paths["positions_file"].stem)
    png = unpack("hires_file")
    hires = Image.open(io.BytesIO(png)).convert("RGB")
    scale = sf["tissue_hires_scalef"]
    original = read_json(GATES)["cohorts"]["F2"]["sections"][gsm]
    transposed = gsm in TRANSPOSE
    gate.assert_inspectable(tif.name)
    source = tifffile.memmap(tif, page=0, mode="r")
    if list(source.shape[:2]) != original["G1"]["image_hw_px"] or source.shape[2] != 3:
        raise ValueError("Unexpected TIFF shape")
    # A view swaps the two spatial axes once. Keep the RGB axis and positions fixed.
    rgb = source
    if transposed:
        view = source.swapaxes(0, 1)
        rgb = np.memmap(tif.with_suffix(".rgb"), mode="w+", shape=view.shape, dtype=view.dtype)
        for start in range(0, source.shape[0], 256):
            rgb[:, start:start+256] = view[:, start:start+256]
        del view
    del source
    h, w = rgb.shape[:2]
    g1 = gate.g1_record(pos, sf, False, 100., 55., [h, w], list(hires.size[::-1]), None)
    mpp = g1["mpp_pitch"]
    tiff = Image.fromarray(cv2.resize(rgb, hires.size, interpolation=cv2.INTER_AREA))
    masks, gray, stats = gate.tissue_mask_and_gray(rgb, mpp)
    small = cv2.resize(rgb, stats["mask_hw"][::-1], interpolation=cv2.INTER_AREA) if gsm == MASK_CASE else None
    del rgb
    scores = d4_scores(gray, png, transposed)
    chosen = "transpose" if transposed else "identity"
    runner = max((k for k in scores if k != chosen), key=scores.get)
    mask, predicted = measure_mask(small, stats, masks["min"], pos, mpp, gsm == MASK_CASE)
    checks = corners(pos, scale, [w, h], tiff, hires)
    make_overlay(out, gsm, tiff, hires, pos, scale, predicted, checks)
    return dict(donor=original["donor"], slide=original["slide"],
                original_flags=original["gate_flags"],
                original_dim_error=original["G1"]["dim_max_rel_err"],
                raw_wh=original["G1"]["image_hw_px"][::-1],
                transform="transpose_once" if transposed else "identity",
                fullres_wh=[w, h], hires_wh=list(hires.size), tissue_hires_scalef=scale,
                expected_wh=g1["expected_fullres_hw_from_hires"][::-1],
                dim_error=g1["dim_max_rel_err"], axis_ratio=g1["lattice"]["axis_ratio_mpp_x_over_y"],
                pitch_px=100 / mpp, mpp_pitch=mpp, ncc_by_raw_orientation=scores,
                hires_ncc=scores[chosen], runner_up=runner, margin=scores[chosen]-scores[runner],
                corners=checks, mask_stats=stats, mask=mask, overlay=out.name)


def make_overlay(out, gsm, tiff, hires, pos, scale, predicted, checks):
    from PIL import Image, ImageDraw
    bg = (21, 29, 43)
    cyan, orange, red, gold = (0, 245, 245), (255, 180, 18), (255, 35, 35), (255, 255, 90)
    canvas = Image.new("RGB", (1000, 690), bg)
    draw = ImageDraw.Draw(canvas)
    label = "transpose once" if gsm in TRANSPOSE else "identity"
    draw.text((13, 9), f"{gsm}   /   Full-resolution TIFF   /   {label}", fill="white")
    draw.text((513, 9), "Hires PNG   /   Same spot coordinates", fill="white")
    for offset, im in ((0, tiff), (500, hires)):
        thumb = im.copy()
        thumb.thumbnail((480, 480), Image.Resampling.LANCZOS)
        origin = np.array([offset + (500-thumb.width)//2, 32 + (480-thumb.height)//2])
        ratio = np.array(thumb.size) / im.size
        canvas.paste(thumb, tuple(origin))
        xy = np.column_stack((pos["px"], pos["py"])) * scale * ratio + origin
        for (x, y), inside, hit in zip(xy, pos["in_tissue"], predicted):
            if inside and hit:
                draw.point((x, y), cyan)
            elif inside:
                draw.ellipse((x-1, y-1, x+1, y+1), outline=orange)
            elif hit:
                draw.rectangle((x-2, y-2, x+2, y+2), outline=red)
        for record in checks.values():
            x, y = record["xy_hires"] * ratio + origin
            draw.line((x-7, y, x+7, y), gold, 2)
            draw.line((x, y-7, x, y+7), gold, 2)
    for x, color, title in ((12, cyan, "Mask + / label +"), (225, orange, "Mask - / label +"),
                            (445, red, "Mask + / label -"), (670, gold, "Spot lattice corners")):
        draw.rectangle((x, 524, x+9, 533), fill=color)
        draw.text((x+16, 522), title, fill="white")
    for i, (key, rec) in enumerate(checks.items()):
        x = i*250 + 8
        draw.text((x, 545), f"{key}    TIFF | PNG     NCC {rec['ncc']:.4f}", fill="white")
        for j, im in enumerate((tiff, hires)):
            tile = im.crop(rec["crop_ltrb"])
            tile.thumbnail((115, 115), Image.Resampling.LANCZOS)
            canvas.paste(tile, (x+j*119, 565))
    for n in (96, 64, 48, 32, 16):
        palette = canvas.quantize(n, dither=Image.Dither.NONE)
        # Reserve the four annotation colours, even when only a few spots disagree.
        colors = palette.getpalette()[:3*n] + list(cyan + orange + red + gold)
        palette.putpalette(colors)
        palette = canvas.quantize(palette=palette, dither=Image.Dither.NONE)
        palette.save(out, optimize=True)
        if out.stat().st_size < 300000:
            return
    raise ValueError("Overlay exceeds 300 KB")



def verdict(gsm, row):
    """Reproduce this review for the pinned files. No general mask waiver."""
    corners_ok = set(row["corners"]) == {"TL", "TR", "BL", "BR"} and all(
        c["inside"] and c["scale_residual_px"] < 1 and c["ncc"] >= .90
        for c in row["corners"].values())
    mask = row["mask"]
    passed = (corners_ok and row["dim_error"] < .001 and .98 <= row["axis_ratio"] <= 1.02
              and .4263 <= row["mpp_pitch"] <= .4274 and row["hires_ncc"] >= .90
              and row["margin"] >= .05 and mask["tf_ge_0_50"] > 0)
    if gsm == MASK_CASE:
        # Apply the documented visual decision only to the same mask evidence.
        diag = mask["diagnosis"]
        if (passed and row["transform"] == "identity" and mask["fn"] == 2203
                and mask["fp"] == 5 and diag["fn_added_by_cleanup"] == 832
                and diag["fn_above_outside_p95"] == 2040 and mask["tf_ge_0_50"] == 2064):
            return "release_with_mandatory_sensitivity_exclusion"
        return "exclude_from_primary"
    if gsm in TRANSPOSE and passed and row["transform"] == "transpose_once" and mask["dice"] >= .8:
        return "release_to_eligible"
    return "remain_quarantined_or_excluded"


def summary(sections, omit=()):
    eligible = {k: v for k, v in sections.items() if k not in omit
                and v["status"] == "eligible" and v["tier"] == "primary"}
    groups = {}
    for row in eligible.values():
        groups.setdefault(row["slide"], []).append(row["donor"])
    return dict(n_sections=len(eligible), n_donors=len({v["donor"] for v in eligible.values()}),
                n_slides=len(groups), donors_by_slide=dict(sorted(groups.items())),
                slide_p_min=gate.sign_flip_min_p(len(groups)))


def write_results(rows):
    v2 = read_json(V1)
    v2.update(version=2, previous_sha256=sha(V1), review="f2_quarantine_review.json")
    f2 = v2["cohorts"]["F2"]
    for gsm in TARGETS:
        sec = f2["sections"][gsm]
        row = rows[gsm]
        if (sec["status"] != "quarantine" or row["original_flags"] != sec["original_flags"]
                or row["transform"] != sec["transform"] or row["donor"] != sec["donor"]):
            raise ValueError("V1 mismatch")
        sec["review_verdict"] = row["verdict"] = verdict(gsm, row)
        if row["verdict"].startswith("release_"):
            sec["status"] = "eligible"
        elif gsm == MASK_CASE:
            sec["status"] = "excluded"
    primary = summary(f2["sections"])
    sensitivity = summary(f2["sections"], f2["mandatory_sensitivity_exclude"])
    f2.update(slide_p_min=primary["slide_p_min"], primary=primary,
              without_GSM8283912=sensitivity)
    result = dict(accession=f2["accession"], zero_rna_count_access=True, rna_files_touched=[],
                  gate_sha256=sha(GATES), v1_sha256=sha(V1), manifest_sha256=sha(MANIFEST),
                  inputs_sha256={f["filename"]: f["sha256"] for f in inputs().values()},
                  sections=rows, primary=primary, without_GSM8283912=sensitivity)
    for name, data in (("f2_quarantine_review.json", result), ("eligibility_amendment_v2.json", v2)):
        (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="Fetch missing allow-listed inputs.")
    args = parser.parse_args()
    scratch = args.scratch.resolve()
    downloaded = [scratch / f"{gsm}_{ROLES['he_file']}" for gsm in TARGETS
                  if not (scratch / f"{gsm}_{ROLES['he_file']}").exists()]
    paths = acquire(scratch, args.download)
    overlays = HERE / "quarantine_overlays"
    overlays.mkdir(exist_ok=True)
    rows = {}
    for gsm, files in paths.items():
        with tempfile.TemporaryDirectory(dir=scratch) as work:
            tif = Path(work) / "fullres.tif"
            gate.gunzip_to(files["he_file"], tif)
            rows[gsm] = review(gsm, files, tif, overlays / f"{gsm}.png")
            print(gsm, verdict(gsm, rows[gsm]), flush=True)
    write_results(rows)
    for path in downloaded:
        path.unlink()


if __name__ == "__main__":
    main()
