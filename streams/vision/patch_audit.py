"""Audit cached HEST patch HDF5 files: barcodes, shapes, pixel size, and join to ST h5ad obs.

Reads only the barcode, coords and attributes of each patch file (no image arrays are loaded),
and the obs index of the matching ST h5ad. Usage from repo root:
    python -m streams.vision.patch_audit
Writes results/vision/patch_audit.csv and local/vision/patch_audit.json.
"""
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np

from tools.project import PLAN, ROOT, path_for

OUT_CSV = ROOT / "results/vision/patch_audit.csv"
OUT_JSON = ROOT / "local/vision/patch_audit.json"


def _decode(values):
    out = []
    for v in values:
        out.append(v.decode("utf-8") if isinstance(v, bytes) else str(v))
    return out


def st_obs_index(h5ad_path):
    """Return the obs index of an h5ad without loading X."""
    with h5py.File(h5ad_path, "r") as f:
        obs = f["obs"]
        key = obs.attrs.get("_index", "_index")
        if isinstance(key, bytes):
            key = key.decode()
        if key not in obs:
            key = "_index" if "_index" in obs else None
        if key is None:
            raise ValueError("no obs index in " + h5ad_path.name)
        return _decode(obs[key][...].reshape(-1))


def audit_one(patch_path, st_path=None):
    with h5py.File(patch_path, "r") as f:
        barcodes = _decode(f["barcode"][...].reshape(-1))
        img = f["img"]
        n, h, w, c = img.shape
        img_dtype = str(img.dtype)
        attrs = {k: (img.attrs[k].decode() if isinstance(img.attrs[k], bytes) else str(img.attrs[k]))
                 for k in img.attrs.keys()}
        coords_shape = "x".join(str(x) for x in f["coords"].shape)
    row = {
        "slide_id": patch_path.stem,
        "n_patches": n,
        "n_unique_barcodes": len(set(barcodes)),
        "n_empty_barcodes": sum(1 for b in barcodes if not b.strip()),
        "img_hw": f"{h}x{w}",
        "channels": c,
        "img_dtype": img_dtype,
        "patch_size_target": attrs.get("patch_size_target", ""),
        "patch_size_src": attrs.get("patch_size_src", ""),
        "downsample": attrs.get("downsample", ""),
        "pixel_size_src_um": attrs.get("pixel_size", ""),
        "coords_shape": coords_shape,
    }
    try:
        src = float(attrs["pixel_size"]) * float(attrs["downsample"])
        row["derived_target_um_per_px"] = round(src, 4)
        row["derived_patch_extent_um"] = round(src * w, 2)
    except (KeyError, ValueError):
        row["derived_target_um_per_px"] = ""
        row["derived_patch_extent_um"] = ""
    row["square_patch"] = h == w
    row["patch_size_matches_img"] = str(h) == str(attrs.get("patch_size_target", ""))
    if st_path is not None and st_path.is_file():
        st_ids = st_obs_index(st_path)
        pset = set(barcodes)
        sset = set(st_ids)
        row["st_obs_n"] = len(st_ids)
        row["st_obs_unique"] = len(sset) == len(st_ids)
        row["patch_not_in_st"] = len(pset - sset)
        row["st_not_in_patch"] = len(sset - pset)
        row["order_identical_to_st"] = barcodes == st_ids
    else:
        row["st_obs_n"] = ""
    return row, barcodes


def main():
    base = path_for("MORPH_HEST") / "gatekeeper_option_a"
    rows, detail = [], {}
    for slide in PLAN["pilot"] + [PLAN["extra"]]:
        pp = base / "patches" / f"{slide}.h5"
        if not pp.is_file():
            rows.append({"slide_id": slide, "error": "missing patch file"})
            continue
        row, barcodes = audit_one(pp, base / "st" / f"{slide}.h5ad")
        rows.append(row)
        detail[slide] = {"n": len(barcodes), "barcode_sha256_lines": None}
        print(slide, row["n_patches"], row["img_hw"], row["derived_target_um_per_px"],
              "unique", row["n_unique_barcodes"], "not_in_st", row.get("patch_not_in_st"),
              "order_same", row.get("order_identical_to_st"), flush=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(detail, indent=1), encoding="utf-8")
    print("wrote", OUT_CSV)


if __name__ == "__main__":
    sys.exit(main())
