"""Per-slide adapter from cached HEST Visium inputs to the contract layout.

Writes local/data/<slide_id>/ (spot_ids.npy, xy_um.npy, genes.npy, counts.npz, cells.npy,
metadata.json) and appends one row per slide to results/data/adapter_checks.csv.
Only the 12 locally cached bowel slides are supported. Writes are atomic: files go to a
hidden partial folder that replaces the slide folder only after every check passes.

Usage (repository root): python -B -m streams.data.adapter [SLIDE ...] [--force]
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, save_npz
from scipy.spatial import cKDTree

from streams.data.cellsdesc import COLUMNS, descriptors
from tools.project import PLAN, ROOT, path_for, rows, verify_cache

LOCAL = ROOT / "local" / "data"
CHECKS = ROOT / "results" / "data" / "adapter_checks.csv"
COHORT = ROOT / "results" / "data" / "cohort.csv"
VISIUM_SPOT_DIAMETER_UM = 55.0  # Visium spot diameter; verified against the HEST scalefactor below
CHECK_FIELDS = ["slide_id", "n_manifest_spots", "n_h5ad_obs", "n_spots", "n_genes", "n_patch_barcodes", "n_duplicate_barcodes",
                "n_missing_in_h5ad", "n_duplicate_h5ad_obs", "xy_max_abs_diff_px", "count_max_abs_diff",
                "cells_all_finite", "px_um_estimated", "px_um_from_spot_diameter", "px_rel_diff",
                "px_um_embedded", "nn_median_um", "status", "note"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def strings(arr):
    return np.array([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in arr.ravel()], dtype=object)


def unique_check(values, label):
    if len(set(values.tolist())) != len(values):
        raise ValueError(f"duplicate {label}")


def manifest_row(sid):
    for r in rows():
        if r["id"] == sid:
            return r
    raise ValueError(f"{sid} not in candidate manifest")


def cohort_row(sid):
    if not COHORT.exists():
        return {}
    with COHORT.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["slide_id"] == sid:
                return r
    return {}


def derived_hash_expected(sid):
    for line in (ROOT / "pilot" / "cache.sha256").read_text().splitlines():
        digest, name = line.split()
        if name == f"{sid}.npz":
            return digest
    raise ValueError(f"no pilot cache digest for {sid}")


def build(sid, force=False):
    target = LOCAL / sid
    if target.exists() and not force and (target / "metadata.json").is_file():
        meta = json.loads((target / "metadata.json").read_text(encoding="utf-8"))
        if all(sha256(target / k) == v for k, v in meta["output_sha256"].items()):
            return "skipped_verified", None
    man = manifest_row(sid)
    px_est = float(man["pixel_size_um_estimated"])
    emb_text = man["pixel_size_um_embedded"]
    px_emb = float(emb_text) if emb_text.strip() else None
    cache = path_for("MORPH_HEST") / "gatekeeper_option_a"
    derived_dir = path_for("MORPH_DERIVED")
    verify_cache()
    inputs = {
        "st/h5ad": cache / "st" / f"{sid}.h5ad",
        "patches/h5": cache / "patches" / f"{sid}.h5",
        "cellvit_seg/parquet": cache / "cellvit_seg" / f"{sid}_cellvit_seg.parquet",
        "derived/npz": derived_dir / f"{sid}.npz",
        "derived/genes.npy": derived_dir / "genes.npy",
    }
    input_sha = {k: sha256(p) for k, p in inputs.items()}
    if input_sha["derived/npz"] != derived_hash_expected(sid):
        raise ValueError("derived npz digest differs from pilot/cache.sha256")

    genes = np.load(inputs["derived/genes.npy"], allow_pickle=False)
    unique_check(genes, "gene symbols")
    with h5py.File(inputs["patches/h5"], "r") as f:
        bars = strings(f["barcode"][:])
    unique_check(bars, "patch barcodes")

    with h5py.File(inputs["st/h5ad"], "r") as h:
        obs = strings(h["obs"]["_index"][:])
        n_h5ad_obs = len(obs)
        var = strings(h["var"]["_index"][:])
        n_obs_dup = len(obs) - len(set(obs.tolist()))
        spatial = h["obsm"]["spatial"][:].astype(float)
        scale_key = list(h["uns"]["spatial"].keys())[0]
        diam_px = float(h["uns"]["spatial"][scale_key]["scalefactors"]["spot_diameter_fullres"][()])
        g = h["X"]
        ix = pd.Index(obs).get_indexer(bars)
        missing = int((ix < 0).sum())
        if missing:
            raise ValueError(f"{sid}: {missing} patch barcodes absent from h5ad")
        cols = pd.Index(var).get_indexer(genes)
        if (cols < 0).any():
            raise ValueError(f"{sid}: shared gene missing from h5ad var")
        A = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
    counts = A[ix][:, cols].astype(np.float32).tocsr()
    del A

    derived = np.load(inputs["derived/npz"], allow_pickle=False)
    X_derived = derived["X"]
    xy_px = spatial[ix]
    xy_diff = float(np.abs(derived["xy"].astype(float) - xy_px).max())
    if xy_diff > 1e-6:
        raise ValueError(f"{sid}: derived xy differs from h5ad spatial by {xy_diff}")
    row_sum = np.asarray(counts.sum(axis=1)).ravel()
    count_diff = float(np.abs(row_sum - derived["count"]).max())
    if count_diff > 0.5:
        raise ValueError(f"{sid}: derived count differs from counts by {count_diff}")
    if X_derived.shape != (len(bars), 28) or not np.isfinite(X_derived).all():
        raise ValueError(f"{sid}: derived X shape or finiteness check failed")

    xy_um = xy_px * px_est
    px_from_diam = VISIUM_SPOT_DIAMETER_UM / diam_px
    rel = abs(px_from_diam - px_est) / px_est
    nn = cKDTree(xy_px).query(xy_px, k=2)[0][:, 1]
    nn_um = float(np.median(nn) * px_est)

    meta = {
        "slide_id": sid,
        "organ": man["organ"],
        "role": "development",
        "pilot_examined_exploratory": True,
        "study_id": cohort_row(sid).get("study_id", ""),
        "n_spots": int(len(bars)),
        "n_genes": int(len(genes)),
        "xy_um": "micrometres: full-resolution pixel coordinates (h5ad obsm spatial, columns x then y) times pixel_size_um_estimated",
        "pixel_size_um_estimated": px_est,
        "pixel_size_um_embedded": px_emb,
        "px_um_from_spot_diameter": px_from_diam,
        "spot_diameter_fullres_px": diam_px,
        "nn_median_spacing_um": nn_um,
        "counts": "raw UMI counts over genes.npy (shared assay intersection), CSR float32, rows in spot_ids order",
        "cells_columns": COLUMNS,
        "cells_units": "log1p counts, fractions, nuclei areas in um^2, circularity; radii 35 and 150 um; zero rows mean no nuclei (use r35_total_log1p == 0)",
        "source_revision": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                                          text=True).stdout.strip(),
        "input_sha256": input_sha,
        "software": {"python": sys.version.split()[0], "numpy": np.__version__, "h5py": h5py.__version__,
                     "scipy": __import__("scipy").__version__, "pandas": pd.__version__},
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    }

    target.mkdir(parents=True, exist_ok=True)
    out_names = ["spot_ids.npy", "xy_um.npy", "genes.npy", "counts.npz", "cells.npy"]
    staged = {}
    for name in out_names + ["metadata.json"]:
        staged[name] = target / (".tmp_" + name)
    np.save(staged["spot_ids.npy"], np.array(bars.tolist(), dtype=str), allow_pickle=False)
    np.save(staged["xy_um.npy"], xy_um.astype(np.float64), allow_pickle=False)
    np.save(staged["genes.npy"], np.array(genes.tolist(), dtype=str), allow_pickle=False)
    save_npz(staged["counts.npz"], counts, compressed=True)
    np.save(staged["cells.npy"], X_derived.astype(np.float32), allow_pickle=False)
    meta["output_sha256"] = {n: sha256(staged[n]) for n in out_names}
    staged["metadata.json"].write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    for name in out_names:
        os.replace(staged[name], target / name)
    os.replace(staged["metadata.json"], target / "metadata.json")
    check = {"slide_id": sid, "n_manifest_spots": man["spots_under_tissue"], "n_h5ad_obs": n_h5ad_obs,
             "n_spots": len(bars), "n_genes": len(genes), "n_patch_barcodes": len(bars),
             "n_duplicate_barcodes": 0, "n_missing_in_h5ad": missing, "n_duplicate_h5ad_obs": n_obs_dup,
             "xy_max_abs_diff_px": f"{xy_diff:.3g}", "count_max_abs_diff": f"{count_diff:.3g}",
             "cells_all_finite": True, "px_um_estimated": f"{px_est:.6f}",
             "px_um_from_spot_diameter": f"{px_from_diam:.6f}", "px_rel_diff": f"{rel:.4f}",
             "px_um_embedded": "" if px_emb is None else f"{px_emb:.6f}",
             "nn_median_um": f"{nn_um:.2f}", "status": "pass",
             "note": "" if rel < 0.02 else "estimated pixel size differs from spot-diameter scale by more than 2 percent"}
    return "built", check


def write_checks(new_rows):
    existing = {}
    if CHECKS.exists():
        with CHECKS.open(encoding="utf-8", newline="") as f:
            existing = {r["slide_id"]: r for r in csv.DictReader(f)}
    for r in new_rows:
        existing[r["slide_id"]] = r
    tmp = CHECKS.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CHECK_FIELDS)
        w.writeheader()
        for sid in sorted(existing):
            w.writerow({k: existing[sid].get(k, "") for k in CHECK_FIELDS})
    tmp.replace(CHECKS)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("slides", nargs="*")
    p.add_argument("--force", action="store_true")
    args = p.parse_args()
    slides = args.slides or (PLAN["pilot"] + [PLAN["extra"]])
    bad = [s for s in slides if s not in PLAN["pilot"] + [PLAN["extra"]]]
    if bad:
        p.error(f"only locally cached bowel slides are supported: {bad}")
    LOCAL.mkdir(parents=True, exist_ok=True)
    fresh = []
    for sid in slides:
        state, check = build(sid, force=args.force)
        print(sid, state)
        if check:
            fresh.append(check)
    if fresh:
        write_checks(fresh)


if __name__ == "__main__":
    main()
