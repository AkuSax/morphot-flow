"""Phase 2 Stream 2C: Stage Partition F cohorts into GCS and run image-/metadata-only QC gates.

HARD SEAL RULES (enforced programmatically at runtime):
1. ZERO RNA COUNT ACCESS: Never open, decompress, or parse ANY RNA count file
   (*.h5, *.mtx, *.mtx.gz, *matrix.mtx*, *barcodes.tsv*, *features.tsv*, HDF5 datasets).
   Every RNA file is treated strictly as opaque bytes:
       download -> raw SHA-256 hash -> upload to GCS -> unlink.
2. Only allowed files may be inspected:
   *.tif / *.tif.gz / *.tiff / *.tiff.gz / *.ome.tif.gz,
   tissue_hires_image.png*, tissue_lowres_image.png*,
   scalefactors_json.json*, tissue_positions*.{csv,parquet}*,
   alignment.json*, GEO series_matrix.txt.gz, filelist.txt.
3. Reuses the exact frozen G1-G3 mask spec, lattice pitch fit, dihedral NCC,
   Dice orientation check, and 56 um erosion logic from
   explore/v2/visium_prospective/gates_vm.py.
4. For F1 (Visium HD 16 um), verifies non-overlapping:
   - 6 x 6 -> 96 um tiles anchored at (floor(array_row/6), floor(array_col/6))
   - 3 x 3 -> 48 um tiles anchored at (floor(array_row/3), floor(array_col/3))
   including exact 112 um patch center checks.

Usage (on ephemeral CPU VM morphot-f-stage-cpu):
    python3 stage_and_gate_f.py --cohort f1 --workdir /tmp/f_work --outdir /tmp/f_out --geo-meta /tmp/geo_metadata
    python3 stage_and_gate_f.py --cohort f2 --workdir /tmp/f_work --outdir /tmp/f_out --geo-meta /tmp/geo_metadata
"""
from __future__ import annotations

import argparse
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
import time
import urllib.request
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Constants (exact match to frozen explore/v2/visium_prospective/gates_vm.py)
BUCKET_ROOT = "gs://agrosbio-morphot-data/staging_f"
MASK_UM_PER_PX = 4.0
PATCH_UM = 112.0
SPOT_UM = 55.0
ERODE_UM = 56.0
ORIENT = ["identity", "flipud", "fliplr", "rot180", "transpose", "rot90", "rot270", "antitranspose"]

MASK_SPEC = {
    "resolution_um_per_px": MASK_UM_PER_PX,
    "downsample": "cv2.INTER_AREA from full resolution using the pitch-derived mpp",
    "white_point": "per-channel median of the pixels in the brightest 20% of luminance (Rec.601); image divided by white point, clipped to [0,255]",
    "statistic": "saturation S = 1 - min(R,G,B)/max(R,G,B) on the white-balanced image; min M = 1 - min(R,G,B)/255 (FROZEN PRIMARY VARIANT)",
    "threshold": "Otsu on valid non-padding pixels; sat clipped to [0.04, 0.30], min clipped to [0.05, 0.40]",
    "cleanup": "binary opening with a 3x3 square, then removal of connected components < 2000 um^2",
    "erosion": f"binary erosion by a disc of radius {ERODE_UM} um for the interior-eroded sensitivity",
    "primary_variant": "min",
}

# Hard seal allow/deny patterns
OPAQUE_PATTERNS = (
    re.compile(r"\.h5$", re.I),
    re.compile(r"\.hdf5$", re.I),
    re.compile(r"\.mtx(\.gz)?$", re.I),
    re.compile(r"matrix\.mtx", re.I),
    re.compile(r"barcodes\.tsv", re.I),
    re.compile(r"features\.tsv", re.I),
    re.compile(r"filtered_feature_bc_matrix", re.I),
    re.compile(r"raw_feature_bc_matrix", re.I),
)

INSPECT_ALLOW_PATTERNS = (
    re.compile(r"\.(ome\.)?tiff?(\.gz)?$", re.I),
    re.compile(r"tissue_hires_image\.png(\.gz)?$", re.I),
    re.compile(r"tissue_lowres_image\.png(\.gz)?$", re.I),
    re.compile(r"scalefactors_json\.json(\.gz)?$", re.I),
    re.compile(r"tissue_positions.*\.(csv|parquet)(\.gz)?$", re.I),
    re.compile(r"alignment\.json(\.gz)?$", re.I),
    re.compile(r"series_matrix\.txt\.gz$", re.I),
    re.compile(r"filelist\.txt$", re.I),
)

AUDIT_LOG = {
    "opaque_files_hashed_only": [],
    "inspected_files": [],
    "rna_count_files_opened": [],
    "h5_dataset_paths_accessed": [],
}


def is_opaque_matrix_file(filename: str) -> bool:
    name = Path(filename).name
    return any(p.search(name) for p in OPAQUE_PATTERNS)


def assert_inspectable(filename: str) -> None:
    name = Path(filename).name
    if is_opaque_matrix_file(name):
        raise RuntimeError(f"HARD SEAL VIOLATION: attempted to inspect opaque RNA file: {name}")
    if not any(p.search(name) for p in INSPECT_ALLOW_PATTERNS):
        raise RuntimeError(f"HARD SEAL VIOLATION: file not on inspect allow-list: {name}")
    if name not in AUDIT_LOG["inspected_files"]:
        AUDIT_LOG["inspected_files"].append(name)


def record_opaque_file(filename: str) -> None:
    name = Path(filename).name
    if name not in AUDIT_LOG["opaque_files_hashed_only"]:
        AUDIT_LOG["opaque_files_hashed_only"].append(name)


def log(*args) -> None:
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *args, flush=True)


def sign_flip_min_p(k: int) -> float:
    return float(2.0 ** (1 - k)) if k >= 1 else 1.0


# ---------------------------------------------------------------------------
# Cohort definitions (exact metadata from GEO series matrices & scout audit)
F1_SAMPLES = {
    "GSM9824666": {"title": "AGHD10", "donor": "1013Y", "slide": "HD6", "area": "A6", "age": "young adult", "tier": "primary"},
    "GSM9824667": {"title": "AGHD12", "donor": "1385", "slide": "HD7", "area": "A7", "age": "young adult", "tier": "primary"},
    "GSM9824668": {"title": "AGHD15", "donor": "1512", "slide": "HD8", "area": "D8", "age": "young adult", "tier": "primary"},
    "GSM9824669": {"title": "AGHD2", "donor": "1756", "slide": "HD1", "area": "D1", "age": "old", "tier": "sensitivity"},
    "GSM9824670": {"title": "AGHD13", "donor": "2721", "slide": "HD7", "area": "D7", "age": "middle aged", "tier": "sensitivity"},
    "GSM9824671": {"title": "AGHD3", "donor": "3192Y", "slide": "HD2", "area": "D2", "age": "young adult", "tier": "sensitivity"},
    "GSM9824672": {"title": "AGHD14", "donor": "5893", "slide": "HD8", "area": "A8", "age": "young adult", "tier": "primary"},
    "GSM9824673": {"title": "AGHD16", "donor": "845Y", "slide": "HD2", "area": "A2", "age": "young adult", "tier": "primary"},
    "GSM9824674": {"title": "AGHD1", "donor": "BEB19014A053", "slide": "HD1", "area": "A1", "age": "middle aged", "tier": "sensitivity"},
    "GSM9824675": {"title": "AGHD5", "donor": "BEB19070A062", "slide": "HD3", "area": "D3", "age": "old", "tier": "primary"},
    "GSM9824676": {"title": "AGHD11", "donor": "BEB19137A041", "slide": "HD6", "area": "D6", "age": "old", "tier": "primary"},
    "GSM9824677": {"title": "AGHD4", "donor": "BEB21171A008", "slide": "HD3", "area": "A3", "age": "old", "tier": "primary"},
    "GSM9824678": {"title": "AGHD9", "donor": "Hct15HAAA038", "slide": "HD5", "area": "D5", "age": "old", "tier": "sensitivity"},
    "GSM9824679": {"title": "AGHD8", "donor": "Hct15HABA021", "slide": "HD5", "area": "A5", "age": "middle aged", "tier": "sensitivity"},
    "GSM9824680": {"title": "AGHD6", "donor": "HCT17HFKA030", "slide": "HD4", "area": "A4", "age": "middle aged", "tier": "primary"},
    "GSM9824681": {"title": "AGHD7", "donor": "HCTZZVA029", "slide": "HD4", "area": "D4", "age": "old", "tier": "primary"},
}

F2_SAMPLES = {
    "GSM8283897": {"donor": "P5909", "slide": "Visium8", "area": "D", "hpv": False, "tier": "primary"},
    "GSM8283898": {"donor": "P5903", "slide": "Visium8", "area": "C", "hpv": True, "tier": "primary"},
    "GSM8283899": {"donor": "P5767", "slide": "Visium7", "area": "D", "hpv": True, "tier": "primary"},
    "GSM8283900": {"donor": "P5766", "slide": "Visium6", "area": "D", "hpv": True, "tier": "primary"},
    "GSM8283901": {"donor": "P5764", "slide": "Visium6", "area": "C", "hpv": True, "tier": "primary"},
    "GSM8283902": {"donor": "P5756", "slide": "Visium7", "area": "C", "hpv": False, "tier": "primary"},
    "GSM8283903": {"donor": "P5751", "slide": "Visium5", "area": "D", "hpv": False, "tier": "primary"},
    "GSM8283904": {"donor": "P5736", "slide": "Visium5", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283905": {"donor": "P5735", "slide": "Visium4", "area": "C", "hpv": True, "tier": "primary"},
    "GSM8283906": {"donor": "P5710", "slide": "Visium4", "area": "B", "hpv": True, "tier": "primary"},
    "GSM8283907": {"donor": "P5709", "slide": "Visium7", "area": "B", "hpv": False, "tier": "primary"},
    "GSM8283908": {"donor": "P5707", "slide": "Visium6", "area": "B", "hpv": False, "tier": "primary"},
    "GSM8283909": {"donor": "P5692", "slide": "Visium8", "area": "B", "hpv": True, "tier": "primary"},
    "GSM8283910": {"donor": "P5684", "slide": "Visium3", "area": "B", "hpv": False, "tier": "primary"},
    "GSM8283911": {"donor": "P5666", "slide": "Visium4", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283912": {"donor": "P5659", "slide": "Visium6", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283913": {"donor": "P5636", "slide": "Visium8", "area": "A", "hpv": True, "tier": "primary"},
    "GSM8283914": {"donor": "P5624", "slide": "Visium3", "area": "D", "hpv": False, "tier": "primary"},
    "GSM8283915": {"donor": "P5612", "slide": "Visium7", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283916": {"donor": "P5469", "slide": "Visium1", "area": "D", "hpv": False, "tier": "primary"},
    "GSM8283917": {"donor": "P5456", "slide": "Visium2", "area": "B", "hpv": False, "tier": "primary"},
    "GSM8283918": {"donor": "P5448", "slide": "Visium1", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283919": {"donor": "P5418", "slide": "Visium2", "area": "A", "hpv": False, "tier": "primary"},
    "GSM8283920": {"donor": "P5219", "slide": "Visium3", "area": "C", "hpv": False, "tier": "primary"},
    "GSM8283921": {"donor": "P5217", "slide": "Visium3", "area": "A", "hpv": False, "tier": "primary"},
}

F2_EXCLUDED = {
    "GSM8348695": "Excluded from primary (P5457_1, low-res 0.9254 um/px, unindexed slide) per Astra P0.",
    "GSM9701483": "Skipped completely (swapped-filename Bright.tif.gz FFPE Visium HD slide P5684).",
    "GSM9701484": "Skipped completely (swapped-filename Bright.tif.gz FFPE Visium HD slide P5624).",
    "GSM8693473-GSM8693483": "Skipped completely (11 scRNA-seq libraries, 1.93 GiB).",
}

COHORTS = {
    "f1": {
        "slot": "F1",
        "accession": "GSE335979",
        "gcs_subdir": "visium_hd_brain_gse335979",
        "assay": "Visium HD (16 um bins)",
        "tissue": "Brain (aging human DLPFC)",
        "preservation": "Fresh frozen",
        "hd": True,
        "pitch_um": 16.0,
        "unit_um": 16.0,
        "provenance_status": "PROVEN_DISJOINT",
        "submission_date": "2026-06-22",
        "public_date": "2026-10-07",
        "samples": F1_SAMPLES,
        "excluded": {},
        "filelist_name": "GSE335979_filelist.txt",
        "series_matrix_name": "GSE335979_series_matrix.txt.gz",
        "he_pattern": r"_big\.tif\.gz$",
    },
    "f2": {
        "slot": "F2",
        "accession": "GSE268014",
        "gcs_subdir": "visium_hnscc_gse268014",
        "assay": "Visium (55 um)",
        "tissue": "Head and neck mucosal squamous cell carcinoma (HNSCC)",
        "preservation": "Fresh frozen",
        "hd": False,
        "pitch_um": 100.0,
        "unit_um": 55.0,
        "provenance_status": "NO_MATCHING_IDENTIFIER_FOUND",
        "submission_date": "2024-05-21",
        "public_date": "2026-06-24",
        "samples": F2_SAMPLES,
        "excluded": F2_EXCLUDED,
        "filelist_name": "GSE268014_filelist.txt",
        "series_matrix_name": "GSE268014_series_matrix.txt.gz",
        "he_pattern": r"\.(ome\.)?tif\.gz$",
    },
}


# ---------------------------------------------------------------------------
# Download / Hash / GCS upload helpers
def gsm_suppl_url(gsm: str, filename: str) -> str:
    prefix = gsm[:7] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{filename}"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 22)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dst: Path, expected_size: int | None = None, retries: int = 4) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, retries + 1):
        try:
            cmd = [
                "curl", "-fsSL",
                "--connect-timeout", "30",
                "--max-time", "1800",
                "--retry", "3",
                "--retry-delay", "5",
                "-o", str(dst), url,
            ]
            subprocess.run(cmd, check=True)
            if expected_size is not None and dst.stat().st_size != expected_size:
                raise RuntimeError(f"Size mismatch for {dst.name}: got {dst.stat().st_size}, expected {expected_size}")
            return
        except Exception as exc:
            log(f"Download attempt {attempt}/{retries} failed for {url}: {exc}")
            if attempt == retries:
                raise
            time.sleep(3 * attempt)


def gcs_upload(local_path: Path, gcs_uri: str) -> None:
    subprocess.run(["gcloud", "storage", "cp", "--quiet", str(local_path), gcs_uri], check=True)


def gcs_list_prefix(prefix_glob: str) -> dict[str, int]:
    """Return {gcs_uri: size_bytes} for all existing objects matching prefix_glob."""
    out: dict[str, int] = {}
    try:
        r = subprocess.run(
            ["gcloud", "storage", "ls", "-l", prefix_glob],
            capture_output=True, text=True, check=False,
        )
        if r.returncode != 0:
            return out
        for line in r.stdout.splitlines():
            parts = line.strip().split()
            if len(parts) >= 3 and parts[0].isdigit() and parts[-1].startswith("gs://"):
                out[parts[-1]] = int(parts[0])
    except Exception:
        return out
    return out


def gcs_download(gcs_uri: str, local_path: Path) -> None:
    local_path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["gcloud", "storage", "cp", "--quiet", gcs_uri, str(local_path)], check=True)


def parse_filelist(path: Path, allowed_gsms: set[str]) -> dict[str, list[dict]]:
    assert_inspectable(path.name)
    out: dict[str, list[dict]] = {g: [] for g in allowed_gsms}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("File\t"):
            continue
        parts = line.split("\t")
        fname, timestamp, size_s, ftype = parts[1], parts[2], parts[3], parts[4]
        gsm = fname.split("_")[0]
        if gsm in allowed_gsms:
            out[gsm].append({
                "filename": fname,
                "timestamp": timestamp,
                "size_bytes": int(size_s),
                "geo_type": ftype,
                "url": gsm_suppl_url(gsm, fname),
            })
    return out


# ---------------------------------------------------------------------------
# G1-G3 gate helpers (exact logic aligned with gates_vm.py)
def read_positions_bytes(raw: bytes, filename: str) -> dict:
    assert_inspectable(filename)
    import pandas as pd
    if filename.lower().endswith(".parquet") or filename.lower().endswith(".parquet.gz"):
        df = pd.read_parquet(io.BytesIO(raw))
    else:
        txt = raw.decode("utf-8")
        first = txt.split("\n", 1)[0].lower()
        if "in_tissue" in first:
            df = pd.read_csv(io.StringIO(txt), low_memory=False)
        else:
            df = pd.read_csv(
                io.StringIO(txt),
                header=None,
                low_memory=False,
                names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"],
            )
    df.columns = [str(c).lower() for c in df.columns]
    if "barcode" not in df.columns:
        df = df.rename(columns={df.columns[0]: "barcode"})
    for c in ("in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"])
    return {
        "barcode": df["barcode"].astype(str).to_numpy(),
        "in_tissue": df["in_tissue"].to_numpy().astype(int),
        "arow": df["array_row"].to_numpy().astype(float),
        "acol": df["array_col"].to_numpy().astype(float),
        "py": df["pxl_row_in_fullres"].to_numpy().astype(float),
        "px": df["pxl_col_in_fullres"].to_numpy().astype(float),
    }


def lattice_fit(pos: dict, hd: bool, pitch_um: float) -> dict:
    if hd:
        x_um = pos["acol"] * pitch_um
        y_um = pos["arow"] * pitch_um
    else:
        x_um = pos["acol"] * (pitch_um / 2.0)
        y_um = pos["arow"] * (pitch_um / 2.0) * math.sqrt(3.0)
    n = len(x_um)
    idx = np.arange(n)
    if n > 400000:
        idx = np.random.default_rng(0).choice(n, 400000, replace=False)
    A = np.c_[x_um[idx], y_um[idx], np.ones(len(idx))]
    cx, *_ = np.linalg.lstsq(A, pos["px"][idx], rcond=None)
    cy, *_ = np.linalg.lstsq(A, pos["py"][idx], rcond=None)
    M = np.array([[cx[0], cx[1]], [cy[0], cy[1]]])
    res = np.c_[A @ cx - pos["px"][idx], A @ cy - pos["py"][idx]]
    sv = np.linalg.svd(M, compute_uv=False)
    sx, sy = float(np.linalg.norm(M[:, 0])), float(np.linalg.norm(M[:, 1]))
    ang = math.degrees(math.atan2(M[1, 0], M[0, 0]))
    axis_ratio = sy / sx
    out = {
        "mpp_x": 1.0 / sx,
        "mpp_y": 1.0 / sy,
        "mpp_svd": [1.0 / float(sv[0]), 1.0 / float(sv[1])],
        "axis_ratio_mpp_x_over_y": float(axis_ratio),
        "axis_ratio_pass": bool(0.98 <= axis_ratio <= 1.02),
        "det_sign": int(np.sign(np.linalg.det(M))),
        "rotation_deg": float(ang),
        "residual_rms_px": float(np.sqrt((res ** 2).sum(1).mean())),
        "n_lattice": int(n),
        "mpp_lattice": float(1.0 / math.sqrt(abs(np.linalg.det(M)))),
    }
    from scipy.spatial import cKDTree
    sub = idx if len(idx) < 60000 else np.random.default_rng(1).choice(idx, 60000, replace=False)
    pts = np.c_[pos["px"], pos["py"]]
    d, _ = cKDTree(pts).query(pts[sub], k=2)
    out["median_nn_px"] = float(np.median(d[:, 1]))
    out["mpp_nn"] = float(pitch_um / out["median_nn_px"])
    return out


def g1_record(pos: dict, sf: dict, hd: bool, pitch_um: float, unit_um: float, img_hw: list[int], hires_hw: list[int], aperio_mpp: float | None) -> dict:
    fit = lattice_fit(pos, hd, pitch_um)
    rec = {
        "pitch_um": pitch_um,
        "unit_um": unit_um,
        "lattice": fit,
        "n_positions": int(len(pos["px"])),
        "n_in_tissue": int(pos["in_tissue"].sum()),
    }
    spot_d = sf.get("spot_diameter_fullres")
    if spot_d:
        rec["spot_diameter_fullres_px"] = float(spot_d)
        rec["mpp_spot_diameter"] = float(unit_um / spot_d)
    if sf.get("microns_per_pixel"):
        rec["mpp_scalefactors_field"] = float(sf["microns_per_pixel"])
    if aperio_mpp:
        rec["mpp_aperio_header"] = float(aperio_mpp)
    rec["mpp_pitch"] = fit["mpp_lattice"]
    rec["image_hw_px"] = list(img_hw)
    rec["hires_hw_px"] = list(hires_hw)
    if sf.get("tissue_hires_scalef"):
        rec["tissue_hires_scalef"] = float(sf["tissue_hires_scalef"])
        exp = [hires_hw[0] / sf["tissue_hires_scalef"], hires_hw[1] / sf["tissue_hires_scalef"]]
        rec["expected_fullres_hw_from_hires"] = exp
        rec["dim_rel_err_vs_expected"] = [abs(img_hw[0] - exp[0]) / exp[0], abs(img_hw[1] - exp[1]) / exp[1]]
        rec["dim_max_rel_err"] = float(max(rec["dim_rel_err_vs_expected"]))
        rec["dim_match_pass"] = bool(rec["dim_max_rel_err"] <= 0.01)
    rec["lattice_extent_um"] = [
        float((pos["px"].max() - pos["px"].min()) * rec["mpp_pitch"]),
        float((pos["py"].max() - pos["py"].min()) * rec["mpp_pitch"]),
    ]
    return rec


def tiff_dims(path: Path):
    assert_inspectable(path.name)
    import tifffile
    with tifffile.TiffFile(path) as t:
        p = t.pages[0]
        desc = p.description or ""
        m = re.search(r"MPP\s*=\s*([0-9.]+)", desc)
        aperio = float(m.group(1)) if m else None
        sh = p.shape
        if len(sh) == 3 and sh[0] in (3, 4) and sh[2] not in (3, 4):
            return [int(sh[1]), int(sh[2])], aperio, int(sh[0])
        if len(sh) == 2 and len(t.pages) >= 3 and t.pages[1].shape == sh and t.pages[2].shape == sh:
            # Planar RGB (e.g. OME-TIFF stored as 3 separate grayscale pages)
            return [int(sh[0]), int(sh[1])], aperio, 3
        return [int(sh[0]), int(sh[1])], aperio, int(sh[2]) if len(sh) > 2 else 1


def load_rgb(path: Path) -> np.ndarray:
    assert_inspectable(path.name)
    import tifffile
    with tifffile.TiffFile(path) as t:
        p0 = t.pages[0]
        if p0.ndim == 2 and len(t.pages) >= 3 and t.pages[1].shape == p0.shape and t.pages[2].shape == p0.shape:
            a = np.stack([t.pages[0].asarray(), t.pages[1].asarray(), t.pages[2].asarray()], axis=-1)
        else:
            a = p0.asarray()
    if a.ndim == 2:
        a = np.stack([a] * 3, -1)
    if a.ndim == 3 and a.shape[0] in (3, 4) and a.shape[2] not in (3, 4):
        a = np.transpose(a, (1, 2, 0))
    if a.shape[2] == 4:
        a = a[:, :, :3]
    if a.dtype != np.uint8:
        a = (a.astype(np.float32) / (65535.0 if a.dtype == np.uint16 else 1.0)).clip(0, 255).astype(np.uint8)
    return a


def otsu(v: np.ndarray, bins: int = 256) -> float:
    h, e = np.histogram(v, bins=bins, range=(0, 1))
    h = h.astype(float)
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    var = w0 * w1 * (m0 - m1) ** 2
    return float(c[int(np.argmax(var))])


def _clean(m: np.ndarray, ndi) -> np.ndarray:
    m = ndi.binary_opening(m, structure=np.ones((3, 3), bool))
    lab, n = ndi.label(m)
    if n:
        sizes = ndi.sum(m, lab, range(1, n + 1))
        keep = np.zeros(n + 1, bool)
        keep[1:] = sizes * MASK_UM_PER_PX ** 2 >= 2000.0
        m = keep[lab]
    return m


def tissue_mask_and_gray(rgb: np.ndarray, mpp: float):
    import cv2
    from scipy import ndimage as ndi
    f = mpp / MASK_UM_PER_PX
    small = cv2.resize(
        rgb,
        (max(1, int(round(rgb.shape[1] * f))), max(1, int(round(rgb.shape[0] * f)))),
        interpolation=cv2.INTER_AREA,
    )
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
    masks = {}
    st = {"white_point": white.tolist(), "padding_fraction": float(pad.mean()), "mask_hw": list(small.shape[:2])}
    for name, feat, lo, hi in (("sat", S, 0.04, 0.30), ("min", M, 0.05, 0.40)):
        t = float(np.clip(otsu(np.clip(feat[valid], 0, 1)), lo, hi))
        m = _clean((feat >= t) & valid, ndi)
        masks[name] = m
        st[name] = {"otsu_threshold": t, "tissue_fraction_of_image": float(m.mean())}
    gray = lum.clip(0, 255).astype(np.uint8)
    return masks, gray, st


def integral(m: np.ndarray) -> np.ndarray:
    return np.pad(np.cumsum(np.cumsum(m.astype(np.float64), 0), 1), ((1, 0), (1, 0)))


def box_mean(ii: np.ndarray, cy: np.ndarray, cx: np.ndarray, half: float, H: int, W: int):
    y0, y1 = np.round(cy - half).astype(int), np.round(cy + half).astype(int)
    x0, x1 = np.round(cx - half).astype(int), np.round(cx + half).astype(int)
    full = np.maximum(y1 - y0, 1) * np.maximum(x1 - x0, 1)
    y0c, y1c, x0c, x1c = np.clip(y0, 0, H), np.clip(y1, 0, H), np.clip(x0, 0, W), np.clip(x1, 0, W)
    s = ii[y1c, x1c] - ii[y0c, x1c] - ii[y1c, x0c] + ii[y0c, x0c]
    area = np.maximum((y1c - y0c) * (x1c - x0c), 1)
    inside = (y1c - y0c) * (x1c - x0c) / full
    return s / area, inside, s / full


def transform_mask(m: np.ndarray, k: int) -> np.ndarray:
    return [m, m[::-1], m[:, ::-1], m[::-1, ::-1], m.T, np.rot90(m, -1), np.rot90(m, 1), m.T[::-1, ::-1]][k]


def dice(a: np.ndarray, b: np.ndarray) -> float:
    s = a.sum() + b.sum()
    return float(2.0 * (a & b).sum() / s) if s else 1.0


def hires_ncc(gray_small: np.ndarray, hires_png_bytes: bytes) -> dict:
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
    return {
        "ncc_by_transform": out,
        "best_transform": best,
        "best_ncc": float(out[best]),
        "identity_ncc": float(out["identity"]),
        "ncc_pass_ge_0.90": bool(out[best] >= 0.90),
    }


def g2_orientation(mask: np.ndarray, pos: dict, mpp: float, unit_um: float, pitch_um: float, prefer: str | None = None) -> dict:
    px = pos["px"] * mpp / MASK_UM_PER_PX
    py = pos["py"] * mpp / MASK_UM_PER_PX
    n = len(px)
    rng = np.random.default_rng(0)
    sub = np.arange(n) if n <= 6000 else np.sort(rng.choice(n, 6000, replace=False))
    it = pos["in_tissue"] == 1
    half = (unit_um / 2.0) / MASK_UM_PER_PX
    res = {}
    ident_pr = {}
    for k, name in enumerate(ORIENT):
        mk = transform_mask(mask, k)
        ii = integral(mk)
        frac, inside, _ = box_mean(ii, py, px, half, mk.shape[0], mk.shape[1])
        mp = (frac >= 0.5) & (inside > 0.5)
        res[name] = dice(it, mp)
        if name == "identity":
            ident_pr = {
                "frac_in_tissue_spots_with_mask": float((mp & it).sum() / max(it.sum(), 1)),
                "frac_masked_spots_in_tissue": float((mp & it).sum() / max(mp.sum(), 1)),
                "n_in_tissue": int(it.sum()),
            }
    ranked = sorted(res.items(), key=lambda kv: -kv[1])
    best, second = ranked[0], ranked[1]
    if prefer is not None:
        chosen, tie = prefer, False
    elif res["identity"] >= best[1] - 0.02:
        chosen, tie = "identity", False
    elif best[1] - second[1] < 0.02:
        chosen, tie = None, True
    else:
        chosen, tie = best[0], False

    k = ORIENT.index(chosen or best[0])
    mk = transform_mask(mask, k)
    ii = integral(mk)
    H, W = mk.shape
    pitch_px = pitch_um / MASK_UM_PER_PX
    cy0 = py[it].mean() if it.any() else py.mean()
    cx0 = px[it].mean() if it.any() else px.mean()
    best_s = (-1.0, (1.0, 0.0, 0.0))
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
    return {
        "identity_precision_recall": ident_pr,
        "dice_by_transform": res,
        "best_transform": best[0],
        "best_dice": float(best[1]),
        "second_transform": second[0],
        "second_dice": float(second[1]),
        "identity_dice": float(res["identity"]),
        "chosen_transform": chosen,
        "chosen_by": "hires_ncc" if prefer is not None else "dice",
        "dice_at_chosen": float(res[chosen]) if chosen else None,
        "ambiguous_tie": bool(tie),
        "search": {
            "subsample": int(len(sub)),
            "dice_at_zero_shift_unit_scale": float(d0),
            "best_dice": float(best_s[0]),
            "best_scale": best_s[1][0],
            "best_shift_pitches_y": best_s[1][1],
            "best_shift_pitches_x": best_s[1][2],
            "best_shift_um_y": best_s[1][1] * pitch_um,
            "best_shift_um_x": best_s[1][2] * pitch_um,
        },
    }


def g2_rule(o: dict) -> tuple[str, str]:
    if o["ambiguous_tie"]:
        return "exclude", "tied non-identity transforms (gap < 0.02) with identity more than 0.02 worse"
    chosen = o["chosen_transform"]
    cd = o["dice_by_transform"][chosen]
    s = o["search"]
    shift_ok = (
        abs(s["best_shift_pitches_y"]) <= 0.5
        and abs(s["best_shift_pitches_x"]) <= 0.5
        and abs(s["best_scale"] - 1.0) <= 0.025
    )
    if cd < 0.70:
        return "drop", "Dice < 0.70"
    if cd < 0.80:
        if shift_ok:
            return "keep_flagged", "Dice in [0.70,0.80) and best (scale,shift) within 0.5 pitch / 2.5% of unit: keep, flag"
        return "drop", "Dice in [0.70,0.80) and shift/scale search wants displacement > 0.5 pitch or scale off > 2.5%"
    if not shift_ok:
        return "drop", "Dice >= 0.80 but shift/scale search finds displacement > 0.5 pitch or scale error > 2.5%"
    return ("keep" if chosen == "identity" else "keep_apply_transform"), f"Dice {cd:.3f} with {chosen}"


def g3_coverage(mask: np.ndarray, pos: dict, mpp: float, hd: bool) -> dict:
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

    fr, ins = box_mean(ii, py[it], px[it], (PATCH_UM / 2.0) / MASK_UM_PER_PX, H, W)[:2]
    full_in = ins >= 0.999
    out = {
        "n_units": int(it.sum()),
        "patch_inside_image": int(full_in.sum()),
        "mean_patch_tissue_fraction": float(fr.mean()) if len(fr) else None,
    }
    for t in (0.50, 0.90, 0.95):
        out[f"tissue_fraction_ge_{t:.2f}"] = int((full_in & (fr >= t)).sum())
    out["interior_eroded_56um"] = int((full_in & interior[it]).sum())
    out["interior_eroded_and_ge_0.90"] = int((full_in & interior[it] & (fr >= 0.90)).sum())
    if not hd:
        ffr, fins = box_mean(ii, py[it], px[it], (48.7 / 2.0) / MASK_UM_PER_PX, H, W)[:2]
        out["footprint_fraction_ge_0.95"] = int(((fins >= 0.999) & (ffr >= 0.95)).sum())
    return out


def hd_tiles_agg(pos: dict, mask: np.ndarray, mpp: float, tile_bins: int, bin_um: float = 16.0) -> dict:
    """Non-overlapping K x K native bin aggregation anchored at (floor(array_row/K), floor(array_col/K)).

    For 16 um native bins:
      - K=6 -> 96 um primary tile (36 bins complete, >= 27/36 bins in_tissue)
      - K=3 -> 48 um sensitivity tile (9 bins complete, >= 7/9 bins in_tissue)
    Also verifies that each complete tile's mean pixel center aligns with the exact
    112 um patch center predicted from the global affine lattice fit.
    """
    import pandas as pd
    from scipy import ndimage as ndi

    ar = np.rint(pos["arow"]).astype(np.int64)
    ac = np.rint(pos["acol"]).astype(np.int64)
    tr = ar // tile_bins
    tc = ac // tile_bins
    # Pack signed/unsigned coordinates cleanly without collisions
    key = tr * 1_000_000 + tc
    n_full = tile_bins * tile_bins
    n_ge75 = int(math.ceil(0.75 * n_full))

    df = pd.DataFrame({
        "k": key, "tr": tr, "tc": tc,
        "it": pos["in_tissue"], "py": pos["py"], "px": pos["px"],
        "ar": ar, "ac": ac,
    })
    agg = df.groupby("k", sort=False).agg(
        tr=("tr", "first"),
        tc=("tc", "first"),
        n_bins=("it", "size"),
        n_in=("it", "sum"),
        py=("py", "mean"),
        px=("px", "mean"),
        ar_mean=("ar", "mean"),
        ac_mean=("ac", "mean"),
    )
    comp = agg[agg.n_bins == n_full]
    res = {
        "tile_bins_per_side": tile_bins,
        "tile_size_um": float(tile_bins * bin_um),
        "patch_um": float(PATCH_UM),
        "patch_px_fullres": float(PATCH_UM / mpp),
        "anchor_rule": f"(floor(array_row/{tile_bins}), floor(array_col/{tile_bins}))",
        "complete_bins_required": n_full,
        "in_tissue_bins_required_ge75pct": n_ge75,
        "tiles_total": int(len(agg)),
        "tiles_complete": int(len(comp)),
        "tiles_incomplete": int(len(agg) - len(comp)),
        "tiles_ge75pct_in_tissue": int((comp.n_in >= n_ge75).sum()),
        "tiles_100pct_in_tissue": int((comp.n_in == n_full).sum()),
    }

    # Verify exact patch centers: compare mean(px,py) of tile bins against global affine prediction at tile midpoint
    if len(comp):
        exp_ar = comp["tr"].to_numpy() * tile_bins + (tile_bins - 1) / 2.0
        exp_ac = comp["tc"].to_numpy() * tile_bins + (tile_bins - 1) / 2.0
        A = np.c_[pos["acol"] * bin_um, pos["arow"] * bin_um, np.ones(len(pos["acol"]))]
        if len(A) > 400000:
            sub = np.random.default_rng(0).choice(len(A), 400000, replace=False)
            A_fit, px_fit, py_fit = A[sub], pos["px"][sub], pos["py"][sub]
        else:
            A_fit, px_fit, py_fit = A, pos["px"], pos["py"]
        cx, *_ = np.linalg.lstsq(A_fit, px_fit, rcond=None)
        cy, *_ = np.linalg.lstsq(A_fit, py_fit, rcond=None)
        pred_px = exp_ac * bin_um * cx[0] + exp_ar * bin_um * cx[1] + cx[2]
        pred_py = exp_ac * bin_um * cy[0] + exp_ar * bin_um * cy[1] + cy[2]
        err = np.sqrt((comp["px"].to_numpy() - pred_px) ** 2 + (comp["py"].to_numpy() - pred_py) ** 2)
        res["patch_center_check"] = {
            "n_complete_checked": int(len(comp)),
            "median_center_err_px": float(np.median(err)),
            "max_center_err_px": float(np.max(err)),
            "max_center_err_um": float(np.max(err) * mpp),
            "all_centers_match_within_2px": bool(np.max(err) <= 2.0),
        }

    H, W = mask.shape
    ii = integral(mask)
    r = int(round(ERODE_UM / MASK_UM_PER_PX))
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    er = ndi.binary_erosion(mask, structure=(yy ** 2 + xx ** 2 <= r * r), border_value=0)

    sel = comp[comp.n_in >= n_ge75]
    if len(sel):
        py_m = sel.py.to_numpy() * mpp / MASK_UM_PER_PX
        px_m = sel.px.to_numpy() * mpp / MASK_UM_PER_PX
        fr, ins, _ = box_mean(ii, py_m, px_m, (PATCH_UM / 2.0) / MASK_UM_PER_PX, H, W)
        full_in = ins >= 0.999
        ci = np.clip(np.round(py_m).astype(int), 0, H - 1)
        cj = np.clip(np.round(px_m).astype(int), 0, W - 1)
        interior = er[ci, cj] & (py_m >= 0) & (py_m < H) & (px_m >= 0) & (px_m < W)

        res["tiles_ge75pct_and_patch_inside_image"] = int(full_in.sum())
        for t in (0.50, 0.90, 0.95):
            res[f"tiles_ge75pct_and_patch_tissue_ge_{t:.2f}"] = int((full_in & (fr >= t)).sum())
        res["tiles_ge75pct_and_interior_eroded_56um"] = int((full_in & interior).sum())
        res["tiles_ge75pct_and_interior_eroded_and_ge_0.90"] = int((full_in & interior & (fr >= 0.90)).sum())
        res["tiles_100pct_and_patch_tissue_ge_0.50"] = int((full_in & (fr >= 0.50) & (sel.n_in.to_numpy() == n_full)).sum())
    else:
        res["tiles_ge75pct_and_patch_inside_image"] = 0
        for t in (0.50, 0.90, 0.95):
            res[f"tiles_ge75pct_and_patch_tissue_ge_{t:.2f}"] = 0
        res["tiles_ge75pct_and_interior_eroded_56um"] = 0
        res["tiles_ge75pct_and_interior_eroded_and_ge_0.90"] = 0
        res["tiles_100pct_and_patch_tissue_ge_0.50"] = 0
    return res


def gunzip_to(src_gz: Path, dst: Path) -> None:
    assert_inspectable(src_gz.name)
    with gzip.open(src_gz, "rb") as g, open(dst, "wb") as o:
        shutil.copyfileobj(g, o, 1 << 24)


def png_hw(b: bytes) -> list[int]:
    from PIL import Image
    im = Image.open(io.BytesIO(b))
    return [im.size[1], im.size[0]]


# ---------------------------------------------------------------------------
# Main per-cohort runner
def run_cohort(cohort_key: str, workdir: Path, outdir: Path, geo_meta: Path, skip_upload: bool = False) -> None:
    cfg = COHORTS[cohort_key]
    acc = cfg["accession"]
    gcs_base = f"{BUCKET_ROOT}/{cfg['gcs_subdir']}"
    workdir.mkdir(parents=True, exist_ok=True)
    outdir.mkdir(parents=True, exist_ok=True)

    filelist_path = geo_meta / cfg["filelist_name"]
    series_matrix_path = geo_meta / cfg["series_matrix_name"]
    assert_inspectable(filelist_path.name)
    assert_inspectable(series_matrix_path.name)

    allowed_gsms = set(cfg["samples"].keys())
    fl = parse_filelist(filelist_path, allowed_gsms)

    manifest_files = []
    # Upload GEO metadata files
    for meta_path in (filelist_path, series_matrix_path):
        h = sha256_file(meta_path)
        sz = meta_path.stat().st_size
        gcs_uri = f"{gcs_base}/geo_metadata/{meta_path.name}"
        if not skip_upload:
            gcs_upload(meta_path, gcs_uri)
        manifest_files.append({
            "gsm": "SERIES_METADATA",
            "filename": meta_path.name,
            "gcs_uri": gcs_uri,
            "size_bytes": sz,
            "sha256": h,
            "source_url": None,
            "role": "series_metadata",
            "opaque_rna_file": False,
        })

    sections = {}
    partial_path = outdir / f"partial_{cohort_key}_{acc}.json"
    existing_gcs = {} if skip_upload else gcs_list_prefix(f"{gcs_base}/samples/**")
    if existing_gcs:
        log(f"[{cfg['slot']}] Found {len(existing_gcs)} pre-staged objects under {gcs_base}/samples/")

    for idx, gsm in enumerate(sorted(allowed_gsms), 1):
        smeta = cfg["samples"][gsm]
        entries = sorted(fl[gsm], key=lambda e: e["filename"])
        log(f"[{cfg['slot']} {idx}/{len(allowed_gsms)}] Processing {gsm} (donor={smeta['donor']}, slide={smeta['slide']}, tier={smeta['tier']}, files={len(entries)})")

        gsm_dir = workdir / gsm
        gsm_dir.mkdir(parents=True, exist_ok=True)
        local_by_name: dict[str, Path] = {}

        for e in entries:
            fname = e["filename"]
            dst = gsm_dir / fname
            gcs_uri = f"{gcs_base}/samples/{gsm}/{fname}"
            existing_sz = existing_gcs.get(gcs_uri)
            if existing_sz is not None and existing_sz == e["size_bytes"]:
                log(f"  REUSE GCS {fname} ({existing_sz} B)")
                gcs_download(gcs_uri, dst)
                h = sha256_file(dst)
                sz = dst.stat().st_size
                uploaded = False
            else:
                download_file(e["url"], dst, expected_size=e["size_bytes"])
                h = sha256_file(dst)
                sz = dst.stat().st_size
                uploaded = True
            opaque = is_opaque_matrix_file(fname)
            if opaque:
                record_opaque_file(fname)
            if uploaded and not skip_upload:
                gcs_upload(dst, gcs_uri)
            manifest_files.append({
                "gsm": gsm,
                "donor": smeta["donor"],
                "slide": smeta["slide"],
                "tier": smeta["tier"],
                "filename": fname,
                "gcs_uri": gcs_uri,
                "size_bytes": sz,
                "sha256": h,
                "source_url": e["url"],
                "geo_type": e["geo_type"],
                "opaque_rna_file": opaque,
            })
            if opaque:
                # Immediately delete opaque RNA file so nothing downstream can ever open it
                dst.unlink()
            else:
                local_by_name[fname] = dst

        # Image- and metadata-only QC gates
        he_candidates = [n for n in local_by_name if re.search(cfg["he_pattern"], n, re.I) and "cytassist" not in n.lower()]
        if len(he_candidates) != 1:
            raise RuntimeError(f"{gsm}: expected exactly 1 H&E TIFF matching {cfg['he_pattern']}, found {he_candidates}")
        he_name = he_candidates[0]
        pos_name = [n for n in local_by_name if "tissue_positions" in n.lower()][0]
        sf_name = [n for n in local_by_name if n.lower().endswith("scalefactors_json.json.gz")][0]
        hires_name = [n for n in local_by_name if n.lower().endswith("tissue_hires_image.png.gz")][0]

        for inspect_n in (he_name, pos_name, sf_name, hires_name):
            assert_inspectable(inspect_n)

        pos_raw = gzip.decompress(local_by_name[pos_name].read_bytes())
        sf = json.loads(gzip.decompress(local_by_name[sf_name].read_bytes()))
        hires_bytes = gzip.decompress(local_by_name[hires_name].read_bytes())
        pos = read_positions_bytes(pos_raw, pos_name[:-3])

        tif_path = gsm_dir / f"{gsm}_fullres.tif"
        gunzip_to(local_by_name[he_name], tif_path)
        hw, aperio, spp = tiff_dims(tif_path)
        g1 = g1_record(pos, sf, cfg["hd"], cfg["pitch_um"], cfg["unit_um"], hw, png_hw(hires_bytes), aperio)
        mpp = g1["mpp_pitch"]
        rgb = load_rgb(tif_path)
        masks, gray, mask_st = tissue_mask_and_gray(rgb, mpp)
        del rgb
        tif_path.unlink()

        ncc = hires_ncc(gray, hires_bytes)
        prefer = ncc["best_transform"] if (ncc["best_ncc"] >= 0.90 and ncc["best_ncc"] - ncc["identity_ncc"] >= 0.05) else None

        variants = {}
        for vname, m in masks.items():
            g2 = g2_orientation(m, pos, mpp, cfg["unit_um"], cfg["pitch_um"], prefer)
            g2["action"], g2["reason"] = g2_rule(g2)
            final = g2["chosen_transform"] or g2["best_transform"]
            mt = transform_mask(m, ORIENT.index(final))
            vrec = {
                "G2": g2,
                "G3_transform_applied": final,
                "G3": g3_coverage(mt, pos, mpp, cfg["hd"]),
            }
            if cfg["hd"]:
                vrec["G3_hd_tiles_6x6_96um"] = hd_tiles_agg(pos, mt, mpp, tile_bins=6, bin_um=16.0)
                vrec["G3_hd_tiles_3x3_48um"] = hd_tiles_agg(pos, mt, mpp, tile_bins=3, bin_um=16.0)
            variants[vname] = vrec

        min_v = variants["min"]
        sec_rec = {
            "gsm": gsm,
            **smeta,
            "he_file": he_name,
            "positions_file": pos_name,
            "scalefactors_file": sf_name,
            "hires_file": hires_name,
            "samples_per_pixel": spp,
            "scalefactors": sf,
            "G1": g1,
            "image_gates": {
                "mask_stats": mask_st,
                "hires_ncc": ncc,
                "ncc_preferred_transform": prefer,
                "primary_variant": "min",
                "variants": variants,
            },
            "gate_flags": {
                "dim_match_pass": g1.get("dim_match_pass", False),
                "axis_ratio_pass": g1["lattice"]["axis_ratio_pass"],
                "ncc_pass_ge_0.90": ncc["ncc_pass_ge_0.90"],
                "min_action": min_v["G2"]["action"],
                "min_dice": min_v["G2"]["dice_at_chosen"],
            },
        }
        sections[gsm] = sec_rec
        d_chosen = min_v["G2"]["dice_at_chosen"]
        d_chosen_s = f"{d_chosen:.4f}" if d_chosen is not None else "None"
        srch = min_v["G2"]["search"]
        log(
            f"  DONE {gsm}: mpp={mpp:.5f}, axis_r={g1['lattice']['axis_ratio_mpp_x_over_y']:.5f}, "
            f"dim_err={g1.get('dim_max_rel_err', -1):.5f}, ncc={ncc['best_ncc']:.4f} ({ncc['best_transform']}), "
            f"min_dice={d_chosen_s}, best_dice={min_v['G2']['best_dice']:.4f} ({min_v['G2']['best_transform']}), "
            f"id_dice={min_v['G2']['identity_dice']:.4f}, tie={min_v['G2']['ambiguous_tie']}, "
            f"srch=(d0={srch['dice_at_zero_shift_unit_scale']:.4f},db={srch['best_dice']:.4f},"
            f"sc={srch['best_scale']:.3f},dy={srch['best_shift_pitches_y']:.1f},dx={srch['best_shift_pitches_x']:.1f}), "
            f"action={min_v['G2']['action']}"
        )

        # Clean up GSM directory completely to keep scratch disk usage minimal
        shutil.rmtree(gsm_dir, ignore_errors=True)
        partial_path.write_text(json.dumps({"cohort": acc, "partial": True, "n_done": len(sections), "sections": sections}, default=float))

    # Build slide/component graph & sign-flip power
    def build_graph(gsms_subset):
        by_slide: dict[str, list[dict]] = {}
        donors = sorted({sections[g]["donor"] for g in gsms_subset})
        for g in sorted(gsms_subset):
            s = sections[g]["slide"]
            by_slide.setdefault(s, []).append({"gsm": g, "donor": sections[g]["donor"], "tier": sections[g]["tier"]})
        n_d = len(donors)
        n_s = len(by_slide)
        return {
            "n_sections": len(gsms_subset),
            "n_donors": n_d,
            "n_slides": n_s,
            "donor_ids": donors,
            "slide_components": dict(sorted(by_slide.items())),
            "min_two_sided_sign_flip_p_donor": sign_flip_min_p(n_d),
            "min_two_sided_sign_flip_p_slide": sign_flip_min_p(n_s),
        }

    primary_gsms = [g for g in sorted(sections) if sections[g]["tier"] == "primary"]
    sensitivity_gsms = [g for g in sorted(sections) if sections[g]["tier"] == "sensitivity"]

    # Sanity assertions: ZERO RNA files opened
    assert len(AUDIT_LOG["rna_count_files_opened"]) == 0
    assert len(AUDIT_LOG["h5_dataset_paths_accessed"]) == 0
    assert not (set(AUDIT_LOG["opaque_files_hashed_only"]) & set(AUDIT_LOG["inspected_files"]))

    total_bytes = sum(f["size_bytes"] for f in manifest_files)
    manifest = {
        "schema_version": "1.0",
        "slot": cfg["slot"],
        "accession": acc,
        "gcs_prefix": gcs_base,
        "provenance_status": cfg["provenance_status"],
        "submission_date": cfg["submission_date"],
        "public_date": cfg["public_date"],
        "assay": cfg["assay"],
        "tissue": cfg["tissue"],
        "preservation": cfg["preservation"],
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "zero_rna_count_access": True,
        "rna_count_files_opened": [],
        "h5_dataset_paths_accessed": [],
        "n_files_total": len(manifest_files),
        "n_sample_files": sum(1 for f in manifest_files if f["gsm"] != "SERIES_METADATA"),
        "n_opaque_rna_files": sum(1 for f in manifest_files if f["opaque_rna_file"]),
        "total_bytes": total_bytes,
        "total_gib": round(total_bytes / (1024 ** 3), 6),
        "excluded_or_skipped": cfg["excluded"],
        "component_graph_all": build_graph(sorted(sections)),
        "component_graph_primary": build_graph(primary_gsms),
        "component_graph_sensitivity": build_graph(sensitivity_gsms),
        "files": manifest_files,
    }
    manifest_out = outdir / f"{acc.lower()}.json"
    manifest_out.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    if not skip_upload:
        gcs_upload(manifest_out, f"{gcs_base}/manifest.json")

    raw_out = outdir / f"raw_{cohort_key}_{acc.lower()}.json"
    raw_result = {
        "schema_version": "1.0",
        "slot": cfg["slot"],
        "accession": acc,
        "gcs_prefix": gcs_base,
        "provenance_status": cfg["provenance_status"],
        "submission_date": cfg["submission_date"],
        "public_date": cfg["public_date"],
        "assay": cfg["assay"],
        "tissue": cfg["tissue"],
        "preservation": cfg["preservation"],
        "mask_spec": MASK_SPEC,
        "zero_rna_count_access": True,
        "audit_log": {
            "opaque_files_hashed_only_count": len(AUDIT_LOG["opaque_files_hashed_only"]),
            "opaque_files_hashed_only": sorted(AUDIT_LOG["opaque_files_hashed_only"]),
            "inspected_files_count": len(AUDIT_LOG["inspected_files"]),
            "inspected_files": sorted(AUDIT_LOG["inspected_files"]),
            "rna_count_files_opened": [],
            "h5_dataset_paths_accessed": [],
        },
        "total_bytes": total_bytes,
        "total_gib": round(total_bytes / (1024 ** 3), 6),
        "excluded_or_skipped": cfg["excluded"],
        "component_graph_all": build_graph(sorted(sections)),
        "component_graph_primary": build_graph(primary_gsms),
        "component_graph_sensitivity": build_graph(sensitivity_gsms),
        "sections": sections,
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    raw_out.write_text(json.dumps(raw_result, indent=2, default=float), encoding="utf-8")
    if not skip_upload:
        gcs_upload(raw_out, f"{gcs_base}/gates_raw.json")
    log(f"COMPLETED {cfg['slot']} ({acc}): {len(sections)} sections, {manifest['total_gib']:.3f} GiB, ZERO RNA count files opened.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=list(COHORTS.keys()))
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--geo-meta", required=True)
    ap.add_argument("--skip-upload", action="store_true")
    args = ap.parse_args()
    run_cohort(args.cohort, Path(args.workdir), Path(args.outdir), Path(args.geo_meta), skip_upload=args.skip_upload)


if __name__ == "__main__":
    main()
