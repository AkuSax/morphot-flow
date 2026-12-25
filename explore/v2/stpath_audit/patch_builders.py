"""Native 112 um (224x224 @ 0.50 um/px) patch builders for P1 (Xenium) and P2 (Visium / HD).

Strictly reuses cached spot coordinates & alignments and asserts exact spot/unit count alignment
against density_decomp/spots/*.npz (P1) and visium_prospective/run/sections/*/units.npz (P2).
NEVER enlarges x56 crops.
"""
import gzip
import io
import json
import os
import shutil
import subprocess
import tarfile
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2
import h5py
import numpy as np
import openslide
from scipy.io import mmread

PATCH_UM = 112.0
SIDE = 224


# ----------------------------------------------------------------------------- P1 (Xenium)
def _read_slide_region(slide, x, y, w):
    n = int(round(w))
    a = np.asarray(slide.read_region((int(round(x - w / 2.0)), int(round(y - w / 2.0))), 0, (n, n)))
    rgb = np.where(a[..., 3:] > 0, a[..., :3], 255).astype(np.uint8)
    if n == SIDE:
        return rgb
    interp = cv2.INTER_AREA if n > SIDE else cv2.INTER_LINEAR
    return cv2.resize(rgb, (SIDE, SIDE), interpolation=interp)


def build_p1_patches(sid, p1_cache="/ssd/p1_cache", p1_stored="/ssd/p1_stored",
                     p1_raw="/ssd/p1_raw", gcs_bucket="gs://agrosbio-morphot-data"):
    """Recrop exact native 112 um patches at the cached density_decomp spot coordinates (he).
    Verifies exact spot count, mpp, and patch_px against density_decomp/spots/{sid}.json/.npz."""
    t0 = time.perf_counter()
    spot_npz = np.load(Path(p1_cache) / "spots" / f"{sid}.npz")
    spot_json = json.loads((Path(p1_cache) / "spots" / f"{sid}.json").read_text())
    align = json.loads((Path(p1_stored) / "align" / f"{sid}.align.json").read_text())

    he = spot_npz["he"]  # (N, 2) pixel centers in full-res H&E image
    n = len(he)
    assert n == int(spot_json["spots"]), f"{sid}: spot count mismatch {n} vs {spot_json['spots']}"
    px = float(align["mpp"])
    assert abs(px - float(spot_json["px"])) < 1e-9, f"{sid}: mpp mismatch {px} vs {spot_json['px']}"
    w = PATCH_UM / px
    assert abs(w - float(spot_json["patch_px"])) < 1e-6, f"{sid}: patch_px mismatch {w} vs {spot_json['patch_px']}"

    rel_img = align["image"][5:]  # strips leading "raw/" or similar ("new/img/...")
    img_path = Path(p1_raw) / rel_img
    if not img_path.exists():
        assert not sid.startswith("NH"), f"Kidney image missing locally: {img_path} (expected from Zenodo 15789780)"
        img_path.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["gcloud", "storage", "cp", "-q", f"{gcs_bucket}/b_data/raw/{rel_img}", str(img_path)],
            check=True,
        )

    # Extract in parallel threads (OpenSlide instances are thread-local)
    import threading
    tls = threading.local()

    def get_slide():
        if not hasattr(tls, "s"):
            tls.s = openslide.OpenSlide(str(img_path))
        return tls.s

    # Check bounds once
    s0 = openslide.OpenSlide(str(img_path))
    W, H = s0.dimensions
    s0.close()

    patches = np.empty((n, SIDE, SIDE, 3), dtype=np.uint8)
    nw = min(12, max(4, os.cpu_count() or 8))

    def job(chunk_idx):
        sl = get_slide()
        for k in chunk_idx:
            patches[k] = _read_slide_region(sl, he[k, 0], he[k, 1], w)

    chunks = np.array_split(np.arange(n), nw * 2)
    with ThreadPoolExecutor(nw) as ex:
        list(ex.map(job, chunks))

    # Sanity: ensure patches aren't blank/padding
    means = patches.mean(axis=(1, 2, 3))
    assert np.isfinite(means).all() and float(patches.std()) > 5.0, f"{sid}: suspicious patch stats"
    dt = time.perf_counter() - t0
    return patches, {
        "sid": sid, "n_spots": n, "mpp": px, "patch_px": w,
        "image_wh": [W, H], "seconds": round(dt, 2), "img_path": str(img_path),
    }


def maybe_cleanup_p1_image(sid, img_path, remaining_sids, p1_stored="/ssd/p1_stored"):
    """Remove downloaded P1 WSI if no remaining section shares it (never deletes kidney image until all NH* done)."""
    rel = None
    for r in remaining_sids:
        a = json.loads((Path(p1_stored) / "align" / f"{r}.align.json").read_text())
        if str(Path("/ssd/p1_raw") / a["image"][5:]) == str(img_path):
            return False
    Path(img_path).unlink(missing_ok=True)
    return True


# ----------------------------------------------------------------------------- P2 (Visium / HD)
_OPEN_TARS = {}


def _open_tar_index(cohort, p2_raw="/ssd/p2_raw"):
    name = {"L": "lung.tar", "B-V": "brca.tar", "B-HD": "brca.tar"}[cohort]
    if name not in _OPEN_TARS:
        tf = tarfile.open(Path(p2_raw) / name)
        mem = {Path(m.name).name: m for m in tf.getmembers() if m.isfile()}
        _OPEN_TARS[name] = (tf, mem)
    return _OPEN_TARS[name]


def _load_rgb_tif(path):
    """Exact replica of gates_vm.load_rgb (handles RGB / RGBA / palette / uint16)."""
    import tifffile
    try:
        arr = tifffile.imread(str(path), series=0, level=0)
    except Exception:
        arr = tifffile.imread(str(path))
    if arr.ndim == 3 and arr.shape[0] in (3, 4) and arr.shape[2] not in (3, 4):
        arr = np.moveaxis(arr, 0, -1)
    if arr.ndim == 2:
        arr = np.stack([arr] * 3, axis=-1)
    if arr.shape[2] == 4:
        arr = arr[..., :3]
    if arr.dtype != np.uint8:
        arr = np.clip(arr, 0, 255).astype(np.uint8)
    return np.ascontiguousarray(arr)


def build_p2_patches(spec, p2_cache="/ssd/p2_cache", p2_raw="/ssd/p2_raw"):
    """Recrop exact native 112 um patches matching visium_prospective/run/prep.py bit-for-bit.
    Loads cached units.npz (already has exact transformed px, py, arow, acol, tf, interior, C, T)
    and verifies exact unit count and mpp against meta.json."""
    t0 = time.perf_counter()
    sid = spec["sid"]
    cohort = spec["cohort"]
    sdir = Path(p2_cache) / "sections" / sid
    meta = json.loads((sdir / "meta.json").read_text())
    units = np.load(sdir / "units.npz")
    ux, uy = units["px"], units["py"]
    n = len(ux)
    assert n == int(meta["n_units"]), f"{sid}: unit count mismatch {n} vs {meta['n_units']}"
    mpp = float(meta["mpp"])
    tr = meta["transform"]
    tmp_dir = Path(p2_raw) / "tmp" / sid
    tmp_dir.mkdir(parents=True, exist_ok=True)

    # Load full-res RGB image in deposited orientation (matches prep.py load_inputs)
    if cohort == "H":
        z = zipfile.ZipFile(Path(p2_raw) / "liver.zip")
        img_p = tmp_dir / "img.tif"
        pre = f"VisiumHD_updated/{meta['capture']}/"
        with z.open(pre + "fullres_image.tif") as a, open(img_p, "wb") as b:
            shutil.copyfileobj(a, b, 1 << 24)
        z.close()
        rgb = _load_rgb_tif(img_p)
    elif cohort == "L":
        rgb = _load_rgb_tif(Path(p2_raw) / "zen" / meta["image_file"])
    else:
        tf, mem = _open_tar_index(cohort, p2_raw=p2_raw)
        he_candidates = [nm for nm in mem if nm.startswith(sid + "_") and nm.endswith("_HE.tif.gz")]
        assert len(he_candidates) == 1, f"{sid}: expected 1 HE tif, got {he_candidates}"
        img_p = tmp_dir / "img.tif"
        with gzip.GzipFile(fileobj=tf.extractfile(mem[he_candidates[0]])) as gz, open(img_p, "wb") as out:
            shutil.copyfileobj(gz, out, 1 << 24)
        rgb = _load_rgb_tif(img_p)

    # Apply exact frozen orientation transform from gates_results.json / meta.json
    if tr != "identity":
        assert tr == "fliplr", f"{sid}: unexpected transform {tr}"
        rgb = np.ascontiguousarray(np.fliplr(rgb))

    Hi, Wi = rgb.shape[:2]
    assert [Hi, Wi] == list(meta["image_hw"]), f"{sid}: image_hw mismatch {[Hi, Wi]} vs {meta['image_hw']}"

    # Exact patch cropping matching prep.py lines 196-205
    w = PATCH_UM / mpp
    side = int(round(w))
    P = np.full((n, SIDE, SIDE, 3), 255, dtype=np.uint8)
    interp = cv2.INTER_AREA if side > SIDE else cv2.INTER_CUBIC

    for k in range(n):
        x0 = int(round(float(ux[k]) - w / 2.0))
        y0 = int(round(float(uy[k]) - w / 2.0))
        tile = np.full((side, side, 3), 255, dtype=np.uint8)
        xa, ya = max(x0, 0), max(y0, 0)
        xb, yb = min(x0 + side, Wi), min(y0 + side, Hi)
        if xb > xa and yb > ya:
            tile[ya - y0:yb - y0, xa - x0:xb - x0] = rgb[ya:yb, xa:xb]
        P[k] = tile if side == SIDE else cv2.resize(tile, (SIDE, SIDE), interpolation=interp)

    shutil.rmtree(tmp_dir, ignore_errors=True)
    assert float(P.std()) > 5.0, f"{sid}: suspicious patch std {P.std()}"
    dt = time.perf_counter() - t0
    return P, {
        "sid": sid, "cohort": cohort, "n_units": n, "mpp": mpp, "transform": tr,
        "image_hw": [Hi, Wi], "patch_side_px": side, "seconds": round(dt, 2),
    }
