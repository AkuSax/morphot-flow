#!/usr/bin/env python3
"""Partition F unit grids and UNI2-h / Prov-GigaPath features from images and coordinates only.

HARD SEAL. Every path passes stage_and_gate_f's opaque-file check before it is opened, copied,
downloaded or unpacked. Links, hard links and ".." are refused. Staged inputs must also be on its
inspect allow-list. No count matrix, barcode list or feature list is ever fetched: unit barcodes
come from the tissue positions table.

Output, relative to --out:
    F1/<gsm>_k6, F1/<gsm>_k3 (10 primary sections), F2/<gsm>
        units.npz, embeddings.npz, meta.json (written last, so it marks a complete grid)
    units_F1.json, units_F2.json (only once every grid of the cohort is complete)
    f2_reconciliation.json (F2 unit counts against the staging gate, a member of units_F2.json)

tissue_fraction is the white-balanced Otsu mask of stage_and_gate_f.py, sampled as in its G3 check.
It alone sets eligibility (>= 0.50) and tf_ge_095. fixed_tissue_fraction_diag is the HEST-1k cache
formula (fixed threshold 0.12, no white balance). It counts grey glass as tissue and is never used.

Usage:
    python phase4_extract_images.py --mode pilot                      # synthetic, CPU, offline
    python phase4_extract_images.py --mode preflight --cohort all     # positions only, CPU
    python phase4_extract_images.py --mode extract --cohort all --out /ssd/f_units
A unit needs its 112 um patch inside the image by both checks: the exact integer crop and the
4 um mask box of the staging gate. Their few disagreements on Partition F are locked by unit key in
LOCKED_DISAGREEMENTS. Any other disagreement stops the run before a model is loaded.
On the VM keep stage_and_gate_f.py, phase4_protocol.json, eligibility_amendment_v2.json,
gates_f_results.json and manifests/ beside this file.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import posixpath
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2
import numpy as np

if __package__:
    from . import stage_and_gate_f as gate
else:
    import stage_and_gate_f as gate

HERE = Path(__file__).resolve().parent
BUCKET = "gs://agrosbio-morphot-data"
UNI_REPO = "models--MahmoodLab--UNI2-h"
WEIGHTS = "pytorch_model.bin"
MODEL_TARS = (  # (object, top folder, path components to unpack): nothing else is unpacked
    (f"{BUCKET}/model_cache/phase2_models.tar", "model_cache", {"prov_gigapath", "manifest.json"}),
    (f"{BUCKET}/morphot_data_snap/hf.tar", "hf", {UNI_REPO}),
)
MANIFESTS = {"F1": "manifests/gse335979.json", "F2": "manifests/gse268014.json"}
EXCLUDED = ("GSM8283916", "GSM8283918")
TRANSPOSE = ("GSM8283917", "GSM8283919")
MIN_IN_TISSUE = {6: 27, 3: 7}
CTR_MAX_PX = 2.0
INSIDE_MIN = 0.999
# Every unit of Partition F on which the two boundary checks differ. Both must pass, so all are out.
LOCKED_DISAGREEMENTS = {
    "F1/GSM9824673_k6": ("r00068_c00044",),
    "F1/GSM9824673_k3": ("r00136_c00054", "r00136_c00055", "r00136_c00056",
                         "r00137_c00121", "r00137_c00122", "r00137_c00123"),
}
F2_TOTALS = (74044, 49934)  # staging gate units with tissue >= 0.50 and >= 0.95, 23 sections
RECONCILIATION = "f2_reconciliation.json"
TF_MIN, TF_DENSE = 0.50, 0.95
F2_MPP = (0.4263, 0.4274)  # mpp_range_rounded of the register, applied to four decimals
PATCH_PX = 224
DIM = 1536
BATCH = 256
ENCODERS = ("uni2h", "gigapath")
# Not "features.npz": phase4_eval.py refuses to freeze any path that contains "features".
EMBEDDINGS = "embeddings.npz"
HEX = re.compile(r"[0-9a-f]{64}")
RESIZE = "cv2.INTER_AREA for side > 224 px, cv2.INTER_LINEAR for side < 224 px"
IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)
# Fixed Macenko H&E stain basis, identical to hest_cache/build_hest389_vm.py
MACENKO_HE = np.array([
    [0.650, 0.704, 0.286],  # Haematoxylin
    [0.072, 0.990, 0.105],  # Eosin
    [0.268, 0.570, 0.776],  # Residual
], dtype=np.float32)
MACENKO_INV = np.linalg.inv(MACENKO_HE).astype(np.float32)


# ---------------------------------------------------------------- 1. hard seal

# Spellings that stage_and_gate_f's end-anchored patterns alone would let through.
SEALED_EXTRA = re.compile(
    r"\.(h5|hdf5|h5ad|mtx)(\.|$)|barcodes\.tsv|features\.tsv|gse250346", re.I)
TOUCHED: list[str] = []  # every file name that passed the guard


def assert_unsealed(path) -> None:
    """Reject a count file by any component of its path, before any access."""
    for part in re.split(r"[\\/]+", str(path)):
        if gate.is_opaque_matrix_file(part) or SEALED_EXTRA.search(part):
            raise RuntimeError(f"HARD SEAL VIOLATION: sealed RNA path: {path}")


def _is_link(info) -> bool:
    # 0x400 marks a Windows reparse point, which includes junctions.
    return stat.S_ISLNK(info.st_mode) or bool(getattr(info, "st_file_attributes", 0) & 0x400)


def check_plain(path, directory=False) -> Path:
    """Refuse links at or above a path, hard links and special files. The path may not exist yet."""
    full = Path(os.path.abspath(path))
    for p in (*reversed(full.parents), full):
        try:
            info = os.lstat(p)
        except FileNotFoundError:
            break
        if _is_link(info):
            raise RuntimeError(f"HARD SEAL VIOLATION: link in path: {p}")
        if p != full or directory:
            if not stat.S_ISDIR(info.st_mode):
                raise RuntimeError(f"HARD SEAL VIOLATION: not a directory: {p}")
        elif not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise RuntimeError(f"HARD SEAL VIOLATION: hard link or special file: {p}")
    return full


def guard(path, staged=True):
    """Check a path by name, then on disk, and log it. Staged inputs need the allow-list."""
    text = str(path)
    remote = text.startswith("gs://")
    if ".." in re.split(r"[\\/]+", text):
        raise RuntimeError(f"HARD SEAL VIOLATION: path traversal: {text}")
    for name in (text,) if remote else (text, os.path.abspath(text)):
        assert_unsealed(name)
        if staged:
            gate.assert_inspectable(re.split(r"[\\/]", name)[-1])
    if not remote:
        check_plain(text)
    TOUCHED.append(text)
    return path


def open_checked(path, staged=False):
    """Open one guarded file for reading and confirm that the checked file is the open one."""
    guard(path, staged)
    before = os.lstat(path)
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_BINARY", 0) | getattr(os, "O_NOFOLLOW", 0))
    after = os.fstat(fd)
    if _is_link(before) or after.st_nlink != 1 or not os.path.samestat(before, after):
        os.close(fd)
        raise RuntimeError(f"HARD SEAL VIOLATION: file replaced during the check: {path}")
    return os.fdopen(fd, "rb")


def read_bytes(path, staged=False) -> bytes:
    with open_checked(path, staged) as f:
        return f.read()


def read_json(path):
    return json.loads(read_bytes(path).decode("utf-8"))


def sha256(path) -> str:
    h = hashlib.sha256()
    with open_checked(path) as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def private_dir(path) -> Path:
    """Create or accept a scratch directory that only this user can enter."""
    full = check_plain(path, directory=True)
    full.mkdir(mode=0o700, parents=True, exist_ok=True)
    info = os.lstat(check_plain(full, directory=True))
    if hasattr(os, "geteuid") and (info.st_uid != os.geteuid() or info.st_mode & 0o077):
        raise RuntimeError(f"Scratch {full} must belong to this user with mode 0700")
    return full


def seal_record() -> dict:
    """The seal fields of every output, derived from the access logs."""
    touched = sorted(
        {p for p in TOUCHED if gate.is_opaque_matrix_file(p) or SEALED_EXTRA.search(p)}
        | set(gate.AUDIT_LOG["rna_count_files_opened"])
        | set(gate.AUDIT_LOG["h5_dataset_paths_accessed"]))
    if touched:
        raise RuntimeError(f"HARD SEAL VIOLATION: RNA files touched: {touched}")
    return {"zero_rna_count_access": True, "rna_files_touched": []}


def fetch(uri, dst, staged=True) -> Path:
    """Copy one object from GCS or a local staging root to a new file in a private directory."""
    guard(uri, staged)
    guard(dst, staged)
    if os.path.lexists(dst):
        raise RuntimeError(f"Refusing to overwrite {dst}")
    if str(uri).startswith("gs://"):
        if os.name == "nt":  # subprocess does not find gcloud.cmd by the bare name
            subprocess.run([shutil.which("gcloud") or "gcloud.cmd", "storage", "cp", "--quiet",
                            str(uri), str(dst)], check=True, stdin=subprocess.DEVNULL)
        else:
            gate.gcs_download(str(uri), Path(dst))
        guard(dst, staged)
    else:
        with open_checked(uri, staged) as src, open(dst, "xb") as out:
            shutil.copyfileobj(src, out, 1 << 22)
    return Path(dst)


# ---------------------------------------------------------------- 2. locked section register


def load_register(root=HERE) -> dict:
    """Return {cohort: {gsm: spec}} for the 16 F1 and 23 F2 sections, from digest-checked files."""
    root = Path(root)
    pins = read_json(root / "phase4_protocol.json")["source_sha256"]
    raw = {}
    for name in ("eligibility_amendment_v2.json", "gates_f_results.json", *MANIFESTS.values()):
        raw[name] = read_bytes(root / name)
        if hashlib.sha256(raw[name]).hexdigest() != pins[name]:
            raise ValueError(f"{name} differs from its protocol pin")
    if sha256(gate.__file__) != pins["stage_and_gate_f.py"]:
        raise ValueError("stage_and_gate_f.py differs from its protocol pin")
    cohorts = json.loads(raw["eligibility_amendment_v2.json"])["cohorts"]
    gates = json.loads(raw["gates_f_results.json"])["cohorts"]
    out = {}
    for cohort, manifest in MANIFESTS.items():
        files = {(f["gsm"], f["filename"]): f for f in json.loads(raw[manifest])["files"]}
        out[cohort] = {}
        for gsm, row in sorted(cohorts[cohort]["sections"].items()):
            if row["status"] == "excluded":
                continue
            if row["status"] not in ("eligible", "sensitivity_only"):
                raise ValueError(f"{gsm}: unresolved status {row['status']}")
            g = gates[cohort]["sections"][gsm]
            out[cohort][gsm] = dict(
                gsm=gsm, cohort=cohort, donor=row["donor"], slide=row["slide"],
                primary=row["status"] == "eligible", transform=row["transform"],
                mpp_pitch=float(row["mpp_pitch"]), raw_image_hw=list(g["G1"]["image_hw_px"]),
                inputs={role: {k: files[gsm, g[key]][k]
                               for k in ("filename", "gcs_uri", "size_bytes", "sha256")}
                        for role, key in (("image", "he_file"), ("positions", "positions_file"))})
    return check_register(out)


def check_register(register) -> dict:
    f1, f2 = register["F1"], register["F2"]
    if len(f1) != 16 or sum(s["primary"] for s in f1.values()) != 10 or len(f2) != 23:
        raise ValueError("Need 16 F1 sections, 10 of them primary, and 23 F2 sections")
    for cohort, sections in register.items():
        for gsm, spec in sections.items():
            if spec["gsm"] != gsm or spec["cohort"] != cohort:
                raise ValueError(f"{gsm}: mislabelled section")
            check_spec(spec)
    return register


def check_spec(spec) -> None:
    gsm = spec["gsm"]
    if gsm in EXCLUDED:
        raise ValueError(f"{gsm} is excluded from every analysis")
    wanted = "transpose_once" if gsm in TRANSPOSE else "identity"
    if spec["transform"] != wanted:
        raise ValueError(f"{gsm}: transform must be {wanted}, got {spec['transform']}")
    if spec["cohort"] == "F2":
        check_f2_mpp(spec["mpp_pitch"], gsm)


def check_f2_mpp(mpp, gsm="F2") -> None:
    if not F2_MPP[0] <= round(mpp, 4) <= F2_MPP[1]:
        raise ValueError(f"{gsm}: mpp_pitch {mpp} rounds outside {F2_MPP}")


def grids(spec) -> list[int]:
    """K values of a section. K = 3 is a sensitivity of the primary F1 sections only."""
    if spec["cohort"] == "F2":
        return [1]
    return [6, 3] if spec["primary"] else [6]


def grid_path(spec, K) -> str:
    return f"{spec['cohort']}/{spec['gsm']}" + (f"_k{K}" if spec["cohort"] == "F1" else "")


# ---------------------------------------------------------------- 3. unit grids


def _positions(pos):
    """Integer lattice indices, with duplicate bins, barcodes and bad flags rejected."""
    ar, ac = (np.rint(pos[k]).astype(np.int64) for k in ("arow", "acol"))
    if (ar != pos["arow"]).any() or (ac != pos["acol"]).any() or min(ar.min(), ac.min()) < 0:
        raise ValueError("Array indices must be nonnegative integers")
    if len(np.unique(np.stack([ar, ac], 1), axis=0)) != len(ar):
        raise ValueError("Duplicate array position")
    barcodes = np.asarray(pos["barcode"]).astype(str)
    if len(np.unique(barcodes)) != len(barcodes):
        raise ValueError("Duplicate barcode")
    if not np.isin(pos["in_tissue"], (0, 1)).all():
        raise ValueError("in_tissue must be 0 or 1")
    return ar, ac, barcodes


def build_f1_units(pos, K, min_in_tissue=None, ctr_max_px=CTR_MAX_PX) -> dict:
    """Complete K x K blocks of 16 um bins with enough tissue bins and an exact center."""
    need = MIN_IN_TISSUE[K] if min_in_tissue is None else min_in_tissue
    ar, ac, barcodes = _positions(pos)
    order = np.lexsort((ac, ar, ac // K, ar // K))  # by block, then by bin within the block
    blocks = np.stack([ar // K, ac // K], 1)[order]
    rc, start, size = np.unique(blocks, axis=0, return_index=True, return_counts=True)
    complete = size == K * K  # positions are unique, so K*K rows are K*K distinct bins
    rc, start = rc[complete], start[complete]
    member = order[start[:, None] + np.arange(K * K)]  # (units, K*K) rows of pos
    n_in = pos["in_tissue"][member].sum(1)
    xy = np.stack([pos["px"], pos["py"]], 1)
    centers = xy[member].mean(1)
    # Affine lattice map as in stage_and_gate_f.hd_tiles_agg, evaluated at the block midpoint.
    A = np.c_[ac, ar, np.ones(len(ar))]
    coef, *_ = np.linalg.lstsq(A, xy, rcond=None)
    middle = rc * K + (K - 1) / 2
    ideal = np.c_[middle[:, 1], middle[:, 0], np.ones(len(rc))] @ coef
    err = np.linalg.norm(centers - ideal, axis=1)
    tissue, centered = n_in >= need, err <= ctr_max_px
    keep = tissue & centered
    return dict(
        unit_keys=np.array([f"r{r:05d}_c{c:05d}" for r, c in rc[keep]], dtype="U13"),
        unit_barcodes_flat=barcodes[member[keep]].ravel(),
        unit_barcode_offsets=np.arange(keep.sum() + 1, dtype=np.int64) * K * K,
        centers_px=centers[keep], array_rc=rc[keep].astype(np.int32),
        in_tissue_count=n_in[keep].astype(np.int32), ctr_err_px=err[keep],
        counts=dict(blocks=len(size), complete=len(rc), enough_tissue=int(tissue.sum()),
                    rejected_center=int((tissue & ~centered).sum()), units=int(keep.sum())))


def build_f2_units(pos) -> dict:
    """In-tissue 55 um spots in ascending barcode order."""
    ar, ac, barcodes = _positions(pos)
    keep = np.flatnonzero(pos["in_tissue"] == 1)
    keep = keep[np.argsort(barcodes[keep], kind="stable")]
    n = len(keep)
    return dict(
        unit_keys=barcodes[keep], unit_barcodes_flat=barcodes[keep].copy(),
        unit_barcode_offsets=np.arange(n + 1, dtype=np.int64),
        centers_px=np.stack([pos["px"], pos["py"]], 1)[keep],
        array_rc=np.stack([ar, ac], 1)[keep].astype(np.int32),
        in_tissue_count=np.ones(n, np.int32), ctr_err_px=np.zeros(n),
        counts=dict(positions=len(ar), units=n))


def unit_barcodes(units, i) -> np.ndarray:
    """Constituent bin barcodes of unit i."""
    a, b = units["unit_barcode_offsets"][i:i + 2]
    return units["unit_barcodes_flat"][a:b]


def select_units(units, keep) -> dict:
    """Subset every per-unit array and the CSR barcode map."""
    offsets, n = units["unit_barcode_offsets"], len(units["unit_keys"])
    keep = np.arange(n)[keep]
    sizes = np.diff(offsets)[keep]
    flat = [units["unit_barcodes_flat"][offsets[i]:offsets[i + 1]] for i in keep]
    out = {k: v[keep] for k, v in units.items()
           if k not in ("unit_barcodes_flat", "unit_barcode_offsets", "counts")}
    out["unit_barcodes_flat"] = np.concatenate(flat) if flat else units["unit_barcodes_flat"][:0]
    out["unit_barcode_offsets"] = np.r_[0, np.cumsum(sizes)].astype(np.int64)
    return out


# ---------------------------------------------------------------- 4. patches and covariates


def apply_transform(rgb, gsm):
    """Swap the image axes once for the two approved F2 sections. Coordinates never change."""
    return np.ascontiguousarray(np.transpose(rgb, (1, 0, 2))) if gsm in TRANSPOSE else rgb


def patch_boxes(centers, side, hw):
    """Integer top-left corners and the exact in-image fraction of each side x side box."""
    x0, y0 = np.floor(np.asarray(centers) - side / 2 + 0.5).astype(np.int64).T
    H, W = hw
    nx = np.clip(np.minimum(x0 + side, W) - np.maximum(x0, 0), 0, None)
    ny = np.clip(np.minimum(y0 + side, H) - np.maximum(y0, 0), 0, None)
    return x0, y0, nx * ny / side ** 2


class BoundaryError(ValueError):
    """A patch leaves the image, or the boundary checks disagree on an unexpected unit."""


def inside_fractions(units, mpp, hw):
    """In-image fractions of the integer crop and of the stage_and_gate_f mask box.

    The staging gate rounds each box on its 4 um mask grid, so a patch within about 2 um of the
    image edge can pass one check only. Eligibility needs both.
    """
    crop = patch_boxes(units["centers_px"], int(round(gate.PATCH_UM / mpp)), hw)[2]
    f = mpp / gate.MASK_UM_PER_PX
    H, W = (max(1, int(round(n * f))) for n in hw)  # as in tissue_mask_and_gray
    x, y = (units["centers_px"] * f).T
    half = gate.PATCH_UM / 2 / gate.MASK_UM_PER_PX
    box = gate.box_mean(np.broadcast_to(0.0, (H + 1, W + 1)), y, x, half, H, W)[1]
    return crop, box


def boundary_summary(path, units, mpp, hw, expected) -> dict:
    """Count one grid's units inside the image and list every disagreement of the two checks.

    expected maps a grid path to the exact unit keys that may disagree.
    """
    crop, box = inside_fractions(units, mpp, hw)
    a, b = crop >= INSIDE_MIN, box >= INSIDE_MIN
    found = [dict(unit_key=str(units["unit_keys"][i]), crop_inside=float(crop[i]),
                  box_inside=float(box[i])) for i in np.flatnonzero(a != b)]
    keys, wanted = [d["unit_key"] for d in found], sorted(expected.get(path, ()))
    if keys != wanted:
        raise BoundaryError(f"{path}: the boundary checks disagree on {found}, expected {wanted}")
    return dict(candidates=len(crop), inside_both=int((a & b).sum()), disagreements=found)


def crop_resize(rgb, x0, y0, side):
    H, W = rgb.shape[:2]
    x1, y1 = x0 + side, y0 + side
    if not (0 <= y0 < y1 <= H and 0 <= x0 < x1 <= W):  # never repeat or pad edge pixels
        raise BoundaryError(f"Crop x {x0}:{x1}, y {y0}:{y1} leaves the {W} x {H} image")
    crop = rgb[y0:y1, x0:x1]
    if crop.shape != (side, side, 3):
        raise BoundaryError(f"Crop has shape {crop.shape}, expected side {side}")
    if side == PATCH_PX:
        return np.array(crop)
    method = cv2.INTER_AREA if side > PATCH_PX else cv2.INTER_LINEAR
    return cv2.resize(crop, (PATCH_PX, PATCH_PX), interpolation=method)


def compute_patch_covariates(im):
    """One 224 x 224 patch, same formulas as hest_cache/build_hest389_vm.py."""
    gray = cv2.cvtColor(im, cv2.COLOR_RGB2GRAY)
    min_stat = 1.0 - im.min(axis=2).astype(np.float32) / 255.0
    od = -np.log(np.clip(im.astype(np.float32), 1.0, 240.0) / 240.0)
    return dict(
        fixed_tissue_fraction_diag=float((min_stat >= 0.12).mean()),
        macenko_h_od=float((od.reshape(-1, 3) @ MACENKO_INV)[:, 0].mean()),
        rgb_mean=im.mean(axis=(0, 1)),
        laplacian_var=float(cv2.Laplacian(gray, cv2.CV_32F).var()),
        bright_bg_frac=float((gray >= 230).mean()))


def gate_tissue_fraction(rgb, centers, mpp):
    """Patch tissue fraction under the protocol mask, sampled as in stage_and_gate_f.g3_coverage."""
    masks, _, stats = gate.tissue_mask_and_gray(rgb, mpp)
    mask, f = masks["min"], mpp / gate.MASK_UM_PER_PX
    x, y = (np.asarray(centers) * f).T
    half = gate.PATCH_UM / 2 / gate.MASK_UM_PER_PX
    fraction = gate.box_mean(gate.integral(mask), y, x, half, *mask.shape)[0]
    return fraction.astype(np.float32), stats


def extract_unit_patches(rgb, units, mpp, tissue=None, workers=None):
    """Return (kept units with covariates, uint8 patches, counts), in ascending key order.

    Eligibility is both boundary checks and tissue >= 0.50, where tissue is the per-unit
    gate_tissue_fraction. It is computed here unless the caller already has it.
    """
    if rgb.dtype != np.uint8 or rgb.ndim != 3 or rgb.shape[2] != 3:
        raise ValueError("Need an H x W x 3 uint8 image")
    keys = units["unit_keys"]
    if (keys[1:] <= keys[:-1]).any():
        raise ValueError("Unit keys must be strictly ascending")
    crop_inside, box_inside = inside_fractions(units, mpp, rgb.shape[:2])
    if tissue is None:
        tissue, _ = gate_tissue_fraction(rgb, units["centers_px"], mpp)
    inside = (crop_inside >= INSIDE_MIN) & (box_inside >= INSIDE_MIN)
    keep = np.flatnonzero(inside & (tissue >= TF_MIN))
    side = int(round(gate.PATCH_UM / mpp))
    x0, y0, _ = patch_boxes(units["centers_px"][keep], side, rgb.shape[:2])
    patches = np.empty((len(keep), PATCH_PX, PATCH_PX, 3), np.uint8)

    def one(i):
        patches[i] = crop_resize(rgb, x0[i], y0[i], side)
        return compute_patch_covariates(patches[i])

    with ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(one, range(len(keep))))
    out = select_units(units, keep)
    out["inside_frac"], out["box_inside_frac"] = crop_inside[keep], box_inside[keep]
    out["tissue_fraction"] = np.asarray(tissue)[keep].astype(np.float32)
    out["tf_ge_095"] = out["tissue_fraction"] >= TF_DENSE
    for name in ("fixed_tissue_fraction_diag", "macenko_h_od", "rgb_mean", "laplacian_var",
                 "bright_bg_frac"):
        shape = (len(rows), 3) if name == "rgb_mean" else (len(rows),)
        out[name] = np.array([r[name] for r in rows], dtype=np.float32).reshape(shape)
    out["mpp_pitch"] = np.float64(mpp)
    return out, patches, dict(candidates=len(keys), inside_image=int(inside.sum()), kept=len(keep))


# ---------------------------------------------------------------- 5. encoders


def _absolute(name) -> bool:
    return bool(re.match(r"[\\/]|[A-Za-z]:", name))


def safe_members(tf, wanted) -> list:
    """Check every tar member before extraction and return those with a wanted path component,
    plus any in-archive target of a selected symlink (e.g., HF dedup blobs under hub/blobs/).

    Traversal, absolute names and links that leave the archive reject the whole archive. A sealed
    name rejects it if selected. Other members are never extracted.
    """
    all_members, by_name = [], {}
    for m in tf.getmembers():
        parts = [p for p in re.split(r"[\\/]+", m.name) if p not in ("", ".")]
        if _absolute(m.name) or ".." in parts:
            raise RuntimeError(f"HARD SEAL VIOLATION: unsafe tar member: {m.name}")
        name = "/".join(parts)
        if m.issym() or m.islnk():
            target = m.linkname.replace("\\", "/")
            base = posixpath.dirname(name) if m.issym() else ""
            if _absolute(target) or posixpath.normpath(posixpath.join(base, target)).split("/")[0] == "..":
                raise RuntimeError(f"HARD SEAL VIOLATION: tar link leaves the archive: {m.name}")
        all_members.append((name, parts, m))
        if name in by_name:
            by_name[name] = None  # mark duplicate
        else:
            by_name[name] = m

    selected, queue = set(), []
    for name, parts, m in all_members:
        if wanted & set(parts):
            if by_name[name] is None:
                raise RuntimeError(f"HARD SEAL VIOLATION: duplicate tar member: {m.name}")
            selected.add(name)
            queue.append((name, m))

    chosen, names, links = [], set(), set()
    while queue:
        name, m = queue.pop(0)
        assert_unsealed(name)
        if m.issym():
            assert_unsealed(m.linkname)
            links.add(name)
            tgt = posixpath.normpath(posixpath.join(posixpath.dirname(name), m.linkname.replace("\\", "/")))
            if tgt in by_name and tgt not in selected:
                if by_name[tgt] is None:
                    raise RuntimeError(f"HARD SEAL VIOLATION: duplicate tar member: {tgt}")
                selected.add(tgt)
                queue.append((tgt, by_name[tgt]))
                # Also pull parent directories of tgt if present in the archive
                tparts = tgt.split("/")
                for i in range(1, len(tparts)):
                    parent = "/".join(tparts[:i])
                    if parent in by_name and by_name[parent] is not None and parent not in selected:
                        selected.add(parent)
                        queue.append((parent, by_name[parent]))
        elif not (m.isreg() or m.isdir()):
            raise RuntimeError(f"HARD SEAL VIOLATION: hard link or special tar member: {m.name}")
        if name in names:
            raise RuntimeError(f"HARD SEAL VIOLATION: duplicate tar member: {m.name}")
        names.add(name)
        chosen.append(m)
    for name in names:  # a path through a link could resolve outside the archive
        parts = name.split("/")
        if any("/".join(parts[:i]) in links for i in range(1, len(parts))):
            raise RuntimeError(f"HARD SEAL VIOLATION: tar member below a link: {name}")
    return chosen


def _tar_strip_filter(member, dest_path):
    """Strip ownership/setuid bits and check relative symlinks against member's own parent dir."""
    dest = os.path.realpath(dest_path)
    out = os.path.realpath(os.path.join(dest, member.name))
    if os.path.commonpath([out, dest]) != dest:
        raise tarfile.OutsideDestinationError(member, out)
    if member.issym():
        if os.path.isabs(member.linkname):
            raise tarfile.AbsoluteLinkError(member)
        target = os.path.realpath(os.path.join(os.path.dirname(out), member.linkname))
        if os.path.commonpath([target, dest]) != dest:
            raise tarfile.LinkOutsideDestinationError(member, target)
        return member.replace(uid=0, gid=0, uname="", gname="")
    mode = (member.mode & 0o755) | (0o700 if member.isdir() else 0o600)
    return member.replace(uid=0, gid=0, uname="", gname="", mode=mode)


def prepare_model_cache(work, sources=MODEL_TARS) -> None:
    """Unpack only the UNI2-h and Prov-GigaPath files. Each tree appears by one atomic rename."""
    work = private_dir(work)
    for uri, top, wanted in sources:
        final = check_plain(work / top, directory=True)
        if final.exists():
            continue
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            local = fetch(uri, Path(tmp) / re.split(r"[\\/]", str(uri))[-1], staged=False)
            root = Path(tmp) / "unpacked"
            root.mkdir(mode=0o700)
            with open_checked(local) as raw, tarfile.open(fileobj=raw, mode="r:") as tf:
                members = safe_members(tf, wanted)
                if not any(m.isfile() for m in members):
                    raise ValueError(f"{uri} holds no {sorted(wanted)} files")
                safe = {"filter": _tar_strip_filter} if hasattr(tarfile, "data_filter") else {}
                tf.extractall(root, members=members, **safe)
            os.replace(root / top if (root / top).is_dir() else root, final)


def _link_target(path):
    return os.readlink(path) if _is_link(os.lstat(path)) else None


def verify_weights(work) -> dict:
    """Hash the exact files that timm will load. Returns {encoder: {path below work: sha256}}.

    UNI2-h is the snapshot that refs/main names. The Hugging Face cache names a large blob by its
    SHA-256, so that digest is checked too. Prov-GigaPath is checked against the digests that
    build_hest389_vm.py recorded in model_cache/manifest.json.
    """
    work = Path(os.path.abspath(work))
    repo, giga = work / "hf" / "hub" / UNI_REPO, work / "model_cache" / "prov_gigapath"
    revision = read_bytes(repo / "refs" / "main").decode("ascii").strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError(f"Invalid UNI2-h revision {revision!r}")
    recorded = read_json(work / "model_cache" / "manifest.json")["models"]["prov_gigapath"]["files"]
    out = {}
    for encoder, folder in (("uni2h", repo / "snapshots" / revision), ("gigapath", giga)):
        check_plain(folder, directory=True)
        found = {n for n in os.listdir(folder)
                 if re.search(r"\.(bin|safetensors|pt|pth|ckpt|msgpack|h5)$", n)}
        if found != {WEIGHTS}:  # timm could prefer another weight file
            raise ValueError(f"{encoder}: expected only {WEIGHTS}, found {sorted(found)}")
        out[encoder] = {}
        for name in ("config.json", WEIGHTS):
            path, expected_set = folder / name, set()
            if encoder == "gigapath":
                expected_set.add(recorded[name]["sha256"])
            elif target := _link_target(path):
                blob = re.fullmatch(r"\.\./\.\./blobs/([0-9a-f]{40}|[0-9a-f]{64})", target.replace("\\", "/"))
                if not blob:
                    raise RuntimeError(f"HARD SEAL VIOLATION: unexpected weight link: {path} -> {target}")
                path = repo / "blobs" / blob[1]
                if len(blob[1]) == 64:
                    expected_set.add(blob[1])
                # Allow one additional dedup-store hop confined inside work/hf/hub/blobs/
                if target2 := _link_target(path):
                    dedup = re.fullmatch(r"\.\./\.\./blobs/([0-9a-f]{2})/([0-9a-f]{64})", target2.replace("\\", "/"))
                    if not dedup:
                        raise RuntimeError(f"HARD SEAL VIOLATION: unexpected weight link: {path} -> {target2}")
                    path = work / "hf" / "hub" / "blobs" / dedup[1] / dedup[2]
                    expected_set.add(dedup[2])
            digest = sha256(path)
            if expected_set and digest not in expected_set:
                exp_str = next(iter(expected_set)) if len(expected_set) == 1 else f"one of {sorted(expected_set)}"
                raise ValueError(f"{encoder}: {name} has SHA-256 {digest}, expected {exp_str}")
            out[encoder][(folder / name).relative_to(work).as_posix()] = digest
    return check_weights(out)


def check_weights(weights) -> dict:
    """Require one or more valid digests for exactly the two encoders."""
    if not isinstance(weights, dict) or set(weights) != set(ENCODERS) or not all(
            isinstance(files, dict) and files
            and all(isinstance(h, str) and HEX.fullmatch(h) for h in files.values())
            for files in weights.values()):
        raise ValueError(f"Need weight digests for exactly {ENCODERS}")
    return weights


def configure_offline(work) -> None:
    """Fix the Hugging Face environment. This must happen before timm is imported."""
    early = {"timm", "huggingface_hub", "transformers"} & set(sys.modules)
    if early:
        raise RuntimeError(f"{sorted(early)} imported before HF_HOME and HF_HUB_OFFLINE were set")
    os.environ.update(HF_HOME=os.path.join(os.path.abspath(work), "hf"), HF_HUB_OFFLINE="1",
                      TRANSFORMERS_OFFLINE="1")
    # Tokens are not needed. The cache variables would override HF_HOME.
    for name in ("HF_TOKEN", "HUGGING_FACE_HUB_TOKEN", "HF_HUB_CACHE", "HUGGINGFACE_HUB_CACHE"):
        os.environ.pop(name, None)


def load_encoders(work, weights, device="cuda") -> dict:
    """Return {name: uint8 NHWC batch -> float32 array}, fully offline.

    weights is the result of verify_weights. The files are hashed again right before loading.
    """
    work = Path(os.path.abspath(work))
    configure_offline(work)
    if verify_weights(work) != check_weights(weights):
        raise ValueError("The encoder weights changed after they were verified")
    import torch

    if device == "cuda":
        if not torch.cuda.is_available():
            raise RuntimeError("Extraction needs a CUDA device")
        # The preinstalled torchaudio library on the DLVM image is broken (vm_hest_2a_equiv.py).
        subprocess.run([sys.executable, "-m", "pip", "uninstall", "-y", "-q", "torchaudio"],
                       check=False)
    import timm

    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    giga = work / "model_cache" / "prov_gigapath"
    models = dict(
        # Same architecture as load_uni2h_exact() in molf_audit/vm_extract_uni2h.py
        uni2h=timm.create_model(
            "hf-hub:MahmoodLab/UNI2-h", pretrained=True, img_size=224, patch_size=14, depth=24,
            num_heads=24, init_values=1e-5, embed_dim=1536, mlp_ratio=2.66667 * 2, num_classes=0,
            no_embed_class=True, mlp_layer=timm.layers.SwiGLUPacked, act_layer=torch.nn.SiLU,
            reg_tokens=8, dynamic_img_size=True),
        gigapath=timm.create_model(f"local-dir:{giga}", pretrained=True))
    mean, std = (torch.tensor(v, device=device).view(1, 3, 1, 1)
                 for v in (IMAGENET_MEAN, IMAGENET_STD))

    def forward(model):
        model = model.eval().to(device)

        @torch.inference_mode()
        def run(batch):
            u = torch.from_numpy(batch).to(device)
            return model((u.permute(0, 3, 1, 2).float() / 255.0 - mean) / std).float().cpu().numpy()

        return run

    return {name: forward(model) for name, model in models.items()}


def mock_weights() -> dict:
    return {n: {"mock": hashlib.sha256(f"mock {n}".encode()).hexdigest()} for n in ENCODERS}


def mock_encoders(seed=0):
    """Deterministic CPU stand-ins with the real interface, for the pilot and the tests."""
    rng = np.random.default_rng(seed)

    def make(projection):
        def run(batch):
            small = batch[:, ::32, ::32].reshape(len(batch), -1).astype(np.float32) / 255
            return small @ projection
        return run

    return {name: make(rng.normal(size=(147, DIM)).astype(np.float32)) for name in ENCODERS}


def extract_features(patches, encoders, batch=BATCH) -> dict:
    """Unnormalized FP16 embeddings of both encoders, in patch order."""
    if set(encoders) != set(ENCODERS):
        raise ValueError(f"Need exactly the encoders {ENCODERS}")
    n, out = len(patches), {}
    if n < 2:
        raise ValueError("Need at least two units per grid")
    for name in ENCODERS:
        z16 = np.empty((n, DIM), np.float16)
        for s in range(0, n, batch):
            chunk = np.ascontiguousarray(patches[s:s + batch])
            z = np.asarray(encoders[name](chunk))
            if z.shape != (len(chunk), DIM):
                raise ValueError(f"{name}: shape {z.shape}, expected {(len(chunk), DIM)}")
            with np.errstate(over="ignore"):
                z16[s:s + batch] = z
        if not np.isfinite(z16).all():
            raise ValueError(f"{name}: nonfinite FP16 features")
        wide = z16.astype(np.float32)
        # Overall spread, and spread between units: identical rows are collapsed too.
        if not (wide.std() > 0.01 and wide.std(0).mean() > 0.01):
            raise ValueError(f"{name}: collapsed features")
        out[name] = z16
    return out


# ---------------------------------------------------------------- 6. artifacts


def _write_atomic(path, write) -> str:
    """Write an exclusive temporary file beside the target, flush, then rename. Returns the digest."""
    path = Path(path)
    guard(path, staged=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    for stale in path.parent.glob(f".{path.name}.*.tmp"):  # left by a killed run
        stale.unlink()
    with tempfile.NamedTemporaryFile(
            dir=path.parent, prefix=f".{path.name}.", suffix=".tmp", delete=False) as f:
        try:
            write(f)
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            f.close()
            os.unlink(f.name)
            raise
    os.replace(f.name, path)
    return sha256(path)


def write_npz(path, arrays) -> str:
    if any(np.asarray(v).dtype == object for v in arrays.values()):
        raise ValueError("Object arrays need pickle")
    return _write_atomic(path, lambda f: np.savez_compressed(f, **arrays))


def write_json(path, obj) -> str:
    raw = (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode("utf-8")
    return _write_atomic(path, lambda f: f.write(raw))


def _identity(spec, K, synthetic) -> dict:
    """What a finished grid must match before a restart may reuse it."""
    return dict(
        section=spec["gsm"], cohort=spec["cohort"], K=K, transform=spec["transform"],
        mpp_pitch=spec["mpp_pitch"], synthetic=synthetic, code_sha256=sha256(__file__),
        input_sha256={role: f["sha256"] for role, f in spec["inputs"].items()})


def verified_meta(out, spec, K, weights, synthetic):
    """Return the meta of a complete grid, None if unfinished. Any mismatch stops the run."""
    folder = Path(out) / grid_path(spec, K)
    guard(folder / "meta.json", staged=False)
    if not (folder / "meta.json").exists():
        return None
    meta = read_json(folder / "meta.json")
    wanted = dict(_identity(spec, K, synthetic), encoder_weights_sha256=check_weights(weights),
                  rna_files_touched=[])
    wrong = [k for k, v in wanted.items() if meta.get(k) != v]
    if meta.get("zero_rna_count_access") is not True:
        wrong.append("zero_rna_count_access")
    digests = meta.get("output_sha256")
    if not isinstance(digests, dict) or set(digests) != {"units.npz", EMBEDDINGS} or not all(
            isinstance(h, str) and HEX.fullmatch(h) for h in digests.values()):
        wrong.append("output_sha256")
    else:
        wrong += [n for n, h in digests.items()
                  if not (folder / n).exists() or sha256(folder / n) != h]
    if wrong:
        raise ValueError(f"{folder} does not match this run ({wrong}). Use a fresh --out")
    return meta


def fetch_input(spec, role, folder, staging_root=None) -> Path:
    """Fetch one staged input and check its size and digest against the staging manifest."""
    check_spec(spec)
    item = spec["inputs"][role]
    uri = item["gcs_uri"]
    if staging_root:
        if not uri.startswith(gate.BUCKET_ROOT + "/"):
            raise ValueError(f"Unexpected object {uri}")
        uri = str(staging_root).rstrip("/") + uri[len(gate.BUCKET_ROOT):]
    path = fetch(uri, Path(folder) / item["filename"])
    if path.stat().st_size != item["size_bytes"] or sha256(path) != item["sha256"]:
        raise ValueError(f"{item['filename']} differs from the staging manifest")
    return path


def load_positions(spec, folder, staging_root=None) -> dict:
    """Read the positions table and check the lattice scale against the register."""
    path = fetch_input(spec, "positions", folder, staging_root)
    pos = gate.read_positions_bytes(
        gzip.decompress(read_bytes(path, staged=True)), path.name.removesuffix(".gz"))
    hd = spec["cohort"] == "F1"
    mpp = gate.lattice_fit(pos, hd, 16.0 if hd else 100.0)["mpp_lattice"]
    if not np.isclose(mpp, spec["mpp_pitch"], rtol=1e-6, atol=0):
        raise ValueError(f"{spec['gsm']}: fitted mpp {mpp} differs from {spec['mpp_pitch']}")
    return pos


def load_image(spec, folder, staging_root=None) -> np.ndarray:
    """Read the full-resolution H&E image and apply the approved transform."""
    path = fetch_input(spec, "image", folder, staging_root)
    tif = Path(folder) / f"{spec['gsm']}_fullres.tif"
    guard(tif)
    with open_checked(path, staged=True) as raw, gzip.open(raw) as src, open(tif, "xb") as dst:
        shutil.copyfileobj(src, dst, 1 << 24)
    path.unlink()
    guard(tif)
    rgb = gate.load_rgb(tif)
    tif.unlink()
    if list(rgb.shape[:2]) != list(spec["raw_image_hw"]):
        raise ValueError(f"{spec['gsm']}: image shape {rgb.shape} differs from the gate report")
    return apply_transform(rgb, spec["gsm"])


def build_units(spec, pos, K) -> dict:
    return build_f1_units(pos, K) if spec["cohort"] == "F1" else build_f2_units(pos)


def preflight(register, cohorts, work, staging_root=None, expected=LOCKED_DISAGREEMENTS) -> dict:
    """Check positions, scales and patch boundaries of every section without any image.

    Returns {grid: boundary_summary}. Raises one BoundaryError that lists every unexpected grid.
    """
    summary, problems = {}, []
    for spec in (s for c in cohorts for _, s in sorted(register[c].items())):
        with tempfile.TemporaryDirectory(dir=private_dir(work)) as folder:
            pos = load_positions(spec, folder, staging_root)
        hw = spec["raw_image_hw"][::-1] if spec["gsm"] in TRANSPOSE else spec["raw_image_hw"]
        for K in grids(spec):
            path = grid_path(spec, K)
            try:
                summary[path] = boundary_summary(
                    path, build_units(spec, pos, K), spec["mpp_pitch"], hw, expected)
            except BoundaryError as error:
                problems.append(str(error))
    if problems:
        raise BoundaryError("\n".join(problems))
    return summary


def process_section(spec, out, work, encoders, weights, staging_root=None, synthetic=False,
                    expected=LOCKED_DISAGREEMENTS):
    """Write every unfinished grid of one section and return their paths."""
    check_spec(spec)
    todo = [K for K in grids(spec) if verified_meta(out, spec, K, weights, synthetic) is None]
    if not todo:
        return []
    mpp, written = spec["mpp_pitch"], []
    with tempfile.TemporaryDirectory(dir=private_dir(work)) as folder:
        pos = load_positions(spec, folder, staging_root)
        rgb = load_image(spec, folder, staging_root)
        for K in todo:
            units = build_units(spec, pos, K)
            grid_counts = units.pop("counts")
            boundary = boundary_summary(grid_path(spec, K), units, mpp, rgb.shape[:2], expected)
            tissue, mask_stats = gate_tissue_fraction(rgb, units["centers_px"], mpp)
            units, patches, counts = extract_unit_patches(rgb, units, mpp, tissue)
            features = extract_features(patches, encoders)
            target = Path(out) / grid_path(spec, K)
            digests = {"units.npz": write_npz(target / "units.npz", units),
                       EMBEDDINGS: write_npz(target / EMBEDDINGS, features)}
            meta = dict(
                _identity(spec, K, synthetic), donor=spec["donor"], slide=spec["slide"],
                primary=spec["primary"], n_units_eligible=counts["kept"],
                n_units_dense=int(units["tf_ge_095"].sum()),
                grid_counts=grid_counts, patch_counts=counts,
                boundary_rule="crop >= 0.999 and staging mask box >= 0.999", boundary=boundary,
                tissue_rule="white-balanced min mask of stage_and_gate_f.py, fraction >= 0.50",
                gate_mask_stats=mask_stats, min_in_tissue=MIN_IN_TISSUE.get(K, 1),
                patch_um=gate.PATCH_UM, patch_side_px=int(round(gate.PATCH_UM / mpp)),
                image_hw=list(rgb.shape[:2]), resize=RESIZE,
                array_rc="block index (array_row // K, array_col // K)" if K > 1
                else "(array_row, array_col)",
                encoder_weights_sha256=weights, input_files={
                    role: f["filename"] for role, f in spec["inputs"].items()},
                output_sha256=digests, **seal_record())
            write_json(target / "meta.json", meta)
            gate.log(f"{grid_path(spec, K)}: {counts}, dense={meta['n_units_dense']}")
            written.append(grid_path(spec, K))
    return written


def check_inventory_weights(out, weights) -> None:
    """Every inventory already in --out must use the same weights, so F1 and F2 cannot differ."""
    for cohort in MANIFESTS:
        path = Path(out) / f"units_{cohort}.json"
        guard(path, staged=False)
        if path.exists() and read_json(path).get("encoder_weights_sha256") != weights:
            raise ValueError(f"{path.name} used different encoder weights")


def f2_reference(register, root=HERE) -> dict:
    """{gsm: (units at tissue >= 0.50, >= 0.95)} from the staging gate's G3 record."""
    name = "gates_f_results.json"
    if sha256(Path(root) / name) != read_json(Path(root) / "phase4_protocol.json")["source_sha256"][name]:
        raise ValueError(f"{name} differs from its protocol pin")
    sections = read_json(Path(root) / name)["cohorts"]["F2"]["sections"]
    out = {}
    for gsm in register["F2"]:
        g3 = sections[gsm]["image_gates"]["variants"]["min"]["G3"]
        out[gsm] = g3["tissue_fraction_ge_0.50"], g3["tissue_fraction_ge_0.95"]
    if tuple(map(sum, zip(*out.values()))) != F2_TOTALS:
        raise ValueError(f"The staging gate counts do not add up to {F2_TOTALS}")
    return out


def reconcile_f2(out, register, weights, reference, synthetic=False) -> dict:
    """Compare F2 unit counts with the staging gate and write f2_reconciliation.json.

    A difference is reported, not fatal. The gate masked the raw image of the two transposed
    sections and then transposed the mask. Here the image is transposed first.
    """
    sections = {}
    for gsm, spec in sorted(register["F2"].items()):
        meta = verified_meta(out, spec, 1, weights, synthetic)
        if meta is None:
            raise ValueError(f"F2 is incomplete: {gsm}")
        found = meta["n_units_eligible"], meta["n_units_dense"]
        diff = [a - b for a, b in zip(found, reference[gsm])]
        sections[gsm] = dict(
            transform=spec["transform"], eligible=found[0], dense=found[1],
            eligible_reference=reference[gsm][0], dense_reference=reference[gsm][1],
            eligible_diff=diff[0], dense_diff=diff[1], match=diff == [0, 0])
    total = {k: sum(s[k] for s in sections.values()) for k in (
        "eligible", "dense", "eligible_reference", "dense_reference", "eligible_diff", "dense_diff")}
    differ = [g for g, s in sections.items() if not s["match"]]
    report = dict(total=total, match=not differ, sections_that_differ=differ,
                  transposed_sections={g: sections[g] for g in TRANSPOSE}, sections=sections,
                  reference="gates_f_results.json, variant min, G3", synthetic=synthetic,
                  **seal_record())
    write_json(Path(out) / RECONCILIATION, report)
    for gsm in differ:
        s = sections[gsm]
        gate.log(f"WARNING: {gsm} ({s['transform']}) differs from the staging gate: eligible "
                 f"{s['eligible']} vs {s['eligible_reference']} ({s['eligible_diff']:+d}), dense "
                 f"{s['dense']} vs {s['dense_reference']} ({s['dense_diff']:+d})")
    gate.log(f"F2 reconciliation: {len(sections) - len(differ)} of {len(sections)} sections match.", total)
    return report


def build_inventory(out, cohort, register, weights, synthetic=False, extra=()) -> dict:
    """Write units_<cohort>.json in the phase4_eval.py inventory schema. Needs every grid."""
    check_inventory_weights(out, weights)
    members = [dict(path=name, sha256=sha256(Path(out) / name)) for name in extra]
    for gsm, spec in sorted(register[cohort].items()):
        for K in grids(spec):
            if verified_meta(out, spec, K, weights, synthetic) is None:
                raise ValueError(f"{cohort} is incomplete: {grid_path(spec, K)}")
            for name in ("units.npz", EMBEDDINGS, "meta.json"):
                path = f"{grid_path(spec, K)}/{name}"
                members.append(dict(path=path, sha256=sha256(Path(out) / path)))
    inventory = dict(members=sorted(members, key=lambda m: m["path"]),
                     encoder_weights_sha256=weights, **seal_record())
    write_json(Path(out) / f"units_{cohort}.json", inventory)
    return inventory


def run(register, cohorts, out, work, weigh, load, staging_root=None, synthetic=False,
        expected=LOCKED_DISAGREEMENTS, reference=None) -> dict:
    """Process the cohorts in protocol order.

    weigh() returns the verified weight digests. load(weights) returns the encoders and is
    called only if a grid is unfinished. Both run after the boundary preflight has passed.
    reference is the result of f2_reference. Without it there is no F2 reconciliation.
    """
    out, work = (check_plain(p, directory=True) for p in (out, work))
    if work == out or out in work.parents or work in out.parents:
        raise ValueError("Scratch and --out must be separate: every file in --out is frozen")
    check_register(register)
    summary = preflight(register, cohorts, work, staging_root, expected)
    gate.log("Preflight passed. Boundary disagreements:",
             {k: v["disagreements"] for k, v in summary.items() if v["disagreements"]})
    weights = check_weights(weigh())
    check_inventory_weights(out, weights)
    encoders, inventories = None, {}
    for cohort in cohorts:
        for gsm, spec in sorted(register[cohort].items()):
            if all(verified_meta(out, spec, K, weights, synthetic) for K in grids(spec)):
                continue
            encoders = encoders or load(weights)
            process_section(spec, out, work, encoders, weights, staging_root, synthetic, expected)
        extra = ()
        if cohort == "F2" and reference is not None:
            reconcile_f2(out, register, weights, reference, synthetic)
            extra = (RECONCILIATION,)
        inventories[cohort] = build_inventory(out, cohort, register, weights, synthetic, extra)
    return inventories


# ---------------------------------------------------------------- 7. synthetic pilot


def synthetic_section(spec, seed=0, blocks=3):
    """Small image and lattice at the section's real scale. Returns (raw rgb, positions frame)."""
    import pandas as pd

    rng, mpp = np.random.default_rng(seed), spec["mpp_pitch"]
    margin = 70 / mpp  # um beyond the lattice, so 112 um patches fit
    if spec["cohort"] == "F1":
        r, c = (v.ravel() for v in np.mgrid[:6 * blocks, :6 * blocks])
        x, y = c * 16 / mpp + margin, r * 16 / mpp + margin
        in_tissue = np.ones(len(r), int)
        names = [f"s_016um_{a:05d}_{b:05d}-1" for a, b in zip(r, c)]
    else:
        r, c = (v.ravel() for v in np.mgrid[:4, :10])
        r, c = r[(r + c) % 2 == 0], c[(r + c) % 2 == 0]
        x, y = c * 50 / mpp + margin, r * 50 * 3 ** 0.5 / mpp + margin
        in_tissue = (c < 8).astype(int)
        names = ["".join(rng.choice(list("ACGT"), 16)) + "-1" for _ in r]
    W, H = (int(np.ceil(v.max() + margin)) for v in (x, y))
    rgb = np.full((H, W, 3), 245, np.uint8)
    tissue = rng.integers(-25, 26, (H // 8 + 1, W // 8 + 1, 3)) + (190, 110, 160)
    tissue = np.kron(tissue, np.ones((8, 8, 1), int))[:H, :W].astype(np.uint8)
    rgb[:, : int(0.8 * W)] = tissue[:, : int(0.8 * W)]
    if spec["transform"] == "transpose_once":
        rgb = np.ascontiguousarray(rgb.transpose(1, 0, 2))
    return rgb, pd.DataFrame(dict(
        barcode=names, in_tissue=in_tissue, array_row=r, array_col=c,
        pxl_row_in_fullres=y, pxl_col_in_fullres=x))


def synthetic_staging(register, root) -> dict:
    """Write a local staging root for every section and return a register bound to it."""
    import tifffile

    out = {}
    for cohort, sections in register.items():
        out[cohort] = {}
        for i, (gsm, spec) in enumerate(sorted(sections.items())):
            rgb, frame = synthetic_section(spec, seed=i)
            table, image = io.BytesIO(), io.BytesIO()
            if cohort == "F1":
                frame.to_parquet(table)
            else:
                table.write(frame.to_csv(index=False, header=False).encode())
            tifffile.imwrite(image, rgb, photometric="rgb")
            inputs = {}
            for role, raw in (("image", image), ("positions", table)):
                item = spec["inputs"][role]
                data = gzip.compress(raw.getvalue(), 1, mtime=0)
                path = Path(root) / item["gcs_uri"][len(gate.BUCKET_ROOT) + 1:]
                guard(path)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
                inputs[role] = dict(item, size_bytes=len(data),
                                    sha256=hashlib.sha256(data).hexdigest())
            out[cohort][gsm] = dict(spec, inputs=inputs, raw_image_hw=list(rgb.shape[:2]))
    return out


def pilot(out, cohorts=("F1", "F2")) -> dict:
    """Run the whole path on synthetic files with mock encoders. Every meta says synthetic: true."""
    with tempfile.TemporaryDirectory() as tmp:
        staging = Path(tmp) / "staging"
        register = synthetic_staging(load_register(), staging)
        return run(register, cohorts, out, Path(tmp) / "work",
                   mock_weights, lambda weights: mock_encoders(),
                   staging_root=staging, synthetic=True, expected={})


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--mode", choices=("pilot", "preflight", "extract"), required=True)
    ap.add_argument("--cohort", choices=("F1", "F2", "all"), default="all")
    ap.add_argument("--out", help="local output directory (optional for the pilot)")
    ap.add_argument("--staging-root", default=gate.BUCKET_ROOT, help="gs:// or local staging root")
    ap.add_argument("--work", help="scratch, owned by you with mode 0700, outside --out. Default: a "
                                   "new private directory, so a restart unpacks the weights again")
    ap.add_argument("--expect-disagreements", choices=("locked", "none"), default="locked",
                    help="units on which the two boundary checks may differ: exactly the locked "
                         "Partition F list, or none. Anything else stops the run")
    args = ap.parse_args(argv)
    expected = LOCKED_DISAGREEMENTS if args.expect_disagreements == "locked" else {}
    cohorts = ("F1", "F2") if args.cohort == "all" else (args.cohort,)
    if args.out and args.out.startswith("gs://"):
        ap.error("--out must be a local directory")
    if args.mode == "extract" and not args.out:
        ap.error("--mode extract needs --out")
    with tempfile.TemporaryDirectory() as tmp:
        work = args.work or os.path.join(tmp, "work")
        if args.mode == "pilot":
            result = pilot(args.out or os.path.join(tmp, "out"), cohorts)
        elif args.mode == "preflight":
            summary = preflight(load_register(), cohorts, work, args.staging_root, expected)
            print(json.dumps(dict(preflight="passed", grids=summary, **seal_record()), indent=2))
            return
        else:
            def weigh():
                prepare_model_cache(work)
                return verify_weights(work)

            register = load_register()
            result = run(register, cohorts, args.out, work, weigh,
                         lambda weights: load_encoders(work, weights), args.staging_root,
                         expected=expected, reference=f2_reference(register))
    gate.log(f"{args.mode} complete:", {c: len(v["members"]) for c, v in result.items()}, seal_record())


if __name__ == "__main__":
    main()
