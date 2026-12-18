"""Offline utilities for encoder geometry, provenance, throughput, and feature health checks.

No network access, no model weights, and no RNA data are used here.
"""

from __future__ import annotations

import math
from typing import Mapping, Sequence

import numpy as np

B1_TILE_PX = 256
B1_UM_PER_PX = 0.2125
B1_MODEL_PX = 224
B1_TOTAL_TILES = 56_707
B1_IPF_CONTROL_TILES = 28_517
B1_TMA_TILES = {
    "TMA1": 13_076,
    "TMA2": 6_204,
    "TMA3": 22_636,
    "TMA4": 14_791,
}

MIDNIGHT_EXPECTED_BYTES = 4_546_005_432
MIDNIGHT_EXPECTED_SHA256 = (
    "52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1"
)
MIDNIGHT_TRAINING_SCALES_UM_PER_PX = (2.0, 1.0, 0.5, 0.25)

CANDIDATE_ENCODERS: Mapping[str, dict] = {
    "midnight-12k": {
        "repo": "kaiko-ai/midnight",
        "revision": "adc6b15679c981cce6f9b018bbad09d16eeeda9f",
        "gated": False,
        "weight_license": "MIT",
        "code_license": "Apache-2.0 (transformers)",
        "embed_dim": 3072,
        "model_px": 224,
        "mean": (0.5, 0.5, 0.5),
        "std": (0.5, 0.5, 0.5),
        "documented_scales_um_per_px": (2.0, 1.0, 0.5, 0.25),
        "scale_source": "paper_arXiv_2504.05186",
        "weights_bytes": MIDNIGHT_EXPECTED_BYTES,
    },
    "phikon-v2": {
        "repo": "owkin/phikon-v2",
        "revision": "2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd",
        "gated": False,
        "weight_license": "Owkin Non-Commercial",
        "code_license": "Apache-2.0 (transformers)",
        "embed_dim": 1024,
        "model_px": 224,
        "mean": (0.485, 0.456, 0.406),
        "std": (0.229, 0.224, 0.225),
        "documented_scales_um_per_px": (0.5,),
        "scale_source": "model_card_and_arXiv_2409.09173",
        "weights_bytes": 1_213_455_560,
    },
    "uni2-h": {
        "repo": "MahmoodLab/UNI2-h",
        "revision": "d517a8dd47902dd7c308b3c36f63bce47e7b9a43",
        "gated": True,
        "weight_license": "CC-BY-NC-ND-4.0",
        "code_license": "Apache-2.0 (timm)",
        "embed_dim": 1536,
        "model_px": 224,
        "mean": (0.485, 0.456, 0.406),
        "std": (0.229, 0.224, 0.225),
        "documented_scales_um_per_px": (0.5,),
        "scale_source": "model_card_and_paper",
        "weights_bytes": 2_725_669_217,
    },
    "ctranspath-port": {
        "repo": "1aurent/swin_tiny_patch4_window7_224.CTransPath",
        "revision": "61bba4fa42592fb75c322bf0cef3506d898b25e4",
        "gated": False,
        "weight_license": "GPL-3.0",
        "code_license": "GPL-3.0 (port)",
        "embed_dim": 768,
        "model_px": 224,
        "mean": (0.485, 0.456, 0.406),
        "std": (0.229, 0.224, 0.225),
        "documented_scales_um_per_px": (),
        "scale_source": "unknown_unspecified",
        "weights_bytes": 111_214_752,
    },
}


def _positive(value: float, name: str) -> float:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive number")
    return float(value)


def _positive_int(value: int, name: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return value


def fov_um(tile_px: int, um_per_px: float) -> float:
    """Return square tile physical side length in micrometers."""
    px = _positive_int(tile_px, "tile_px")
    scale = _positive(um_per_px, "um_per_px")
    return px * scale


def resize_geometry(tile_px: int, um_per_px: float, target_px: int) -> dict:
    """Describe pure resize from tile_px to target_px (no cropping)."""
    in_px = _positive_int(tile_px, "tile_px")
    out_px = _positive_int(target_px, "target_px")
    in_um = _positive(um_per_px, "um_per_px")
    fov = in_px * in_um
    out_um = fov / out_px
    return {
        "mode": "resize",
        "fov_um": fov,
        "area_retained": 1.0,
        "area_discarded": 0.0,
        "um_per_px_in": in_um,
        "um_per_px_out": out_um,
        "scale_change_pct": (out_um / in_um - 1.0) * 100.0,
        "rna_footprint_match": True,
    }


def center_crop_geometry(tile_px: int, um_per_px: float, crop_px: int) -> dict:
    """Describe center crop without resize; raises if crop_px exceeds tile_px."""
    in_px = _positive_int(tile_px, "tile_px")
    c_px = _positive_int(crop_px, "crop_px")
    in_um = _positive(um_per_px, "um_per_px")
    if c_px > in_px:
        raise ValueError("crop_px cannot exceed tile_px")
    retained = (c_px / in_px) ** 2
    return {
        "mode": "center_crop",
        "fov_um": c_px * in_um,
        "area_retained": retained,
        "area_discarded": 1.0 - retained,
        "um_per_px_in": in_um,
        "um_per_px_out": in_um,
        "scale_change_pct": 0.0,
        "rna_footprint_match": c_px == in_px,
    }


def scale_mismatch_pct(actual_um_per_px: float, training_scales: Sequence[float]) -> float:
    """Return signed percent difference from the nearest documented training scale."""
    actual = _positive(actual_um_per_px, "actual_um_per_px")
    if not training_scales:
        raise ValueError("training_scales must be non-empty")
    scales = [_positive(s, "training_scale") for s in training_scales]
    nearest = min(scales, key=lambda s: abs(actual - s))
    return (actual / nearest - 1.0) * 100.0


def checkpoint_completeness(observed_bytes: int, expected_bytes: int) -> dict:
    """Compare observed local checkpoint size against expected LFS size."""
    if not isinstance(observed_bytes, int) or isinstance(observed_bytes, bool) or observed_bytes < 0:
        raise ValueError("observed_bytes must be a non-negative integer")
    exp = _positive_int(expected_bytes, "expected_bytes")
    return {
        "observed_bytes": observed_bytes,
        "expected_bytes": exp,
        "fraction": observed_bytes / exp,
        "complete": observed_bytes == exp,
    }


def estimate_extraction(
    n_tiles: int,
    tiles_per_s: float,
    embed_dim: int,
    dtype_bytes: int = 2,
) -> dict:
    """Estimate wall-clock runtime and raw embedding storage from measured throughput."""
    tiles = _positive_int(n_tiles, "n_tiles")
    tps = _positive(tiles_per_s, "tiles_per_s")
    dim = _positive_int(embed_dim, "embed_dim")
    b = _positive_int(dtype_bytes, "dtype_bytes")
    seconds = tiles / tps
    total_bytes = tiles * dim * b
    return {
        "n_tiles": tiles,
        "tiles_per_s": tps,
        "seconds": seconds,
        "hours": seconds / 3600.0,
        "bytes_per_tile": dim * b,
        "total_bytes": total_bytes,
        "total_mb": total_bytes / 1_000_000.0,
    }


def check_embeddings(
    emb: np.ndarray,
    expected_dim: int | None = None,
    std_eps: float = 1e-8,
    dup_tol: float = 1e-12,
) -> dict:
    """Validate synthetic or real frozen embeddings for shape, finiteness, and collapse.

    No RNA values are accepted or inspected.
    """
    arr = np.asarray(emb)
    if arr.ndim != 2 or arr.shape[0] == 0 or arr.shape[1] == 0:
        raise ValueError("embeddings must be a non-empty 2D array")
    if expected_dim is not None:
        exp = _positive_int(expected_dim, "expected_dim")
        if arr.shape[1] != exp:
            raise ValueError(f"expected embed_dim {exp}, got {arr.shape[1]}")
    finite = bool(np.isfinite(arr).all())
    if not finite:
        return {
            "n_tiles": int(arr.shape[0]),
            "embed_dim": int(arr.shape[1]),
            "finite": False,
            "zero_rows": 0,
            "collapsed_dims": 0,
            "collapsed_fraction": 1.0,
            "all_rows_identical": False,
            "ok": False,
        }
    arr64 = arr.astype(np.float64, copy=False)
    row_norms = np.linalg.norm(arr64, axis=1)
    zero_rows = int(np.sum(row_norms <= std_eps))
    col_std = np.std(arr64, axis=0)
    collapsed_dims = int(np.sum(col_std <= std_eps))
    collapsed_fraction = collapsed_dims / arr64.shape[1]
    all_identical = bool(
        arr64.shape[0] > 1 and np.max(np.abs(arr64 - arr64[0:1])) <= dup_tol
    )
    ok = (
        finite
        and zero_rows == 0
        and not all_identical
        and collapsed_fraction < 0.5
    )
    return {
        "n_tiles": int(arr.shape[0]),
        "embed_dim": int(arr.shape[1]),
        "finite": finite,
        "zero_rows": zero_rows,
        "collapsed_dims": collapsed_dims,
        "collapsed_fraction": collapsed_fraction,
        "all_rows_identical": all_identical,
        "ok": ok,
    }


def check_reproducibility(run_a: np.ndarray, run_b: np.ndarray, atol: float = 1e-6) -> dict:
    """Compare two inference passes on identical inputs."""
    a = np.asarray(run_a, dtype=np.float64)
    b = np.asarray(run_b, dtype=np.float64)
    if a.shape != b.shape:
        raise ValueError(f"shape mismatch: {a.shape} vs {b.shape}")
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("non-finite values in reproducibility comparison")
    max_abs_diff = float(np.max(np.abs(a - b)))
    return {
        "shape": tuple(int(x) for x in a.shape),
        "max_abs_diff": max_abs_diff,
        "reproducible": max_abs_diff <= atol,
    }


def is_permissive_ungated(encoder_name: str) -> bool:
    """Return True only if encoder is ungated and uses a permissive license (MIT/Apache-2.0)."""
    if encoder_name not in CANDIDATE_ENCODERS:
        raise ValueError(f"unknown encoder {encoder_name!r}")
    meta = CANDIDATE_ENCODERS[encoder_name]
    lic = meta["weight_license"].upper()
    return (not meta["gated"]) and (lic.startswith("MIT") or lic.startswith("APACHE-2.0"))
