"""Multi-scale FOV / spatial-offset dry-run interfaces and GPU benchmark spec (s03).

Implements Requirements 16–17 of ``features-s03``:
- Dry-run interfaces for multi-scale FOV (``54.4 um`` vs ``108.8 um`` context) and spatial-offset
  (``+/-2 um``, ``+/-4 um``) feature stability checks on deterministic synthetic tiles.
- Cost-bounded, authorization-ready cross-TMA GPU benchmark specification documenting real-weight,
  license, hardware, and compute dependencies (zero downloads, zero GPU jobs, zero license acceptance).
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from phase2.production.features.extractor import (
    INPUT_TILE_PX,
    MODEL_INPUT_PX,
    NATIVE_FOV_UM,
    NATIVE_UM_PER_PX,
    RESIZE_EFFECTIVE_UM_PER_PX,
    FrozenEncoderProtocol,
    preprocess_tiles,
)

# Verified local & reference measurements from phase2/validity/encoder/encoder-s01/REPORT.md
# and phase2/runs/b1-s01/evidence.json (no real donor/sample IDs).
MIDNIGHT_LOCAL_BYTES = 259_911_680
MIDNIGHT_EXPECTED_BYTES = 4_546_005_432
B1_TOTAL_TILES = 56_707
B1_PRIMARY_IPF_CTRL_TILES = 28_517
B1_TMA_TILES = {
    "TMA1": 13_076,
    "TMA2": 6_204,
    "TMA3": 22_636,
    "TMA4": 14_791,
}


@dataclass(frozen=True)
class MultiScaleWindowSpec:
    """Physical FOV window specification centered on a target 54.4 um RNA tile."""

    label: str
    fov_um: float
    native_crop_px: int
    model_px: int = MODEL_INPUT_PX

    @property
    def effective_um_per_px(self) -> float:
        return self.fov_um / self.model_px

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["effective_um_per_px"] = self.effective_um_per_px
        return d


DEFAULT_MULTISCALE_SPECS = (
    MultiScaleWindowSpec(label="target_54p4um", fov_um=54.4, native_crop_px=256),
    MultiScaleWindowSpec(label="context_108p8um", fov_um=108.8, native_crop_px=512),
)

DEFAULT_SPATIAL_OFFSETS_UM = (
    (0.0, 0.0),
    (2.0, 0.0),
    (-2.0, 0.0),
    (0.0, 2.0),
    (0.0, -2.0),
    (4.0, 0.0),
    (-4.0, 0.0),
    (0.0, 4.0),
    (0.0, -4.0),
)


def _extract_centered_window_256(
    context_tile: np.ndarray,
    *,
    crop_px: int,
    dx_um: float = 0.0,
    dy_um: float = 0.0,
    native_um_per_px: float = NATIVE_UM_PER_PX,
) -> np.ndarray:
    """Extract a shifted square window of size ``crop_px`` and downsample deterministically to 256px."""
    h, w, c = context_tile.shape
    if crop_px > h or crop_px > w:
        raise ValueError(f"context tile shape {(h, w)} smaller than requested crop_px={crop_px}")
    shift_x = int(round(dx_um / native_um_per_px))
    shift_y = int(round(dy_um / native_um_per_px))

    cy, cx = h // 2 + shift_y, w // 2 + shift_x
    half = crop_px // 2
    y0 = max(0, min(h - crop_px, cy - half))
    x0 = max(0, min(w - crop_px, cx - half))
    window = context_tile[y0 : y0 + crop_px, x0 : x0 + crop_px, :]
    if crop_px == INPUT_TILE_PX:
        return window.copy()

    # Exact integer block average when crop_px is a multiple of 256; else nearest-grid sample.
    if crop_px % INPUT_TILE_PX == 0:
        f = crop_px // INPUT_TILE_PX
        return window.reshape(INPUT_TILE_PX, f, INPUT_TILE_PX, f, c).mean(axis=(1, 3)).astype(np.float32)
    idx = np.linspace(0, crop_px - 1, INPUT_TILE_PX).round().astype(np.intp)
    return window[idx][:, idx, :].astype(np.float32)


def _cosine_stability(base: np.ndarray, shifted: np.ndarray) -> dict[str, float]:
    a = np.asarray(base, dtype=np.float64)
    b = np.asarray(shifted, dtype=np.float64)
    na = np.linalg.norm(a, axis=1)
    nb = np.linalg.norm(b, axis=1)
    denom = na * nb
    cos = np.where(denom > 1e-12, np.sum(a * b, axis=1) / np.where(denom > 1e-12, denom, 1.0), 1.0)
    return {
        "mean_cosine": float(np.mean(cos)),
        "min_cosine": float(np.min(cos)),
        "max_abs_diff": float(np.max(np.abs(a - b))),
    }


def dry_run_multiscale_sensitivity(
    context_tiles: np.ndarray,
    encoder: FrozenEncoderProtocol,
    *,
    specs: Sequence[MultiScaleWindowSpec] = DEFAULT_MULTISCALE_SPECS,
    strategy: str = "fov_preserving_resize_224",
) -> dict[str, Any]:
    """Dry-run image-only feature stability across physical FOV scales (zero RNA accessed)."""
    ctx = np.asarray(context_tiles)
    if ctx.ndim != 4 or ctx.shape[3] != 3:
        raise ValueError(f"context_tiles must be 4D [N, H, W, 3], got {ctx.shape}")
    if ctx.dtype == np.uint8:
        ctx_f32 = ctx.astype(np.float32) / np.float32(255.0)
    else:
        ctx_f32 = ctx.astype(np.float32, copy=False)
    if not np.isfinite(ctx_f32).all():
        raise ValueError("context_tiles contains non-finite values")

    embeddings: dict[str, np.ndarray] = {}
    scale_records: list[dict[str, Any]] = []
    for sp in specs:
        win_batch = np.stack(
            [_extract_centered_window_256(ctx_f32[i], crop_px=sp.native_crop_px) for i in range(ctx_f32.shape[0])],
            axis=0,
        )
        prepped, _ = preprocess_tiles(win_batch, strategy=strategy)
        emb = encoder.encode_batch(prepped)
        embeddings[sp.label] = emb
        scale_records.append(sp.to_dict())

    ref_label = specs[0].label
    comparisons: dict[str, dict[str, float]] = {}
    for sp in specs[1:]:
        comparisons[f"{ref_label}_vs_{sp.label}"] = _cosine_stability(embeddings[ref_label], embeddings[sp.label])

    return {
        "dry_run": True,
        "uses_rna": False,
        "n_tiles": int(ctx_f32.shape[0]),
        "encoder_id": encoder.encoder_id,
        "preprocessing_strategy": strategy,
        "scales": scale_records,
        "comparisons": comparisons,
    }


def dry_run_spatial_offset_sensitivity(
    context_tiles: np.ndarray,
    encoder: FrozenEncoderProtocol,
    *,
    offsets_um: Sequence[tuple[float, float]] = DEFAULT_SPATIAL_OFFSETS_UM,
    strategy: str = "fov_preserving_resize_224",
) -> dict[str, Any]:
    """Dry-run image-only feature stability under +/-2 um and +/-4 um spatial shifts."""
    ctx = np.asarray(context_tiles)
    if ctx.ndim != 4 or ctx.shape[3] != 3:
        raise ValueError(f"context_tiles must be 4D [N, H, W, 3], got {ctx.shape}")
    if ctx.dtype == np.uint8:
        ctx_f32 = ctx.astype(np.float32) / np.float32(255.0)
    else:
        ctx_f32 = ctx.astype(np.float32, copy=False)
    if not np.isfinite(ctx_f32).all():
        raise ValueError("context_tiles contains non-finite values")

    base_batch = np.stack(
        [_extract_centered_window_256(ctx_f32[i], crop_px=INPUT_TILE_PX, dx_um=0.0, dy_um=0.0) for i in range(ctx_f32.shape[0])],
        axis=0,
    )
    base_prepped, _ = preprocess_tiles(base_batch, strategy=strategy)
    base_emb = encoder.encode_batch(base_prepped)

    results: list[dict[str, Any]] = []
    for dx, dy in offsets_um:
        shifted_batch = np.stack(
            [
                _extract_centered_window_256(ctx_f32[i], crop_px=INPUT_TILE_PX, dx_um=dx, dy_um=dy)
                for i in range(ctx_f32.shape[0])
            ],
            axis=0,
        )
        shifted_prepped, _ = preprocess_tiles(shifted_batch, strategy=strategy)
        shifted_emb = encoder.encode_batch(shifted_prepped)
        stats = _cosine_stability(base_emb, shifted_emb)
        results.append(
            {
                "dx_um": float(dx),
                "dy_um": float(dy),
                "radial_um": float(np.hypot(dx, dy)),
                **stats,
            }
        )

    return {
        "dry_run": True,
        "uses_rna": False,
        "n_tiles": int(ctx_f32.shape[0]),
        "encoder_id": encoder.encoder_id,
        "preprocessing_strategy": strategy,
        "offsets": results,
    }


def build_gpu_benchmark_spec() -> dict[str, Any]:
    """Return concrete, cost-bounded cross-TMA GPU benchmark specification for future user approval."""
    return {
        "schema": "s03.gpu_benchmark_spec.v1",
        "authorization_required": True,
        "executed": False,
        "uses_rna": False,
        "geometry": {
            "input_px": INPUT_TILE_PX,
            "model_px": MODEL_INPUT_PX,
            "native_um_per_px": NATIVE_UM_PER_PX,
            "primary_strategy": "fov_preserving_resize_224",
            "effective_um_per_px": RESIZE_EFFECTIVE_UM_PER_PX,
            "fov_um": NATIVE_FOV_UM,
            "forbidden_without_rna_recrop": "center_crop_224",
        },
        "candidate_encoders": [
            {
                "id": "Midnight-12k",
                "repo": "kaiko-ai/midnight",
                "revision_prefix": "adc6b156",
                "access": "ungated",
                "weight_license": "MIT",
                "documented_scale_um_per_px": [2.0, 1.0, 0.5, 0.25],
                "embed_dim": 3072,
                "expected_bytes": MIDNIGHT_EXPECTED_BYTES,
                "local_partial_bytes": MIDNIGHT_LOCAL_BYTES,
                "local_complete_pct": round(100.0 * MIDNIGHT_LOCAL_BYTES / MIDNIGHT_EXPECTED_BYTES, 2),
                "status": "provisional_primary_pending_user_approval",
            },
            {
                "id": "Phikon-v2",
                "repo": "owkin/phikon-v2",
                "revision_prefix": "2ae989a9",
                "access": "ungated",
                "weight_license": "Owkin non-commercial",
                "documented_scale_um_per_px": [0.5],
                "embed_dim": 1024,
                "expected_bytes": 1_210_000_000,
                "local_partial_bytes": 0,
                "local_complete_pct": 0.0,
                "status": "alternative_requires_license_acceptance",
            },
            {
                "id": "UNI2-h",
                "repo": "MahmoodLab/UNI2-h",
                "revision_prefix": "d517a8dd",
                "access": "gated_academic",
                "weight_license": "CC-BY-NC-ND 4.0",
                "documented_scale_um_per_px": [0.5],
                "embed_dim": 1536,
                "expected_bytes": 2_730_000_000,
                "local_partial_bytes": 0,
                "local_complete_pct": 0.0,
                "status": "alternative_requires_gated_access_and_license",
            },
        ],
        "cohort_scope": {
            "total_tiles_all_24": B1_TOTAL_TILES,
            "primary_tiles_ipf_control": B1_PRIMARY_IPF_CTRL_TILES,
            "tma_tile_counts": dict(B1_TMA_TILES),
            "pilot_cross_tma_tiles": 512,
            "pilot_tiles_per_tma": 128,
        },
        "storage_estimates_mb": {
            "all_56707_midnight_fp16_mb": round(B1_TOTAL_TILES * 3072 * 2 / (1024**2), 2),
            "all_56707_midnight_fp32_mb": round(B1_TOTAL_TILES * 3072 * 4 / (1024**2), 2),
            "primary_28517_midnight_fp16_mb": round(B1_PRIMARY_IPF_CTRL_TILES * 3072 * 2 / (1024**2), 2),
        },
        "compute_envelope": {
            "cpu_extrapolation_80t_all_hours": 7.62,
            "cpu_extrapolation_80t_primary_hours": 3.83,
            "gpu_target_hardware": "1x A100 40GB/80GB (or equivalent)",
            "gpu_budget_cap_minutes_pilot": 10,
            "gpu_budget_cap_minutes_full": 30,
            "gpu_runtime_note": "unmeasured assumption; pilot required before full extraction",
        },
        "verification_gates_before_full_extraction": [
            "full_checkpoint_sha256_match",
            "two_pass_reproducibility_check",
            "batch_size_invariance_4_vs_32",
            "non_finite_and_feature_collapse_check",
            "image_only_multiscale_54p4_vs_108p8um_check",
            "image_only_spatial_offset_pm2_pm4um_check",
            "donor_disjoint_slide_probe_and_residual_protocol_ready",
        ],
    }
