"""Zero-weight classical H&E stain/nuclei proxy estimator and checkpoint inspection helper (s04).

Uses only NumPy and SciPy (``scipy.ndimage``) — zero external model weights, zero license
risk, strictly image-only, deterministic on CPU.
"""
from __future__ import annotations

from collections.abc import Sequence
import importlib.util
from pathlib import Path
from typing import Any

import numpy as np
from scipy import ndimage

from phase2.production.composition.interface import (
    CompositionEstimate,
    _validate_rgb_batch,
    _validate_row_ids,
)
from phase2.production.types import sha256_hex, sha256_json

# Ruifrok & Johnston (2001) normalized optical density vectors for H&E + residual channel.
_RUIFROK_HE_BASIS = np.array(
    [
        [0.650, 0.704, 0.286],  # Hematoxylin
        [0.072, 0.990, 0.105],  # Eosin
        [0.268, 0.570, 0.776],  # Residual / DAB-orthogonal vector
    ],
    dtype=np.float64,
)
_RUIFROK_HE_BASIS /= np.linalg.norm(_RUIFROK_HE_BASIS, axis=1, keepdims=True)
_RUIFROK_HE_INV = np.linalg.inv(_RUIFROK_HE_BASIS)

RUIFROK_FEATURE_NAMES: tuple[str, ...] = (
    "tissue_fraction",
    "hematoxylin_od_q50",
    "hematoxylin_od_q90",
    "eosin_od_q50",
    "nuclei_count",
    "nuclei_density_per_mm2",
    "nuclear_area_fraction",
    "nuclear_mean_area_um2",
    "nuclear_mean_eccentricity",
)


def ruifrok_he_deconvolution(rgb_patch: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deconvolve an ``(H, W, 3)`` RGB patch into ``(hematoxylin, eosin, total_od)`` maps."""
    od = -np.log10(np.clip(rgb_patch, 0.0, 255.0) / 256.0 + (1.0 / 256.0))
    # Map shape (H, W, 3) -> (H*W, 3) @ inv -> (H, W, 3)
    conc = np.reshape(od, (-1, 3)) @ _RUIFROK_HE_INV
    conc = np.reshape(conc, od.shape)
    hematoxylin = np.maximum(conc[:, :, 0], 0.0)
    eosin = np.maximum(conc[:, :, 1], 0.0)
    total_od = np.linalg.norm(od, axis=2)
    return hematoxylin, eosin, total_od


def _otsu_threshold(values: np.ndarray, n_bins: int = 128) -> float:
    """Compute a deterministic Otsu threshold on a 1D non-negative array."""
    flat = values[np.isfinite(values)]
    if flat.size == 0:
        return 0.0
    v_min = float(np.min(flat))
    v_max = float(np.max(flat))
    if v_max <= v_min + 1e-12:
        return v_max
    hist, bin_edges = np.histogram(flat, bins=n_bins, range=(v_min, v_max))
    hist = hist.astype(np.float64)
    centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    weight1 = np.cumsum(hist)
    weight2 = np.cumsum(hist[::-1])[::-1]
    mean1 = np.cumsum(hist * centers) / np.maximum(weight1, 1e-12)
    mean2 = (np.cumsum((hist * centers)[::-1]) / np.maximum(weight2[::-1], 1e-12))[::-1]
    between = weight1[:-1] * weight2[1:] * (mean1[:-1] - mean2[1:]) ** 2
    idx = int(np.argmax(between))
    return float(centers[idx])


def _component_eccentricity(ys: np.ndarray, xs: np.ndarray) -> float:
    """Compute 2D second-moment eccentricity proxy in ``[0.0, 1.0]`` for a binary object."""
    if ys.size < 3:
        return 0.0
    dy = ys.astype(np.float64) - float(np.mean(ys))
    dx = xs.astype(np.float64) - float(np.mean(xs))
    cov_yy = float(np.mean(dy * dy))
    cov_xx = float(np.mean(dx * dx))
    cov_xy = float(np.mean(dx * dy))
    tr = cov_xx + cov_yy
    diff = cov_xx - cov_yy
    disc = float(np.sqrt(max(0.0, diff * diff + 4.0 * cov_xy * cov_xy)))
    lam1 = 0.5 * (tr + disc)
    lam2 = max(0.0, 0.5 * (tr - disc))
    if lam1 <= 1e-12:
        return 0.0
    return float(np.clip(np.sqrt(max(0.0, 1.0 - lam2 / lam1)), 0.0, 1.0))


class RuifrokStainNucleiEstimator:
    """Deterministic zero-weight H&E stain deconvolution + morphological nuclei proxy.

    Produces tier ``nuclear_morphology`` features (tissue fraction, stain OD quantiles,
    nuclei density, nuclear area fraction, mean nuclear area, and mean eccentricity).
    Strictly below ``broad_predicted_cell_categories`` and
    ``validated_cell_type_composition``.
    """

    def __init__(
        self,
        *,
        estimator_id: str = "ruifrok_he_nuclei_proxy_v1",
        tissue_od_threshold: float = 0.12,
        nuclei_min_od: float = 0.28,
        smooth_sigma_px: float = 1.0,
        min_nucleus_area_um2: float = 4.0,
        max_nucleus_area_um2: float = 400.0,
    ) -> None:
        if tissue_od_threshold < 0.0 or nuclei_min_od < 0.0 or smooth_sigma_px < 0.0:
            raise ValueError("thresholds and smooth_sigma_px must be nonnegative")
        if min_nucleus_area_um2 <= 0.0 or max_nucleus_area_um2 <= min_nucleus_area_um2:
            raise ValueError("require 0 < min_nucleus_area_um2 < max_nucleus_area_um2")
        self.estimator_id = estimator_id
        self.tier = "nuclear_morphology"
        self.is_synthetic = False
        self.license_status = "permissive_internal_zero_weights"
        self.tissue_od_threshold = float(tissue_od_threshold)
        self.nuclei_min_od = float(nuclei_min_od)
        self.smooth_sigma_px = float(smooth_sigma_px)
        self.min_nucleus_area_um2 = float(min_nucleus_area_um2)
        self.max_nucleus_area_um2 = float(max_nucleus_area_um2)

    def _extract_one(self, patch_rgb: np.ndarray, mpp_um_per_px: float) -> np.ndarray:
        h_px, w_px, _ = patch_rgb.shape
        px_area_um2 = float(mpp_um_per_px) ** 2
        patch_area_mm2 = (h_px * w_px * px_area_um2) / 1e6
        min_area_px = max(3, int(np.floor(self.min_nucleus_area_um2 / px_area_um2)))
        max_area_px = max(min_area_px + 1, int(np.ceil(self.max_nucleus_area_um2 / px_area_um2)))

        hema, eosin, total_od = ruifrok_he_deconvolution(patch_rgb)
        tissue_mask = total_od >= self.tissue_od_threshold
        tissue_fraction = float(np.mean(tissue_mask))

        h_q50 = float(np.quantile(hema, 0.50))
        h_q90 = float(np.quantile(hema, 0.90))
        e_q50 = float(np.quantile(eosin, 0.50))

        if tissue_fraction <= 0.0:
            return np.array(
                [0.0, h_q50, h_q90, e_q50, 0.0, 0.0, 0.0, 0.0, 0.0],
                dtype=np.float64,
            )

        hema_smooth = (
            ndimage.gaussian_filter(hema, sigma=self.smooth_sigma_px)
            if self.smooth_sigma_px > 0.0
            else hema
        )
        tissue_hema = hema_smooth[tissue_mask]
        otsu_thr = _otsu_threshold(tissue_hema)
        thr = max(self.nuclei_min_od, otsu_thr)
        raw_mask = (hema_smooth >= thr) & tissue_mask

        # Clean single-pixel noise deterministically.
        cleaned_mask = ndimage.binary_opening(raw_mask, structure=np.ones((3, 3), dtype=bool))
        labels, n_labels = ndimage.label(cleaned_mask)

        kept_areas_px: list[int] = []
        kept_ecc: list[float] = []
        if n_labels > 0:
            slices = ndimage.find_objects(labels)
            for idx, sl in enumerate(slices, start=1):
                if sl is None:
                    continue
                sub = labels[sl] == idx
                area_px = int(np.count_nonzero(sub))
                if min_area_px <= area_px <= max_area_px:
                    ys, xs = np.nonzero(sub)
                    kept_areas_px.append(area_px)
                    kept_ecc.append(_component_eccentricity(ys, xs))

        n_nuclei = len(kept_areas_px)
        nuclei_density = float(n_nuclei) / patch_area_mm2
        total_nuc_px = int(sum(kept_areas_px))
        nuc_area_frac = float(total_nuc_px) / float(h_px * w_px)
        mean_area_um2 = (float(total_nuc_px) / float(n_nuclei)) * px_area_um2 if n_nuclei > 0 else 0.0
        mean_ecc = float(np.mean(kept_ecc)) if n_nuclei > 0 else 0.0

        return np.array(
            [
                tissue_fraction,
                h_q50,
                h_q90,
                e_q50,
                float(n_nuclei),
                nuclei_density,
                nuc_area_frac,
                mean_area_um2,
                mean_ecc,
            ],
            dtype=np.float64,
        )

    def estimate(
        self,
        images: np.ndarray,
        row_ids: Sequence[str],
        *,
        mpp_um_per_px: float = 0.2125,
    ) -> CompositionEstimate:
        if not np.isfinite(mpp_um_per_px) or float(mpp_um_per_px) <= 0.0:
            raise ValueError("mpp_um_per_px must be positive and finite")
        batch = _validate_rgb_batch(images)
        rids = _validate_row_ids(row_ids, batch.shape[0])

        rows = [self._extract_one(batch[i], float(mpp_um_per_px)) for i in range(batch.shape[0])]
        mat = np.vstack(rows)

        prov = sha256_json(
            {
                "estimator_id": self.estimator_id,
                "tier": self.tier,
                "is_synthetic": False,
                "mpp_um_per_px": float(mpp_um_per_px),
                "tissue_od_threshold": self.tissue_od_threshold,
                "nuclei_min_od": self.nuclei_min_od,
                "smooth_sigma_px": self.smooth_sigma_px,
                "min_nucleus_area_um2": self.min_nucleus_area_um2,
                "max_nucleus_area_um2": self.max_nucleus_area_um2,
                "feature_names": list(RUIFROK_FEATURE_NAMES),
                "row_ids": list(rids),
                "input_digest": sha256_hex(np.ascontiguousarray(batch, dtype="<f8").tobytes()),
            }
        )
        return CompositionEstimate(
            features=mat,
            feature_names=RUIFROK_FEATURE_NAMES,
            row_ids=rids,
            tier=self.tier,
            estimator_id=self.estimator_id,
            is_synthetic=False,
            uses_rna=False,
            license_status=self.license_status,
            domain_shift_notes=(
                "Classical Ruifrok & Johnston H&E optical density proxy with zero pretrained weights. "
                "Sensitive to scanner stain calibration; provides tissue_fraction, nuclei_density, "
                "and nuclear_morphology ONLY (no cell-type classification)."
            ),
            provenance_sha256=prov,
        )


def inspect_local_cellvit_checkpoint(
    ckpt_path: str | Path,
    *,
    load_metadata: bool = False,
) -> dict[str, Any]:
    """Safely inspect a local CellViT checkpoint file and runtime dependency readiness.

    Never downloads weights, never installs packages, and never runs inference.
    """
    path = Path(ckpt_path)
    deps = {
        pkg: (importlib.util.find_spec(pkg) is not None)
        for pkg in ("torch", "torchvision", "timm", "einops", "cellvit", "cv2", "skimage")
    }
    report: dict[str, Any] = {
        "path": path.name,
        "exists": path.is_file(),
        "size_bytes": int(path.stat().st_size) if path.is_file() else 0,
        "runtime_dependencies": deps,
        "metadata_loaded": False,
        "checkpoint_metadata": {},
        "missing_for_bounded_pilot": [],
        "ready_in_current_env": False,
    }
    missing = [pkg for pkg in ("timm", "einops", "cellvit") if not deps[pkg]]
    if not path.is_file():
        missing.insert(0, "checkpoint_file")
    if not deps["torch"]:
        missing.insert(0, "torch")
    report["missing_for_bounded_pilot"] = missing

    if load_metadata and path.is_file() and deps["torch"]:
        import torch  # noqa: PLC0415

        try:
            ckpt = torch.load(path, map_location="cpu", weights_only=True, mmap=True)
            if isinstance(ckpt, dict):
                conf = ckpt.get("config", {}) if isinstance(ckpt.get("config"), dict) else {}
                sd = ckpt.get("model_state_dict")
                report["metadata_loaded"] = True
                report["checkpoint_metadata"] = {
                    "top_keys": sorted(str(k) for k in ckpt.keys()),
                    "arch": ckpt.get("arch"),
                    "backbone": conf.get("model.backbone"),
                    "num_nuclei_classes": conf.get("data.num_nuclei_classes"),
                    "num_tissue_classes": conf.get("data.num_tissue_classes"),
                    "n_state_dict_tensors": len(sd) if isinstance(sd, dict) else 0,
                    "load_mode": "weights_only=True,mmap=True",
                }
        except Exception as exc:  # noqa: BLE001
            report["checkpoint_metadata"] = {"load_error": f"{type(exc).__name__}: {exc}"}

    return report
