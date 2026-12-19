"""Frozen feature extraction, tile geometry, resumable batching, and integrity checks (s03).

Implements Requirements 1–11 of ``features-s03`` strictly offline using NumPy and stdlib only:
- Explicit ``256x256x3`` tile validation at native ``0.2125 um/px`` (``54.4 um`` physical FOV).
- Distinct ``fov_preserving_resize_224`` (``0.24285714285714285 um/px``, ``54.4 um`` FOV) vs
  ``center_crop_224`` (``0.2125 um/px``, ``47.6 um`` FOV) preprocessing.
- ``DeterministicMockEncoder`` for reproducible offline validation without weights or GPUs.
- Exact ``row_id`` alignment, deterministic batching, and atomic crash-resumable chunked extraction.
- Integrity verification (missing/duplicated/reordered rows, corruption, non-finite, feature collapse).
- Provenance manifest generation and two-pass reproducibility diagnostics.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import tempfile
from typing import Any, Protocol

import numpy as np

from phase2.production.types import (
    sha256_hex,
    sha256_json,
    validate_1d_id_array,
    validate_nonempty_token,
)

INPUT_TILE_PX = 256
MODEL_INPUT_PX = 224
NATIVE_UM_PER_PX = 0.2125
NATIVE_FOV_UM = INPUT_TILE_PX * NATIVE_UM_PER_PX  # 54.4 um
RESIZE_EFFECTIVE_UM_PER_PX = NATIVE_FOV_UM / MODEL_INPUT_PX  # 0.24285714285714285 um/px
CROP_FOV_UM = MODEL_INPUT_PX * NATIVE_UM_PER_PX  # 47.6 um
CROP_AREA_RETAINED = (MODEL_INPUT_PX / INPUT_TILE_PX) ** 2  # 0.765625

PREPROCESSING_STRATEGIES = (
    "fov_preserving_resize_224",
    "center_crop_224",
)


@dataclass(frozen=True)
class TileGeometry:
    """Exact physical footprint and pixel-scale geometry for a preprocessing strategy."""

    strategy: str
    input_px: int
    model_px: int
    native_um_per_px: float
    effective_um_per_px: float
    fov_um: float
    area_retained_fraction: float
    area_discarded_fraction: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def describe_tile_geometry(strategy: str) -> TileGeometry:
    """Return exact physical FOV and pixel scale for an explicit preprocessing strategy."""
    if strategy == "fov_preserving_resize_224":
        return TileGeometry(
            strategy=strategy,
            input_px=INPUT_TILE_PX,
            model_px=MODEL_INPUT_PX,
            native_um_per_px=NATIVE_UM_PER_PX,
            effective_um_per_px=RESIZE_EFFECTIVE_UM_PER_PX,
            fov_um=NATIVE_FOV_UM,
            area_retained_fraction=1.0,
            area_discarded_fraction=0.0,
        )
    if strategy == "center_crop_224":
        return TileGeometry(
            strategy=strategy,
            input_px=INPUT_TILE_PX,
            model_px=MODEL_INPUT_PX,
            native_um_per_px=NATIVE_UM_PER_PX,
            effective_um_per_px=NATIVE_UM_PER_PX,
            fov_um=CROP_FOV_UM,
            area_retained_fraction=CROP_AREA_RETAINED,
            area_discarded_fraction=1.0 - CROP_AREA_RETAINED,
        )
    raise ValueError(
        f"unsupported preprocessing strategy: {strategy!r}; "
        f"expected one of {PREPROCESSING_STRATEGIES}"
    )


def validate_rgb_tiles(
    tiles: Any,
    *,
    expected_px: int = INPUT_TILE_PX,
    field_name: str = "tiles",
) -> np.ndarray:
    """Validate RGB tile array ``[N, H, W, 3]`` as ``uint8`` or finite ``[0, 1]`` float.

    Returns a normalized ``float32`` array in ``[0, 1]`` with shape ``[N, H, W, 3]``.
    """
    arr = np.asarray(tiles)
    if arr.ndim != 4:
        raise ValueError(f"{field_name} must be 4D [N, H, W, 3], got shape {arr.shape}")
    n, h, w, c = arr.shape
    if n == 0:
        raise ValueError(f"{field_name} must contain at least one tile")
    if h != expected_px or w != expected_px or c != 3:
        raise ValueError(
            f"{field_name} must have spatial shape ({expected_px}, {expected_px}, 3), "
            f"got ({h}, {w}, {c})"
        )
    if arr.dtype == np.uint8:
        return arr.astype(np.float32) / np.float32(255.0)
    if arr.dtype.kind == "f":
        out = arr.astype(np.float32, copy=False)
        if not np.isfinite(out).all():
            raise ValueError(f"{field_name} contains non-finite values")
        if np.any(out < 0.0) or np.any(out > 1.0):
            raise ValueError(f"{field_name} float values must lie in [0, 1]")
        return out
    raise ValueError(f"{field_name} must have dtype uint8 or float, got {arr.dtype}")


def _bilinear_resize_batch(tiles_f32: np.ndarray, out_px: int = MODEL_INPUT_PX) -> np.ndarray:
    """Deterministic vectorized bilinear resize ``[N, H, W, 3] -> [N, out_px, out_px, 3]``."""
    n, h, w, c = tiles_f32.shape
    # Align pixel centers so resize preserves the full physical FOV symmetrically.
    y_coords = (np.arange(out_px, dtype=np.float64) + 0.5) * (h / out_px) - 0.5
    x_coords = (np.arange(out_px, dtype=np.float64) + 0.5) * (w / out_px) - 0.5
    y_coords = np.clip(y_coords, 0.0, h - 1.0)
    x_coords = np.clip(x_coords, 0.0, w - 1.0)

    y0 = np.floor(y_coords).astype(np.intp)
    x0 = np.floor(x_coords).astype(np.intp)
    y1 = np.minimum(y0 + 1, h - 1)
    x1 = np.minimum(x0 + 1, w - 1)

    wy = (y_coords - y0).astype(np.float32)[:, None, None]
    wx = (x_coords - x0).astype(np.float32)[None, :, None]

    out = np.empty((n, out_px, out_px, c), dtype=np.float32)
    for i in range(n):
        img = tiles_f32[i]
        top = (1.0 - wx) * img[y0][:, x0] + wx * img[y0][:, x1]
        bot = (1.0 - wx) * img[y1][:, x0] + wx * img[y1][:, x1]
        out[i] = (1.0 - wy) * top + wy * bot
    return np.clip(out, 0.0, 1.0)


def preprocess_tiles(
    tiles: Any,
    strategy: str,
    *,
    normalize_mean: Sequence[float] = (0.5, 0.5, 0.5),
    normalize_std: Sequence[float] = (0.5, 0.5, 0.5),
) -> tuple[np.ndarray, TileGeometry]:
    """Validate and preprocess ``256x256x3`` tiles into ``224x224x3`` using an explicit strategy.

    Returns ``(processed_tiles_float32, TileGeometry)``.
    """
    geom = describe_tile_geometry(strategy)
    norm_tiles = validate_rgb_tiles(tiles, expected_px=geom.input_px)

    if strategy == "fov_preserving_resize_224":
        spatial = _bilinear_resize_batch(norm_tiles, out_px=geom.model_px)
    else:
        margin = (geom.input_px - geom.model_px) // 2
        spatial = norm_tiles[
            :, margin : margin + geom.model_px, margin : margin + geom.model_px, :
        ].copy()

    mean = np.asarray(normalize_mean, dtype=np.float32)
    std = np.asarray(normalize_std, dtype=np.float32)
    if mean.shape != (3,) or std.shape != (3,) or np.any(std <= 0) or not np.isfinite(std).all():
        raise ValueError("normalize_mean and normalize_std must be finite 3-vectors with std > 0")
    normalized = (spatial - mean[None, None, None, :]) / std[None, None, None, :]
    return normalized.astype(np.float32, copy=False), geom


class FrozenEncoderProtocol(Protocol):
    """Protocol implemented by deterministic mock and future real frozen pathology encoders."""

    encoder_id: str
    checkpoint_sha256: str
    embed_dim: int

    def encode_batch(self, preprocessed_tiles: np.ndarray) -> np.ndarray: ...


class DeterministicMockEncoder:
    """Offline deterministic encoder producing stable synthetic embeddings per tile.

    Maps each ``224x224x3`` tile independently via fixed multi-band spatial pooling
    followed by a seeded orthogonal-like projection so outputs are strictly batch-size
    invariant and reproducible across runs without model weights or GPU.
    """

    def __init__(
        self,
        embed_dim: int = 32,
        *,
        seed: int = 20261219,
        encoder_id: str = "deterministic-mock-224-v1",
    ) -> None:
        if embed_dim <= 0:
            raise ValueError("embed_dim must be positive")
        validate_nonempty_token(encoder_id, "encoder_id")
        self.encoder_id = encoder_id
        self.embed_dim = int(embed_dim)
        self.seed = int(seed)

        # Build a deterministic 4x4 grid x 3 channels x (mean, std) = 96-dim descriptor.
        self._grid = 4
        raw_dim = self._grid * self._grid * 3 * 2
        rng = np.random.default_rng(self.seed)
        proj = rng.normal(0.0, 1.0 / np.sqrt(raw_dim), size=(raw_dim, self.embed_dim))
        self._proj = proj.astype(np.float64)
        self.checkpoint_sha256 = sha256_json(
            {
                "encoder_id": self.encoder_id,
                "embed_dim": self.embed_dim,
                "seed": self.seed,
                "proj_sha256": sha256_hex(self._proj.tobytes()),
            }
        )

    def _tile_descriptor(self, tile: np.ndarray) -> np.ndarray:
        # tile: [224, 224, 3]
        h, w, _ = tile.shape
        g = self._grid
        blocks = tile.reshape(g, h // g, g, w // g, 3)
        means = blocks.mean(axis=(1, 3)).reshape(-1)
        stds = blocks.std(axis=(1, 3)).reshape(-1)
        return np.concatenate([means, stds], axis=0).astype(np.float64, copy=False)

    def encode_batch(self, preprocessed_tiles: np.ndarray) -> np.ndarray:
        arr = np.asarray(preprocessed_tiles)
        if arr.ndim != 4 or arr.shape[1:] != (MODEL_INPUT_PX, MODEL_INPUT_PX, 3):
            raise ValueError(
                f"expected preprocessed batch shape [B, {MODEL_INPUT_PX}, {MODEL_INPUT_PX}, 3], "
                f"got {arr.shape}"
            )
        if not np.isfinite(arr).all():
            raise ValueError("preprocessed_tiles contains non-finite values")
        feats = np.empty((arr.shape[0], self.embed_dim), dtype=np.float32)
        for i in range(arr.shape[0]):
            desc = self._tile_descriptor(arr[i])
            feats[i] = (desc @ self._proj).astype(np.float32)
        return feats


@dataclass(frozen=True)
class ExtractionManifest:
    """Complete provenance manifest for a frozen feature extraction run."""

    encoder_id: str
    checkpoint_sha256: str
    preprocessing_strategy: str
    input_px: int
    model_px: int
    native_um_per_px: float
    effective_um_per_px: float
    fov_um: float
    precision: str
    batch_size: int
    n_tiles: int
    embed_dim: int
    row_id_sha256: str
    embeddings_sha256: str
    config_sha256: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _atomic_write_bytes(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.tmp.")
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _atomic_write_json(path: Path, obj: Mapping[str, Any]) -> None:
    _atomic_write_bytes(path, (json.dumps(obj, indent=2, sort_keys=True) + "\n").encode("utf-8"))


def _atomic_write_npy(path: Path, arr: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.tmp.")
    try:
        with os.fdopen(fd, "wb") as fh:
            np.save(fh, arr, allow_pickle=False)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def extract_features_resumable(
    tiles: Any,
    row_ids: Sequence[str] | np.ndarray,
    encoder: FrozenEncoderProtocol,
    out_dir: str | Path,
    *,
    strategy: str = "fov_preserving_resize_224",
    batch_size: int = 8,
    precision: str = "float32",
    max_chunks_this_call: int | None = None,
) -> tuple[np.ndarray, np.ndarray, ExtractionManifest | None]:
    """Extract frozen features in deterministic atomic chunks with crash-safe resume.

    If ``max_chunks_this_call`` is set and remaining chunks exist, returns
    ``(partial_features, partial_row_ids, None)`` so the caller can resume by calling
    again with the same ``out_dir`` and configuration. Once complete, writes and returns
    the assembled ``(features, row_ids, manifest)``.
    """
    if batch_size <= 0:
        raise ValueError("batch_size must be positive")
    if precision not in ("float32", "float16"):
        raise ValueError(f"unsupported precision: {precision!r}")
    dtype = np.float32 if precision == "float32" else np.float16
    if max_chunks_this_call is not None and max_chunks_this_call <= 0:
        raise ValueError("max_chunks_this_call must be positive when provided")

    validated_tiles = validate_rgb_tiles(tiles, expected_px=INPUT_TILE_PX)
    rids = validate_1d_id_array(row_ids, "row_id", n_rows=validated_tiles.shape[0], unique=True)
    geom = describe_tile_geometry(strategy)

    n_tiles = len(rids)
    n_chunks = (n_tiles + batch_size - 1) // batch_size
    row_id_digest = sha256_json(rids.tolist())
    config_payload = {
        "encoder_id": encoder.encoder_id,
        "checkpoint_sha256": encoder.checkpoint_sha256,
        "embed_dim": int(encoder.embed_dim),
        "preprocessing_strategy": geom.strategy,
        "input_px": geom.input_px,
        "model_px": geom.model_px,
        "native_um_per_px": geom.native_um_per_px,
        "effective_um_per_px": geom.effective_um_per_px,
        "fov_um": geom.fov_um,
        "precision": precision,
        "batch_size": int(batch_size),
        "n_tiles": int(n_tiles),
        "row_id_sha256": row_id_digest,
    }
    config_digest = sha256_json(config_payload)

    out_path = Path(out_dir)
    chunks_dir = out_path / "chunks"
    meta_path = out_path / "run_config.json"

    if meta_path.is_file():
        existing_cfg = json.loads(meta_path.read_text(encoding="utf-8"))
        if existing_cfg.get("config_sha256") != config_digest:
            raise ValueError(
                "resumed out_dir config mismatch: existing run_config.json does not match "
                "requested encoder/strategy/batch_size/row_ids"
            )
    else:
        chunks_dir.mkdir(parents=True, exist_ok=True)
        _atomic_write_json(meta_path, {**config_payload, "config_sha256": config_digest})

    processed_this_call = 0
    for c_idx in range(n_chunks):
        chunk_feat_path = chunks_dir / f"chunk_{c_idx:05d}.npy"
        chunk_meta_path = chunks_dir / f"chunk_{c_idx:05d}.json"
        start = c_idx * batch_size
        end = min(start + batch_size, n_tiles)
        expected_rids = rids[start:end].tolist()

        if chunk_feat_path.is_file() and chunk_meta_path.is_file():
            meta = json.loads(chunk_meta_path.read_text(encoding="utf-8"))
            if meta.get("row_ids") != expected_rids:
                raise ValueError(f"chunk {c_idx} row_id mismatch on resume")
            arr = np.load(chunk_feat_path, allow_pickle=False)
            if sha256_hex(arr.tobytes()) != meta.get("embeddings_sha256"):
                raise ValueError(f"chunk {c_idx} payload checksum mismatch on resume")
            continue

        if max_chunks_this_call is not None and processed_this_call >= max_chunks_this_call:
            break

        prepped, _ = preprocess_tiles(validated_tiles[start:end], strategy=strategy)
        batch_feats = np.asarray(encoder.encode_batch(prepped), dtype=dtype)
        if batch_feats.shape != (end - start, encoder.embed_dim):
            raise ValueError(
                f"encoder returned shape {batch_feats.shape}, expected {(end - start, encoder.embed_dim)}"
            )
        if not np.isfinite(batch_feats).all():
            raise ValueError(f"encoder produced non-finite values in chunk {c_idx}")

        _atomic_write_npy(chunk_feat_path, batch_feats)
        _atomic_write_json(
            chunk_meta_path,
            {
                "chunk_index": c_idx,
                "start": start,
                "end": end,
                "row_ids": expected_rids,
                "embeddings_sha256": sha256_hex(batch_feats.tobytes()),
            },
        )
        processed_this_call += 1

    # Assemble available chunks in strict index order.
    assembled_feats: list[np.ndarray] = []
    assembled_rids: list[str] = []
    complete = True
    for c_idx in range(n_chunks):
        chunk_feat_path = chunks_dir / f"chunk_{c_idx:05d}.npy"
        chunk_meta_path = chunks_dir / f"chunk_{c_idx:05d}.json"
        if not (chunk_feat_path.is_file() and chunk_meta_path.is_file()):
            complete = False
            continue
        meta = json.loads(chunk_meta_path.read_text(encoding="utf-8"))
        arr = np.load(chunk_feat_path, allow_pickle=False)
        assembled_feats.append(arr)
        assembled_rids.extend(meta["row_ids"])

    if not assembled_feats:
        empty = np.empty((0, encoder.embed_dim), dtype=dtype)
        return empty, np.asarray([], dtype=str), None

    features_out = np.concatenate(assembled_feats, axis=0)
    row_ids_out = np.asarray(assembled_rids, dtype=str)

    if not complete:
        return features_out, row_ids_out, None

    if row_ids_out.tolist() != rids.tolist():
        raise ValueError("assembled row_ids do not exactly match input row_ids order")

    emb_digest = sha256_hex(features_out.tobytes())
    manifest = ExtractionManifest(
        encoder_id=encoder.encoder_id,
        checkpoint_sha256=encoder.checkpoint_sha256,
        preprocessing_strategy=geom.strategy,
        input_px=geom.input_px,
        model_px=geom.model_px,
        native_um_per_px=geom.native_um_per_px,
        effective_um_per_px=geom.effective_um_per_px,
        fov_um=geom.fov_um,
        precision=precision,
        batch_size=int(batch_size),
        n_tiles=int(n_tiles),
        embed_dim=int(encoder.embed_dim),
        row_id_sha256=row_id_digest,
        embeddings_sha256=emb_digest,
        config_sha256=config_digest,
    )
    _atomic_write_npy(out_path / "features.npy", features_out)
    _atomic_write_json(out_path / "row_ids.json", {"row_ids": row_ids_out.tolist()})
    _atomic_write_json(out_path / "manifest.json", manifest.to_dict())
    return features_out, row_ids_out, manifest


def _effective_rank(centered: np.ndarray) -> float:
    """Compute Shannon-entropy effective rank of singular values."""
    if centered.shape[0] < 2 or centered.shape[1] < 1:
        return 0.0
    s = np.linalg.svd(centered, full_matrices=False, compute_uv=False)
    s_pos = s[s > 1e-12]
    if s_pos.size == 0:
        return 0.0
    p = (s_pos**2) / float(np.sum(s_pos**2))
    entropy = -float(np.sum(p * np.log(p)))
    return float(np.exp(entropy))


def verify_extracted_features(
    features: Any,
    row_ids: Sequence[str] | np.ndarray,
    expected_row_ids: Sequence[str] | np.ndarray,
    *,
    expected_dim: int | None = None,
    variance_floor: float = 1e-6,
    min_effective_rank: float = 2.0,
    max_mean_pairwise_cosine: float = 0.995,
    expected_sha256: str | None = None,
) -> dict[str, Any]:
    """Audit extracted embeddings for row-ID integrity, corruption, non-finite values, and collapse."""
    issues: list[str] = []

    exp_rids = [str(r) for r in np.asarray(expected_row_ids, dtype=object).tolist()]
    got_rids_arr = np.asarray(row_ids, dtype=object)
    if got_rids_arr.ndim != 1:
        return {
            "passed": False,
            "issues": ["row_ids_not_1d"],
            "n_expected": len(exp_rids),
            "n_actual": 0,
        }
    got_rids = [str(r) for r in got_rids_arr.tolist()]

    # Row-ID checks: missing, duplicated, extra, reordered.
    seen: set[str] = set()
    duplicates: list[str] = []
    for r in got_rids:
        if r in seen:
            duplicates.append(r)
        seen.add(r)
    missing = [r for r in exp_rids if r not in seen]
    exp_set = set(exp_rids)
    extra = [r for r in got_rids if r not in exp_set]
    if duplicates:
        issues.append("duplicate_row_ids")
    if missing:
        issues.append("missing_row_ids")
    if extra:
        issues.append("extra_row_ids")
    if not duplicates and not missing and not extra and got_rids != exp_rids:
        issues.append("reordered_row_ids")

    arr = np.asarray(features)
    if arr.ndim != 2 or arr.dtype.kind not in "f":
        issues.append("corrupted_array_shape_or_dtype")
        return {
            "passed": False,
            "issues": issues,
            "missing_count": len(missing),
            "duplicate_count": len(duplicates),
            "extra_count": len(extra),
        }

    if arr.shape[0] != len(got_rids):
        issues.append("truncated_or_mismatched_rows")
    if expected_dim is not None and arr.shape[1] != expected_dim:
        issues.append("wrong_embed_dim")

    if expected_sha256 is not None:
        actual_sha = sha256_hex(arr.tobytes())
        if actual_sha != expected_sha256:
            issues.append("checksum_mismatch")

    f64 = arr.astype(np.float64, copy=False)
    n_nonfinite = int(np.size(f64) - np.sum(np.isfinite(f64)))
    if n_nonfinite > 0:
        issues.append("non_finite_values")
        return {
            "passed": False,
            "issues": issues,
            "n_nonfinite": n_nonfinite,
            "missing_count": len(missing),
            "duplicate_count": len(duplicates),
            "extra_count": len(extra),
        }

    if f64.shape[0] == 0 or f64.shape[1] == 0:
        issues.append("empty_features")
        return {"passed": False, "issues": issues}

    per_dim_var = np.var(f64, axis=0)
    min_var = float(np.min(per_dim_var))
    median_var = float(np.median(per_dim_var))
    dead_dims = int(np.sum(per_dim_var < variance_floor))

    centered = f64 - np.mean(f64, axis=0, keepdims=True)
    eff_rank = _effective_rank(centered)

    # Mean pairwise cosine similarity on a deterministic subset (up to 256 rows).
    n_rows = f64.shape[0]
    if n_rows >= 2:
        step = max(1, n_rows // 256)
        sub = f64[::step][:256]
        norms = np.linalg.norm(sub, axis=1, keepdims=True)
        safe = np.where(norms > 1e-12, norms, 1.0)
        unit = sub / safe
        cos_mat = unit @ unit.T
        tri = np.triu_indices(sub.shape[0], k=1)
        mean_cos = float(np.mean(cos_mat[tri]))
    else:
        mean_cos = 0.0

    # Feature collapse conditions
    if median_var < variance_floor:
        issues.append("feature_collapse_variance")
    if n_rows >= 2 and eff_rank < min(min_effective_rank, float(min(n_rows - 1, f64.shape[1]))):
        issues.append("feature_collapse_rank")
    if n_rows >= 2 and mean_cos > max_mean_pairwise_cosine:
        issues.append("feature_collapse_cosine")

    return {
        "passed": len(issues) == 0,
        "issues": issues,
        "n_rows": int(f64.shape[0]),
        "embed_dim": int(f64.shape[1]),
        "n_nonfinite": n_nonfinite,
        "missing_count": len(missing),
        "duplicate_count": len(duplicates),
        "extra_count": len(extra),
        "min_dim_variance": min_var,
        "median_dim_variance": median_var,
        "dead_dims": dead_dims,
        "effective_rank": eff_rank,
        "mean_pairwise_cosine": mean_cos,
    }


def compare_extraction_reproducibility(
    features_a: Any,
    row_ids_a: Sequence[str] | np.ndarray,
    features_b: Any,
    row_ids_b: Sequence[str] | np.ndarray,
    *,
    atol: float = 1e-5,
    min_cosine_threshold: float = 0.99999,
) -> dict[str, Any]:
    """Compare two extraction passes for exact row-ID match, bitwise equality, and cosine stability."""
    rids_a = [str(r) for r in np.asarray(row_ids_a, dtype=object).tolist()]
    rids_b = [str(r) for r in np.asarray(row_ids_b, dtype=object).tolist()]
    row_id_exact = rids_a == rids_b

    a = np.asarray(features_a, dtype=np.float64)
    b = np.asarray(features_b, dtype=np.float64)
    if a.shape != b.shape or not row_id_exact:
        return {
            "passed": False,
            "row_id_exact": row_id_exact,
            "shape_match": a.shape == b.shape,
            "bitwise_identical": False,
            "max_abs_diff": float("inf"),
            "min_cosine_sim": -1.0,
        }

    raw_a = np.asarray(features_a)
    raw_b = np.asarray(features_b)
    bitwise = bool(raw_a.dtype == raw_b.dtype and np.array_equal(raw_a, raw_b))
    max_abs = float(np.max(np.abs(a - b)))

    norm_a = np.linalg.norm(a, axis=1)
    norm_b = np.linalg.norm(b, axis=1)
    denom = norm_a * norm_b
    cos = np.where(denom > 1e-12, np.sum(a * b, axis=1) / np.where(denom > 1e-12, denom, 1.0), 1.0)
    min_cos = float(np.min(cos))

    passed = bool(row_id_exact and max_abs <= atol and min_cos >= min_cosine_threshold)
    return {
        "passed": passed,
        "row_id_exact": row_id_exact,
        "shape_match": True,
        "bitwise_identical": bitwise,
        "max_abs_diff": max_abs,
        "min_cosine_sim": min_cos,
    }
