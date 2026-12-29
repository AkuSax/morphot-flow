"""Read-only HEST Visium Phase 3 cache loader for Phase 1 JEPA development (folds 0-2 ONLY).

Hard safety guards enforced at load time:
- Only loads sections from allowed development folds (default: {0, 1, 2}).
  Reserved holdout folds {3, 4} are refused unless explicitly unlocked in a future frozen lock.
- Automatically drops the 8 duplicate H5AD sections documented in V2 (`NCBI599`,
  `NCBI534`-`NCBI540`) so zero duplicate slides cross folds.
- Explicitly blocks sealed cohorts (`GSE335979`, `GSE268014`, `GSE250346`, `staging_f`).
- Computes physical micrometer coordinates (`coords_um`) directly from `spatial_px`
  via measured Visium 100 um nearest-neighbor pitch (with hexagonal array fallback).
"""

from __future__ import annotations

import io
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import torch
from scipy.spatial import cKDTree

try:
    from .train import SlideSample
except ImportError:
    from train import SlideSample


# 8 duplicate H5AD sections dropped in V2 source correction (PHASE4_PROTOCOL_V2.md §3).
DROPPED_DUPLICATE_IDS: Set[str] = {
    "NCBI599",
    "NCBI534",
    "NCBI535",
    "NCBI536",
    "NCBI537",
    "NCBI538",
    "NCBI539",
    "NCBI540",
}

ALLOWED_DEV_FOLDS: Set[int] = {0, 1, 2}

SEALED_TOKENS: Tuple[str, ...] = (
    "GSE335979",
    "GSE268014",
    "GSE250346",
    "staging_f",
    "phase2_lung_sealed",
)

DEFAULT_MANIFEST = (
    Path(__file__).resolve().parents[1] / "phase3_shootout" / "MANIFEST_V1.json"
)


def assert_unsealed_path(uri_or_path: str) -> None:
    """Refuse any path or URI referencing sealed cohorts."""
    low = str(uri_or_path).lower()
    for tok in SEALED_TOKENS:
        if tok.lower() in low:
            raise PermissionError(
                f"Blocked access to sealed cohort token '{tok}' in path: {uri_or_path}"
            )


def load_dev_manifest(
    manifest_path: Path | str = DEFAULT_MANIFEST,
    allowed_folds: Set[int] = ALLOWED_DEV_FOLDS,
) -> Dict:
    """Load MANIFEST_V1.json read-only, deduplicate, and filter strictly to dev folds."""
    path = Path(manifest_path)
    assert_unsealed_path(str(path))
    if not set(allowed_folds).issubset(ALLOWED_DEV_FOLDS):
        raise PermissionError(
            f"Refusing non-dev folds {sorted(set(allowed_folds) - ALLOWED_DEV_FOLDS)}. "
            "Folds 3-4 are reserved holdout."
        )
    with path.open("r", encoding="utf-8") as f:
        cfg = json.load(f)

    assert_unsealed_path(cfg.get("cache", ""))
    kept_rows = []
    for row in cfg["rows"]:
        sid = row["id"]
        if sid in DROPPED_DUPLICATE_IDS:
            continue
        if int(row["fold"]) not in allowed_folds:
            continue
        kept_rows.append(row)

    return {
        "cache": cfg["cache"],
        "panel": list(cfg["panel"]),
        "ensembl": dict(cfg.get("ensembl", {})),
        "rows": kept_rows,
        "allowed_folds": sorted(allowed_folds),
    }


def spatial_px_to_um(
    spatial_px: Optional[np.ndarray],
    array_row: Optional[np.ndarray] = None,
    array_col: Optional[np.ndarray] = None,
    visium_pitch_um: float = 100.0,
) -> np.ndarray:
    """Convert Visium spot pixel coordinates to physical micrometers (um).

    Uses median nearest-neighbor pixel spacing = 100 um (matching the repo's
    `mpp := 100 / measured_pitch_px` convention), falling back to the standard
    Visium hexagonal lattice from (array_row, array_col) if spatial_px is missing.
    """
    if spatial_px is not None:
        pts = np.asarray(spatial_px, dtype=np.float64)
        if pts.ndim == 2 and pts.shape[1] == 2 and np.isfinite(pts).all() and len(pts) >= 4:
            tree = cKDTree(pts)
            dists, _ = tree.query(pts, k=2)
            nn = dists[:, 1]
            pos = nn[nn > 1e-3]
            if len(pos) > 0:
                pitch_px = float(np.median(pos))
                mpp = visium_pitch_um / pitch_px
                return ((pts - pts.mean(axis=0, keepdims=True)) * mpp).astype(np.float32)

    if array_row is not None and array_col is not None:
        r = np.asarray(array_row, dtype=np.float64)
        c = np.asarray(array_col, dtype=np.float64)
        if np.isfinite(r).all() and np.isfinite(c).all():
            x_um = c * (0.5 * visium_pitch_um)
            y_um = r * (0.5 * np.sqrt(3.0) * visium_pitch_um)
            pts = np.column_stack([x_um, y_um])
            return (pts - pts.mean(axis=0, keepdims=True)).astype(np.float32)

    raise ValueError("Neither valid spatial_px nor (array_row, array_col) available")


def _resolve_panel_columns(
    var_names: Sequence[str],
    gene_ids: Optional[Sequence[str]],
    panel: Sequence[str],
    ensembl_cfg: Dict[str, str],
    sid: str,
) -> np.ndarray:
    """Match Phase 3's exact symbol / Ensembl panel alignment logic."""
    strip = lambda s: re.sub(r"^GRCh38_+", "", str(s))
    vn_clean = [strip(v) for v in var_names]
    vn_sym = {v: i for i, v in enumerate(vn_clean)}
    vn_ens = {v.split(".")[0]: i for i, v in enumerate(vn_clean)}

    gid_clean = [strip(v).split(".")[0] for v in gene_ids] if gene_ids is not None else None
    gid_map: Dict[str, int] = {}
    if gid_clean is not None:
        for i, g_id in enumerate(gid_clean):
            if g_id.startswith("ENSG"):
                gid_map.setdefault(g_id, i)

    cols_list = []
    for symbol in panel:
        ens = ensembl_cfg.get(symbol)
        idx_col = None
        if gid_clean is not None and ens is not None and ens in gid_map:
            idx_col = gid_map[ens]
        elif symbol in vn_sym:
            idx_col = vn_sym[symbol]
        elif ens is not None and ens in vn_ens:
            idx_col = vn_ens[ens]
        if idx_col is None:
            raise ValueError(f"Missing panel gene {symbol} ({ens}) in {sid}")
        cols_list.append(idx_col)
    return np.asarray(cols_list, dtype=np.int64)


def _make_fetcher(cache_root: str) -> Callable[[str, str], bytes]:
    """Return a `(sid, filename) -> bytes` reader for either local dir or GCS prefix.

    Matches Phase 3 HEST cache layout: `<cache_root>/sections/<sid>/<filename>`.
    """
    assert_unsealed_path(cache_root)
    if cache_root.startswith("gs://"):
        import gcsfs

        fs = gcsfs.GCSFileSystem()
        prefix = cache_root.rstrip("/")

        def fetch_gcs(sid: str, name: str) -> bytes:
            uri = f"{prefix}/sections/{sid}/{name}"
            assert_unsealed_path(uri)
            return fs.cat_file(uri)

        return fetch_gcs

    root_path = Path(cache_root)

    def fetch_local(sid: str, name: str) -> bytes:
        p = root_path / "sections" / sid / name
        if not p.is_file():
            p = root_path / sid / name
        assert_unsealed_path(str(p))
        return p.read_bytes()

    return fetch_local


def load_section_from_cache(
    fetch: Callable[[str, str], bytes],
    row: Dict,
    panel: Sequence[str],
    ensembl_cfg: Dict[str, str],
) -> SlideSample:
    """Load one unsealed HEST Visium section into a `SlideSample`."""
    import anndata

    sid = str(row["id"])
    if sid in DROPPED_DUPLICATE_IDS:
        raise ValueError(f"Refusing dropped V2 duplicate section: {sid}")
    if int(row["fold"]) not in ALLOWED_DEV_FOLDS:
        raise PermissionError(f"Refusing non-dev fold {row['fold']} for section {sid}")

    with np.load(io.BytesIO(fetch(sid, "features.npz"))) as f:
        x = np.asarray(f["uni2h"], dtype=np.float32)

    with np.load(io.BytesIO(fetch(sid, "units.npz"))) as f:
        st_idx = np.asarray(f["st_row_idx"], dtype=np.int64)
        totals = np.asarray(f["T_b"], dtype=np.float32)
        he_od = np.asarray(f["macenko_h_od"], dtype=np.float32)
        spatial_px = f["spatial_px"] if "spatial_px" in f else None
        array_row = f["array_row"] if "array_row" in f else None
        array_col = f["array_col"] if "array_col" in f else None

    coords_um = spatial_px_to_um(spatial_px, array_row, array_col)

    adata = anndata.read_h5ad(io.BytesIO(fetch(sid, f"{sid}.h5ad")))
    gene_ids = list(adata.var["gene_ids"]) if "gene_ids" in adata.var else None
    cols = _resolve_panel_columns(
        list(adata.var_names), gene_ids, panel, ensembl_cfg, sid
    )

    mat = adata.X[st_idx][:, cols]
    counts = (mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)).astype(np.float32)

    if len(x) != len(counts) or len(x) != len(coords_um):
        raise ValueError(f"Row count mismatch in {sid}: X={len(x)}, C={len(counts)}")

    # Keep spots with positive total RNA molecules (matches Phase 3 source convention).
    keep = (counts.sum(axis=1) > 0) & np.isfinite(x).all(axis=1) & np.isfinite(coords_um).all(axis=1)
    if int(keep.sum()) < 8:
        raise ValueError(f"Too few valid spots ({int(keep.sum())}) in {sid}")

    return SlideSample(
        slide_id=sid,
        study_id=str(row["component_id"]),
        x_img=torch.from_numpy(x[keep]),
        coords_um=torch.from_numpy(coords_um[keep]),
        counts=torch.from_numpy(counts[keep]),
        totals=torch.from_numpy(np.maximum(totals[keep], 1.0)),
        he_density=torch.from_numpy(he_od[keep]),
    )


def load_hest_dev_slides(
    manifest_path: Path | str = DEFAULT_MANIFEST,
    cache_override: Optional[str] = None,
    allowed_folds: Set[int] = ALLOWED_DEV_FOLDS,
    max_slides: Optional[int] = None,
    workers: int = 12,
) -> Tuple[List[SlideSample], Dict[str, int], List[str]]:
    """Load deduplicated unsealed HEST Visium dev slides (folds 0-2 only).

    Returns:
        slides: List of `SlideSample` objects.
        fold_map: `{slide_id: fold_int}` for outer CV evaluation.
        panel: Ordered list of gene symbols.
    """
    dev_cfg = load_dev_manifest(manifest_path=manifest_path, allowed_folds=allowed_folds)
    rows = dev_cfg["rows"]
    if max_slides is not None:
        rows = rows[: int(max_slides)]

    cache_root = cache_override or dev_cfg["cache"]
    fetch = _make_fetcher(cache_root)
    panel = dev_cfg["panel"]
    ensembl_cfg = dev_cfg["ensembl"]

    def _one(r: Dict) -> SlideSample:
        return load_section_from_cache(fetch, r, panel, ensembl_cfg)

    if workers <= 1:
        slides = [_one(r) for r in rows]
    else:
        with ThreadPoolExecutor(max_workers=int(workers)) as pool:
            slides = list(pool.map(_one, rows))

    fold_map = {str(r["id"]): int(r["fold"]) for r in rows}
    return slides, fold_map, panel
