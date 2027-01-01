"""JEPA-Zero-STP v3 on Official STP-Bench (`ncche/xenium` lung, 16 dev slides, 302 genes, 5 folds).

Equal-playing-field head-to-head against official upstream STP-Bench reproductions
(`LinearProb 0.4979`, `Path2Space 0.5297`, `DeepSpot 0.5422`, `TRIPLEX 0.5562` median PCC):
- Uses the EXACT pinned official splits (`ids.csv`, SHA-256 verified) and 302-gene list
  (`genes.json`, SHA-256 verified) from STP-Bench commit `a8b4097`.
- Uses the EXACT precomputed `UNI2-h` multi-scale features already cached in GCS
  (`global (N, 1536)`, `target (N, 9, 1536)`, `neighbor (N, 25, 1536)` + `mask_tb`, `coords`).
- Uses the EXACT official validation-slide epoch selection (`val_ids`) and exact `score.py`
  Pearson evaluation (`genewise_302_median`, `genewise_302_count_ge_0.7`, `test_hmhvg_200_mean`,
  `test_all_302_mean`), PLUS identical density-shuffle & pure-composition audits on saved
  upstream `TRIPLEX`/`DeepSpot`/`Path2Space`/`LinearProb` predictions.

v3 upgrades over v2 (`F20261231-4571be`, which set #1 `id_lift=0.2679` vs `TRIPLEX 0.2605`
and beat `DeepSpot` on `hmhvg_200=0.5942`, while trailing `TRIPLEX` on `shuf_r` and raw median):
1. Explicit Spot Cellularity / Total-RNA Density Head (`density_head` + fold-slope-initialized
   per-gene `alpha_density`): extracts pre-LayerNorm embedding norms, intra-spot variance, and
   `mask_tb` tissue-coverage cues to predict spot total RNA density (`w_density=0.50`), closing
   the `-0.014` `shuf_r` gap without diluting gene-identity `id_lift`.
2. Full-Slide 64-Landmark Nystrom Global Attention + 2D sinusoidal physical coordinate encoding
   inside every Spatial Transformer block (`NystromMultiScaleSpatialBlock`, `O(N * M)`), giving
   every spot dynamic whole-slide context alongside `k=32` local k-NN attention.
3. True Masked Spatial JEPA (`jepa_sadl` mode): masks contiguous spatial discs (~35% of spots)
   with a learnable `jepa_mask_token` and predicts the masked spots' target RNA spatial latents
   (`z_rna`) purely from surrounding unmasked H&E context, with non-destructive `[h_img, z_hat_0]`
   readout wiring and lighter rank-preserving `lambda_jepa=0.15, lambda_S=0.05, lambda_D=0.02`.
4. Per-gene gated multi-scale fusion (`branch_gate_lin/net/tile`), rebalanced `STPCGLLoss`
   (`w_joint=2.0, w_within=1.0, w_corr=1.25, w_density=0.50, w_aux=0.35`), and leak-free
   validation selection by `0.5 * val_all_302 + 0.5 * val_median_302`.

Hard safety guards:
- Only permits the 16 `stp-ncche-xenium` development sample IDs (verified by `ids.csv` SHA-256).
- Refuses any held-out STP-Bench cohort (`visium`, `gbm`, `wustl`, `brca`, `pdac`, `rcc`) or
  sealed cohort token (`gse250346`, `partition_f`, `staging_f`).
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import math
import os
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

try:
    from .losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from .masking import SpatialGraph, build_knn_graph
    from .model import LocalSpatialAttentionBlock, Projector, SpatialPredictor
    from .zero_shot_baselines import _mean_gene_corr, _wrong_gene_shuffle_corr_fast
    from .zero_shot_model import GlobalSlideContext, MultiScaleSpatialBlock
except ImportError:
    from losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from masking import SpatialGraph, build_knn_graph
    from model import LocalSpatialAttentionBlock, Projector, SpatialPredictor
    from zero_shot_baselines import _mean_gene_corr, _wrong_gene_shuffle_corr_fast
    from zero_shot_model import GlobalSlideContext, MultiScaleSpatialBlock


OFFICIAL_IDS_SHA256 = "0a109ca6c8387fee4d95681896861d80954fb8ab4c04efc9b978189d26151794"
OFFICIAL_GENES_SHA256 = "5ff15d5dde6e75b2c577857bac56076f1bde9321b27fbb27d50aada2fc0a0406"
BLOCKED_TOKENS: Tuple[str, ...] = (
    "gse250346",
    "partition_f",
    "staging_f",
    "snu",
    "gbm",
    "wustl",
    "brca",
    "pdac",
    "rcc",
    "visium",
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_stp_dev_only(value: str) -> None:
    low = str(value).lower()
    for tok in BLOCKED_TOKENS:
        if tok in low:
            raise PermissionError(f"Blocked non-dev/sealed token '{tok}' in {value!r}")


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _atomic_write_json(path: Path, obj: Dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


def stp_pearson_per_gene(pred: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Exact STP-Bench `score.py::pearson` (per-gene Pearson, NaN for constant genes)."""
    a = np.asarray(pred, dtype=np.float64)
    b = np.asarray(target, dtype=np.float64)
    a = a - a.mean(axis=0, keepdims=True)
    b = b - b.mean(axis=0, keepdims=True)
    den = np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (a * b).sum(axis=0) / den, np.nan)


def evaluate_stp_slide(
    pred_log1p: np.ndarray,
    true_counts: np.ndarray,
    hmhvg_idx: np.ndarray,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Compute exact STP-Bench per-gene Pearson + density-shuffle & composition audit."""
    y_true = np.log1p(np.asarray(true_counts, dtype=np.float64))
    y_pred = np.asarray(pred_log1p, dtype=np.float64)
    r_gene = stp_pearson_per_gene(y_pred, y_true)
    shuf_r = _wrong_gene_shuffle_corr_fast(y_true, y_pred)

    c = np.maximum(np.asarray(true_counts, dtype=np.float64), 0.0)
    c_cp = np.log1p(1e4 * c / np.maximum(c.sum(axis=1, keepdims=True), 1.0))
    p_rates = np.maximum(np.expm1(np.clip(y_pred, 0.0, 20.0)), 1e-6)
    p_cp = np.log1p(1e4 * p_rates / np.maximum(p_rates.sum(axis=1, keepdims=True), 1e-6))
    panel_r = _mean_gene_corr(c_cp, p_cp)
    comp_shuf_r = _wrong_gene_shuffle_corr_fast(c_cp, p_cp)

    all_302 = float(np.nanmean(r_gene))
    return r_gene, {
        "hmhvg_200": float(np.nanmean(r_gene[hmhvg_idx])),
        "all_302": all_302,
        "shuf_r": float(shuf_r),
        "id_lift_raw": float(all_302 - shuf_r),
        "panel_r": float(panel_r),
        "comp_shuf_r": float(comp_shuf_r),
        "comp_id_lift": float(panel_r - comp_shuf_r),
        "nan_genes_302": int(np.isnan(r_gene).sum()),
    }


@dataclass
class STPSlideSample:
    """In-memory STP-Bench `ncche/xenium` slide with exact multi-scale UNI2-h features."""

    sample_id: str
    x_global: torch.Tensor     # (N, 1536) float16/float32
    x_target: torch.Tensor     # (N, 9, 1536) float16/float32
    x_neighbor: torch.Tensor   # (N, 25, 1536) float16/float32
    mask_tb: torch.Tensor      # (N, 25) float32/bool (1 = valid tissue tile)
    coords: torch.Tensor       # (N, 2) float32 normalized physical coordinates (um)
    counts: torch.Tensor       # (N, 302) float32 raw integer counts
    y_log1p: torch.Tensor      # (N, 302) float32 log1p(counts) (exact STP-Bench native target)
    barcodes: Tuple[str, ...] = ()
    graph: Optional[SpatialGraph] = None


def _read_h5_features(path: Path) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], Optional[np.ndarray]]:
    import h5py

    with h5py.File(path, "r") as f:
        key = "features" if "features" in f else "embeddings"
        feats = np.asarray(f[key][:])
        b_key = "barcodes" if "barcodes" in f else "barcode"
        raw_b = np.asarray(f[b_key][:]).reshape(-1)
        barcodes = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in raw_b])
        coords = np.asarray(f["coords"][:], dtype=np.float32) if "coords" in f else None
        mask_tb = np.asarray(f["mask_tb"][:], dtype=np.float32) if "mask_tb" in f else None
    return feats, barcodes, coords, mask_tb


def _coords_to_um(coords: np.ndarray, target_nn_um: float = 100.0) -> np.ndarray:
    """Scale pixel/grid spot coordinates to physical micrometers via median NN pitch."""
    from scipy.spatial import cKDTree

    pts = np.asarray(coords, dtype=np.float64)
    if len(pts) < 4:
        return pts.astype(np.float32)
    tree = cKDTree(pts)
    dists, _ = tree.query(pts, k=2)
    nn = dists[:, 1]
    med = float(np.median(nn[nn > 0])) if np.any(nn > 0) else 1.0
    return ((pts - pts.mean(axis=0, keepdims=True)) * (target_nn_um / max(med, 1e-6))).astype(np.float32)


def load_stp_ncche_xenium(
    data_dir: Path,
    meta_dir: Path,
    verify_official_hashes: bool = True,
) -> Tuple[Dict[str, STPSlideSample], List[Dict[str, str]], List[str], np.ndarray]:
    """Load all 16 official `stp-ncche-xenium` dev slides with strict SHA-256 & barcode checks."""
    import anndata as ad
    from scipy import sparse

    ids_path = Path(meta_dir) / "ids.csv"
    genes_path = Path(meta_dir) / "genes.json"
    if verify_official_hashes:
        got_ids = _sha256_file(ids_path)
        got_genes = _sha256_file(genes_path)
        if got_ids != OFFICIAL_IDS_SHA256:
            raise ValueError(f"ids.csv SHA-256 mismatch: {got_ids} != {OFFICIAL_IDS_SHA256}")
        if got_genes != OFFICIAL_GENES_SHA256:
            raise ValueError(f"genes.json SHA-256 mismatch: {got_genes} != {OFFICIAL_GENES_SHA256}")

    with ids_path.open("r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    gene_sets = json.loads(genes_path.read_text(encoding="utf-8"))["sets"]
    total_genes = list(gene_sets["total"]["genes"])
    hmhvg_genes = list(gene_sets["hmhvg_200"]["genes"])
    hmhvg_idx = np.array([total_genes.index(g) for g in hmhvg_genes], dtype=np.int64)

    slides: Dict[str, STPSlideSample] = {}
    for row in rows:
        sid = row["sample_id"]
        assert_stp_dev_only(sid)
        g_path = Path(data_dir) / "emb" / "global" / "features_uni_v2" / f"{sid}.h5"
        t_path = Path(data_dir) / "emb" / "target" / "features_uni_v2" / f"{sid}.h5"
        n_path = Path(data_dir) / "emb" / "neighbor" / "features_uni_v2" / f"{sid}.h5"
        st_path = Path(data_dir) / "st" / f"{sid}.h5ad"

        xg, bg, coords, _ = _read_h5_features(g_path)
        xt, bt, _, _ = _read_h5_features(t_path)
        xn, bn, _, mask_tb = _read_h5_features(n_path)

        if not (np.array_equal(bg, bt) and np.array_equal(bg, bn)):
            raise ValueError(f"{sid}: barcode order mismatch across global/target/neighbor H5 files")
        if coords is None:
            raise ValueError(f"{sid}: missing coords in global H5")
        if mask_tb is None:
            mask_tb = np.ones(xn.shape[:2], dtype=np.float32)

        adata = ad.read_h5ad(st_path)
        var_idx = {}
        for i, v in enumerate(adata.var_names):
            var_idx.setdefault(str(v), i)
        cols = np.array([var_idx[g] for g in total_genes], dtype=np.int64)
        obs_idx = {str(b): i for i, b in enumerate(adata.obs_names)}
        row_sel = np.array([obs_idx[str(b)] for b in bg], dtype=np.int64)
        mat = adata.X[row_sel][:, cols]
        counts = (mat.toarray() if sparse.issparse(mat) else np.asarray(mat)).astype(np.float32)
        if (counts < 0).any() or not np.allclose(counts, np.round(counts)):
            raise ValueError(f"{sid}: expected non-negative integer raw counts")

        slides[sid] = STPSlideSample(
            sample_id=sid,
            x_global=torch.from_numpy(xg.astype(np.float16)),
            x_target=torch.from_numpy(xt.astype(np.float16)),
            x_neighbor=torch.from_numpy(xn.astype(np.float16)),
            mask_tb=torch.from_numpy(mask_tb.astype(np.float32)),
            coords=torch.from_numpy(_coords_to_um(coords)),
            counts=torch.from_numpy(counts),
            y_log1p=torch.from_numpy(np.log1p(counts).astype(np.float32)),
            barcodes=tuple(str(b) for b in bg),
        )
    return slides, rows, total_genes, hmhvg_idx


@dataclass
class STPJEPAConfig:
    img_dim: int = 1536
    n_genes: int = 302
    d_model: int = 256
    d_proj: int = 256
    img_layers: int = 4
    rna_layers: int = 2
    pred_layers: int = 2
    n_heads: int = 8
    k_neighbors: int = 32
    max_radius_um: float = 700.0
    n_global_tokens: int = 16
    n_landmarks: int = 64
    n_target_tiles: int = 9
    n_neighbor_tiles: int = 25
    n_density_cues: int = 8
    head_width: int = 384
    dropout: float = 0.20
    lin_dropout: float = 0.25
    feat_jitter_std: float = 0.02
    stop_grad_target: bool = True


def _extract_density_cues(
    x_global: torch.Tensor,
    x_target: torch.Tensor,
    x_neighbor: torch.Tensor,
    mask_tb: torch.Tensor,
) -> torch.Tensor:
    """Extract 8 pre-LayerNorm physical/cellularity density cues per spot `(N, 8)`."""
    xg = x_global.float()
    xt = x_target.float()
    xn = x_neighbor.float()
    m = mask_tb.float()

    xt_mean = xt.mean(dim=1)
    m_sum = m.sum(dim=1, keepdim=True).clamp_min(1.0)
    xn_mean = (xn * m.unsqueeze(-1)).sum(dim=1) / m_sum

    norm_g = torch.log1p(torch.linalg.norm(xg, dim=-1, keepdim=True))
    norm_t = torch.log1p(torch.linalg.norm(xt_mean, dim=-1, keepdim=True))
    norm_n = torch.log1p(torch.linalg.norm(xn_mean, dim=-1, keepdim=True))
    t_var = torch.log1p(xt.var(dim=1, unbiased=False).mean(dim=-1, keepdim=True).clamp_min(0.0))

    m_all = m.mean(dim=1, keepdim=True)
    if m.shape[1] >= 10:
        m_inner = m[:, :9].mean(dim=1, keepdim=True)
        m_outer = m[:, 9:].mean(dim=1, keepdim=True)
    else:
        m_inner = m_all
        m_outer = m_all
    cos_gt = F.cosine_similarity(xg, xt_mean, dim=-1, eps=1e-6).unsqueeze(-1)
    return torch.cat([norm_g, norm_t, norm_n, t_var, m_all, m_inner, m_outer, cos_gt], dim=-1)


def sample_spatial_block_mask(
    coords_um: torch.Tensor,
    target_frac: float = 0.35,
    rng: Optional[np.random.Generator] = None,
) -> torch.Tensor:
    """Sample contiguous spatial disc masks (~35% of spots) for True Masked Spatial JEPA."""
    if rng is None:
        rng = np.random.default_rng()
    n = int(coords_um.shape[0])
    device = coords_um.device
    if n < 6:
        mask = torch.zeros(n, dtype=torch.bool, device=device)
        mask[0] = True
        return mask

    pts = coords_um.detach().cpu().numpy().astype(np.float64)
    span = np.maximum(pts.max(axis=0) - pts.min(axis=0), 100.0)
    diag = float(np.linalg.norm(span))
    min_r = max(120.0, 0.04 * diag)
    max_r = max(280.0, 0.14 * diag)

    masked = np.zeros(n, dtype=bool)
    target_n = max(1, int(round(target_frac * n)))
    max_n = max(target_n, int(round(0.55 * n)))

    for _ in range(16):
        if masked.sum() >= target_n:
            break
        unmasked_idx = np.flatnonzero(~masked)
        if len(unmasked_idx) == 0:
            break
        c_idx = int(rng.choice(unmasked_idx))
        rad = float(rng.uniform(min_r, max_r))
        d = np.linalg.norm(pts - pts[c_idx : c_idx + 1], axis=-1)
        disc = d <= rad
        cand = masked | disc
        if cand.sum() <= max_n or masked.sum() == 0:
            masked = cand

    if masked.sum() == 0:
        masked[int(rng.integers(0, n))] = True
    if masked.all():
        masked[int(rng.integers(0, n))] = False
    return torch.as_tensor(masked, dtype=torch.bool, device=device)


class StructuredTileCrossAttention(nn.Module):
    """Spot-query multi-head cross-attention over a 2D tile grid (3x3 target or 5x5 neighbor).

    Adds learnable 2D grid positional embeddings so distinct heads can specialize on
    center cells, ring-1 boundary, and ring-2 microenvironment while respecting `mask_tb`.
    """

    def __init__(
        self,
        img_dim: int,
        d_model: int,
        n_tiles: int,
        n_heads: int = 8,
        dropout: float = 0.20,
    ) -> None:
        super().__init__()
        self.d_model = int(d_model)
        self.n_heads = int(n_heads)
        self.d_head = self.d_model // self.n_heads
        self.scale = self.d_head ** -0.5

        self.tile_proj = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.pos_emb = nn.Parameter(torch.randn(1, n_tiles, d_model) * 0.02)
        self.q_proj = nn.Linear(d_model, d_model)
        self.kv_proj = nn.Linear(d_model, 2 * d_model)
        self.out_proj = nn.Linear(d_model, d_model)
        self.attn_drop = nn.Dropout(dropout)
        self.norm = nn.LayerNorm(d_model)
        self.ffn = nn.Sequential(
            nn.LayerNorm(d_model),
            nn.Linear(d_model, d_model * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model * 2, d_model),
            nn.Dropout(dropout),
        )

    def forward(
        self,
        spot_q: torch.Tensor,
        tiles: torch.Tensor,
        mask: Optional[torch.Tensor] = None,
    ) -> torch.Tensor:
        """spot_q: `(N, D)`, tiles: `(N, M, img_dim)`, mask: `(N, M)` -> `(N, D)`."""
        n, m, _ = tiles.shape
        t = self.tile_proj(tiles.float()) + self.pos_emb[:, :m, :]  # (N, M, D)
        q = self.q_proj(spot_q).view(n, self.n_heads, self.d_head)  # (N, H, dh)
        kv = self.kv_proj(t).view(n, m, 2, self.n_heads, self.d_head)
        k, v = kv[:, :, 0], kv[:, :, 1]  # (N, M, H, dh)

        logits = torch.einsum("nhd,nmhd->nhm", q, k) * self.scale  # (N, H, M)
        if mask is not None:
            valid = mask.float() > 0.5
            all_bad = ~valid.any(dim=1, keepdim=True)
            valid = valid | all_bad
            logits = logits.masked_fill(~valid.unsqueeze(1), -1e4)
        attn = self.attn_drop(F.softmax(logits, dim=-1))
        ctx = torch.einsum("nhm,nmhd->nhd", attn, v).reshape(n, self.d_model)
        h = self.norm(spot_q + self.out_proj(ctx))
        return h + self.ffn(h)


class NystromMultiScaleSpatialBlock(nn.Module):
    """Local k-NN Spatial Attention + Dynamic M-Landmark Nystrom Global Self-Attention (`O(N * M)`)."""

    def __init__(
        self,
        d_model: int,
        n_heads: int,
        n_landmarks: int = 64,
        dropout: float = 0.20,
        init_scale: float = 0.2,
    ) -> None:
        super().__init__()
        self.local_block = LocalSpatialAttentionBlock(
            d_model=d_model,
            n_heads=n_heads,
            dropout=dropout,
            init_scale=init_scale,
        )
        self.d_model = int(d_model)
        self.n_heads = int(n_heads)
        self.d_head = self.d_model // self.n_heads
        self.n_landmarks = int(n_landmarks)
        self.scale = self.d_head ** -0.5

        self.g_norm = nn.LayerNorm(d_model)
        self.landmarks = nn.Parameter(torch.randn(self.n_landmarks, self.n_heads, self.d_head) * 0.02)
        self.qkv = nn.Linear(d_model, 3 * d_model)
        self.g_out = nn.Linear(d_model, d_model)
        self.g_drop = nn.Dropout(dropout)
        self.g_ls = nn.Parameter(torch.full((d_model,), 0.15))

    def forward(self, x: torch.Tensor, graph: SpatialGraph) -> torch.Tensor:
        x = self.local_block(x, graph)
        n, d = x.shape
        qkv = self.qkv(self.g_norm(x)).view(n, 3, self.n_heads, self.d_head)
        q, k, v = qkv[:, 0], qkv[:, 1], qkv[:, 2]  # (N, H, dh)

        # Up-projection: M landmarks summarize all N spots dynamically (O(N * M))
        up_logits = torch.einsum("mhd,nhd->mhn", self.landmarks, k) * self.scale  # (M, H, N)
        up_attn = self.g_drop(F.softmax(up_logits, dim=-1))
        z_land_v = torch.einsum("mhn,nhd->mhd", up_attn, v)  # (M, H, dh)
        z_land_k = torch.einsum("mhn,nhd->mhd", up_attn, k)  # (M, H, dh)

        # Down-projection: every spot attends to all M dynamic tissue landmarks
        dn_logits = torch.einsum("nhd,mhd->nhm", q, z_land_k) * self.scale  # (N, H, M)
        dn_attn = self.g_drop(F.softmax(dn_logits, dim=-1))
        out = torch.einsum("nhm,mhd->nhd", dn_attn, z_land_v).reshape(n, d)
        return x + self.g_ls * self.g_drop(self.g_out(out))


class UncenteredMultiScaleSpatialEncoder(nn.Module):
    """Uncentered spot + 2D coordinate encoding -> 4-layer Local k-NN + Nystrom Global Transformer."""

    def __init__(
        self,
        in_dim: int,
        d_model: int,
        n_layers: int,
        n_heads: int,
        n_landmarks: int = 64,
        dropout: float = 0.20,
    ) -> None:
        super().__init__()
        self.in_linear = nn.Linear(in_dim, d_model)
        self.in_norm = nn.LayerNorm(d_model)
        self.coord_enc = nn.Sequential(
            nn.Linear(12, d_model),
            nn.GELU(),
            nn.Linear(d_model, d_model),
        )
        nn.init.normal_(self.coord_enc[-1].weight, std=0.01)
        nn.init.zeros_(self.coord_enc[-1].bias)
        self.film = nn.Linear(d_model, 2 * d_model)
        nn.init.zeros_(self.film.weight)
        nn.init.zeros_(self.film.bias)

        self.blocks = nn.ModuleList(
            [
                NystromMultiScaleSpatialBlock(
                    d_model, n_heads, n_landmarks=n_landmarks, dropout=dropout
                )
                for _ in range(n_layers)
            ]
        )
        self.ctx_weight = nn.Parameter(torch.full((d_model,), 0.5))

    @staticmethod
    def _encode_coords(coords_um: torch.Tensor) -> torch.Tensor:
        """Multi-frequency sinusoidal encoding of slide-normalized 2D physical coordinates."""
        c = coords_um.float()
        span = (c.max(dim=0, keepdim=True).values - c.min(dim=0, keepdim=True).values).clamp_min(100.0)
        cn = (c - c.mean(dim=0, keepdim=True)) / (0.5 * span)  # approx [-1, 1]
        feats = [cn]
        for freq in (1.0, 2.0):
            ang = cn * (math.pi * freq)
            feats.append(torch.sin(ang))
            feats.append(torch.cos(ang))
        r = torch.linalg.norm(cn, dim=-1, keepdim=True)
        feats.append(r)
        feats.append(r * r)
        return torch.cat(feats, dim=-1)  # (N, 12)

    def forward(
        self,
        x_in: torch.Tensor,
        coords_um: torch.Tensor,
        graph: SpatialGraph,
        g_slide: torch.Tensor,
    ) -> torch.Tensor:
        local = self.in_norm(self.in_linear(x_in.float()))
        pos = self.coord_enc(self._encode_coords(coords_um))
        gamma, beta = self.film(g_slide).chunk(2, dim=-1)
        h = (local + pos) * (1.0 + 0.25 * torch.tanh(gamma)) + 0.25 * beta
        for blk in self.blocks:
            h = blk(h, graph)
        return local + self.ctx_weight * (h - local)


class UncenteredRNASpatialEncoder(nn.Module):
    """Training-only spatial encoder over fold-standardized 302-gene RNA (uncentered per slide)."""

    def __init__(
        self,
        in_dim: int,
        d_model: int,
        n_layers: int,
        n_heads: int,
        dropout: float = 0.15,
    ) -> None:
        super().__init__()
        self.in_linear = nn.Linear(in_dim, d_model)
        self.in_norm = nn.LayerNorm(d_model)
        self.blocks = nn.ModuleList(
            [LocalSpatialAttentionBlock(d_model, n_heads, dropout=dropout) for _ in range(n_layers)]
        )
        self.ctx_weight = nn.Parameter(torch.full((d_model,), 0.5))

    def forward(self, y_std: torch.Tensor, graph: SpatialGraph) -> torch.Tensor:
        local = self.in_norm(self.in_linear(y_std.float()))
        h = local
        for blk in self.blocks:
            h = blk(h, graph)
        return local + self.ctx_weight * (h - local)


class STPJEPAModel(nn.Module):
    """JEPA-Zero-STP v3: Cellularity-Coupled Nystrom Spatial Transformer + True Masked Spatial JEPA."""

    def __init__(self, cfg: STPJEPAConfig) -> None:
        super().__init__()
        self.cfg = cfg

        # 0. Fold-level feature, density-cue, & target standardization buffers (fitted strictly on train!)
        self.register_buffer("x_mean_ref", torch.zeros(1, cfg.img_dim))
        self.register_buffer("x_std_ref", torch.ones(1, cfg.img_dim))
        self.register_buffer("d_feat_mean_ref", torch.zeros(1, cfg.n_density_cues))
        self.register_buffer("d_feat_std_ref", torch.ones(1, cfg.n_density_cues))
        self.register_buffer("y_mean_ref", torch.zeros(1, cfg.n_genes))
        self.register_buffer("y_std_ref", torch.ones(1, cfg.n_genes))
        self.register_buffer("y_spot_mean_ref", torch.zeros(1, 1))
        self.register_buffer("y_spot_std_ref", torch.ones(1, 1))

        # 1. Spot query encoder + 2D structured cross-attention over 3x3 target & 5x5 neighbor tiles
        self.spot_q_enc = nn.Sequential(
            nn.Linear(cfg.img_dim, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
        )
        self.target_attn = StructuredTileCrossAttention(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_tiles=cfg.n_target_tiles,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.neighbor_attn = StructuredTileCrossAttention(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_tiles=cfg.n_neighbor_tiles,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )

        # 2. Whole-slide global context descriptor
        self.global_ctx = GlobalSlideContext(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_global_tokens=cfg.n_global_tokens,
            dropout=cfg.dropout,
        )

        # 3. Uncentered 4-layer Local k-NN + Nystrom Global Spatial Transformer + Masked JEPA Predictor
        self.fuse_in_dim = cfg.img_dim + 2 * cfg.d_model + cfg.n_density_cues
        self.jepa_mask_token = nn.Parameter(torch.randn(1, self.fuse_in_dim) * 0.02)
        self.img_encoder = UncenteredMultiScaleSpatialEncoder(
            in_dim=self.fuse_in_dim,
            d_model=cfg.d_model,
            n_layers=cfg.img_layers,
            n_heads=cfg.n_heads,
            n_landmarks=cfg.n_landmarks,
            dropout=cfg.dropout,
        )
        self.img_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")
        self.predictor = SpatialPredictor(
            d_proj=cfg.d_proj,
            n_layers=cfg.pred_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )

        # 4. Training-only RNA Spatial Encoder + Projector (removed completely at test time)
        self.rna_encoder = UncenteredRNASpatialEncoder(
            in_dim=cfg.n_genes,
            d_model=cfg.d_model,
            n_layers=cfg.rna_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.rna_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")

        # 5. Explicit Spot Cellularity / Total-RNA Density Head + per-gene sensitivity alpha_g
        self.density_lin = nn.Linear(3 * cfg.img_dim + cfg.n_density_cues, 1)
        nn.init.normal_(self.density_lin.weight, std=0.005)
        nn.init.zeros_(self.density_lin.bias)
        self.density_mlp = nn.Sequential(
            nn.Linear(4 * cfg.d_model + cfg.n_density_cues, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.d_model, 1),
        )
        nn.init.normal_(self.density_mlp[-1].weight, std=0.01)
        nn.init.zeros_(self.density_mlp[-1].bias)
        self.alpha_density = nn.Parameter(torch.zeros(1, cfg.n_genes))

        # 6. Per-Gene Gated Multi-Scale Readout anchored at training gene mean `y_mean_ref`:
        #    (a) Full-rank UNCENTERED multi-resolution linear skip [x_g, x_t_mean, x_n_mean, d_cues] -> G
        self.lin_drop = nn.Dropout(cfg.lin_dropout)
        self.micro_linear = nn.Linear(3 * cfg.img_dim + cfg.n_density_cues, cfg.n_genes)
        nn.init.normal_(self.micro_linear.weight, std=0.005)
        nn.init.zeros_(self.micro_linear.bias)

        #    (b) Non-destructive Multi-Scale Spatial JEPA head [h_img, z_hat_0, h_target, h_nbr, d_cues, g_slide] -> G
        self.micro_head = nn.Sequential(
            nn.Linear(cfg.d_model + cfg.d_proj + 3 * cfg.d_model + cfg.n_density_cues, cfg.head_width),
            nn.LayerNorm(cfg.head_width),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.head_width, cfg.head_width),
            nn.LayerNorm(cfg.head_width),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.head_width, cfg.n_genes),
        )
        nn.init.normal_(self.micro_head[-1].weight, std=0.01)
        nn.init.zeros_(self.micro_head[-1].bias)

        #    (c) Slide-level macro refinement head
        self.macro_head = nn.Sequential(
            nn.Linear(2 * cfg.img_dim + cfg.d_model, cfg.head_width // 2),
            nn.LayerNorm(cfg.head_width // 2),
            nn.GELU(),
            nn.Dropout(cfg.lin_dropout),
            nn.Linear(cfg.head_width // 2, cfg.n_genes),
        )
        nn.init.normal_(self.macro_head[-1].weight, std=0.005)
        nn.init.zeros_(self.macro_head[-1].bias)

        #    (d) Dedicated 2D tile branch head (also fused via per-gene gate)
        self.aux_tile_head = nn.Sequential(
            nn.Linear(2 * cfg.d_model + cfg.n_density_cues, cfg.head_width // 2),
            nn.LayerNorm(cfg.head_width // 2),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.head_width // 2, cfg.n_genes),
        )
        nn.init.normal_(self.aux_tile_head[-1].weight, std=0.01)
        nn.init.zeros_(self.aux_tile_head[-1].bias)

        #    (e) Learnable per-gene branch fusion gates
        self.gate_lin = nn.Parameter(torch.ones(1, cfg.n_genes))
        self.gate_net = nn.Parameter(torch.ones(1, cfg.n_genes))
        self.gate_tile = nn.Parameter(torch.full((1, cfg.n_genes), 0.35))

    def set_fold_stats(
        self,
        x_mean: torch.Tensor,
        x_std: torch.Tensor,
        d_feat_mean: torch.Tensor,
        d_feat_std: torch.Tensor,
        y_mean: torch.Tensor,
        y_std: torch.Tensor,
        y_spot_mean: float,
        y_spot_std: float,
        alpha_init: torch.Tensor,
    ) -> None:
        dev = self.y_mean_ref.device
        self.x_mean_ref.copy_(torch.as_tensor(x_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.x_std_ref.copy_(torch.as_tensor(x_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.d_feat_mean_ref.copy_(torch.as_tensor(d_feat_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.d_feat_std_ref.copy_(torch.as_tensor(d_feat_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.y_mean_ref.copy_(torch.as_tensor(y_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.y_std_ref.copy_(torch.as_tensor(y_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.y_spot_mean_ref.fill_(float(y_spot_mean))
        self.y_spot_std_ref.fill_(max(float(y_spot_std), 1e-3))
        with torch.no_grad():
            self.alpha_density.copy_(
                torch.as_tensor(alpha_init, dtype=torch.float32, device=dev).reshape(1, -1)
            )

    def forward(
        self,
        x_global: torch.Tensor,
        x_target: torch.Tensor,
        x_neighbor: torch.Tensor,
        mask_tb: torch.Tensor,
        coords: torch.Tensor,
        y_log1p: Optional[torch.Tensor] = None,
        graph: Optional[SpatialGraph] = None,
        compute_targets: bool = False,
        spot_mask: Optional[torch.Tensor] = None,
    ) -> Dict[str, torch.Tensor]:
        # 0. Extract pre-LayerNorm physical density cues before standardization
        raw_cues = _extract_density_cues(x_global, x_target, x_neighbor, mask_tb)
        d_cues = (raw_cues - self.d_feat_mean_ref) / self.d_feat_std_ref

        # Standardize all 3 UNI2-h tiers using the training fold's global stats (uncentered per slide!)
        xg = (x_global.float() - self.x_mean_ref) / self.x_std_ref
        xt = (x_target.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
        xn = (x_neighbor.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
        m_tb = mask_tb.float()

        # Light training-only Gaussian feature jitter to prevent overfitting on 12 slides.
        if self.training and self.cfg.feat_jitter_std > 0.0:
            j = float(self.cfg.feat_jitter_std)
            xg = xg + torch.randn_like(xg) * j
            xt = xt + torch.randn_like(xt) * j
            xn = xn + torch.randn_like(xn) * j

        if graph is None:
            graph = build_knn_graph(coords, k=self.cfg.k_neighbors, max_radius_um=self.cfg.max_radius_um)

        # 1. Spot query + 2D structured cross-attention over 3x3 target & 5x5 masked neighbor tiles
        q_spot = self.spot_q_enc(xg)  # (N, D)
        h_target = self.target_attn(q_spot, xt)  # (N, D)
        h_nbr = self.neighbor_attn(q_spot, xn, mask=m_tb)  # (N, D)

        xt_mean = xt.mean(dim=1)  # (N, 1536)
        m_sum = m_tb.sum(dim=1, keepdim=True).clamp_min(1.0)
        xn_mean = (xn * m_tb.unsqueeze(-1)).sum(dim=1) / m_sum  # (N, 1536)

        # 2. Whole-slide global context + Uncentered 4-layer Local k-NN + Nystrom Global Transformer
        _, g_slide, x_mean, x_std = self.global_ctx(xg)
        x_fused = torch.cat([xg, h_target, h_nbr, d_cues], dim=-1)
        h_img = self.img_encoder(x_fused, coords, graph, g_slide)
        z_img = self.img_projector(h_img)
        z_hat_0 = self.predictor(z_img=z_img, graph=graph)

        # 3. Explicit Spot Cellularity / Total-RNA Density prediction (standardized scalar)
        g_exp = g_slide.expand(xg.shape[0], -1)
        lin_in = torch.cat([xg, xt_mean, xn_mean, d_cues], dim=-1)
        d_hat = self.density_lin(self.lin_drop(lin_in)) + self.density_mlp(
            torch.cat([h_img, h_target, h_nbr, g_exp, d_cues], dim=-1)
        )  # (N, 1)

        # 4. Per-Gene Gated Multi-Scale Readout anchored at training gene mean + cellularity coupling
        b_macro = self.macro_head(torch.cat([x_mean, x_std, g_slide], dim=-1))  # (1, G)
        base_anchor = self.y_mean_ref + b_macro + d_hat * self.alpha_density

        pred_lin_delta = self.micro_linear(self.lin_drop(lin_in))
        pred_net_delta = self.micro_head(
            torch.cat([h_img, z_hat_0, h_target, h_nbr, d_cues, g_exp], dim=-1)
        )
        pred_tile_delta = self.aux_tile_head(torch.cat([h_target, h_nbr, d_cues], dim=-1))

        pred = (
            base_anchor
            + self.gate_lin * pred_lin_delta
            + self.gate_net * pred_net_delta
            + self.gate_tile * pred_tile_delta
        )
        pred_lin = base_anchor + pred_lin_delta
        pred_net = base_anchor + pred_net_delta
        pred_tile = base_anchor + pred_tile_delta

        out: Dict[str, torch.Tensor] = {
            "h_img": h_img,
            "z_img": z_img,
            "z_hat_0": z_hat_0,
            "d_hat": d_hat,
            "pred": pred,
            "pred_lin": pred_lin,
            "pred_net": pred_net,
            "pred_tile": pred_tile,
        }

        if compute_targets and y_log1p is not None:
            y_std = (y_log1p.float() - self.y_mean_ref) / self.y_std_ref
            h_rna = self.rna_encoder(y_std, graph)
            z_rna = self.rna_projector(h_rna)
            out["h_rna"] = h_rna
            out["z_rna"] = z_rna

            # True Masked Spatial JEPA: hide contiguous spatial discs and predict RNA latents
            # purely from surrounding unmasked H&E context + 2D coordinates.
            if spot_mask is not None and bool(spot_mask.any()):
                m_bool = spot_mask.to(device=x_fused.device, dtype=torch.bool).reshape(-1, 1)
                tok = self.jepa_mask_token.to(dtype=x_fused.dtype).expand_as(x_fused)
                x_fused_masked = torch.where(m_bool, tok, x_fused)
                h_img_masked = self.img_encoder(x_fused_masked, coords, graph, g_slide)
                z_img_masked = self.img_projector(h_img_masked)
                z_hat_masked = self.predictor(z_img=z_img_masked, graph=graph)
                out["z_hat_masked"] = z_hat_masked
                out["spot_mask"] = m_bool.squeeze(-1)

        return out


class STPCGLLoss(nn.Module):
    """Joint MSE + Within-Slide CGL MSE + Gene Pearson + Spot Density Loss + Aux Supervision."""

    def __init__(
        self,
        w_joint: float = 2.0,
        w_within: float = 1.0,
        w_corr: float = 1.25,
        w_density: float = 0.50,
        w_aux: float = 0.35,
    ) -> None:
        super().__init__()
        self.w_joint = float(w_joint)
        self.w_within = float(w_within)
        self.w_corr = float(w_corr)
        self.w_density = float(w_density)
        self.w_aux = float(w_aux)

    @staticmethod
    def _within_corr_loss(pred: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        pc = pred - pred.mean(dim=0, keepdim=True)
        tc = target - target.mean(dim=0, keepdim=True)
        pn = pc.norm(dim=0)
        tn = tc.norm(dim=0)
        active = (pn > 1e-6) & (tn > 1e-6)
        if not active.any():
            return pred.new_zeros(())
        cos = (pc[:, active] / pn[active] * (tc[:, active] / tn[active])).sum(dim=0)
        return 1.0 - cos.mean()

    @staticmethod
    def _branch_loss(pred: torch.Tensor, y: torch.Tensor, y_c: torch.Tensor) -> torch.Tensor:
        p = pred.float()
        p_c = p - p.mean(dim=0, keepdim=True)
        return 0.6 * F.mse_loss(p, y) + 0.4 * F.mse_loss(p_c, y_c) + 0.4 * STPCGLLoss._within_corr_loss(p, y)

    def forward(
        self,
        pred: torch.Tensor,
        pred_lin: torch.Tensor,
        pred_net: torch.Tensor,
        pred_tile: torch.Tensor,
        d_hat: torch.Tensor,
        y_log1p: torch.Tensor,
        y_spot_std: torch.Tensor,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        p = pred.float()
        y = y_log1p.float()
        p_c = p - p.mean(dim=0, keepdim=True)
        y_c = y - y.mean(dim=0, keepdim=True)

        loss_joint = F.mse_loss(p, y)
        loss_within = F.mse_loss(p_c, y_c)
        loss_corr = self._within_corr_loss(p, y)

        dh = d_hat.float().reshape(-1, 1)
        dt = y_spot_std.float().reshape(-1, 1)
        loss_density = F.mse_loss(dh, dt) + self._within_corr_loss(dh, dt)

        loss_aux = (
            self._branch_loss(pred_lin, y, y_c)
            + self._branch_loss(pred_net, y, y_c)
            + self._branch_loss(pred_tile, y, y_c)
        ) / 3.0

        total = (
            self.w_joint * loss_joint
            + self.w_within * loss_within
            + self.w_corr * loss_corr
            + self.w_density * loss_density
            + self.w_aux * loss_aux
        )
        return total, {
            "loss_joint": float(loss_joint.detach().cpu()),
            "loss_within": float(loss_within.detach().cpu()),
            "loss_corr": float(loss_corr.detach().cpu()),
            "loss_density": float(loss_density.detach().cpu()),
            "loss_aux": float(loss_aux.detach().cpu()),
        }


@dataclass
class STPTrainConfig:
    mode: str = "jepa_sadl"  # "jepa_sadl" | "supervised_only"
    epochs: int = 90
    lr: float = 3e-4
    weight_decay: float = 0.05
    lin_weight_decay: float = 0.20
    warmup_frac: float = 0.08
    ema_decay: float = 0.985
    mask_frac: float = 0.35
    sigreg_slices: int = 256
    sigreg_points: int = 17
    lambda_jepa: float = 0.15
    lambda_D: float = 0.02
    lambda_S: float = 0.05
    w_joint: float = 2.0
    w_within: float = 1.0
    w_corr: float = 1.25
    w_density: float = 0.50
    w_aux: float = 0.35
    grad_clip: float = 1.0
    use_amp: bool = True
    seed: int = 0
    device: str = "cpu"


@torch.no_grad()
def predict_stp_slide(
    model: STPJEPAModel,
    slide: STPSlideSample,
    device: str = "cpu",
) -> np.ndarray:
    """Pure 0-shot H&E inference returning `(N, 302)` predicted `log1p` expression."""
    model.eval()
    dev = torch.device(device)
    coords = slide.coords.to(dev)
    graph = (
        slide.graph
        if slide.graph is not None
        else build_knn_graph(coords, k=min(model.cfg.k_neighbors, len(coords)), max_radius_um=model.cfg.max_radius_um)
    )
    out = model(
        x_global=slide.x_global.to(dev),
        x_target=slide.x_target.to(dev),
        x_neighbor=slide.x_neighbor.to(dev),
        mask_tb=slide.mask_tb.to(dev),
        coords=coords,
        y_log1p=None,
        graph=graph,
        compute_targets=False,
    )
    return out["pred"].detach().cpu().numpy().astype(np.float64)


def _compute_fold_stats(
    train_slides: List[STPSlideSample],
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, float, float, torch.Tensor]:
    """Exact training-fold stats for features, density cues, targets, & cellularity slopes (zero leakage)."""
    xs = [s.x_global.float() for s in train_slides]
    ds = [_extract_density_cues(s.x_global, s.x_target, s.x_neighbor, s.mask_tb) for s in train_slides]
    ys = [s.y_log1p.float() for s in train_slides]
    x_cat = torch.cat(xs, dim=0)
    d_cat = torch.cat(ds, dim=0)
    y_cat = torch.cat(ys, dim=0)

    y_spot = y_cat.mean(dim=1)  # (N_total,)
    y_spot_mean = float(y_spot.mean().item())
    y_spot_std = float(y_spot.std(unbiased=False).clamp_min(1e-3).item())
    y_spot_z = (y_spot - y_spot_mean) / y_spot_std  # zero mean, unit variance
    y_c = y_cat - y_cat.mean(dim=0, keepdim=True)
    alpha_init = (y_c * y_spot_z.unsqueeze(1)).mean(dim=0)  # OLS slope per gene wrt standardized spot density

    return (
        x_cat.mean(dim=0),
        x_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        d_cat.mean(dim=0),
        d_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        y_cat.mean(dim=0),
        y_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        y_spot_mean,
        y_spot_std,
        alpha_init,
    )


def _update_ema(ema_model: nn.Module, model: nn.Module, decay: float) -> None:
    with torch.no_grad():
        for p_ema, p in zip(ema_model.parameters(), model.parameters()):
            p_ema.mul_(decay).add_(p.detach(), alpha=1.0 - decay)
        for b_ema, b in zip(ema_model.buffers(), model.buffers()):
            b_ema.copy_(b)


def train_and_select_stp_fold(
    model: STPJEPAModel,
    train_slides: List[STPSlideSample],
    val_slides: List[STPSlideSample],
    hmhvg_idx: np.ndarray,
    cfg: STPTrainConfig,
) -> Tuple[Dict[str, torch.Tensor], Dict]:
    """Train on `train_slides`, select best epoch (raw or EMA) strictly by `val_slides` Pearson."""
    if cfg.mode not in ("jepa_sadl", "supervised_only"):
        raise ValueError(f"Unknown STP mode: {cfg.mode}")

    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    dev = torch.device(cfg.device)
    model.to(dev)

    (
        x_mean,
        x_std,
        d_feat_mean,
        d_feat_std,
        y_mean,
        y_std,
        y_spot_mean,
        y_spot_std,
        alpha_init,
    ) = _compute_fold_stats(train_slides)
    model.set_fold_stats(
        x_mean, x_std, d_feat_mean, d_feat_std, y_mean, y_std, y_spot_mean, y_spot_std, alpha_init
    )

    ema_model = copy.deepcopy(model).to(dev)
    ema_model.eval()
    for p in ema_model.parameters():
        p.requires_grad_(False)

    tr_graphs = [
        build_knn_graph(
            s.coords.to(dev),
            k=min(model.cfg.k_neighbors, len(s.coords)),
            max_radius_um=model.cfg.max_radius_um,
        )
        for s in train_slides
    ]
    for s in val_slides:
        if s.graph is None:
            s.graph = build_knn_graph(
                s.coords.to(dev),
                k=min(model.cfg.k_neighbors, len(s.coords)),
                max_radius_um=model.cfg.max_radius_um,
            )

    sigreg_fn = SIGRegLoss(num_slices=cfg.sigreg_slices, num_points=cfg.sigreg_points).to(dev)
    sadl_fn = SADLLoss().to(dev)
    loss_fn = STPCGLLoss(
        w_joint=cfg.w_joint,
        w_within=cfg.w_within,
        w_corr=cfg.w_corr,
        w_density=cfg.w_density,
        w_aux=cfg.w_aux,
    ).to(dev)

    lin_params, other_params = [], []
    for name, param in model.named_parameters():
        if not param.requires_grad:
            continue
        if name.startswith(("micro_linear.", "macro_head.", "density_lin.")):
            lin_params.append(param)
        else:
            other_params.append(param)

    param_groups = [{"params": other_params, "weight_decay": cfg.weight_decay}]
    if lin_params:
        param_groups.append({"params": lin_params, "weight_decay": cfg.lin_weight_decay})

    optimizer = torch.optim.AdamW(param_groups, lr=cfg.lr)
    total_steps = max(1, cfg.epochs * len(train_slides))
    warmup_steps = max(1, int(cfg.warmup_frac * total_steps))

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return 0.5 * (1.0 + math.cos(math.pi * prog))

    scheduler = torch.optim.lr_scheduler.LambdaLR(optimizer, lr_lambda)
    amp_enabled = bool(cfg.use_amp and dev.type == "cuda")
    amp_dtype = torch.bfloat16 if (amp_enabled and torch.cuda.is_bf16_supported()) else torch.float16
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_enabled and amp_dtype == torch.float16))
    use_jepa = cfg.mode == "jepa_sadl"

    best_val_score = -np.inf
    best_val_all302 = -np.inf
    best_epoch = 1
    best_is_ema = False
    best_state: Dict[str, torch.Tensor] = {}
    last_telem: Dict[str, float] = {}
    step_count = 0
    val_ema_r, val_ema_med, val_ema_hm = 0.0, 0.0, 0.0

    for epoch in range(cfg.epochs):
        model.train()
        order = rng.permutation(len(train_slides))
        agg: Dict[str, List[float]] = {}
        track_telem = (epoch == 0) or ((epoch + 1) % 10 == 0) or ((epoch + 1) == cfg.epochs)

        for step_i, idx in enumerate(order):
            si = int(idx)
            s = train_slides[si]
            g = tr_graphs[si]
            y_t = s.y_log1p.to(dev)
            y_spot_std_t = (y_t.mean(dim=1, keepdim=True) - model.y_spot_mean_ref) / model.y_spot_std_ref
            spot_mask = (
                sample_spatial_block_mask(s.coords, target_frac=cfg.mask_frac, rng=rng).to(dev)
                if use_jepa
                else None
            )
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_global=s.x_global.to(dev),
                    x_target=s.x_target.to(dev),
                    x_neighbor=s.x_neighbor.to(dev),
                    mask_tb=s.mask_tb.to(dev),
                    coords=s.coords.to(dev),
                    y_log1p=(y_t if use_jepa else None),
                    graph=g,
                    compute_targets=use_jepa,
                    spot_mask=spot_mask,
                )
            loss, stats = loss_fn(
                out["pred"],
                out["pred_lin"],
                out["pred_net"],
                out["pred_tile"],
                out["d_hat"],
                y_t,
                y_spot_std_t,
            )

            if use_jepa:
                z_target = out["z_rna"].detach() if model.cfg.stop_grad_target else out["z_rna"]
                if "z_hat_masked" in out and "spot_mask" in out:
                    sm = out["spot_mask"]
                    jepa_masked = F.smooth_l1_loss(out["z_hat_masked"][sm], z_target[sm])
                    jepa_full = F.smooth_l1_loss(out["z_hat_0"], z_target)
                    jepa_loss = jepa_masked + 0.25 * jepa_full
                else:
                    jepa_loss = F.smooth_l1_loss(out["z_hat_0"], z_target)
                d_img = sigreg_fn(out["z_img"])
                d_rna = sigreg_fn(out["z_rna"])
                d_total = d_img + d_rna
                s_img, _ = sadl_fn(out["h_img"], out["z_img"], d_img)
                s_rna, _ = sadl_fn(out["h_rna"], out["z_rna"], d_rna)
                s_total = s_img + s_rna
                loss = loss + cfg.lambda_jepa * jepa_loss + cfg.lambda_D * d_total + cfg.lambda_S * s_total
                stats["loss_jepa"] = float(jepa_loss.detach().cpu())
                stats["loss_sadl"] = float(s_total.detach().cpu())

            optimizer.zero_grad(set_to_none=True)
            if scaler.is_enabled():
                scaler.scale(loss).backward()
                if cfg.grad_clip > 0:
                    scaler.unscale_(optimizer)
                    torch.nn.utils.clip_grad_norm_(model.parameters(), cfg.grad_clip)
                scaler.step(optimizer)
                scaler.update()
            else:
                loss.backward()
                if cfg.grad_clip > 0:
                    torch.nn.utils.clip_grad_norm_(model.parameters(), cfg.grad_clip)
                optimizer.step()
            scheduler.step()
            step_count += 1

            # Adaptive ramp-up for EMA decay so early epochs track fast, late epochs smooth cleanly.
            eff_decay = min(float(cfg.ema_decay), float(step_count) / float(step_count + 10))
            _update_ema(ema_model, model, eff_decay)

            stats["loss_total"] = float(loss.detach().cpu())
            if track_telem and step_i >= max(0, len(order) - 4):
                stats.update(collapse_telemetry(out["h_img"], prefix="H_img"))
                if "h_rna" in out:
                    stats.update(collapse_telemetry(out["h_rna"], prefix="H_rna"))
            for k, v in stats.items():
                agg.setdefault(k, []).append(v)

        # Evaluate strictly on official validation slide(s) every 2 epochs (and epoch 1 / final).
        do_val = (epoch == 0) or ((epoch + 1) % 2 == 0) or ((epoch + 1) == cfg.epochs)
        if do_val:
            for is_ema, cand_m in ((False, model), (True, ema_model)):
                val_r_list = []
                val_hm_list = []
                val_gene_rows = []
                for vs in val_slides:
                    pred_v = predict_stp_slide(cand_m, vs, device=cfg.device)
                    rg_v, mv = evaluate_stp_slide(pred_v, vs.counts.numpy(), hmhvg_idx)
                    val_r_list.append(mv["all_302"])
                    val_hm_list.append(mv["hmhvg_200"])
                    val_gene_rows.append(rg_v)
                vr = float(np.mean(val_r_list))
                vhm = float(np.mean(val_hm_list))
                vmed = float(np.nanmedian(np.nanmean(np.stack(val_gene_rows, axis=0), axis=0)))
                vscore = 0.5 * vr + 0.5 * vmed
                if vscore > best_val_score:
                    best_val_score = vscore
                    best_val_all302 = vr
                    best_epoch = epoch + 1
                    best_is_ema = is_ema
                    best_state = {k: v.detach().cpu().clone() for k, v in cand_m.state_dict().items()}
                if is_ema:
                    val_ema_r, val_ema_med, val_ema_hm = vr, vmed, vhm

        ep_stats = {k: float(np.mean(v)) for k, v in agg.items()}
        if track_telem:
            last_telem = ep_stats
        if (epoch + 1) == 1 or (epoch + 1) % 20 == 0 or (epoch + 1) == cfg.epochs:
            print(
                f"  [epoch {epoch + 1:03d}/{cfg.epochs}] mode={cfg.mode} "
                f"loss={ep_stats['loss_total']:.4f} dens={ep_stats['loss_density']:.4f} "
                f"corr={ep_stats['loss_corr']:.4f} jepa={ep_stats.get('loss_jepa', 0.0):.4f} "
                f"val_ema302={val_ema_r:.4f} val_med={val_ema_med:.4f} val_hm200={val_ema_hm:.4f} "
                f"(best@{best_epoch}{'E' if best_is_ema else 'R'}={best_val_score:.4f}) "
                f"rankH={ep_stats.get('H_img_eff_rank', 0.0):.1f}",
                flush=True,
            )

    model.load_state_dict(best_state)
    model.eval()
    return best_state, {
        "selected_epoch": int(best_epoch),
        "selected_ema": bool(best_is_ema),
        "epochs_run": int(cfg.epochs),
        "best_val_all_302": float(best_val_all302),
        "best_val_score": float(best_val_score),
        "telemetry": last_telem,
    }


def make_synthetic_stp_cohort(
    n_slides: int = 8,
    grid_side: int = 8,
    img_dim: int = 32,
    n_genes: int = 24,
    seed: int = 42,
) -> Tuple[Dict[str, STPSlideSample], List[Dict[str, str]], List[str], np.ndarray]:
    """Synthetic multi-scale STP-Bench cohort for offline CPU unit tests."""
    rng = np.random.default_rng(seed)
    w_g = rng.normal(0.0, 0.35, size=(img_dim, n_genes))
    w_t = rng.normal(0.0, 0.45, size=(img_dim, n_genes))
    w_n = rng.normal(0.0, 0.45, size=(img_dim, n_genes))
    base_b = rng.uniform(0.5, 2.5, size=(n_genes,))

    gx, gy = np.meshgrid(np.arange(grid_side) * 100.0, np.arange(grid_side) * 100.0, indexing="ij")
    coords = np.stack([gx.ravel(), gy.ravel()], axis=1).astype(np.float32)
    n_spots = len(coords)

    slides: Dict[str, STPSlideSample] = {}
    rows: List[Dict[str, str]] = []
    for i in range(n_slides):
        sid = f"SYNTH_{i:02d}"
        centers = rng.uniform(0.0, (grid_side - 1) * 100.0, size=(3, 2))
        d = np.linalg.norm(coords[:, None, :] - centers[None, :, :], axis=-1)
        rp = np.exp(-d / 250.0)
        rp /= rp.sum(axis=1, keepdims=True)
        proto = rng.normal(0.0, 1.0, size=(3, img_dim))
        xg = (rp @ proto + rng.normal(0.0, 0.25, size=(n_spots, img_dim))).astype(np.float32)
        xt = (xg[:, None, :] + rng.normal(0.0, 0.20, size=(n_spots, 9, img_dim))).astype(np.float32)
        xn = (xg[:, None, :] + rng.normal(0.0, 0.30, size=(n_spots, 25, img_dim))).astype(np.float32)
        mask_tb = (rng.uniform(size=(n_spots, 25)) > 0.1).astype(np.float32)
        mask_tb[:, 0] = 1.0

        rate = np.exp(
            np.clip(
                base_b[None, :] + 0.5 * (xg @ w_g) + 0.4 * (xt.mean(1) @ w_t) + 0.4 * (xn.mean(1) @ w_n),
                -2.0,
                4.5,
            )
        )
        counts = rng.poisson(rate).astype(np.float32)
        slides[sid] = STPSlideSample(
            sample_id=sid,
            x_global=torch.from_numpy(xg),
            x_target=torch.from_numpy(xt),
            x_neighbor=torch.from_numpy(xn),
            mask_tb=torch.from_numpy(mask_tb),
            coords=torch.from_numpy(coords),
            counts=torch.from_numpy(counts),
            y_log1p=torch.from_numpy(np.log1p(counts).astype(np.float32)),
            barcodes=tuple(f"BC_{j}" for j in range(n_spots)),
        )
        row = {"sample_id": sid, "case_id": sid}
        for f in range(2):
            if i >= n_slides - 2:
                lab = "test"
            elif i == f:
                lab = "val"
            else:
                lab = "train"
            row[f"fold_{f}"] = lab
        rows.append(row)

    total_genes = [f"G{g:03d}" for g in range(n_genes)]
    hmhvg_idx = np.arange(min(16, n_genes), dtype=np.int64)
    return slides, rows, total_genes, hmhvg_idx


def run_stp_benchmark(
    slides: Dict[str, STPSlideSample],
    rows: List[Dict[str, str]],
    total_genes: List[str],
    hmhvg_idx: np.ndarray,
    out_dir: Path,
    modes: Sequence[str] = ("jepa_sadl", "supervised_only"),
    seeds: Sequence[int] = (0,),
    epochs: int = 120,
    d_model: int = 256,
    img_layers: int = 4,
    rna_layers: int = 2,
    pred_layers: int = 2,
    n_heads: int = 8,
    k_neighbors: int = 32,
    device: str = "auto",
    use_amp: bool = True,
    upstream_models_dir: Optional[Path] = None,
) -> Dict:
    """Run exact 5-fold official STP-Bench evaluation and compare against upstream models."""
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"

    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    pred_dir = out_dir / "preds"
    weights_dir = out_dir / "weights"
    done_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)
    weights_dir.mkdir(parents=True, exist_ok=True)

    fold_cols = sorted(k for k in rows[0].keys() if k.startswith("fold_"))
    folds = [int(c.split("_")[1]) for c in fold_cols]
    sample0 = next(iter(slides.values()))
    img_dim = int(sample0.x_global.shape[1])
    n_genes = len(total_genes)
    eff_k = min(int(k_neighbors), min(len(s.coords) for s in slides.values()))

    all_summaries: Dict[str, Dict] = {}

    for mode in modes:
        for seed in seeds:
            tag = f"{mode}_seed{seed}" if len(seeds) > 1 else mode
            fold_records: List[Dict] = []
            test_gene_corrs: List[np.ndarray] = []

            for fold in folds:
                ckpt_path = done_dir / f"{mode}_fold{fold}_seed{seed}.json"
                r_path = pred_dir / f"{mode}_fold{fold}_seed{seed}_test_r.npy"
                if ckpt_path.is_file() and r_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    r_arr = np.load(r_path)
                    fold_records.append(rec)
                    for row_r in r_arr:
                        test_gene_corrs.append(row_r)
                    print(
                        f"[resume] {ckpt_path.name} test_hm200={rec['test']['hmhvg_200']:.4f} "
                        f"all302={rec['test']['all_302']:.4f}",
                        flush=True,
                    )
                    continue

                tr_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "train"]
                va_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "val"]
                te_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "test"]
                tr_slides = [slides[sid] for sid in tr_ids]
                va_slides = [slides[sid] for sid in va_ids]
                te_slides = [slides[sid] for sid in te_ids]

                t0 = time.time()
                mcfg = STPJEPAConfig(
                    img_dim=img_dim,
                    n_genes=n_genes,
                    d_model=d_model,
                    d_proj=d_model,
                    img_layers=img_layers,
                    rna_layers=rna_layers,
                    pred_layers=pred_layers,
                    n_heads=n_heads,
                    k_neighbors=eff_k,
                    n_global_tokens=(16 if img_dim >= 256 else 4),
                    n_landmarks=(64 if img_dim >= 256 else 8),
                    head_width=max(64, min(384, d_model * 3 // 2)),
                )
                model = STPJEPAModel(mcfg)
                tcfg = STPTrainConfig(
                    mode=mode,
                    epochs=epochs,
                    sigreg_slices=256 if img_dim >= 256 else 64,
                    use_amp=(use_amp and device == "cuda"),
                    seed=int(seed),
                    device=device,
                )
                best_state, tr_meta = train_and_select_stp_fold(
                    model, tr_slides, va_slides, hmhvg_idx, tcfg
                )

                test_slides_out: Dict[str, Dict[str, float]] = {}
                fold_r_rows: List[np.ndarray] = []
                for ts in te_slides:
                    pred_t = predict_stp_slide(model, ts, device=device)
                    r_g, mt = evaluate_stp_slide(pred_t, ts.counts.numpy(), hmhvg_idx)
                    test_slides_out[ts.sample_id] = mt
                    fold_r_rows.append(r_g)
                    test_gene_corrs.append(r_g)
                    np.save(
                        pred_dir / f"{mode}_fold{fold}_seed{seed}_{ts.sample_id}.npy",
                        pred_t.astype(np.float16),
                    )

                val_slides_out: Dict[str, Dict[str, float]] = {}
                for vs in va_slides:
                    pred_v = predict_stp_slide(model, vs, device=device)
                    _, mv = evaluate_stp_slide(pred_v, vs.counts.numpy(), hmhvg_idx)
                    val_slides_out[vs.sample_id] = mv

                np.save(r_path, np.stack(fold_r_rows, axis=0))
                w_path = weights_dir / f"{mode}_fold{fold}_seed{seed}.pt"
                state_f16 = {
                    k: (v.half() if v.is_floating_point() else v) for k, v in best_state.items()
                }
                torch.save({"mcfg": asdict(mcfg), "state_dict": state_f16, **tr_meta}, w_path)

                def _avg_slide_dict(d: Dict[str, Dict[str, float]]) -> Dict[str, float]:
                    ks = list(next(iter(d.values())).keys())
                    return {k: float(np.mean([v[k] for v in d.values()])) for k in ks}

                rec = {
                    "mode": mode,
                    "fold": int(fold),
                    "seed": int(seed),
                    "elapsed_sec": round(time.time() - t0, 2),
                    **tr_meta,
                    "test": {**_avg_slide_dict(test_slides_out), "slides": test_slides_out},
                    "selection": {**_avg_slide_dict(val_slides_out), "slides": val_slides_out},
                }
                _atomic_write_json(ckpt_path, rec)
                fold_records.append(rec)
                print(
                    f"[done] {mode} fold={fold} seed={seed} ({rec['elapsed_sec']}s, ep={rec['selected_epoch']}"
                    f"{'E' if rec['selected_ema'] else 'R'}) "
                    f"test_hm200={rec['test']['hmhvg_200']:.4f} all302={rec['test']['all_302']:.4f} "
                    f"panel_r={rec['test']['panel_r']:.4f} shuf_r={rec['test']['shuf_r']:.4f} "
                    f"id_lift={rec['test']['id_lift_raw']:.4f}",
                    flush=True,
                )

            per_gene = np.nanmean(np.stack(test_gene_corrs, axis=0), axis=0)
            hm_folds = [r["test"]["hmhvg_200"] for r in fold_records]
            all_folds = [r["test"]["all_302"] for r in fold_records]
            all_summaries[tag] = {
                "mode": mode,
                "seed": int(seed),
                "test_hmhvg_200_mean": float(np.mean(hm_folds)),
                "test_hmhvg_200_sd_over_folds": float(np.std(hm_folds, ddof=1)) if len(hm_folds) > 1 else 0.0,
                "test_all_302_mean": float(np.mean(all_folds)),
                "genewise_302_median": float(np.nanmedian(per_gene)),
                "genewise_302_count_ge_0.7": int((per_gene >= 0.7).sum()),
                "test_panel_r_mean": float(np.mean([r["test"]["panel_r"] for r in fold_records])),
                "test_shuf_r_mean": float(np.mean([r["test"]["shuf_r"] for r in fold_records])),
                "test_id_lift_mean": float(np.mean([r["test"]["id_lift_raw"] for r in fold_records])),
                "test_comp_id_lift_mean": float(np.mean([r["test"]["comp_id_lift"] for r in fold_records])),
                "folds": fold_records,
            }

    upstream_audit: Dict[str, Dict[str, float]] = {}
    if upstream_models_dir is not None and Path(upstream_models_dir).is_dir():
        import anndata as ad

        for m_name in ("LinearProb", "Path2Space", "DeepSpot", "TRIPLEX"):
            m_root = Path(upstream_models_dir) / m_name
            if not m_root.is_dir():
                continue
            g_rows = []
            fold_hm, fold_all, fold_pr, fold_sr, fold_id, fold_cid = [], [], [], [], [], []
            ok = True
            for fold in folds:
                te_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "test"]
                s_hm, s_all, s_pr, s_sr, s_id, s_cid = [], [], [], [], [], []
                for sid in te_ids:
                    p_h5ad = m_root / f"fold{fold}" / "test_slides" / f"{sid}.h5ad"
                    if not p_h5ad.is_file():
                        ok = False
                        break
                    a = ad.read_h5ad(p_h5ad)
                    pred = np.asarray(a.X.toarray() if hasattr(a.X, "toarray") else a.X, dtype=np.float64)
                    r_g, mt = evaluate_stp_slide(pred, slides[sid].counts.numpy(), hmhvg_idx)
                    g_rows.append(r_g)
                    s_hm.append(mt["hmhvg_200"])
                    s_all.append(mt["all_302"])
                    s_pr.append(mt["panel_r"])
                    s_sr.append(mt["shuf_r"])
                    s_id.append(mt["id_lift_raw"])
                    s_cid.append(mt["comp_id_lift"])
                if not ok:
                    break
                fold_hm.append(float(np.mean(s_hm)))
                fold_all.append(float(np.mean(s_all)))
                fold_pr.append(float(np.mean(s_pr)))
                fold_sr.append(float(np.mean(s_sr)))
                fold_id.append(float(np.mean(s_id)))
                fold_cid.append(float(np.mean(s_cid)))
            if ok and g_rows:
                pg = np.nanmean(np.stack(g_rows, axis=0), axis=0)
                upstream_audit[m_name] = {
                    "test_hmhvg_200_mean": float(np.mean(fold_hm)),
                    "test_all_302_mean": float(np.mean(fold_all)),
                    "genewise_302_median": float(np.nanmedian(pg)),
                    "genewise_302_count_ge_0.7": int((pg >= 0.7).sum()),
                    "test_panel_r_mean": float(np.mean(fold_pr)),
                    "test_shuf_r_mean": float(np.mean(fold_sr)),
                    "test_id_lift_mean": float(np.mean(fold_id)),
                    "test_comp_id_lift_mean": float(np.mean(fold_cid)),
                }

    lines = [
        "# STP-Bench Lung (`ncche/xenium`, 16 slides, 302 genes, 5 folds) — JEPA-Zero-STP v3 Results",
        "",
        "| Model | `genewise_302_median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `all_302` ↑ | `panel_r` ↑ | `shuf_r` ↓ | `id_lift` ↑ |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, blk in upstream_audit.items():
        lines.append(
            f"| `{name}` *(official)* | {blk['genewise_302_median']:.4f} | "
            f"{blk['genewise_302_count_ge_0.7']} | {blk['test_hmhvg_200_mean']:.4f} | "
            f"{blk['test_all_302_mean']:.4f} | {blk['test_panel_r_mean']:.4f} | "
            f"{blk['test_shuf_r_mean']:.4f} | {blk['test_id_lift_mean']:.4f} |"
        )
    for tag, blk in all_summaries.items():
        lines.append(
            f"| **`JEPA-Zero-STP v3 ({tag})`** | **{blk['genewise_302_median']:.4f}** | "
            f"**{blk['genewise_302_count_ge_0.7']}** | **{blk['test_hmhvg_200_mean']:.4f}** | "
            f"**{blk['test_all_302_mean']:.4f}** | {blk['test_panel_r_mean']:.4f} | "
            f"{blk['test_shuf_r_mean']:.4f} | {blk['test_id_lift_mean']:.4f} |"
        )
    lines.append("")

    payload = {"summary": all_summaries, "upstream_official": upstream_audit}
    _atomic_write_json(out_dir / "results_stp_bench.json", payload)
    (out_dir / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="JEPA-Zero-STP v3 official STP-Bench runner")
    parser.add_argument("--mode", choices=["pilot", "ncche_xenium"], default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=Path("/data/stp_data"))
    parser.add_argument("--meta-dir", type=Path, default=Path("/data/stp_meta"))
    parser.add_argument("--upstream-models-dir", type=Path, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--seeds", type=str, default="0")
    parser.add_argument("--ablations", type=str, default="jepa_sadl,supervised_only")
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    args = parser.parse_args(argv)

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    modes = [x.strip() for x in args.ablations.split(",") if x.strip()]

    if args.mode == "pilot":
        slides, rows, total_genes, hmhvg_idx = make_synthetic_stp_cohort()
        epochs = args.epochs or 12
        d_model = args.d_model or 32
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 1, 1, 1, 4, 12
    else:
        slides, rows, total_genes, hmhvg_idx = load_stp_ncche_xenium(
            data_dir=args.data_dir, meta_dir=args.meta_dir, verify_official_hashes=True
        )
        epochs = args.epochs or 90
        d_model = args.d_model or 256
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 4, 2, 2, 8, 32

    run_stp_benchmark(
        slides=slides,
        rows=rows,
        total_genes=total_genes,
        hmhvg_idx=hmhvg_idx,
        out_dir=args.out,
        modes=modes,
        seeds=seeds,
        epochs=epochs,
        d_model=d_model,
        img_layers=img_layers,
        rna_layers=rna_layers,
        pred_layers=pred_layers,
        n_heads=n_heads,
        k_neighbors=k_nbrs,
        device=args.device,
        use_amp=(not args.no_amp),
        upstream_models_dir=args.upstream_models_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
