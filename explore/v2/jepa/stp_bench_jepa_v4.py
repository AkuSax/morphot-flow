"""JEPA-Zero-STP v4 on Official STP-Bench (`ncche/xenium` lung, 16 dev slides, 302 genes, 5 folds).

Targets published SOTA (`DeepSpot 0.5422`, `TRIPLEX 0.5562` median PCC, `58` genes >= 0.7)
strictly on frozen precomputed `UNI2-h` features by fixing the exact bottlenecks diagnosed from
v2 (`F20261231-4571be`), v3 (`F20270101-6f554c`), and official `TRIPLEX`/`DeepSpot` configs:

1. Shuffled cross-slide spot mini-batching (`batch_size = 256` spots mixed across all 12 training
   slides -> ~140 low-variance cross-patient updates/epoch, ~4,900 steps in 35 epochs, vs 12
   noisy single-slide steps/epoch in v1-v3).
2. High-width `d_model = 512` (no `256`-dim bottleneck!) + 5-scale spatial context per spot:
   - Sub-spot `3x3 target` (2D positional multi-head cross-attention)
   - Center spot `global` (both uncentered AND slide-centered contrast + pre-LN density cues)
   - Microenvironment `5x5 neighbor` (`mask_tb`-masked 2D positional multi-head cross-attention)
   - Self-excluded physical spatial graph means (`knn8` local + `knn32` mesoscale, Gaussian kernel)
   - Whole-slide global context (`slide_mean`, `slide_std`)
3. Multi-head Deep Ensemble readout (`n_ensemble = 8` parallel residual heads with independent
   dropout `p = 0.30` + full-rank linear skip), trained with exact-scale `MSE` + mild batch
   Pearson (`w_corr = 0.15`) + Polyak EMA (`decay = 0.995` over steps) to maximize median PCC,
   `genes >= 0.7`, and `hmhvg_200` while preserving `#1 id_lift`.
4. Zero-leakage True Masked Spatial JEPA (`jepa_sadl` mode, removed completely at inference):
   hides the entire center spot (`global` + all `9` `target` tiles) AND randomly masks 40% of
   `25` `neighbor` tiles, forcing the encoder+predictor to infer the hidden spot's spatial RNA
   latent (`[y_std, y_knn16_std]`) purely from surrounding tissue context (`neighbor` + self-
   excluded `knn8`/`knn32` + slide stats), paired with light rank-preserving `SIGReg + SADL`.

Hard safety guards:
- Only permits the 16 `stp-ncche-xenium` development sample IDs (verified by `ids.csv` SHA-256).
- Refuses any held-out STP-Bench cohort (`visium`, `gbm`, `wustl`, `brca`, `pdac`, `rcc`) or
  sealed cohort token (`gse250346`, `partition_f`, `staging_f`).
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch
from scipy.spatial import cKDTree
from torch import nn
from torch.nn import functional as F

try:
    from .losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from .model import Projector
    from .stp_bench_jepa import (
        STPSlideSample,
        StructuredTileCrossAttention,
        _atomic_write_json,
        _extract_density_cues,
        _set_seed,
        assert_stp_dev_only,
        evaluate_stp_slide,
        load_stp_ncche_xenium,
        make_synthetic_stp_cohort,
    )
except ImportError:
    from losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from model import Projector
    from stp_bench_jepa import (
        STPSlideSample,
        StructuredTileCrossAttention,
        _atomic_write_json,
        _extract_density_cues,
        _set_seed,
        assert_stp_dev_only,
        evaluate_stp_slide,
        load_stp_ncche_xenium,
        make_synthetic_stp_cohort,
    )


@dataclass
class SlidePrecompV4:
    """Per-slide precomputed self-excluded spatial context + density cues (zero cross-slide leakage)."""

    sample_id: str
    x_global: torch.Tensor       # (N, D) f16/f32
    x_target: torch.Tensor       # (N, 9, D) f16/f32
    x_neighbor: torch.Tensor     # (N, 25, D) f16/f32
    mask_tb: torch.Tensor        # (N, 25) f32
    d_cues: torch.Tensor         # (N, 8) f32 pre-LN physical density cues
    x_knn8: torch.Tensor         # (N, D) f16 self-excluded local Gaussian neighborhood mean
    x_knn32: torch.Tensor        # (N, D) f16 self-excluded mesoscale Gaussian neighborhood mean
    x_slide_mean: torch.Tensor   # (1, D) f32 slide mean of x_global
    x_slide_std: torch.Tensor    # (1, D) f32 slide std of x_global
    counts: torch.Tensor         # (N, G) f32 raw counts
    y_log1p: torch.Tensor        # (N, G) f32 log1p(counts)
    y_knn16: torch.Tensor        # (N, G) f32 training-only spatial RNA neighborhood mean


def _precompute_slide_context(slide: STPSlideSample) -> SlidePrecompV4:
    """Compute self-excluded multi-scale spatial averages strictly within a single slide."""
    xg = slide.x_global.float()
    y = slide.y_log1p.float()
    n = xg.shape[0]
    pts = slide.coords.detach().cpu().numpy().astype(np.float64)

    def _knn_avg(mat: torch.Tensor, k: int, sigma_um: float, exclude_self: bool = True) -> torch.Tensor:
        if n <= 1:
            return mat.clone()
        k_eff = min(k + (1 if exclude_self else 0), n)
        tree = cKDTree(pts)
        dists, idx = tree.query(pts, k=k_eff)
        if k_eff == 1:
            dists = dists[:, None]
            idx = idx[:, None]
        if exclude_self and k_eff > 1:
            # Drop self (distance 0 at column 0 when unique)
            self_mask = idx == np.arange(n)[:, None]
            weights = np.exp(-0.5 * (dists / max(sigma_um, 1.0)) ** 2)
            weights[self_mask] = 0.0
            row_sum = weights.sum(axis=1, keepdims=True)
            zero_rows = row_sum[:, 0] <= 1e-12
            if np.any(zero_rows):
                weights[zero_rows] = 1.0
                row_sum = weights.sum(axis=1, keepdims=True)
            weights = (weights / row_sum).astype(np.float32)
        else:
            weights = np.exp(-0.5 * (dists / max(sigma_um, 1.0)) ** 2)
            weights = (weights / np.maximum(weights.sum(axis=1, keepdims=True), 1e-12)).astype(np.float32)

        idx_t = torch.from_numpy(idx.astype(np.int64))
        w_t = torch.from_numpy(weights)  # (N, K)
        # Chunked weighted average to keep peak RAM tiny even for large slides
        out = torch.empty_like(mat)
        chunk = 1024
        for start in range(0, n, chunk):
            end = min(n, start + chunk)
            nbr = mat[idx_t[start:end]]  # (C, K, F)
            out[start:end] = (nbr * w_t[start:end].unsqueeze(-1)).sum(dim=1)
        return out

    x_knn8 = _knn_avg(xg, k=8, sigma_um=180.0, exclude_self=True).to(torch.float16)
    x_knn32 = _knn_avg(xg, k=32, sigma_um=450.0, exclude_self=True).to(torch.float16)
    y_knn16 = _knn_avg(y, k=16, sigma_um=250.0, exclude_self=False).to(torch.float32)

    d_cues = _extract_density_cues(slide.x_global, slide.x_target, slide.x_neighbor, slide.mask_tb)
    x_slide_mean = xg.mean(dim=0, keepdim=True)
    x_slide_std = xg.std(dim=0, unbiased=False, keepdim=True).clamp_min(1e-3) if n > 1 else torch.ones_like(x_slide_mean)

    return SlidePrecompV4(
        sample_id=slide.sample_id,
        x_global=slide.x_global,
        x_target=slide.x_target,
        x_neighbor=slide.x_neighbor,
        mask_tb=slide.mask_tb,
        d_cues=d_cues,
        x_knn8=x_knn8,
        x_knn32=x_knn32,
        x_slide_mean=x_slide_mean,
        x_slide_std=x_slide_std,
        counts=slide.counts,
        y_log1p=slide.y_log1p,
        y_knn16=y_knn16,
    )


@dataclass
class STPJEPAV4Config:
    img_dim: int = 1536
    n_genes: int = 302
    d_model: int = 512
    d_proj: int = 512
    n_heads: int = 8
    n_target_tiles: int = 9
    n_neighbor_tiles: int = 25
    n_density_cues: int = 8
    n_ensemble: int = 8
    ens_hidden: int = 512
    dropout: float = 0.30
    lin_dropout: float = 0.30
    feat_jitter_std: float = 0.02
    nbr_mask_prob: float = 0.40
    stop_grad_target: bool = True


class ResidualMLPBlock(nn.Module):
    """Pre-Norm GELU residual MLP block for high-width multi-scale fusion."""

    def __init__(self, dim: int, hidden_mult: int = 2, dropout: float = 0.30) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(dim),
            nn.Linear(dim, dim * hidden_mult),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(dim * hidden_mult, dim),
            nn.Dropout(dropout),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return x + self.net(x)


class STPJEPAV4Model(nn.Module):
    """JEPA-Zero-STP v4: High-Width 5-Scale Encoder + 8-Head Deep Ensemble + True Masked Spatial JEPA."""

    def __init__(self, cfg: STPJEPAV4Config) -> None:
        super().__init__()
        self.cfg = cfg

        # 0. Training-fold-only standardization buffers (zero val/test leakage)
        self.register_buffer("x_mean_ref", torch.zeros(1, cfg.img_dim))
        self.register_buffer("x_std_ref", torch.ones(1, cfg.img_dim))
        self.register_buffer("d_feat_mean_ref", torch.zeros(1, cfg.n_density_cues))
        self.register_buffer("d_feat_std_ref", torch.ones(1, cfg.n_density_cues))
        self.register_buffer("y_mean_ref", torch.zeros(1, cfg.n_genes))
        self.register_buffer("y_std_ref", torch.ones(1, cfg.n_genes))

        # 1. Scale-specific encoders (full d_model = 512, no 256-dim bottleneck!)
        self.spot_q_enc = nn.Sequential(
            nn.Linear(cfg.img_dim, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout * 0.5),
        )
        self.target_attn = StructuredTileCrossAttention(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_tiles=cfg.n_target_tiles,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout * 0.5,
        )
        self.neighbor_attn = StructuredTileCrossAttention(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_tiles=cfg.n_neighbor_tiles,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout * 0.5,
        )

        # Dual-contrast + spatial-graph + whole-slide encoders
        self.center_proj = nn.Sequential(
            nn.Linear(2 * cfg.img_dim + cfg.n_density_cues, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
        )
        self.graph_proj = nn.Sequential(
            nn.Linear(2 * cfg.img_dim, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
        )
        self.slide_proj = nn.Sequential(
            nn.Linear(2 * cfg.img_dim, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
        )

        # Learnable mask tokens for True Masked Spatial JEPA (center spot & sub-spot hidden!)
        self.mask_token_center = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)
        self.mask_token_target = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)
        self.mask_token_query = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)

        # 2. Shared 5-scale fusion backbone (5 * d_model -> d_model)
        #    Used for BOTH unmasked inference AND masked microenvironment -> RNA JEPA!
        self.fuse_in = nn.Sequential(
            nn.Linear(5 * cfg.d_model, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
        )
        self.fuse_blocks = nn.Sequential(
            ResidualMLPBlock(cfg.d_model, hidden_mult=2, dropout=cfg.dropout),
            ResidualMLPBlock(cfg.d_model, hidden_mult=2, dropout=cfg.dropout),
        )
        self.img_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")
        self.jepa_predictor = nn.Sequential(
            nn.LayerNorm(cfg.d_proj),
            nn.Linear(cfg.d_proj, cfg.d_proj),
            nn.GELU(),
            nn.Dropout(cfg.dropout * 0.5),
            nn.Linear(cfg.d_proj, cfg.d_proj),
        )

        # 3. Training-only Spatial RNA Target Encoder (encodes [y_std, y_knn16_std], removed at test time)
        self.rna_encoder = nn.Sequential(
            nn.Linear(2 * cfg.n_genes, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(0.15),
            ResidualMLPBlock(cfg.d_model, hidden_mult=2, dropout=0.15),
        )
        self.rna_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")

        # 4. Full-rank multi-scale linear skip: [xg, xg_centered, xt_mean, xn_mean, x_knn8, x_knn32, d_cues]
        self.lin_drop = nn.Dropout(cfg.lin_dropout)
        self.lin_skip = nn.Linear(6 * cfg.img_dim + cfg.n_density_cues, cfg.n_genes)
        nn.init.normal_(self.lin_skip.weight, std=0.002)
        nn.init.zeros_(self.lin_skip.bias)

        # 5. DeepSpot-inspired Multi-Head Deep Ensemble Readout (K diverse residual MLP heads)
        #    Reads non-destructive [h_img, h_center, h_target, h_nbr, h_graph]
        ens_in_dim = 5 * cfg.d_model
        self.ens_heads = nn.ModuleList(
            [
                nn.Sequential(
                    nn.Dropout(cfg.dropout),
                    nn.Linear(ens_in_dim, cfg.ens_hidden),
                    nn.LayerNorm(cfg.ens_hidden),
                    nn.GELU(),
                    nn.Dropout(cfg.dropout),
                    nn.Linear(cfg.ens_hidden, cfg.n_genes),
                )
                for _ in range(cfg.n_ensemble)
            ]
        )
        for head in self.ens_heads:
            nn.init.normal_(head[-1].weight, std=0.01)
            nn.init.zeros_(head[-1].bias)

        # Learnable blend between full-rank linear skip and ensemble neural head per gene
        self.skip_scale = nn.Parameter(torch.full((1, cfg.n_genes), 0.5))

    def set_fold_stats(
        self,
        x_mean: torch.Tensor,
        x_std: torch.Tensor,
        d_feat_mean: torch.Tensor,
        d_feat_std: torch.Tensor,
        y_mean: torch.Tensor,
        y_std: torch.Tensor,
    ) -> None:
        dev = self.y_mean_ref.device
        self.x_mean_ref.copy_(torch.as_tensor(x_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.x_std_ref.copy_(torch.as_tensor(x_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.d_feat_mean_ref.copy_(torch.as_tensor(d_feat_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.d_feat_std_ref.copy_(torch.as_tensor(d_feat_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.y_mean_ref.copy_(torch.as_tensor(y_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.y_std_ref.copy_(torch.as_tensor(y_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))

    def _fuse(
        self,
        h_center: torch.Tensor,
        h_target: torch.Tensor,
        h_nbr: torch.Tensor,
        h_graph: torch.Tensor,
        h_slide: torch.Tensor,
    ) -> torch.Tensor:
        x = torch.cat([h_center, h_target, h_nbr, h_graph, h_slide], dim=-1)
        return self.fuse_blocks(self.fuse_in(x))

    def forward(
        self,
        x_global: torch.Tensor,
        x_target: torch.Tensor,
        x_neighbor: torch.Tensor,
        mask_tb: torch.Tensor,
        d_cues_raw: torch.Tensor,
        x_knn8: torch.Tensor,
        x_knn32: torch.Tensor,
        x_slide_mean: torch.Tensor,
        x_slide_std: torch.Tensor,
        y_log1p: Optional[torch.Tensor] = None,
        y_knn16: Optional[torch.Tensor] = None,
        compute_targets: bool = False,
    ) -> Dict[str, torch.Tensor]:
        # Standardize all UNI2-h tiers using training-fold-only global stats
        xg = (x_global.float() - self.x_mean_ref) / self.x_std_ref
        xt = (x_target.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
        xn = (x_neighbor.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
        xk8 = (x_knn8.float() - self.x_mean_ref) / self.x_std_ref
        xk32 = (x_knn32.float() - self.x_mean_ref) / self.x_std_ref
        xsm = (x_slide_mean.float() - self.x_mean_ref) / self.x_std_ref
        xss = x_slide_std.float() / self.x_std_ref
        d_cues = (d_cues_raw.float() - self.d_feat_mean_ref) / self.d_feat_std_ref
        m_tb = mask_tb.float()

        if self.training and self.cfg.feat_jitter_std > 0.0:
            j = float(self.cfg.feat_jitter_std)
            xg = xg + torch.randn_like(xg) * j
            xt = xt + torch.randn_like(xt) * j
            xn = xn + torch.randn_like(xn) * j
            xk8 = xk8 + torch.randn_like(xk8) * j
            xk32 = xk32 + torch.randn_like(xk32) * j

        # Dual uncentered + slide-centered contrast
        xg_rel = xg - xsm

        # 1. Multi-scale representations
        q_spot = self.spot_q_enc(xg)
        h_target = self.target_attn(q_spot, xt)
        h_nbr = self.neighbor_attn(q_spot, xn, mask=m_tb)
        h_center = self.center_proj(torch.cat([xg, xg_rel, d_cues], dim=-1))
        h_graph = self.graph_proj(torch.cat([xk8, xk32], dim=-1))
        h_slide = self.slide_proj(torch.cat([xsm, xss], dim=-1))

        h_img = self._fuse(h_center, h_target, h_nbr, h_graph, h_slide)
        z_img = self.img_projector(h_img)

        # 2. Full-rank linear skip + 8-head deep ensemble readout
        xt_mean = xt.mean(dim=1)
        m_sum = m_tb.sum(dim=1, keepdim=True).clamp_min(1.0)
        xn_mean = (xn * m_tb.unsqueeze(-1)).sum(dim=1) / m_sum
        lin_in = torch.cat([xg, xg_rel, xt_mean, xn_mean, xk8, xk32, d_cues], dim=-1)
        pred_lin_delta = self.lin_skip(self.lin_drop(lin_in))

        ens_in = torch.cat([h_img, h_center, h_target, h_nbr, h_graph], dim=-1)
        head_deltas = torch.stack([hd(ens_in) for hd in self.ens_heads], dim=0)  # (E, B, G)
        ens_mean_delta = head_deltas.mean(dim=0)

        pred = self.y_mean_ref + self.skip_scale * pred_lin_delta + ens_mean_delta
        head_preds = self.y_mean_ref.unsqueeze(0) + self.skip_scale.unsqueeze(0) * pred_lin_delta.detach().unsqueeze(0) + head_deltas
        pred_lin = self.y_mean_ref + pred_lin_delta

        out: Dict[str, torch.Tensor] = {
            "h_img": h_img,
            "z_img": z_img,
            "pred": pred,
            "head_preds": head_preds,
            "pred_lin": pred_lin,
        }

        if compute_targets and y_log1p is not None and y_knn16 is not None:
            y_std = (y_log1p.float() - self.y_mean_ref) / self.y_std_ref
            yk_std = (y_knn16.float() - self.y_mean_ref) / self.y_std_ref
            h_rna = self.rna_encoder(torch.cat([y_std, yk_std], dim=-1))
            z_rna = self.rna_projector(h_rna)
            out["h_rna"] = h_rna
            out["z_rna"] = z_rna

            # True Masked Spatial JEPA (ZERO center-spot leakage!):
            # Hide the entire center spot (h_center & h_target) AND 40% of 5x5 neighbor tiles,
            # forcing the predictor to infer z_rna purely from surrounding tissue microenvironment.
            b = xg.shape[0]
            q_mask = self.mask_token_query.expand(b, -1)
            if self.training and self.cfg.nbr_mask_prob > 0.0:
                keep = (torch.rand_like(m_tb) > self.cfg.nbr_mask_prob).float()
                m_masked = m_tb * keep
                # Ensure at least one valid tile remains when m_tb had any valid tile
                empty = (m_masked.sum(dim=1, keepdim=True) < 0.5) & (m_tb.sum(dim=1, keepdim=True) >= 0.5)
                m_masked = torch.where(empty, m_tb, m_masked)
            else:
                m_masked = m_tb

            h_nbr_masked = self.neighbor_attn(q_mask, xn, mask=m_masked)
            h_c_mask = self.mask_token_center.expand(b, -1)
            h_t_mask = self.mask_token_target.expand(b, -1)
            h_img_masked = self._fuse(h_c_mask, h_t_mask, h_nbr_masked, h_graph, h_slide)
            z_img_masked = self.img_projector(h_img_masked)
            z_hat_masked = self.jepa_predictor(z_img_masked)
            z_hat_full = self.jepa_predictor(z_img)
            out["z_hat_masked"] = z_hat_masked
            out["z_hat_full"] = z_hat_full

        return out


class STPV4Loss(nn.Module):
    """Exact-scale MSE + Ensemble Head Supervision + Mild Batch Pearson (preserves shuf_r & id_lift)."""

    def __init__(
        self,
        w_mse: float = 1.0,
        w_ens: float = 0.50,
        w_corr: float = 0.15,
        w_lin: float = 0.25,
    ) -> None:
        super().__init__()
        self.w_mse = float(w_mse)
        self.w_ens = float(w_ens)
        self.w_corr = float(w_corr)
        self.w_lin = float(w_lin)

    @staticmethod
    def _batch_corr_loss(pred: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        pc = pred - pred.mean(dim=0, keepdim=True)
        tc = target - target.mean(dim=0, keepdim=True)
        pn = pc.norm(dim=0)
        tn = tc.norm(dim=0)
        active = (pn > 1e-6) & (tn > 1e-6)
        if not active.any():
            return pred.new_zeros(())
        cos = (pc[:, active] / pn[active] * (tc[:, active] / tn[active])).sum(dim=0)
        return 1.0 - cos.mean()

    def forward(
        self,
        pred: torch.Tensor,
        head_preds: torch.Tensor,
        pred_lin: torch.Tensor,
        y_log1p: torch.Tensor,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        p = pred.float()
        y = y_log1p.float()
        loss_mse = F.mse_loss(p, y)
        loss_ens = F.mse_loss(head_preds.float(), y.unsqueeze(0).expand_as(head_preds))
        loss_corr = self._batch_corr_loss(p, y)
        loss_lin = F.mse_loss(pred_lin.float(), y)
        total = (
            self.w_mse * loss_mse
            + self.w_ens * loss_ens
            + self.w_corr * loss_corr
            + self.w_lin * loss_lin
        )
        return total, {
            "loss_mse": float(loss_mse.detach().cpu()),
            "loss_ens": float(loss_ens.detach().cpu()),
            "loss_corr": float(loss_corr.detach().cpu()),
            "loss_lin": float(loss_lin.detach().cpu()),
        }


@dataclass
class STPV4TrainConfig:
    mode: str = "jepa_sadl"  # "jepa_sadl" | "supervised_only"
    epochs: int = 35
    batch_size: int = 256
    lr: float = 3e-4
    weight_decay: float = 0.03
    lin_weight_decay: float = 0.15
    warmup_frac: float = 0.06
    ema_decay: float = 0.995
    sigreg_slices: int = 256
    sigreg_points: int = 17
    lambda_jepa: float = 0.12
    lambda_D: float = 0.015
    lambda_S: float = 0.04
    w_mse: float = 1.0
    w_ens: float = 0.50
    w_corr: float = 0.15
    w_lin: float = 0.25
    grad_clip: float = 1.0
    use_amp: bool = True
    seed: int = 0
    device: str = "cpu"


def _compute_fold_stats_v4(
    train_slides: List[SlidePrecompV4],
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    xs = [s.x_global.float() for s in train_slides]
    ds = [s.d_cues.float() for s in train_slides]
    ys = [s.y_log1p.float() for s in train_slides]
    x_cat = torch.cat(xs, dim=0)
    d_cat = torch.cat(ds, dim=0)
    y_cat = torch.cat(ys, dim=0)
    return (
        x_cat.mean(dim=0),
        x_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        d_cat.mean(dim=0),
        d_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        y_cat.mean(dim=0),
        y_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
    )


def _gather_cross_slide_batch(
    slides: List[SlidePrecompV4],
    slide_ids: np.ndarray,
    spot_ids: np.ndarray,
    device: torch.device,
    include_targets: bool = True,
) -> Dict[str, torch.Tensor]:
    """Zero-copy RAM cross-slide batch gather (~1 ms/batch, avoids duplicating 6 GiB of features)."""
    b = len(slide_ids)
    # Group indices by slide so each slide does a single contiguous index_select
    order = np.argsort(slide_ids, kind="mergesort")
    s_sorted = slide_ids[order]
    i_sorted = spot_ids[order]
    uniq_s, splits = np.unique(s_sorted, return_index=True)
    splits_end = list(splits[1:]) + [b]

    xg_l, xt_l, xn_l, m_l, dc_l, k8_l, k32_l, sm_l, ss_l = [], [], [], [], [], [], [], [], []
    y_l, yk_l = [], []
    for s_idx, a, z in zip(uniq_s, splits, splits_end):
        sl = slides[int(s_idx)]
        idx_t = torch.from_numpy(i_sorted[a:z])
        c = z - a
        xg_l.append(sl.x_global.index_select(0, idx_t))
        xt_l.append(sl.x_target.index_select(0, idx_t))
        xn_l.append(sl.x_neighbor.index_select(0, idx_t))
        m_l.append(sl.mask_tb.index_select(0, idx_t))
        dc_l.append(sl.d_cues.index_select(0, idx_t))
        k8_l.append(sl.x_knn8.index_select(0, idx_t))
        k32_l.append(sl.x_knn32.index_select(0, idx_t))
        sm_l.append(sl.x_slide_mean.expand(c, -1))
        ss_l.append(sl.x_slide_std.expand(c, -1))
        if include_targets:
            y_l.append(sl.y_log1p.index_select(0, idx_t))
            yk_l.append(sl.y_knn16.index_select(0, idx_t))

    non_block = device.type == "cuda"
    batch: Dict[str, torch.Tensor] = {
        "x_global": torch.cat(xg_l, dim=0).to(device, non_blocking=non_block),
        "x_target": torch.cat(xt_l, dim=0).to(device, non_blocking=non_block),
        "x_neighbor": torch.cat(xn_l, dim=0).to(device, non_blocking=non_block),
        "mask_tb": torch.cat(m_l, dim=0).to(device, non_blocking=non_block),
        "d_cues": torch.cat(dc_l, dim=0).to(device, non_blocking=non_block),
        "x_knn8": torch.cat(k8_l, dim=0).to(device, non_blocking=non_block),
        "x_knn32": torch.cat(k32_l, dim=0).to(device, non_blocking=non_block),
        "x_slide_mean": torch.cat(sm_l, dim=0).to(device, non_blocking=non_block),
        "x_slide_std": torch.cat(ss_l, dim=0).to(device, non_blocking=non_block),
    }
    if include_targets:
        batch["y_log1p"] = torch.cat(y_l, dim=0).to(device, non_blocking=non_block)
        batch["y_knn16"] = torch.cat(yk_l, dim=0).to(device, non_blocking=non_block)
    return batch


@torch.no_grad()
def predict_stp_slide_v4(
    model: STPJEPAV4Model,
    slide: SlidePrecompV4,
    device: str = "cpu",
    chunk_size: int = 512,
) -> np.ndarray:
    """Pure 0-shot H&E inference returning `(N, G)` predicted `log1p` expression."""
    model.eval()
    dev = torch.device(device)
    n = slide.x_global.shape[0]
    preds: List[np.ndarray] = []
    sm = slide.x_slide_mean.to(dev)
    ss = slide.x_slide_std.to(dev)
    for start in range(0, n, chunk_size):
        end = min(n, start + chunk_size)
        c = end - start
        out = model(
            x_global=slide.x_global[start:end].to(dev),
            x_target=slide.x_target[start:end].to(dev),
            x_neighbor=slide.x_neighbor[start:end].to(dev),
            mask_tb=slide.mask_tb[start:end].to(dev),
            d_cues_raw=slide.d_cues[start:end].to(dev),
            x_knn8=slide.x_knn8[start:end].to(dev),
            x_knn32=slide.x_knn32[start:end].to(dev),
            x_slide_mean=sm.expand(c, -1),
            x_slide_std=ss.expand(c, -1),
            compute_targets=False,
        )
        preds.append(out["pred"].detach().cpu().numpy().astype(np.float64))
    return np.concatenate(preds, axis=0)


def _update_ema(ema_model: nn.Module, model: nn.Module, decay: float) -> None:
    with torch.no_grad():
        for p_ema, p in zip(ema_model.parameters(), model.parameters()):
            p_ema.mul_(decay).add_(p.detach(), alpha=1.0 - decay)
        for b_ema, b in zip(ema_model.buffers(), model.buffers()):
            b_ema.copy_(b)


def train_and_select_stp_v4_fold(
    model: STPJEPAV4Model,
    train_slides: List[SlidePrecompV4],
    val_slides: List[SlidePrecompV4],
    hmhvg_idx: np.ndarray,
    cfg: STPV4TrainConfig,
) -> Tuple[Dict[str, torch.Tensor], Dict]:
    """Train with shuffled cross-slide mini-batches and select best epoch (raw/EMA) strictly on val_slides."""
    if cfg.mode not in ("jepa_sadl", "supervised_only"):
        raise ValueError(f"Unknown mode: {cfg.mode}")

    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    dev = torch.device(cfg.device)
    model.to(dev)

    model.set_fold_stats(*_compute_fold_stats_v4(train_slides))

    ema_model = copy.deepcopy(model).to(dev)
    ema_model.eval()
    for p in ema_model.parameters():
        p.requires_grad_(False)

    # Flat index table over all training spots across all training slides
    all_slide_ids = np.concatenate(
        [np.full(s.x_global.shape[0], i, dtype=np.int32) for i, s in enumerate(train_slides)]
    )
    all_spot_ids = np.concatenate(
        [np.arange(s.x_global.shape[0], dtype=np.int64) for s in train_slides]
    )
    n_total = len(all_slide_ids)
    bs = min(int(cfg.batch_size), n_total)
    steps_per_epoch = max(1, (n_total + bs - 1) // bs)
    total_steps = max(1, cfg.epochs * steps_per_epoch)
    warmup_steps = max(1, int(cfg.warmup_frac * total_steps))

    sigreg_fn = SIGRegLoss(num_slices=cfg.sigreg_slices, num_points=cfg.sigreg_points).to(dev)
    sadl_fn = SADLLoss().to(dev)
    loss_fn = STPV4Loss(
        w_mse=cfg.w_mse, w_ens=cfg.w_ens, w_corr=cfg.w_corr, w_lin=cfg.w_lin
    ).to(dev)

    lin_params, other_params = [], []
    for name, param in model.named_parameters():
        if not param.requires_grad:
            continue
        if name.startswith("lin_skip."):
            lin_params.append(param)
        else:
            other_params.append(param)
    param_groups = [{"params": other_params, "weight_decay": cfg.weight_decay}]
    if lin_params:
        param_groups.append({"params": lin_params, "weight_decay": cfg.lin_weight_decay})

    optimizer = torch.optim.AdamW(param_groups, lr=cfg.lr)

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return 0.03 + 0.97 * 0.5 * (1.0 + math.cos(math.pi * prog))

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
        perm = rng.permutation(n_total)
        agg: Dict[str, List[float]] = {}
        track_telem = (epoch == 0) or ((epoch + 1) % 5 == 0) or ((epoch + 1) == cfg.epochs)

        for bi, start in enumerate(range(0, n_total, bs)):
            end = min(n_total, start + bs)
            if end - start < 8 and n_total >= 16:
                continue  # skip tiny degenerate tail batch for clean correlation/SIGReg stats
            sel = perm[start:end]
            batch = _gather_cross_slide_batch(
                train_slides, all_slide_ids[sel], all_spot_ids[sel], dev, include_targets=True
            )

            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_global=batch["x_global"],
                    x_target=batch["x_target"],
                    x_neighbor=batch["x_neighbor"],
                    mask_tb=batch["mask_tb"],
                    d_cues_raw=batch["d_cues"],
                    x_knn8=batch["x_knn8"],
                    x_knn32=batch["x_knn32"],
                    x_slide_mean=batch["x_slide_mean"],
                    x_slide_std=batch["x_slide_std"],
                    y_log1p=(batch["y_log1p"] if use_jepa else None),
                    y_knn16=(batch["y_knn16"] if use_jepa else None),
                    compute_targets=use_jepa,
                )

            loss, stats = loss_fn(out["pred"], out["head_preds"], out["pred_lin"], batch["y_log1p"])

            if use_jepa:
                z_target = out["z_rna"].detach() if model.cfg.stop_grad_target else out["z_rna"]
                jepa_masked = F.smooth_l1_loss(out["z_hat_masked"], z_target)
                jepa_full = F.smooth_l1_loss(out["z_hat_full"], z_target)
                jepa_loss = jepa_masked + 0.25 * jepa_full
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

            eff_decay = min(float(cfg.ema_decay), float(step_count) / float(step_count + 20))
            _update_ema(ema_model, model, eff_decay)

            stats["loss_total"] = float(loss.detach().cpu())
            if track_telem and bi >= max(0, steps_per_epoch - 4):
                stats.update(collapse_telemetry(out["h_img"], prefix="H_img"))
                if "h_rna" in out:
                    stats.update(collapse_telemetry(out["h_rna"], prefix="H_rna"))
            for k, v in stats.items():
                agg.setdefault(k, []).append(v)

        # Evaluate EVERY epoch strictly on official val_slides (fast: ~0.25s/slide)
        for is_ema, cand_m in ((False, model), (True, ema_model)):
            val_r_list, val_hm_list, val_gene_rows = [], [], []
            for vs in val_slides:
                pred_v = predict_stp_slide_v4(cand_m, vs, device=cfg.device)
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
        if (epoch + 1) == 1 or (epoch + 1) % 5 == 0 or (epoch + 1) == cfg.epochs:
            print(
                f"  [epoch {epoch + 1:02d}/{cfg.epochs}] mode={cfg.mode} "
                f"mse={ep_stats['loss_mse']:.4f} corr={ep_stats['loss_corr']:.4f} "
                f"jepa={ep_stats.get('loss_jepa', 0.0):.4f} "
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
        "steps_run": int(step_count),
        "best_val_all_302": float(best_val_all302),
        "best_val_score": float(best_val_score),
        "telemetry": last_telem,
    }


def run_stp_benchmark_v4(
    slides: Dict[str, STPSlideSample],
    rows: List[Dict[str, str]],
    total_genes: List[str],
    hmhvg_idx: np.ndarray,
    out_dir: Path,
    modes: Sequence[str] = ("jepa_sadl", "supervised_only"),
    seeds: Sequence[int] = (0,),
    epochs: int = 35,
    batch_size: int = 256,
    d_model: int = 512,
    n_heads: int = 8,
    n_ensemble: int = 8,
    device: str = "auto",
    use_amp: bool = True,
    upstream_models_dir: Optional[Path] = None,
) -> Dict:
    """Run exact 5-fold official STP-Bench v4 evaluation and compare against official upstream models."""
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"

    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    pred_dir = out_dir / "preds"
    weights_dir = out_dir / "weights"
    done_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)
    weights_dir.mkdir(parents=True, exist_ok=True)

    print("[v4] Precomputing self-excluded multi-scale spatial contexts per slide...", flush=True)
    t_pre = time.time()
    pre_slides: Dict[str, SlidePrecompV4] = {sid: _precompute_slide_context(s) for sid, s in slides.items()}
    print(f"[v4] Precomputed {len(pre_slides)} slides in {time.time() - t_pre:.1f}s", flush=True)

    fold_cols = sorted(k for k in rows[0].keys() if k.startswith("fold_"))
    folds = [int(c.split("_")[1]) for c in fold_cols]
    sample0 = next(iter(pre_slides.values()))
    img_dim = int(sample0.x_global.shape[1])
    n_genes = len(total_genes)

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
                tr_slides = [pre_slides[sid] for sid in tr_ids]
                va_slides = [pre_slides[sid] for sid in va_ids]
                te_slides = [pre_slides[sid] for sid in te_ids]

                t0 = time.time()
                mcfg = STPJEPAV4Config(
                    img_dim=img_dim,
                    n_genes=n_genes,
                    d_model=d_model,
                    d_proj=d_model,
                    n_heads=n_heads,
                    n_ensemble=n_ensemble,
                    ens_hidden=d_model,
                )
                model = STPJEPAV4Model(mcfg)
                tcfg = STPV4TrainConfig(
                    mode=mode,
                    epochs=epochs,
                    batch_size=batch_size,
                    sigreg_slices=256 if img_dim >= 256 else 64,
                    use_amp=(use_amp and device == "cuda"),
                    seed=int(seed),
                    device=device,
                )
                best_state, tr_meta = train_and_select_stp_v4_fold(
                    model, tr_slides, va_slides, hmhvg_idx, tcfg
                )

                test_slides_out: Dict[str, Dict[str, float]] = {}
                fold_r_rows: List[np.ndarray] = []
                for ts in te_slides:
                    pred_t = predict_stp_slide_v4(model, ts, device=device)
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
                    pred_v = predict_stp_slide_v4(model, vs, device=device)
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
        "# STP-Bench Lung (`ncche/xenium`, 16 slides, 302 genes, 5 folds) — JEPA-Zero-STP v4 Results",
        "",
        "| Model | `genewise_302_median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `all_302` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |",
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
            f"| **`JEPA-Zero-STP v4 ({tag})`** | **{blk['genewise_302_median']:.4f}** | "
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
    parser = argparse.ArgumentParser(description="JEPA-Zero-STP v4 official STP-Bench runner")
    parser.add_argument("--mode", choices=["pilot", "ncche_xenium"], default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=Path("/data/stp_data"))
    parser.add_argument("--meta-dir", type=Path, default=Path("/data/stp_meta"))
    parser.add_argument("--upstream-models-dir", type=Path, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--n-ensemble", type=int, default=None)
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
        batch_size = args.batch_size or 64
        d_model = args.d_model or 64
        n_heads = 4
        n_ensemble = args.n_ensemble or 4
    else:
        slides, rows, total_genes, hmhvg_idx = load_stp_ncche_xenium(
            data_dir=args.data_dir, meta_dir=args.meta_dir, verify_official_hashes=True
        )
        epochs = args.epochs or 35
        batch_size = args.batch_size or 256
        d_model = args.d_model or 512
        n_heads = 8
        n_ensemble = args.n_ensemble or 8

    run_stp_benchmark_v4(
        slides=slides,
        rows=rows,
        total_genes=total_genes,
        hmhvg_idx=hmhvg_idx,
        out_dir=args.out,
        modes=modes,
        seeds=seeds,
        epochs=epochs,
        batch_size=batch_size,
        d_model=d_model,
        n_heads=n_heads,
        n_ensemble=n_ensemble,
        device=args.device,
        use_amp=(not args.no_amp),
        upstream_models_dir=args.upstream_models_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
