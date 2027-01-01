"""Unified MorphoJEPA architecture for zero-shot H&E -> Spatial Transcriptomics.

One single backbone (`MorphoJEPAModel`) shared across BOTH cross-study Visium (`hest-381`,
multinomial CGL readout) and multi-scale Xenium/Visium STP-Bench (`stp-ncche-xenium` and
multi-organ cohorts, `log1p` regression readout), with clean flags for paper ablations:

1. Unified 5-Scale Spatial Context (`d_model = 512`, no 256-dim bottleneck):
   - Center spot `x_global` with dual uncentered + slide-centered contrast + pre-LN density cues.
   - Self-excluded physical spatial graph context (`x_knn8` local 180 um + `x_knn32` mesoscale 450 um).
   - Whole-slide global descriptor (`x_slide_mean`, `x_slide_std`).
   - Optional multi-resolution 2D positional cross-attention over `3x3 target` & `5x5 neighbor`
     tiles when available (enabled automatically on STP-Bench; zero overhead on single-scale HEST).
2. Zero-Leakage True Masked Spatial JEPA (`use_jepa=True`, removed completely at test time):
   - Training-only Spatial RNA Target Encoder over `[y_std, y_knn16_std]`.
   - Hides the ENTIRE center spot (`mask_token_center`, plus `mask_token_target` & 40% neighbor drop
     when multi-tile) and predicts `z_rna.detach()` purely from self-excluded surrounding tissue
     context, paired with light rank-preserving `SIGReg + SADL`.
3. Dual-Task Readout Heads (same backbone, task-appropriate likelihood):
   - `readout_type="log1p"` (STP-Bench): `y_mean_ref + skip_scale * lin_skip + mean_k ens_head_k`
   - `readout_type="cgl_multinomial"` (HEST Visium):
     `log_p_ref + b_macro(slide) + slide_gate * (skip_scale * lin_skip + mean_k ens_head_k)`
4. Clean Ablation Controls (for publishable component attribution):
   - `use_jepa`: True (Masked Spatial JEPA) vs False (`supervised_only`)
   - `use_spatial_context`: True (5-scale) vs False (center-spot only)
   - `n_ensemble`: 8 (deep ensemble) vs 1 (single head)
   - `use_linear_skip`: True vs False
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import torch
from scipy.spatial import cKDTree
from torch import nn
from torch.nn import functional as F

try:
    from .model import Projector
    from .stp_bench_jepa import StructuredTileCrossAttention, _extract_density_cues
except ImportError:
    from model import Projector
    from stp_bench_jepa import StructuredTileCrossAttention, _extract_density_cues


def extract_single_scale_density_cues(
    x_global: torch.Tensor,
    x_knn8: torch.Tensor,
    x_knn32: torch.Tensor,
) -> torch.Tensor:
    """8 pre-LayerNorm physical/density cues for single-scale spot slides (HEST Visium)."""
    xg = x_global.float()
    xk8 = x_knn8.float()
    xk32 = x_knn32.float()

    norm_g = torch.log1p(torch.linalg.norm(xg, dim=-1, keepdim=True))
    norm_k8 = torch.log1p(torch.linalg.norm(xk8, dim=-1, keepdim=True))
    norm_k32 = torch.log1p(torch.linalg.norm(xk32, dim=-1, keepdim=True))
    diff_8 = torch.log1p(torch.linalg.norm(xg - xk8, dim=-1, keepdim=True))
    diff_32 = torch.log1p(torch.linalg.norm(xg - xk32, dim=-1, keepdim=True))
    cos_8 = F.cosine_similarity(xg, xk8, dim=-1, eps=1e-6).unsqueeze(-1)
    cos_32 = F.cosine_similarity(xg, xk32, dim=-1, eps=1e-6).unsqueeze(-1)
    cos_8_32 = F.cosine_similarity(xk8, xk32, dim=-1, eps=1e-6).unsqueeze(-1)
    return torch.cat([norm_g, norm_k8, norm_k32, diff_8, diff_32, cos_8, cos_32, cos_8_32], dim=-1)


def compute_self_excluded_knn(
    mat: torch.Tensor,
    coords_um: torch.Tensor,
    k: int,
    sigma_um: float,
    exclude_self: bool = True,
) -> torch.Tensor:
    """Chunked Gaussian physical-distance spatial average strictly within one slide."""
    m_f = mat.float()
    n = int(m_f.shape[0])
    if n <= 1:
        return m_f.clone()
    pts = coords_um.detach().cpu().numpy().astype(np.float64)
    k_eff = min(int(k) + (1 if exclude_self else 0), n)
    tree = cKDTree(pts)
    dists, idx = tree.query(pts, k=k_eff)
    if k_eff == 1:
        dists = dists[:, None]
        idx = idx[:, None]

    weights = np.exp(-0.5 * (dists / max(float(sigma_um), 1.0)) ** 2)
    if exclude_self and k_eff > 1:
        self_mask = idx == np.arange(n)[:, None]
        weights[self_mask] = 0.0
    row_sum = weights.sum(axis=1, keepdims=True)
    zero_rows = row_sum[:, 0] <= 1e-12
    if np.any(zero_rows):
        weights[zero_rows] = 1.0
        row_sum = weights.sum(axis=1, keepdims=True)
    weights = (weights / row_sum).astype(np.float32)

    idx_t = torch.from_numpy(idx.astype(np.int64))
    w_t = torch.from_numpy(weights)
    out = torch.empty_like(m_f)
    chunk = 1024
    for start in range(0, n, chunk):
        end = min(n, start + chunk)
        nbr = m_f[idx_t[start:end]]
        out[start:end] = (nbr * w_t[start:end].unsqueeze(-1)).sum(dim=1)
    return out


class ResidualMLPBlock(nn.Module):
    """Pre-Norm GELU residual MLP block."""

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


@dataclass
class MorphoJEPAConfig:
    img_dim: int = 1536
    n_genes: int = 302
    d_model: int = 512
    d_proj: int = 512
    n_heads: int = 8
    has_tiles: bool = True
    n_target_tiles: int = 9
    n_neighbor_tiles: int = 25
    n_density_cues: int = 8
    n_ensemble: int = 8
    ens_hidden: int = 512
    dropout: float = 0.30
    lin_dropout: float = 0.30
    macro_dropout: float = 0.35
    feat_jitter_std: float = 0.02
    nbr_mask_prob: float = 0.40
    readout_type: str = "log1p"  # "log1p" (STP-Bench) | "cgl_multinomial" (HEST Visium)
    use_spatial_context: bool = True
    use_linear_skip: bool = True
    stop_grad_target: bool = True


class MorphoJEPAModel(nn.Module):
    """Unified MorphoJEPA model for both STP-Bench (`log1p`) and cross-study HEST (`cgl_multinomial`)."""

    def __init__(self, cfg: MorphoJEPAConfig) -> None:
        super().__init__()
        if cfg.readout_type not in ("log1p", "cgl_multinomial"):
            raise ValueError(f"Unknown readout_type: {cfg.readout_type}")
        self.cfg = cfg

        # 0. Training-fold standardization & prior buffers (zero val/test leakage)
        self.register_buffer("x_mean_ref", torch.zeros(1, cfg.img_dim))
        self.register_buffer("x_std_ref", torch.ones(1, cfg.img_dim))
        self.register_buffer("d_feat_mean_ref", torch.zeros(1, cfg.n_density_cues))
        self.register_buffer("d_feat_std_ref", torch.ones(1, cfg.n_density_cues))
        self.register_buffer("y_mean_ref", torch.zeros(1, cfg.n_genes))
        self.register_buffer("y_std_ref", torch.ones(1, cfg.n_genes))
        self.register_buffer("log_p_ref", torch.zeros(1, cfg.n_genes))

        # 1. Multi-resolution tile cross-attention (only instantiated when has_tiles=True)
        if cfg.has_tiles:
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
            self.mask_token_target = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)
            self.mask_token_query = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)
        else:
            self.spot_q_enc = None
            self.target_attn = None
            self.neighbor_attn = None
            self.mask_token_target = None
            self.mask_token_query = None

        # 2. Core scale encoders (shared across single-scale HEST and multi-tile STP-Bench!)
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
        self.mask_token_center = nn.Parameter(torch.randn(1, cfg.d_model) * 0.02)

        n_scales = 5 if cfg.has_tiles else 3
        self.fuse_in = nn.Sequential(
            nn.Linear(n_scales * cfg.d_model, cfg.d_model),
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

        # 3. Training-only Spatial RNA Target Encoder (removed completely at test time)
        self.rna_encoder = nn.Sequential(
            nn.Linear(2 * cfg.n_genes, cfg.d_model),
            nn.LayerNorm(cfg.d_model),
            nn.GELU(),
            nn.Dropout(0.15),
            ResidualMLPBlock(cfg.d_model, hidden_mult=2, dropout=0.15),
        )
        self.rna_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")

        # 4. Full-rank multi-scale linear skip
        lin_in_dim = (6 * cfg.img_dim + cfg.n_density_cues) if cfg.has_tiles else (4 * cfg.img_dim + cfg.n_density_cues)
        self.lin_drop = nn.Dropout(cfg.lin_dropout)
        self.lin_skip = nn.Linear(lin_in_dim, cfg.n_genes)
        nn.init.normal_(self.lin_skip.weight, std=0.002)
        nn.init.zeros_(self.lin_skip.bias)
        self.skip_scale = nn.Parameter(torch.full((1, cfg.n_genes), 0.5))

        # 5. Multi-Head Deep Ensemble Readout (K diverse heads, K=1 for single-head ablation)
        ens_scales = 5 if cfg.has_tiles else 3
        ens_in_dim = ens_scales * cfg.d_model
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
                for _ in range(max(1, int(cfg.n_ensemble)))
            ]
        )
        for head in self.ens_heads:
            nn.init.normal_(head[-1].weight, std=0.01)
            nn.init.zeros_(head[-1].bias)

        # 6. CGL Multinomial Macro Baseline + Slide Gate (used when readout_type == "cgl_multinomial")
        if cfg.readout_type == "cgl_multinomial":
            macro_rank = min(64, cfg.d_model)
            self.macro_drop = nn.Dropout(cfg.macro_dropout)
            self.macro_linear = nn.Sequential(
                nn.Linear(cfg.img_dim, macro_rank, bias=False),
                nn.Linear(macro_rank, cfg.n_genes),
            )
            nn.init.normal_(self.macro_linear[0].weight, std=0.01)
            nn.init.zeros_(self.macro_linear[1].weight)
            nn.init.zeros_(self.macro_linear[1].bias)
            self.macro_mlp = nn.Sequential(
                nn.Linear(2 * cfg.img_dim + cfg.d_model, cfg.d_model // 2),
                nn.LayerNorm(cfg.d_model // 2),
                nn.GELU(),
                nn.Dropout(cfg.macro_dropout),
                nn.Linear(cfg.d_model // 2, cfg.n_genes),
            )
            nn.init.normal_(self.macro_mlp[-1].weight, std=0.005)
            nn.init.zeros_(self.macro_mlp[-1].bias)
            self.slide_gate_head = nn.Sequential(
                nn.Linear(cfg.d_model, 64),
                nn.GELU(),
                nn.Linear(64, 1),
            )
            nn.init.zeros_(self.slide_gate_head[-1].weight)
            nn.init.zeros_(self.slide_gate_head[-1].bias)
        else:
            self.macro_drop = None
            self.macro_linear = None
            self.macro_mlp = None
            self.slide_gate_head = None

    def set_fold_stats(
        self,
        x_mean: torch.Tensor,
        x_std: torch.Tensor,
        d_feat_mean: torch.Tensor,
        d_feat_std: torch.Tensor,
        y_mean: torch.Tensor,
        y_std: torch.Tensor,
        p_ref: Optional[np.ndarray] = None,
    ) -> None:
        dev = self.y_mean_ref.device
        self.x_mean_ref.copy_(torch.as_tensor(x_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.x_std_ref.copy_(torch.as_tensor(x_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.d_feat_mean_ref.copy_(torch.as_tensor(d_feat_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.d_feat_std_ref.copy_(torch.as_tensor(d_feat_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        self.y_mean_ref.copy_(torch.as_tensor(y_mean, dtype=torch.float32, device=dev).reshape(1, -1))
        self.y_std_ref.copy_(torch.as_tensor(y_std, dtype=torch.float32, device=dev).reshape(1, -1).clamp_min(1e-3))
        if p_ref is not None:
            p = np.asarray(p_ref, dtype=np.float64).reshape(-1)
            p = np.maximum(p, 1e-12)
            p = p / p.sum()
            lp = np.log(p)
            lp = lp - lp.mean()
            self.log_p_ref.copy_(torch.as_tensor(lp, dtype=torch.float32, device=dev).reshape(1, -1))

    def _fuse(self, parts: List[torch.Tensor]) -> torch.Tensor:
        return self.fuse_blocks(self.fuse_in(torch.cat(parts, dim=-1)))

    def forward(
        self,
        x_global: torch.Tensor,
        d_cues_raw: torch.Tensor,
        x_knn8: torch.Tensor,
        x_knn32: torch.Tensor,
        x_slide_mean: torch.Tensor,
        x_slide_std: torch.Tensor,
        x_target: Optional[torch.Tensor] = None,
        x_neighbor: Optional[torch.Tensor] = None,
        mask_tb: Optional[torch.Tensor] = None,
        y_target: Optional[torch.Tensor] = None,
        y_knn16: Optional[torch.Tensor] = None,
        compute_targets: bool = False,
    ) -> Dict[str, torch.Tensor]:
        xg = (x_global.float() - self.x_mean_ref) / self.x_std_ref
        xk8 = (x_knn8.float() - self.x_mean_ref) / self.x_std_ref
        xk32 = (x_knn32.float() - self.x_mean_ref) / self.x_std_ref
        xsm = (x_slide_mean.float() - self.x_mean_ref) / self.x_std_ref
        xss = x_slide_std.float() / self.x_std_ref
        d_cues = (d_cues_raw.float() - self.d_feat_mean_ref) / self.d_feat_std_ref

        if self.training and self.cfg.feat_jitter_std > 0.0:
            j = float(self.cfg.feat_jitter_std)
            xg = xg + torch.randn_like(xg) * j
            xk8 = xk8 + torch.randn_like(xk8) * j
            xk32 = xk32 + torch.randn_like(xk32) * j

        # Ablation hook: disable surrounding spatial context if use_spatial_context=False
        if not self.cfg.use_spatial_context:
            xk8 = torch.zeros_like(xk8)
            xk32 = torch.zeros_like(xk32)

        xg_rel = xg - xsm
        h_center = self.center_proj(torch.cat([xg, xg_rel, d_cues], dim=-1))
        h_graph = self.graph_proj(torch.cat([xk8, xk32], dim=-1))
        h_slide = self.slide_proj(torch.cat([xsm, xss], dim=-1))

        if self.cfg.has_tiles:
            assert x_target is not None and x_neighbor is not None and mask_tb is not None
            xt = (x_target.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
            xn = (x_neighbor.float() - self.x_mean_ref.unsqueeze(1)) / self.x_std_ref.unsqueeze(1)
            m_tb = mask_tb.float()
            if self.training and self.cfg.feat_jitter_std > 0.0:
                j = float(self.cfg.feat_jitter_std)
                xt = xt + torch.randn_like(xt) * j
                xn = xn + torch.randn_like(xn) * j
            if not self.cfg.use_spatial_context:
                xn = torch.zeros_like(xn)
            q_spot = self.spot_q_enc(xg)
            h_target = self.target_attn(q_spot, xt)
            h_nbr = self.neighbor_attn(q_spot, xn, mask=m_tb)

            h_img = self._fuse([h_center, h_target, h_nbr, h_graph, h_slide])
            ens_in = torch.cat([h_img, h_center, h_target, h_nbr, h_graph], dim=-1)

            xt_mean = xt.mean(dim=1)
            m_sum = m_tb.sum(dim=1, keepdim=True).clamp_min(1.0)
            xn_mean = (xn * m_tb.unsqueeze(-1)).sum(dim=1) / m_sum
            lin_in = torch.cat([xg, xg_rel, xt_mean, xn_mean, xk8, xk32, d_cues], dim=-1)
        else:
            xt = xn = m_tb = None
            h_img = self._fuse([h_center, h_graph, h_slide])
            ens_in = torch.cat([h_img, h_center, h_graph], dim=-1)
            lin_in = torch.cat([xg, xg_rel, xk8, xk32, d_cues], dim=-1)

        z_img = self.img_projector(h_img)

        # Readout branches
        pred_lin_delta = self.lin_skip(self.lin_drop(lin_in))
        if not self.cfg.use_linear_skip:
            pred_lin_delta = pred_lin_delta * 0.0

        head_deltas = torch.stack([hd(ens_in) for hd in self.ens_heads], dim=0)  # (E, B, G)
        ens_mean_delta = head_deltas.mean(dim=0)

        out: Dict[str, torch.Tensor] = {
            "h_img": h_img,
            "z_img": z_img,
        }

        if self.cfg.readout_type == "log1p":
            pred = self.y_mean_ref + self.skip_scale * pred_lin_delta + ens_mean_delta
            head_preds = (
                self.y_mean_ref.unsqueeze(0)
                + self.skip_scale.unsqueeze(0) * pred_lin_delta.detach().unsqueeze(0)
                + head_deltas
            )
            pred_lin = self.y_mean_ref + pred_lin_delta
            out["pred"] = pred
            out["head_preds"] = head_preds
            out["pred_lin"] = pred_lin
        else:
            # CGL Multinomial Readout (for cross-study HEST Visium):
            # b_slide is anchored at fold log_p_ref + low-rank macro skip + regularized macro MLP
            # u_spatial = slide_gate * (skip_scale * pred_lin_delta + ens_mean_delta)
            b_slide = (
                self.log_p_ref
                + self.macro_linear(self.macro_drop(xsm))
                + self.macro_mlp(torch.cat([xsm, xss, h_slide], dim=-1))
            )
            b_slide = b_slide - b_slide.mean(dim=-1, keepdim=True)
            slide_gate = 2.0 * torch.sigmoid(self.slide_gate_head(h_slide))  # (B, 1) in (0, 2)

            u_raw = self.skip_scale * pred_lin_delta + ens_mean_delta
            u_spatial = slide_gate * u_raw
            logits = b_slide + u_spatial
            out["b_slide"] = b_slide
            out["u_spatial"] = u_spatial
            out["logits"] = logits
            out["head_u"] = slide_gate.unsqueeze(0) * (
                self.skip_scale.unsqueeze(0) * pred_lin_delta.detach().unsqueeze(0) + head_deltas
            )
            out["slide_gate"] = slide_gate

        if compute_targets and y_target is not None and y_knn16 is not None:
            y_std = (y_target.float() - self.y_mean_ref) / self.y_std_ref
            yk_std = (y_knn16.float() - self.y_mean_ref) / self.y_std_ref
            h_rna = self.rna_encoder(torch.cat([y_std, yk_std], dim=-1))
            z_rna = self.rna_projector(h_rna)
            out["h_rna"] = h_rna
            out["z_rna"] = z_rna

            # Zero-leakage True Masked Spatial JEPA: hide center spot completely and predict z_rna
            # purely from surrounding self-excluded tissue context!
            b = xg.shape[0]
            h_c_mask = self.mask_token_center.expand(b, -1)
            if self.cfg.has_tiles:
                assert xn is not None and m_tb is not None
                q_mask = self.mask_token_query.expand(b, -1)
                if self.training and self.cfg.nbr_mask_prob > 0.0:
                    keep = (torch.rand_like(m_tb) > self.cfg.nbr_mask_prob).float()
                    m_masked = m_tb * keep
                    empty = (m_masked.sum(dim=1, keepdim=True) < 0.5) & (m_tb.sum(dim=1, keepdim=True) >= 0.5)
                    m_masked = torch.where(empty, m_tb, m_masked)
                else:
                    m_masked = m_tb
                h_nbr_masked = self.neighbor_attn(q_mask, xn, mask=m_masked)
                h_t_mask = self.mask_token_target.expand(b, -1)
                h_img_masked = self._fuse([h_c_mask, h_t_mask, h_nbr_masked, h_graph, h_slide])
            else:
                h_img_masked = self._fuse([h_c_mask, h_graph, h_slide])

            z_img_masked = self.img_projector(h_img_masked)
            out["z_hat_masked"] = self.jepa_predictor(z_img_masked)
            out["z_hat_full"] = self.jepa_predictor(z_img)

        return out
