"""JEPA-Zero (`ZeroShotSpatialJEPA`): Multi-Scale Spatial JEPA + Component-Guided Multinomial Readout.

Designed specifically for pure 0-shot H&E -> Spatial Transcriptomics (zero target-slide RNA):
1. `GlobalSlideContext`: MIL-style gated attention pooling over uncentered UNI2-h features
   + slide mean/std -> `K_reg` whole-slide summary tokens + global descriptor `g_slide`.
   Fixes v5's slide-centering blind spot on `G_const` while providing organ/tissue context.
2. `MultiScaleSpatialEncoder`: Local k-NN Spatial Transformer (`k=32`, <=700 um) + O(N * K_reg)
   global slide-token cross-attention + global FiLM conditioning on slide-centered features.
3. Explicit Component-Guided Multinomial Decomposition (Neural CGL-Multinomial):
       logits_i = b_slide(X_img) + alpha_spatial * Delta_i(Z_hat_0, g_slide)
   where `Delta_i` is strictly zero-mean across spots on every slide (`mean_i(Delta_i) == 0`).
4. `CGLMultinomialLoss`: Jointly supervises:
   - Macro slide baseline `b_slide` against pooled slide counts (optimizes `G_const`)
   - Oracle-intercept within-slide multinomial NLL `log(p_slide) + alpha * Delta_i`
     (optimizes `L_equal` / `L_matched` with zero cross-study baseline interference!)
   - End-to-end joint multinomial NLL `b_slide + alpha * Delta_i` (optimizes `G_s`)
   - Within-slide positive gene correlation + explicit density-orthogonalization penalty
     (suppresses `shuf_r` density shortcuts and lifts `comp_delta_id_res`).
5. Training-only within-slide centered RNA Spatial Transformer + JEPA + SIGReg + SADL
   (removed completely at inference; zero target-slide RNA ever used).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import math
import torch
from torch import nn
from torch.nn import functional as F

try:
    from .masking import SpatialGraph, build_knn_graph
    from .model import LocalSpatialAttentionBlock, Projector, SpatialEncoder, SpatialPredictor
except ImportError:
    from masking import SpatialGraph, build_knn_graph
    from model import LocalSpatialAttentionBlock, Projector, SpatialEncoder, SpatialPredictor


@dataclass
class ZeroShotJEPAConfig:
    img_dim: int = 1536
    n_genes: int = 32
    d_model: int = 256
    d_proj: int = 256
    img_layers: int = 4
    rna_layers: int = 2
    pred_layers: int = 2
    n_heads: int = 8
    k_neighbors: int = 32
    max_radius_um: float = 700.0
    n_global_tokens: int = 4
    head_width: int = 256
    dropout: float = 0.15
    macro_dropout: float = 0.25
    micro_lin_dropout: float = 0.35
    stop_grad_target: bool = True


class GlobalSlideContext(nn.Module):
    """Extract whole-slide global summary tokens and descriptor from uncentered UNI2-h."""

    def __init__(
        self,
        img_dim: int,
        d_model: int,
        n_global_tokens: int = 4,
        dropout: float = 0.15,
    ) -> None:
        super().__init__()
        self.n_global_tokens = int(n_global_tokens)
        self.spot_proj = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        # Learnable compartment queries (e.g., tumor, stroma, immune, epithelium)
        self.queries = nn.Parameter(torch.randn(self.n_global_tokens, d_model) * 0.02)
        self.scale = d_model ** -0.5
        self.k_proj = nn.Linear(d_model, d_model)
        self.v_proj = nn.Linear(d_model, d_model)
        self.tok_norm = nn.LayerNorm(d_model)

        # Fuse attention-pooled summary + slide mean & std into a global descriptor g_slide
        self.stats_proj = nn.Sequential(
            nn.Linear(2 * img_dim + d_model, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
        )

    def forward(self, x_img: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return `(g_tokens (K, D), g_slide (1, D), x_mean (1, img_dim), x_std (1, img_dim))`."""
        xf = x_img.float()
        x_mean = xf.mean(dim=0, keepdim=True)
        if xf.shape[0] > 1:
            x_std = xf.std(dim=0, unbiased=False, keepdim=True)
        else:
            x_std = torch.zeros_like(x_mean)

        u = self.spot_proj(xf)  # (N, D)
        k = self.k_proj(u)
        v = self.v_proj(u)
        # Attention from K learnable slide queries to all N spots: O(N * K)
        attn_logits = (self.queries @ k.T) * self.scale  # (K, N)
        attn = F.softmax(attn_logits, dim=-1)
        g_tokens = self.tok_norm(attn @ v + self.queries)  # (K, D)

        pooled = g_tokens.mean(dim=0, keepdim=True)  # (1, D)
        g_slide = self.stats_proj(torch.cat([x_mean, x_std, pooled], dim=-1))  # (1, D)
        return g_tokens, g_slide, x_mean, x_std


class MultiScaleSpatialBlock(nn.Module):
    """Local k-NN Spatial Attention + lightweight Global Slide-Token Cross-Attention."""

    def __init__(
        self,
        d_model: int,
        n_heads: int,
        dropout: float = 0.15,
        init_scale: float = 0.2,
    ) -> None:
        super().__init__()
        self.local_block = LocalSpatialAttentionBlock(
            d_model=d_model,
            n_heads=n_heads,
            dropout=dropout,
            init_scale=init_scale,
        )
        self.d_model = d_model
        self.n_heads = n_heads
        self.d_head = d_model // n_heads
        self.scale = self.d_head ** -0.5

        self.g_norm_q = nn.LayerNorm(d_model)
        self.g_norm_kv = nn.LayerNorm(d_model)
        self.g_q = nn.Linear(d_model, d_model)
        self.g_kv = nn.Linear(d_model, 2 * d_model)
        self.g_out = nn.Linear(d_model, d_model)
        self.g_drop = nn.Dropout(dropout)
        self.g_ls = nn.Parameter(torch.full((d_model,), 0.1))

    def forward(self, x: torch.Tensor, graph: SpatialGraph, g_tokens: torch.Tensor) -> torch.Tensor:
        x = self.local_block(x, graph)
        n, d = x.shape
        k_tok = g_tokens.shape[0]

        q = self.g_q(self.g_norm_q(x)).view(n, self.n_heads, self.d_head)
        kv = self.g_kv(self.g_norm_kv(g_tokens)).view(k_tok, 2, self.n_heads, self.d_head)
        k_g, v_g = kv[:, 0], kv[:, 1]  # (K, H, dh)

        logits = torch.einsum("nhd,khd->nhk", q, k_g) * self.scale
        attn = self.g_drop(F.softmax(logits, dim=-1))
        out = torch.einsum("nhk,khd->nhd", attn, v_g).reshape(n, d)
        return x + self.g_ls * self.g_drop(self.g_out(out))


class MultiScaleSpatialEncoder(nn.Module):
    """Slide-centered local detail + global slide context conditioning -> H_img."""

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
        # FiLM conditioning from whole-slide context g_slide (organ/tissue-aware local features)
        self.film = nn.Linear(d_model, 2 * d_model)
        nn.init.zeros_(self.film.weight)
        nn.init.zeros_(self.film.bias)

        self.blocks = nn.ModuleList(
            [MultiScaleSpatialBlock(d_model, n_heads, dropout=dropout) for _ in range(n_layers)]
        )
        self.ctx_weight = nn.Parameter(torch.full((d_model,), 0.5))

    def forward(
        self,
        x_img: torch.Tensor,
        graph: SpatialGraph,
        g_tokens: torch.Tensor,
        g_slide: torch.Tensor,
    ) -> torch.Tensor:
        xf = x_img.float()
        if xf.shape[0] > 1:
            xf = xf - xf.mean(dim=0, keepdim=True)
        local = self.in_norm(self.in_linear(xf))
        gamma_beta = self.film(g_slide)  # (1, 2D)
        gamma, beta = gamma_beta.chunk(2, dim=-1)
        h = local * (1.0 + 0.25 * torch.tanh(gamma)) + 0.25 * beta
        for blk in self.blocks:
            h = blk(h, graph, g_tokens)
        return local + self.ctx_weight * (h - local)


class ZeroShotSpatialJEPA(nn.Module):
    """JEPA-Zero: Multi-Scale Spatial JEPA + Component-Guided Multinomial Readout."""

    def __init__(self, cfg: ZeroShotJEPAConfig) -> None:
        super().__init__()
        self.cfg = cfg

        # 1. Global whole-slide context extractor (uncentered UNI2-h)
        self.global_ctx = GlobalSlideContext(
            img_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_global_tokens=cfg.n_global_tokens,
            dropout=cfg.dropout,
        )

        # 2. Multi-scale H&E spatial encoder + projector
        self.img_encoder = MultiScaleSpatialEncoder(
            in_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_layers=cfg.img_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.img_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")

        # 3. Training-only within-slide RNA spatial encoder + projector (removed at test time)
        self.rna_encoder = SpatialEncoder(
            in_dim=cfg.n_genes,
            d_model=cfg.d_model,
            n_layers=cfg.rna_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.rna_projector = Projector(cfg.d_model, cfg.d_proj, norm="ln")

        # 4. Spatial predictor Z_img -> Z_hat_0
        self.predictor = SpatialPredictor(
            d_proj=cfg.d_proj,
            n_layers=cfg.pred_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )

        # 5. Component-Guided Multinomial Readout:
        #    (a) Macro slide baseline head b_slide = log(p_ref) + delta_b(X_img):
        #        Anchored at the fold's empirical source prior `p_ref` with a low-rank skip +
        #        regularized MLP so ~12 training studies cannot overfit `G_const`.
        self.register_buffer("log_p_ref", torch.zeros(1, cfg.n_genes))
        macro_rank = min(64, cfg.head_width)
        self.macro_drop = nn.Dropout(cfg.macro_dropout)
        self.macro_linear = nn.Sequential(
            nn.Linear(cfg.img_dim, macro_rank, bias=False),
            nn.Linear(macro_rank, cfg.n_genes),
        )
        self.macro_mlp = nn.Sequential(
            nn.Linear(2 * cfg.img_dim + cfg.d_model, cfg.head_width),
            nn.LayerNorm(cfg.head_width),
            nn.GELU(),
            nn.Dropout(cfg.macro_dropout),
            nn.Linear(cfg.head_width, cfg.n_genes),
        )
        # Small-scale init on residual macro/micro outputs so epoch 0 starts cleanly near p_ref.
        nn.init.normal_(self.macro_linear[-1].weight, std=0.01)
        nn.init.zeros_(self.macro_linear[-1].bias)
        nn.init.normal_(self.macro_mlp[-1].weight, std=0.01)
        nn.init.zeros_(self.macro_mlp[-1].bias)

        #    (b) Micro within-slide spatial contrast head Delta_i (zero-mean):
        #        1) Full-rank bottleneck-free linear skip from [x_c, x_nbr_c] (strict superset
        #           of CGL-Linear & CGL-Smooth, avoiding rank-256 bottleneck on 1321 genes).
        #        2) Multi-scale nonlinear Spatial JEPA contrast head on [Z_hat_0, g_slide].
        self.micro_lin_drop = nn.Dropout(cfg.micro_lin_dropout)
        self.micro_linear = nn.Linear(2 * cfg.img_dim, cfg.n_genes, bias=False)
        nn.init.normal_(self.micro_linear.weight, std=0.005)
        self.micro_head = nn.Sequential(
            nn.Linear(cfg.d_proj + cfg.d_model, cfg.head_width),
            nn.LayerNorm(cfg.head_width),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.head_width, cfg.n_genes),
        )
        nn.init.normal_(self.micro_head[-1].weight, std=0.01)
        nn.init.zeros_(self.micro_head[-1].bias)
        # Per-slide heterogeneity gate in (0, 2), initialized to exact 1.0 so homogeneous
        # slides can automatically damp noisy spatial amplitudes while heterogeneous slides keep full signal.
        self.slide_gate = nn.Sequential(
            nn.Linear(cfg.d_model, 32),
            nn.GELU(),
            nn.Linear(32, 1),
        )
        nn.init.zeros_(self.slide_gate[-1].weight)
        nn.init.zeros_(self.slide_gate[-1].bias)
        # Learnable positive spatial amplitude scale initialized smoothly near ~0.7
        self.raw_alpha_spatial = nn.Parameter(torch.tensor(math.log(math.expm1(0.7))))

        #    (c) Strictly decoupled total RNA mass head
        self.mass_head = nn.Sequential(
            nn.Linear(cfg.d_proj + cfg.d_model, cfg.head_width),
            nn.GELU(),
            nn.Linear(cfg.head_width, 1),
        )

    def set_p_ref(self, p_ref: torch.Tensor) -> None:
        """Anchor `b_slide` at the training fold's pooled gene prior `p_ref` (zero leakage)."""
        p = torch.as_tensor(p_ref, dtype=torch.float32, device=self.log_p_ref.device).reshape(1, -1)
        p = p.clamp_min(1e-10)
        p = p / p.sum(dim=-1, keepdim=True)
        log_p = torch.log(p)
        log_p = log_p - log_p.mean(dim=-1, keepdim=True)
        self.log_p_ref.copy_(log_p)

    @property
    def alpha_spatial(self) -> torch.Tensor:
        return F.softplus(self.raw_alpha_spatial)

    def forward(
        self,
        x_img: torch.Tensor,
        coords_um: torch.Tensor,
        y_comp: Optional[torch.Tensor] = None,
        graph: Optional[SpatialGraph] = None,
        compute_targets: bool = False,
        tau_override: Optional[float] = None,
        tau_macro_override: Optional[float] = None,
    ) -> Dict[str, torch.Tensor]:
        if graph is None:
            graph = build_knn_graph(
                coords_um, k=self.cfg.k_neighbors, max_radius_um=self.cfg.max_radius_um
            )

        # 1. Whole-slide context + multi-scale spatial encoding
        g_tokens, g_slide, x_mean, x_std = self.global_ctx(x_img)
        h_img = self.img_encoder(x_img, graph, g_tokens, g_slide)
        z_img = self.img_projector(h_img)
        z_hat_0 = self.predictor(z_img=z_img, graph=graph)

        # 2. Macro slide baseline b_slide = log(p_ref) + tau_m * b_slide_delta: (1, G)
        macro_in = torch.cat([x_mean, x_std, g_slide], dim=-1)
        b_slide_delta = self.macro_linear(self.macro_drop(x_mean)) + self.macro_mlp(macro_in)
        b_slide_delta = b_slide_delta - b_slide_delta.mean(dim=-1, keepdim=True)
        tau_m = 1.0 if tau_macro_override is None else float(tau_macro_override)
        b_slide = self.log_p_ref + tau_m * b_slide_delta

        # 3. Micro zero-mean within-slide spatial contrast Delta_i: (N, G)
        #    Combine full-rank centered [x_c, x_nbr_c] linear skip + multi-scale JEPA nonlinear head.
        xf = x_img.float()
        x_c = xf - x_mean if xf.shape[0] > 1 else torch.zeros_like(xf)
        nbr_x = x_c[graph.knn_idx]  # (N, k, img_dim)
        nbr_w = graph.knn_valid.float().unsqueeze(-1)  # (N, k, 1)
        x_nbr_c = (nbr_x * nbr_w).sum(dim=1) / nbr_w.sum(dim=1).clamp_min(1.0)
        delta_lin = self.micro_linear(self.micro_lin_drop(torch.cat([x_c, x_nbr_c], dim=-1)))

        g_exp = g_slide.expand(z_hat_0.shape[0], -1)
        delta_net = self.micro_head(torch.cat([z_hat_0, g_exp], dim=-1))
        raw_delta = delta_lin + delta_net
        if raw_delta.shape[0] > 1:
            delta_logits = raw_delta - raw_delta.mean(dim=0, keepdim=True)
        else:
            delta_logits = torch.zeros_like(raw_delta)

        gate = 2.0 * torch.sigmoid(self.slide_gate(g_slide))  # (1, 1) in (0, 2)
        alpha = self.alpha_spatial if tau_override is None else (self.alpha_spatial * float(tau_override))
        scaled_delta = (alpha * gate) * delta_logits
        comp_logits = b_slide + scaled_delta

        pred_probs = F.softmax(comp_logits, dim=-1)
        pred_mass = self.mass_head(torch.cat([z_img, g_exp], dim=-1)).clamp(-15.0, 15.0).exp()
        pred_counts = pred_mass * pred_probs

        out: Dict[str, torch.Tensor] = {
            "h_img": h_img,
            "z_img": z_img,
            "z_hat_0": z_hat_0,
            "g_slide": g_slide,
            "b_slide": b_slide,
            "b_slide_delta": b_slide_delta,
            "slide_gate": gate,
            "delta_logits": delta_logits,
            "scaled_delta": scaled_delta,
            "comp_logits": comp_logits,
            "pred_probs": pred_probs,
            "pred_mass": pred_mass,
            "pred_counts": pred_counts,
        }

        # 4. Training-only within-slide centered RNA target encodings
        if compute_targets and y_comp is not None:
            h_rna = self.rna_encoder(y_comp, graph)
            z_rna = self.rna_projector(h_rna)
            out["h_rna"] = h_rna
            out["z_rna"] = z_rna

        return out


class CGLMultinomialLoss(nn.Module):
    """Component-Guided Multinomial Loss + Density-Orthogonalization for 0-shot ST.

    Decomposes composition supervision cleanly into:
    1. `L_macro`: slide-level multinomial NLL on `b_slide` vs pooled slide counts (trains `G_const`).
    2. `L_within`: oracle-intercept within-slide equal-spot multinomial NLL on
       `sg(log p_slide) + scaled_delta` (trains `L_equal` / `L_matched` with zero baseline interference).
    3. `L_joint`: end-to-end equal-spot multinomial NLL on `b_slide + scaled_delta` (trains `G_s`).
    4. `L_corr`: within-slide positive gene correlation on `q_within`.
    5. `L_orth`: density-orthogonalization penalty penalizing correlation between predicted
       gene composition and spot total RNA mass (suppresses `shuf_r` density shortcut).
    6. `L_mass`: decoupled log1p total RNA mass MSE.
    """

    def __init__(
        self,
        w_macro: float = 0.5,
        w_within: float = 1.0,
        w_joint: float = 0.5,
        w_corr: float = 0.25,
        w_cp_mse: float = 0.0,
        w_orth: float = 0.15,
        w_mass: float = 0.5,
        w_gate_reg: float = 0.0,
    ) -> None:
        super().__init__()
        self.w_macro = float(w_macro)
        self.w_within = float(w_within)
        self.w_joint = float(w_joint)
        self.w_corr = float(w_corr)
        self.w_cp_mse = float(w_cp_mse)
        self.w_orth = float(w_orth)
        self.w_mass = float(w_mass)
        self.w_gate_reg = float(w_gate_reg)

    @staticmethod
    def _equal_mult_nll(logits: torch.Tensor, c: torch.Tensor, t_panel: torch.Tensor) -> torch.Tensor:
        valid = t_panel > 0
        if not valid.any():
            return logits.new_zeros(())
        log_q = F.log_softmax(logits.float(), dim=-1)
        nll = -(c * log_q).sum(dim=-1)
        return (nll[valid] / t_panel[valid].clamp_min(1.0)).mean()

    def forward(
        self,
        b_slide: torch.Tensor,
        scaled_delta: torch.Tensor,
        comp_logits: torch.Tensor,
        pred_mass: torch.Tensor,
        counts: torch.Tensor,
        totals: Optional[torch.Tensor] = None,
        slide_gate: Optional[torch.Tensor] = None,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        c = counts.float().clamp_min(0.0)
        t_panel = c.sum(dim=1)
        g = c.shape[1]

        # Empirical slide-pooled composition p_slide (smoothed with Jeffreys 0.5 prior)
        c_slide = c.sum(dim=0, keepdim=True)  # (1, G)
        p_slide = (c_slide + 0.5) / (c_slide.sum() + 0.5 * float(g))
        log_p_slide = torch.log(p_slide.clamp_min(1e-10)).detach()

        # 1. Macro loss: slide baseline b_slide vs empirical pooled slide composition
        log_q_macro = F.log_softmax(b_slide.float(), dim=-1)
        loss_macro = -(p_slide * log_q_macro).sum(dim=-1).mean()

        # 2. Oracle-intercept within-slide multinomial NLL (pure spatial contrast!)
        within_logits = log_p_slide + scaled_delta.float()
        loss_within = self._equal_mult_nll(within_logits, c, t_panel)

        # 3. Joint end-to-end multinomial NLL
        loss_joint = self._equal_mult_nll(comp_logits, c, t_panel)

        # 4. Within-slide positive gene correlation, equal-gene CP10K MSE & density-orthogonalization
        q_within = F.softmax(within_logits, dim=-1)
        u = torch.log1p(1e4 * q_within)
        v = torch.log1p(1e4 * c / t_panel.unsqueeze(1).clamp_min(1.0))
        u_c = u - u.mean(dim=0, keepdim=True)
        v_c = v - v.mean(dim=0, keepdim=True)
        loss_cp_mse = F.mse_loss(u_c, v_c) if self.w_cp_mse > 0.0 else comp_logits.new_zeros(())
        u_n = u_c.norm(dim=0)
        v_n = v_c.norm(dim=0)
        active = (u_n > 1e-6) & (v_n > 1e-6)
        if active.any():
            u_unit = u_c[:, active] / u_n[active]
            v_unit = v_c[:, active] / v_n[active]
            cos = (u_unit * v_unit).sum(dim=0)
            loss_corr = 1.0 - cos.mean()

            # Density-orthogonalization (mirrors phase3_shootout/models.py `orth=True`)
            t_true = t_panel if totals is None else totals.float().reshape(-1)
            dens = torch.log1p(t_true.clamp_min(0.0)).detach()
            dens_c = dens - dens.mean()
            dens_n = dens_c.norm()
            if float(dens_n.detach()) > 1e-6:
                dens_unit = (dens_c / dens_n).unsqueeze(1)  # (N, 1)
                loss_orth = (dens_unit.T @ u_unit).square().mean()
            else:
                loss_orth = comp_logits.new_zeros(())
        else:
            loss_corr = comp_logits.new_zeros(())
            loss_orth = comp_logits.new_zeros(())

        # 5. Gentle centering prior on slide_gate so training amplitudes don't drift upward
        if slide_gate is not None and self.w_gate_reg > 0.0:
            loss_gate = (slide_gate.float() - 1.0).square().mean()
        else:
            loss_gate = comp_logits.new_zeros(())

        # 6. Decoupled total RNA mass loss
        t_true = t_panel if totals is None else totals.float().reshape(-1)
        loss_mass = F.mse_loss(
            torch.log1p(pred_mass.float().reshape(-1).clamp_min(1e-4)),
            torch.log1p(t_true.clamp_min(0.0)),
        )

        total = (
            self.w_macro * loss_macro
            + self.w_within * loss_within
            + self.w_joint * loss_joint
            + self.w_corr * loss_corr
            + self.w_cp_mse * loss_cp_mse
            + self.w_orth * loss_orth
            + self.w_mass * loss_mass
            + self.w_gate_reg * loss_gate
        )
        stats = {
            "loss_macro": float(loss_macro.detach().cpu()),
            "loss_within": float(loss_within.detach().cpu()),
            "loss_joint": float(loss_joint.detach().cpu()),
            "loss_corr": float(loss_corr.detach().cpu()),
            "loss_cp_mse": float(loss_cp_mse.detach().cpu()),
            "loss_orth": float(loss_orth.detach().cpu()),
            "loss_mass": float(loss_mass.detach().cpu()),
            "loss_gate": float(loss_gate.detach().cpu()),
        }
        return total, stats
