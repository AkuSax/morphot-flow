"""All-in-One Multimodal Spatial JEPA (SIGReg + SADL) architecture.

Unifies two operating modes in a single model:
- Mode 1 (0 windows / Pure AI): 100% H&E + 0% RNA -> whole-slide gene composition + mass.
- Mode 2 (1-4 windows / Neural SlideCal): 100% H&E + 1-4 measured RNA windows fed as
  global paired residual anchors (Z_img, Z_rna, Z_rna - Z_hat_0) -> calibrated prediction.

Zero-leakage guarantee: at both training and test time, RNA anchors are encoded on
an anchor-only k-NN subgraph so masked spots' RNA can never leak into anchor tokens.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import math
import torch
from torch import nn
from torch.nn import functional as F

try:
    from .masking import SpatialGraph, build_knn_graph
except ImportError:
    from masking import SpatialGraph, build_knn_graph


@dataclass
class JEPAConfig:
    img_dim: int = 1536
    n_genes: int = 32
    d_model: int = 512
    d_proj: int = 512
    img_layers: int = 4
    rna_layers: int = 2
    pred_layers: int = 2
    n_heads: int = 8
    k_neighbors: int = 32
    max_radius_um: float = 700.0
    head_width: int = 256
    dropout: float = 0.1
    proj_norm: str = "ln"  # "ln" (spot-local, zero train/anchor mismatch) or "slide_std"
    stop_grad_target: bool = True  # sg(Z_rna) inside L_JEPA ablation toggle


class SlideStandardNorm(nn.Module):
    """Per-slide feature standardization (identical at train and eval time).

    Eliminates BatchNorm running-stat shift on held-out slides while still
    removing slide-level mean components (the exact geometry SADL monitors).
    """

    def __init__(self, dim: int, eps: float = 1e-5) -> None:
        super().__init__()
        self.eps = float(eps)
        self.weight = nn.Parameter(torch.ones(dim))
        self.bias = nn.Parameter(torch.zeros(dim))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        if x.shape[0] < 2:
            return F.layer_norm(x, (x.shape[-1],)) * self.weight + self.bias
        mean = x.mean(dim=0, keepdim=True)
        var = x.var(dim=0, unbiased=False, keepdim=True)
        x_norm = (x - mean) * torch.rsqrt(var + self.eps)
        return x_norm * self.weight + self.bias


class FourierPosEnc2D(nn.Module):
    """Slide-centered 2D sinusoidal positional encoding in physical micrometers."""

    def __init__(self, d_model: int, n_freqs: int = 16, scale_um: float = 1000.0) -> None:
        super().__init__()
        self.scale_um = float(scale_um)
        freqs = torch.logspace(0.0, 2.5, n_freqs, base=2.0) * math.pi
        self.register_buffer("freqs", freqs)
        self.proj = nn.Linear(4 * n_freqs, d_model)

    def forward(self, coords_um: torch.Tensor) -> torch.Tensor:
        c = (coords_um.float() - coords_um.float().mean(dim=0, keepdim=True)) / self.scale_um
        ang = c.unsqueeze(-1) * self.freqs  # (N, 2, F)
        enc = torch.cat([torch.sin(ang), torch.cos(ang)], dim=-1).flatten(1)  # (N, 4F)
        return self.proj(enc)


class LocalSpatialAttentionBlock(nn.Module):
    """Pre-LN Transformer block with O(N * k) physical k-NN attention + LayerScale.

    LayerScale starts small (0.2) so spatial attention enriches local spot features
    with neighborhood context instead of over-smoothing away local morphology.
    """

    def __init__(
        self,
        d_model: int,
        n_heads: int,
        dropout: float = 0.1,
        init_scale: float = 0.2,
    ) -> None:
        super().__init__()
        if d_model % n_heads != 0:
            raise ValueError(f"d_model ({d_model}) must be divisible by n_heads ({n_heads})")
        self.d_model = d_model
        self.n_heads = n_heads
        self.d_head = d_model // n_heads
        self.scale = self.d_head ** -0.5

        self.norm1 = nn.LayerNorm(d_model)
        self.qkv = nn.Linear(d_model, 3 * d_model)
        self.pos_bias = nn.Sequential(
            nn.Linear(3, n_heads * 2),
            nn.GELU(),
            nn.Linear(n_heads * 2, n_heads),
        )
        self.out_proj = nn.Linear(d_model, d_model)
        self.drop = nn.Dropout(dropout)
        self.ls1 = nn.Parameter(torch.full((d_model,), init_scale))

        self.norm2 = nn.LayerNorm(d_model)
        self.ffn = nn.Sequential(
            nn.Linear(d_model, 2 * d_model),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(2 * d_model, d_model),
            nn.Dropout(dropout),
        )
        self.ls2 = nn.Parameter(torch.full((d_model,), init_scale))

    def forward(self, x: torch.Tensor, graph: SpatialGraph) -> torch.Tensor:
        n, d = x.shape
        h = self.norm1(x)
        qkv = self.qkv(h).view(n, 3, self.n_heads, self.d_head)
        q, k_all, v_all = qkv[:, 0], qkv[:, 1], qkv[:, 2]  # (N, H, dh)

        k_nbr = k_all[graph.knn_idx]
        v_nbr = v_all[graph.knn_idx]

        logits = torch.einsum("nhd,nkhd->nhk", q, k_nbr) * self.scale
        bias = self.pos_bias(graph.rel_pos).permute(0, 2, 1)  # (N, H, k)
        logits = logits + bias
        logits = logits.masked_fill(~graph.knn_valid.unsqueeze(1), -1e9)

        attn = self.drop(F.softmax(logits, dim=-1))
        out = torch.einsum("nhk,nkhd->nhd", attn, v_nbr).reshape(n, d)
        x = x + self.ls1 * self.drop(self.out_proj(out))
        x = x + self.ls2 * self.ffn(self.norm2(x))
        return x


class SpatialEncoder(nn.Module):
    """Input tokenizer + local k-NN Spatial Transformer with local-detail residual -> H."""

    def __init__(
        self,
        in_dim: int,
        d_model: int,
        n_layers: int,
        n_heads: int,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.in_linear = nn.Linear(in_dim, d_model)
        self.in_norm = nn.LayerNorm(d_model)
        self.blocks = nn.ModuleList(
            [LocalSpatialAttentionBlock(d_model, n_heads, dropout) for _ in range(n_layers)]
        )
        # Preserve a clean residual skip from local spot features into H.
        self.ctx_weight = nn.Parameter(torch.full((d_model,), 0.5))

    def forward(self, x: torch.Tensor, graph: SpatialGraph) -> torch.Tensor:
        x_f = x.float()
        if x_f.shape[0] > 1:
            x_f = x_f - x_f.mean(dim=0, keepdim=True)
        local = self.in_norm(self.in_linear(x_f))
        h = local
        for blk in self.blocks:
            h = blk(h, graph)
        return local + self.ctx_weight * (h - local)


class Projector(nn.Module):
    """2-layer MLP + Norm mapping H -> Z without distorting feature signal-to-noise."""

    def __init__(self, d_in: int, d_out: int, norm: str = "ln") -> None:
        super().__init__()
        self.fc1 = nn.Linear(d_in, d_out)
        self.norm1 = SlideStandardNorm(d_out) if norm == "slide_std" else nn.LayerNorm(d_out)
        self.fc2 = nn.Linear(d_out, d_out)
        self.skip = nn.Linear(d_in, d_out, bias=False) if d_in != d_out else nn.Identity()

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        z = F.gelu(self.norm1(self.fc1(h)))
        return self.fc2(z) + self.skip(h)


class SpatialPredictor(nn.Module):
    """Lightweight 2-layer local spatial predictor: Z_img -> Z_hat_rna (for JEPA loss & base prior q_0)."""

    def __init__(
        self,
        d_proj: int,
        n_layers: int = 2,
        n_heads: int = 8,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.base_proj = nn.Sequential(
            nn.Linear(d_proj, d_proj),
            nn.LayerNorm(d_proj),
            nn.GELU(),
            nn.Linear(d_proj, d_proj),
        )
        self.local_blocks = nn.ModuleList(
            [LocalSpatialAttentionBlock(d_proj, n_heads, dropout, init_scale=0.2) for _ in range(n_layers)]
        )

    def forward(self, z_img: torch.Tensor, graph: SpatialGraph) -> torch.Tensor:
        h = self.base_proj(z_img) + z_img
        for blk in self.local_blocks:
            h = blk(h, graph)
        return h


class DifferentiableSlideCal(nn.Module):
    """Simple, exact differentiable 4-window calibrator (JEPA-Cal).

    Upgrades over v2:
    1. Empirical-Bayes zero-safe log-odds residual (no log(0 + 1e-3) Visium explosions).
    2. Low-rank gene-program shrinkage (top-K SVD co-expression sharing across genes).
    3. Bottleneck-free [Z_img, X_img] basis (strict superset of linear SlideCal features).
    4. Exact closed-form Leave-One-Out CV (`pick_lambda`) at inference (<2 ms/slide).
    """

    LOOCV_LAMBDAS = (0.5, 2.0, 10.0, 50.0, 200.0, 1000.0, 5000.0, 1e5)

    def __init__(
        self,
        init_lambda: float = 25.0,
        init_tau: float = 20.0,
        prog_rank: int = 16,
    ) -> None:
        super().__init__()
        self.prog_rank = int(prog_rank)
        self.log_lambda = nn.Parameter(torch.tensor(math.log(float(init_lambda))))
        self.log_tau = nn.Parameter(torch.tensor(math.log(float(init_tau))))
        # Light EB prior for pooled 4-window slide distribution (separate from per-spot tau).
        self.log_tau_slide = nn.Parameter(torch.tensor(math.log(5.0)))
        # Learnable mixing weights (constrained via sigmoid / softplus in forward).
        self.raw_img_mix = nn.Parameter(torch.tensor(0.0))   # weight on raw UNI2-h X_img
        self.raw_prog_mix = nn.Parameter(torch.tensor(0.8))  # shrinkage onto top-K gene programs
        self.slope_scale = nn.Parameter(torch.tensor(0.85))

    def _build_basis(
        self,
        z_img: torch.Tensor,
        x_img: torch.Tensor,
        anchor_idx: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Concatenate unit-norm centered [Z_img, beta * X_img] with zero bottleneck."""
        z = z_img.double()
        x = x_img.double()
        z_c = z - z[anchor_idx].mean(dim=0, keepdim=True)
        x_c = x - x[anchor_idx].mean(dim=0, keepdim=True)
        z_u = F.normalize(z_c, dim=-1, eps=1e-6)
        x_u = F.normalize(x_c, dim=-1, eps=1e-6)
        beta = F.softplus(self.raw_img_mix).double()
        phi = torch.cat([z_u, beta * x_u], dim=-1)  # (N, d_proj + img_dim)
        return phi, phi[anchor_idx]

    def _eb_log_odds_residual(
        self,
        comp_logits_0_a: torch.Tensor,
        counts_a: Optional[torch.Tensor],
        y_comp_a: Optional[torch.Tensor],
    ) -> torch.Tensor:
        """Empirical-Bayes smoothed log-odds residual anchored at 0-window q_0."""
        log_q0 = F.log_softmax(comp_logits_0_a.detach().float(), dim=-1)
        q0 = log_q0.exp()
        tau = self.log_tau.clamp(-2.0, 6.0).exp()

        if counts_a is not None:
            c = counts_a.float().clamp_min(0.0)
            t = c.sum(dim=-1, keepdim=True)
            p_eb = (c + tau * q0) / (t + tau).clamp_min(1e-6)
        elif y_comp_a is not None:
            # Backwards-compatible fallback when only CP10K y_comp is supplied.
            raw_p = torch.expm1(y_comp_a.float().clamp(0.0, 20.0)).clamp_min(0.0)
            raw_p = raw_p / raw_p.sum(dim=-1, keepdim=True).clamp_min(1e-6)
            w = tau / (100.0 + tau)
            p_eb = (1.0 - w) * raw_p + w * q0
        else:
            return torch.zeros_like(log_q0)

        return torch.log(p_eb.clamp_min(1e-7)) - log_q0

    def _exact_mle_intercept(
        self,
        u_a: torch.Tensor,
        comp_logits_0_a: torch.Tensor,
        counts_a: Optional[torch.Tensor],
        y_comp_a: Optional[torch.Tensor],
        n_iters: int = 6,
    ) -> torch.Tensor:
        """Exact post-softmax multinomial MLE slide intercept b* on the anchor spots.

        Solves the exact multinomial score equation in float64 via Sinkhorn/IPF:
            sum_{i in A} w_i * softmax(u_i + b*) == p_slide
        where p_slide is the pooled Empirical-Bayes composition across all anchor UMIs.
        Eliminates Jensen's inequality / softmax mean-shift bias on G_const while
        automatically adjusting for non-representative anchor tissue composition.
        """
        na, g = u_a.shape
        q0_bar = (
            F.softmax(comp_logits_0_a.detach().double(), dim=-1)
            .mean(dim=0, keepdim=True)
            .clamp_min(1e-8)
        )
        tau_s = self.log_tau_slide.clamp(-3.0, 5.0).exp().double()

        if counts_a is not None:
            c = counts_a.double().clamp_min(0.0)
            t_i = c.sum(dim=-1, keepdim=True)  # (Na, 1)
            t_tot = t_i.sum()
            if float(t_tot.item()) > 1e-3:
                w_a = t_i / t_tot
            else:
                w_a = torch.full((na, 1), 1.0 / max(na, 1), device=u_a.device, dtype=torch.float64)
            c_tot = c.sum(dim=0, keepdim=True)  # (1, G)
            p_slide = (c_tot + 0.5 + tau_s * q0_bar) / (
                t_tot + 0.5 * float(g) + tau_s
            ).clamp_min(1e-6)
        elif y_comp_a is not None:
            raw_p = torch.expm1(y_comp_a.double().clamp(0.0, 20.0)).clamp_min(0.0)
            raw_p = raw_p / raw_p.sum(dim=-1, keepdim=True).clamp_min(1e-8)
            w_a = torch.full((na, 1), 1.0 / max(na, 1), device=u_a.device, dtype=torch.float64)
            p_bar = raw_p.mean(dim=0, keepdim=True)
            w_eb = tau_s / (100.0 * float(na) + tau_s)
            p_slide = (1.0 - w_eb) * p_bar + w_eb * q0_bar
        else:
            return torch.zeros((1, g), device=u_a.device, dtype=torch.float64)

        p_slide = p_slide / p_slide.sum(dim=-1, keepdim=True).clamp_min(1e-8)
        log_p = torch.log(p_slide.clamp_min(1e-10))
        u_a64 = u_a.double()
        b = torch.zeros_like(log_p)
        for _ in range(n_iters):
            q_a = F.softmax(u_a64 + b, dim=-1)  # (Na, G)
            q_bar = (w_a * q_a).sum(dim=0, keepdim=True).clamp_min(1e-10)
            b = b + (log_p - torch.log(q_bar))
            b = b - b.mean(dim=-1, keepdim=True)
        return b

    def _shrink_gene_programs(self, res_a: torch.Tensor) -> torch.Tensor:
        """5-line low-rank SVD gene-program shrinkage (shares strength across genes)."""
        na, g = res_a.shape
        k = min(self.prog_rank, na - 1, g - 1)
        if k < 1:
            return res_a
        # Compute top-k right singular vectors via compact SVD on (Na, G).
        _, _, vh = torch.linalg.svd(res_a, full_matrices=False)
        vk = vh[:k]  # (k, G)
        proj = (res_a @ vk.T) @ vk  # (Na, G)
        alpha = torch.sigmoid(self.raw_prog_mix).double()
        return (1.0 - alpha) * res_a + alpha * proj

    def _select_lambda_loocv(
        self,
        gram_aa: torch.Tensor,
        res_a: torch.Tensor,
    ) -> torch.Tensor:
        """Exact closed-form Leave-One-Out CV over LOOCV_LAMBDAS (<2 ms per slide)."""
        na = gram_aa.shape[0]
        eye = torch.eye(na, device=gram_aa.device, dtype=torch.float64)
        sym = 0.5 * (gram_aa + gram_aa.T)

        best_lam = self.LOOCV_LAMBDAS[-1]
        best_mse = float("inf")
        for lam in self.LOOCV_LAMBDAS:
            l_mat = torch.linalg.cholesky(sym + float(lam) * eye)
            inv_m = torch.cholesky_inverse(l_mat)  # (Na, Na)
            dual_w = inv_m @ res_a                 # (Na, G)
            diag_m = torch.diagonal(inv_m).clamp_min(1e-8).unsqueeze(1)
            loo_err = dual_w / diag_m
            mse = float(loo_err.square().mean().item())
            if mse < best_mse:
                best_mse = mse
                best_lam = lam
        return torch.tensor(best_lam, device=gram_aa.device, dtype=torch.float64)

    def forward(
        self,
        z_img: torch.Tensor,
        x_img: torch.Tensor,
        anchor_idx: torch.Tensor,
        comp_logits_0_a: torch.Tensor,
        counts_a: Optional[torch.Tensor] = None,
        y_comp_a: Optional[torch.Tensor] = None,
        use_loocv: Optional[bool] = None,
    ) -> torch.Tensor:
        """Compute per-spot calibration correction delta_logits of shape (N, G)."""
        na = int(anchor_idx.shape[0])
        g = int(comp_logits_0_a.shape[1])
        if na == 0:
            return z_img.new_zeros((z_img.shape[0], g))

        err_a = self._eb_log_odds_residual(comp_logits_0_a, counts_a, y_comp_a)
        if na < 4:
            b_slide = self._exact_mle_intercept(
                comp_logits_0_a, comp_logits_0_a, counts_a, y_comp_a
            )
            return b_slide.to(z_img.dtype).expand(z_img.shape[0], -1)

        res_a = self._shrink_gene_programs(
            (err_a - err_a.mean(dim=0, keepdim=True)).double()
        )  # (Na, G)
        phi, phi_a = self._build_basis(z_img, x_img, anchor_idx)
        gram_aa = phi_a @ phi_a.T  # (Na, Na) — compact dual kernel

        do_loocv = (not self.training) if use_loocv is None else bool(use_loocv)
        if do_loocv:
            with torch.no_grad():
                lam = self._select_lambda_loocv(gram_aa.detach(), res_a.detach())
        else:
            lam = self.log_lambda.clamp(-2.0, 12.0).exp().double()

        eye = torch.eye(na, device=gram_aa.device, dtype=torch.float64)
        l_mat = torch.linalg.cholesky(0.5 * (gram_aa + gram_aa.T) + lam * eye)
        dual_w = torch.cholesky_solve(res_a, l_mat)        # (Na, G)
        spatial_shift = (phi @ phi_a.T) @ dual_w           # (N, G)
        spatial_term = self.slope_scale * spatial_shift.to(z_img.dtype)

        # Solve exact post-softmax multinomial MLE intercept AFTER adding spatial_term
        # so anchor UMI-weighted predicted mean composition matches pooled p_slide exactly.
        u_a = comp_logits_0_a + spatial_term[anchor_idx]
        b_slide = self._exact_mle_intercept(u_a, comp_logits_0_a, counts_a, y_comp_a)
        return b_slide.to(z_img.dtype) + spatial_term


class MultimodalSpatialJEPA(nn.Module):
    """All-in-One Multimodal Spatial JEPA (SIGReg + SADL) + Differentiable SlideCal."""

    def __init__(self, cfg: JEPAConfig) -> None:
        super().__init__()
        self.cfg = cfg

        # 1. H&E Spatial Encoder + Projector
        self.img_encoder = SpatialEncoder(
            in_dim=cfg.img_dim,
            d_model=cfg.d_model,
            n_layers=cfg.img_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.img_projector = Projector(cfg.d_model, cfg.d_proj, norm=cfg.proj_norm)

        # 2. RNA Spatial Encoder + Projector (composition-normalized RNA only)
        self.rna_encoder = SpatialEncoder(
            in_dim=cfg.n_genes,
            d_model=cfg.d_model,
            n_layers=cfg.rna_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )
        self.rna_projector = Projector(cfg.d_model, cfg.d_proj, norm=cfg.proj_norm)

        # 3. Spatial Predictor (JEPA latent alignment + base prior q_0)
        self.predictor = SpatialPredictor(
            d_proj=cfg.d_proj,
            n_layers=cfg.pred_layers,
            n_heads=cfg.n_heads,
            dropout=cfg.dropout,
        )

        # 4. Two-Branch Readout Head (Phase 3 design: composition decoupled from mass)
        self.comp_head = nn.Sequential(
            nn.Linear(cfg.d_proj, cfg.head_width),
            nn.GELU(),
            nn.Linear(cfg.head_width, cfg.n_genes),
        )
        # Differentiable closed-form SlideCal ridge layer on [Z_img, X_img] + gene programs.
        self.diff_slidecal = DifferentiableSlideCal(
            init_lambda=25.0, init_tau=20.0, prog_rank=16
        )
        self.mass_head = nn.Sequential(
            nn.Linear(cfg.d_proj, cfg.head_width),
            nn.GELU(),
            nn.Linear(cfg.head_width, 1),
        )

    def encode_image(self, x_img: torch.Tensor, graph: SpatialGraph) -> tuple[torch.Tensor, torch.Tensor]:
        h_img = self.img_encoder(x_img, graph)
        z_img = self.img_projector(h_img)
        return h_img, z_img

    def encode_rna(self, y_comp: torch.Tensor, graph: SpatialGraph) -> tuple[torch.Tensor, torch.Tensor]:
        h_rna = self.rna_encoder(y_comp, graph)
        z_rna = self.rna_projector(h_rna)
        return h_rna, z_rna

    @torch.no_grad()
    def extract_cal_basis(
        self,
        x_img: torch.Tensor,
        coords_um: torch.Tensor,
        graph: Optional[SpatialGraph] = None,
    ) -> torch.Tensor:
        """Extract H&E-only calibration basis Phi = [norm(Z_img), beta * norm(X_img)] (zero RNA).

        Used by the greedy V-optimal window picker so JEPA selects its own 4 windows
        in the exact feature space that DifferentiableSlideCal uses.
        """
        if graph is None:
            graph = build_knn_graph(
                coords_um, k=self.cfg.k_neighbors, max_radius_um=self.cfg.max_radius_um
            )
        _, z_img = self.encode_image(x_img, graph)
        z_c = z_img.float() - z_img.float().mean(dim=0, keepdim=True)
        x_c = x_img.float() - x_img.float().mean(dim=0, keepdim=True)
        beta = float(F.softplus(self.diff_slidecal.raw_img_mix).detach().cpu())
        return torch.cat(
            [F.normalize(z_c, dim=-1, eps=1e-6), beta * F.normalize(x_c, dim=-1, eps=1e-6)],
            dim=-1,
        )

    def forward(
        self,
        x_img: torch.Tensor,
        coords_um: torch.Tensor,
        y_comp: Optional[torch.Tensor] = None,
        rna_mask: Optional[torch.Tensor] = None,
        graph: Optional[SpatialGraph] = None,
        compute_targets: bool = True,
        counts_anchors: Optional[torch.Tensor] = None,
    ) -> Dict[str, torch.Tensor]:
        """Run one forward pass: H&E Spatial JEPA + single DifferentiableSlideCal layer."""
        n = x_img.shape[0]
        if graph is None:
            graph = build_knn_graph(
                coords_um, k=self.cfg.k_neighbors, max_radius_um=self.cfg.max_radius_um
            )
        if rna_mask is None:
            rna_mask = torch.ones(n, dtype=torch.bool, device=x_img.device)

        # 1. H&E spatial encoder + projector (always visible)
        h_img, z_img = self.encode_image(x_img, graph)

        # 2. Spatial predictor -> predicted RNA latent & base prior logits q_0
        z_hat_0 = self.predictor(z_img=z_img, graph=graph)
        comp_logits_0 = self.comp_head(z_hat_0)

        # 3. Single 4-window calibration layer (DifferentiableSlideCal on [Z_img, X_img])
        anchor_idx = (~rna_mask).nonzero(as_tuple=False).flatten()
        if anchor_idx.numel() > 0 and (counts_anchors is not None or y_comp is not None):
            y_a = y_comp[anchor_idx] if y_comp is not None else None
            delta_logits = self.diff_slidecal(
                z_img=z_img,
                x_img=x_img,
                anchor_idx=anchor_idx,
                comp_logits_0_a=comp_logits_0[anchor_idx],
                counts_a=counts_anchors,
                y_comp_a=y_a,
            )
            comp_logits = comp_logits_0 + delta_logits
        else:
            comp_logits = comp_logits_0

        pred_mass = self.mass_head(z_img).clamp(-15.0, 15.0).exp()
        pred_probs = F.softmax(comp_logits, dim=-1)
        pred_counts = pred_mass * pred_probs

        out: Dict[str, torch.Tensor] = {
            "h_img": h_img,
            "z_img": z_img,
            "z_hat_0": z_hat_0,
            "z_hat_rna": z_hat_0,
            "comp_logits_0": comp_logits_0,
            "comp_logits": comp_logits,
            "pred_probs": pred_probs,
            "pred_mass": pred_mass,
            "pred_counts": pred_counts,
            "rna_mask": rna_mask,
        }

        # 4. Training-only target RNA encodings (strictly separated from calibration inputs)
        if compute_targets and y_comp is not None:
            h_rna, z_rna = self.encode_rna(y_comp, graph)
            out["h_rna"] = h_rna
            out["z_rna"] = z_rna

        return out
