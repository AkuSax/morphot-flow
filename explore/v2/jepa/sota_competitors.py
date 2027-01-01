"""Faithful STP-Bench top competitor baselines on unified UNI2-h features: TRIPLEX & DeepSpot.

Implements the #1 and #2 neural architectures from STP-Bench (arXiv:2609.05956v2) for
strictly apples-to-apples 0-shot comparison against `JEPA-Zero`, `CGL-Linear`, and ridge
on the exact same HEST Visium dev folds, frozen `UNI2-h` spot embeddings, 2D physical
coordinates, and Protocol v4.3 matched metrics (`L_equal`, `L_matched`, `G_s`, `comp_delta_id_res`):

1. `TriplexModel` (Chung et al., CVPR 2024):
   - Target (spot) branch: MLP encoder on spot UNI2-h embedding.
   - Neighbor (local) branch: k-NN local Transformer encoder with 2D relative position bias.
   - Global (WSI) branch: Whole-slide attention-pooled global context + cross-attention fusion
     (O(N * K_g) exact global attention over learnable slide summary tokens so large slides fit cleanly).
   - Exact TRIPLEX multi-branch auxiliary supervision: joint MSE + Pearson correlation loss
     on fused prediction PLUS auxiliary heads on target, neighbor, and global branches.

2. `DeepSpotModel` (Nonchev et al., 2025):
   - Permutation-invariant DeepSets over k-NN spatial neighborhood (`rho(mean phi(x_nbr))`)
     + whole-slide DeepSets context + spot encoder, fused into a residual gene prediction head,
     trained with MSE + Pearson correlation loss on `log1p(CP10K)`.

Both models are scored BOTH unshrunk (`raw`) and with strictly leak-free study-grouped
inner OOF spatial temperature calibration (`_oof`), using `evaluate_zero_shot_predictions`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

try:
    from .masking import SpatialGraph, build_knn_graph
    from .model import LocalSpatialAttentionBlock
    from .train import SlideSample
    from .zero_shot_baselines import (
        _decode_to_probs,
        _encode_target,
        calibrate_spatial_temperature,
        evaluate_zero_shot_predictions,
        shrink_probs_within_slide,
    )
except ImportError:
    from masking import SpatialGraph, build_knn_graph
    from model import LocalSpatialAttentionBlock
    from train import SlideSample
    from zero_shot_baselines import (
        _decode_to_probs,
        _encode_target,
        calibrate_spatial_temperature,
        evaluate_zero_shot_predictions,
        shrink_probs_within_slide,
    )


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _mse_pearson_loss(pred: torch.Tensor, target: torch.Tensor, corr_weight: float = 0.25) -> torch.Tensor:
    """Standard spatial transcriptomics MSE + within-slide gene Pearson loss on log1p(CP10K)."""
    p = pred.float()
    t = target.float()
    mse = F.mse_loss(p, t)
    if corr_weight <= 0.0 or p.shape[0] < 3:
        return mse
    pc = p - p.mean(dim=0, keepdim=True)
    tc = t - t.mean(dim=0, keepdim=True)
    pn = pc.norm(dim=0)
    tn = tc.norm(dim=0)
    active = (pn > 1e-6) & (tn > 1e-6)
    if not active.any():
        return mse
    cos = (pc[:, active] / pn[active] * (tc[:, active] / tn[active])).sum(dim=0)
    return mse + float(corr_weight) * (1.0 - cos.mean())


class TriplexModel(nn.Module):
    """Multi-scale Target + Neighbor + Global Fusion Transformer (TRIPLEX, CVPR 2024)."""

    def __init__(
        self,
        img_dim: int,
        n_genes: int,
        d_model: int = 256,
        n_heads: int = 8,
        n_local_layers: int = 2,
        n_global_tokens: int = 8,
        k_neighbors: int = 24,
        max_radius_um: float = 600.0,
        dropout: float = 0.15,
    ) -> None:
        super().__init__()
        self.img_dim = int(img_dim)
        self.n_genes = int(n_genes)
        self.d_model = int(d_model)
        self.k_neighbors = int(k_neighbors)
        self.max_radius_um = float(max_radius_um)

        # 1. Target (spot) branch
        self.target_enc = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
        )

        # 2. Neighbor (local spatial) branch
        self.nbr_in = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
        )
        self.nbr_blocks = nn.ModuleList(
            [
                LocalSpatialAttentionBlock(d_model=d_model, n_heads=n_heads, dropout=dropout)
                for _ in range(n_local_layers)
            ]
        )

        # 3. Global (WSI) branch: attention-pooled slide tokens + cross-attention back to spots
        self.global_in = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.g_queries = nn.Parameter(torch.randn(n_global_tokens, d_model) * 0.02)
        self.g_attn_in = nn.MultiheadAttention(d_model, n_heads, dropout=dropout, batch_first=True)
        self.g_ffn = nn.Sequential(
            nn.LayerNorm(d_model),
            nn.Linear(d_model, d_model * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model * 2, d_model),
        )
        self.g_cross = nn.MultiheadAttention(d_model, n_heads, dropout=dropout, batch_first=True)
        self.g_norm = nn.LayerNorm(d_model)

        # 4. Fusion encoder (cross-scale gating & fusion)
        self.fusion = nn.Sequential(
            nn.Linear(3 * d_model, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
        )

        # 5. Primary fused head + TRIPLEX auxiliary heads for Target, Neighbor, Global
        self.head_fused = nn.Linear(d_model, n_genes)
        self.head_target = nn.Linear(d_model, n_genes)
        self.head_nbr = nn.Linear(d_model, n_genes)
        self.head_global = nn.Linear(d_model, n_genes)

    def forward(
        self,
        x_img: torch.Tensor,
        coords_um: torch.Tensor,
        graph: Optional[SpatialGraph] = None,
    ) -> Dict[str, torch.Tensor]:
        xf = x_img.float()
        if graph is None:
            graph = build_knn_graph(coords_um, k=self.k_neighbors, max_radius_um=self.max_radius_um)

        h_t = self.target_enc(xf)  # (N, D)

        h_n = self.nbr_in(xf)
        for blk in self.nbr_blocks:
            h_n = blk(h_n, graph)

        u = self.global_in(xf).unsqueeze(0)  # (1, N, D)
        q_g = self.g_queries.unsqueeze(0)  # (1, K, D)
        g_tok, _ = self.g_attn_in(q_g, u, u, need_weights=False)
        g_tok = g_tok + q_g
        g_tok = g_tok + self.g_ffn(g_tok)  # (1, K, D)
        h_g_ctx, _ = self.g_cross(h_t.unsqueeze(0), g_tok, g_tok, need_weights=False)
        h_g = self.g_norm(h_t + h_g_ctx.squeeze(0))  # (N, D)

        h_f = self.fusion(torch.cat([h_t, h_n, h_g], dim=-1)) + h_t
        return {
            "pred": self.head_fused(h_f),
            "pred_target": self.head_target(h_t),
            "pred_nbr": self.head_nbr(h_n),
            "pred_global": self.head_global(h_g),
        }


class DeepSpotModel(nn.Module):
    """Multi-scale DeepSets Spatial Transcriptomics predictor (DeepSpot, 2025)."""

    def __init__(
        self,
        img_dim: int,
        n_genes: int,
        d_model: int = 256,
        k_neighbors: int = 16,
        max_radius_um: float = 500.0,
        dropout: float = 0.20,
    ) -> None:
        super().__init__()
        self.img_dim = int(img_dim)
        self.n_genes = int(n_genes)
        self.k_neighbors = int(k_neighbors)
        self.max_radius_um = float(max_radius_um)

        # Spot MLP
        self.phi_spot = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        # Local neighborhood DeepSets (phi -> mean/max pool -> rho)
        self.phi_nbr = nn.Sequential(
            nn.Linear(img_dim, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.rho_nbr = nn.Sequential(
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
        )
        # Slide context DeepSets (mean over all spots -> rho_slide)
        self.rho_slide = nn.Sequential(
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
        )
        # Joint prediction head
        self.head = nn.Sequential(
            nn.Linear(3 * d_model, d_model),
            nn.LayerNorm(d_model),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_model, n_genes),
        )

    def forward(
        self,
        x_img: torch.Tensor,
        coords_um: torch.Tensor,
        graph: Optional[SpatialGraph] = None,
    ) -> Dict[str, torch.Tensor]:
        xf = x_img.float()
        if graph is None:
            graph = build_knn_graph(coords_um, k=self.k_neighbors, max_radius_um=self.max_radius_um)

        h_spot = self.phi_spot(xf)  # (N, D)
        u_nbr = self.phi_nbr(xf)
        nbr_emb = u_nbr[graph.knn_idx]  # (N, k, D)
        nbr_w = graph.knn_valid.float().unsqueeze(-1)  # (N, k, 1)
        pooled_nbr = (nbr_emb * nbr_w).sum(dim=1) / nbr_w.sum(dim=1).clamp_min(1.0)
        h_nbr = self.rho_nbr(pooled_nbr)

        h_slide = self.rho_slide(u_nbr.mean(dim=0, keepdim=True)).expand_as(h_spot)
        pred = self.head(torch.cat([h_spot, h_nbr, h_slide], dim=-1))
        return {"pred": pred}


@dataclass
class CompetitorTrainConfig:
    arch: str = "triplex"  # "triplex" | "deepspot"
    epochs: int = 20
    lr: float = 3e-4
    weight_decay: float = 0.05
    d_model: int = 256
    n_heads: int = 8
    k_neighbors: int = 24
    corr_weight: float = 0.25
    aux_weight: float = 0.30  # TRIPLEX auxiliary branch loss weight
    grad_clip: float = 1.0
    use_amp: bool = True
    seed: int = 0
    device: str = "cpu"


def build_competitor_model(
    arch: str,
    img_dim: int,
    n_genes: int,
    d_model: int = 256,
    n_heads: int = 8,
    k_neighbors: int = 24,
) -> nn.Module:
    if arch == "triplex":
        return TriplexModel(
            img_dim=img_dim,
            n_genes=n_genes,
            d_model=d_model,
            n_heads=n_heads,
            k_neighbors=k_neighbors,
        )
    if arch == "deepspot":
        return DeepSpotModel(
            img_dim=img_dim,
            n_genes=n_genes,
            d_model=d_model,
            k_neighbors=min(16, k_neighbors),
        )
    raise ValueError(f"Unknown competitor arch: {arch}")


def train_competitor_model(
    model: nn.Module,
    slides: List[SlideSample],
    cfg: CompetitorTrainConfig,
) -> Dict[str, float]:
    """Train `TriplexModel` or `DeepSpotModel` on `log1p(CP10K)` and return summary stats."""
    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    dev = torch.device(cfg.device)
    model.to(dev)

    k_nbr = int(getattr(model, "k_neighbors", cfg.k_neighbors))
    max_r = float(getattr(model, "max_radius_um", 600.0))
    graphs = [
        build_knn_graph(s.coords_um.to(dev), k=min(k_nbr, len(s.x_img)), max_radius_um=max_r)
        for s in slides
    ]
    targets = [
        torch.from_numpy(_encode_target(s.counts.detach().cpu().numpy(), kind="cp").astype(np.float32))
        for s in slides
    ]
    # Initialize output head bias(es) to the training fold's empirical log1p(CP10K) gene mean
    # so TRIPLEX & DeepSpot start cleanly at the training prior (zero strawman under-training).
    y_mean = torch.stack([t.mean(dim=0) for t in targets], dim=0).mean(dim=0).to(dev)
    with torch.no_grad():
        for head_name in ("head_fused", "head_target", "head_nbr", "head_global"):
            if hasattr(model, head_name):
                getattr(model, head_name).bias.copy_(y_mean)
        if hasattr(model, "head") and isinstance(model.head, nn.Sequential):
            last = model.head[-1]
            if isinstance(last, nn.Linear) and last.bias is not None:
                last.bias.copy_(y_mean)

    optimizer = torch.optim.AdamW(model.parameters(), lr=cfg.lr, weight_decay=cfg.weight_decay)
    total_steps = max(1, cfg.epochs * len(slides))
    warmup_steps = max(1, int(0.1 * total_steps))

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return 0.5 * (1.0 + math.cos(math.pi * prog))

    scheduler = torch.optim.lr_scheduler.LambdaLR(optimizer, lr_lambda)
    amp_enabled = bool(cfg.use_amp and dev.type == "cuda")
    amp_dtype = (
        torch.bfloat16
        if (amp_enabled and torch.cuda.is_bf16_supported())
        else torch.float16
    )
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_enabled and amp_dtype == torch.float16))

    last_loss = 0.0
    for _epoch in range(cfg.epochs):
        model.train()
        losses = []
        for idx in rng.permutation(len(slides)):
            si = int(idx)
            s = slides[si]
            x = s.x_img.to(dev)
            coords = s.coords_um.to(dev)
            y = targets[si].to(dev)
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(x, coords, graph=graphs[si])
            loss = _mse_pearson_loss(out["pred"], y, corr_weight=cfg.corr_weight)
            if "pred_target" in out and cfg.aux_weight > 0.0:
                aux = (
                    _mse_pearson_loss(out["pred_target"], y, corr_weight=cfg.corr_weight)
                    + _mse_pearson_loss(out["pred_nbr"], y, corr_weight=cfg.corr_weight)
                    + _mse_pearson_loss(out["pred_global"], y, corr_weight=cfg.corr_weight)
                ) / 3.0
                loss = loss + float(cfg.aux_weight) * aux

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
            losses.append(float(loss.detach().cpu()))
        last_loss = float(np.mean(losses)) if losses else 0.0

    model.eval()
    return {"final_loss": last_loss}


@torch.no_grad()
def predict_competitor_slide(
    model: nn.Module,
    slide: SlideSample,
    mean_mass: float,
    device: str = "cpu",
    tau_oof: Optional[float] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return `(pred_counts, pred_probs)` for a trained TRIPLEX/DeepSpot model."""
    model.eval()
    dev = torch.device(device)
    k_nbr = int(getattr(model, "k_neighbors", 24))
    max_r = float(getattr(model, "max_radius_um", 600.0))
    coords = slide.coords_um.to(dev)
    graph = build_knn_graph(coords, k=min(k_nbr, len(slide.x_img)), max_radius_um=max_r)
    out = model(slide.x_img.to(dev), coords, graph=graph)
    y_hat = np.maximum(out["pred"].detach().cpu().numpy().astype(np.float64), 0.0)
    probs = _decode_to_probs(y_hat, kind="cp")
    if tau_oof is not None:
        probs = shrink_probs_within_slide(probs, float(tau_oof))
    pred_counts = np.maximum(float(mean_mass) * probs, 1e-3)
    return pred_counts, probs


def evaluate_competitor_fold(
    arch: str,
    train_slides: List[SlideSample],
    test_slides: List[SlideSample],
    p_ref: np.ndarray,
    cfg: CompetitorTrainConfig,
    oof_folds: int = 2,
    oof_epochs: Optional[int] = None,
    tau_oof_override: Optional[float] = None,
) -> Dict:
    """Train + OOF-calibrate + evaluate TRIPLEX or DeepSpot on one outer fold."""
    img_dim = int(train_slides[0].x_img.shape[1])
    n_genes = int(train_slides[0].counts.shape[1])
    mean_mass = float(
        np.mean([float(s.counts.detach().cpu().numpy().sum(axis=1).mean()) for s in train_slides])
    )
    eff_k = min(int(cfg.k_neighbors), min(len(s.x_img) for s in train_slides + test_slides))

    # 1. Leak-free inner study-grouped OOF spatial temperature calibration (skip if cached per fold)
    if tau_oof_override is not None:
        tau_oof = float(tau_oof_override)
    else:
        tau_oof = 1.0
        studies = sorted({s.study_id for s in train_slides})
        if oof_folds >= 2 and len(studies) >= 2:
            n_blocks = min(int(oof_folds), len(studies))
            blocks = [set(b.tolist()) for b in np.array_split(studies, n_blocks)]
            inner_ep = int(oof_epochs) if oof_epochs is not None else max(1, min(cfg.epochs, 12))
            oof_items: List[Tuple[str, np.ndarray, np.ndarray]] = []
            for bi in range(n_blocks):
                tr_in = [s for s in train_slides if s.study_id not in blocks[bi]]
                va_in = [s for s in train_slides if s.study_id in blocks[bi]]
                if not tr_in or not va_in:
                    continue
                m_in = build_competitor_model(
                    arch=arch,
                    img_dim=img_dim,
                    n_genes=n_genes,
                    d_model=cfg.d_model,
                    n_heads=cfg.n_heads,
                    k_neighbors=eff_k,
                )
                c_in = CompetitorTrainConfig(
                    arch=arch,
                    epochs=inner_ep,
                    lr=cfg.lr,
                    weight_decay=cfg.weight_decay,
                    d_model=cfg.d_model,
                    n_heads=cfg.n_heads,
                    k_neighbors=eff_k,
                    corr_weight=cfg.corr_weight,
                    aux_weight=cfg.aux_weight,
                    grad_clip=cfg.grad_clip,
                    use_amp=cfg.use_amp,
                    seed=cfg.seed + 100 + bi,
                    device=cfg.device,
                )
                train_competitor_model(m_in, tr_in, c_in)
                for s in va_in:
                    cnt = s.counts.detach().cpu().numpy().astype(np.float64)
                    if cnt.sum() <= 0:
                        continue
                    _, pp = predict_competitor_slide(m_in, s, mean_mass=mean_mass, device=cfg.device)
                    oof_items.append((s.study_id, cnt, pp))
            tau_oof = calibrate_spatial_temperature(oof_items, p_ref)

    # 2. Train full model on 100% of outer training slides
    model = build_competitor_model(
        arch=arch,
        img_dim=img_dim,
        n_genes=n_genes,
        d_model=cfg.d_model,
        n_heads=cfg.n_heads,
        k_neighbors=eff_k,
    )
    train_stats = train_competitor_model(model, train_slides, cfg)

    raw_rows: List[Dict[str, float]] = []
    oof_rows: List[Dict[str, float]] = []
    for slide in test_slides:
        cnt = slide.counts.detach().cpu().numpy().astype(np.float64)
        if cnt.sum() <= 0:
            continue
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)
        pc_raw, pp_raw = predict_competitor_slide(
            model, slide, mean_mass=mean_mass, device=cfg.device, tau_oof=None
        )
        raw_rows.append(evaluate_zero_shot_predictions(cnt, pc_raw, p_ref, he_dens, pred_probs=pp_raw))

        pc_oof, pp_oof = predict_competitor_slide(
            model, slide, mean_mass=mean_mass, device=cfg.device, tau_oof=tau_oof
        )
        oof_rows.append(evaluate_zero_shot_predictions(cnt, pc_oof, p_ref, he_dens, pred_probs=pp_oof))

    def _avg(rows: List[Dict[str, float]]) -> Dict[str, float]:
        if not rows:
            return {}
        return {k: float(np.mean([r[k] for r in rows])) for k in rows[0].keys()}

    return {
        "arch": arch,
        "tau_oof": float(tau_oof),
        "train_stats": train_stats,
        "summary_raw": _avg(raw_rows),
        "summary_oof": _avg(oof_rows),
        "per_slide_raw": raw_rows,
        "per_slide_oof": oof_rows,
    }
