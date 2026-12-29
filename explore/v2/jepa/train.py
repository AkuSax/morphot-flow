"""Training loop, ablation modes, and synthetic 2D tissue cohort generator (Phase 0).

Supports three ablation modes on the exact same backbone:
- 'jepa_sadl': Full Multimodal Spatial JEPA + SIGReg + SADL + Composition/Mass readout.
- 'jepa_sigreg_only': JEPA + SIGReg without SADL (to test silent encoder collapse).
- 'supervised_only': Pure supervised Spatial Transformer (no JEPA latent loss / SIGReg / SADL).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import math
import numpy as np
import torch
from torch.nn import functional as F

try:
    from .losses import (
        CompositionMassLoss,
        SADLLoss,
        SIGRegLoss,
        collapse_telemetry,
        normalize_composition_rna,
    )
    from .masking import SpatialGraph, build_knn_graph, sample_rna_mask
    from .model import JEPAConfig, MultimodalSpatialJEPA
except ImportError:
    from losses import (
        CompositionMassLoss,
        SADLLoss,
        SIGRegLoss,
        collapse_telemetry,
        normalize_composition_rna,
    )
    from masking import SpatialGraph, build_knn_graph, sample_rna_mask
    from model import JEPAConfig, MultimodalSpatialJEPA


@dataclass
class SlideSample:
    """In-memory representation matching the Phase 3 HEST cache schema."""

    slide_id: str
    study_id: str
    x_img: torch.Tensor              # (N, D_img) float32/float16
    coords_um: torch.Tensor          # (N, 2) float32 in micrometers
    counts: torch.Tensor             # (N, G) float32 integer-valued gene counts
    totals: torch.Tensor             # (N,) float32 full-panel spot RNA totals
    he_density: torch.Tensor         # (N,) float32 H&E nuclear/hematoxylin density
    graph: Optional[SpatialGraph] = None


@dataclass
class TrainConfig:
    mode: str = "jepa_sadl"  # "jepa_sadl" | "jepa_sigreg_only" | "supervised_only"
    epochs: int = 20
    lr: float = 3e-4
    weight_decay: float = 0.05
    warmup_frac: float = 0.1
    p_zeroshot: float = 0.0  # 100% focused on 2-4 window calibration!
    num_windows: Tuple[int, int] = (2, 4)
    window_radius_um: Tuple[float, float] = (250.0, 450.0)
    max_anchor_frac: float = 0.25
    cal_loss_weight: float = 0.85  # 85% weight on calibrated 4-window prediction, 15% base prior q_0
    sigreg_slices: int = 256
    sigreg_points: int = 17
    lambda_jepa: float = 1.0
    lambda_read: float = 1.0
    lambda_D: float = 0.05
    lambda_S: float = 0.2
    grad_clip: float = 1.0
    use_amp: bool = False
    seed: int = 0
    device: str = "cpu"


def make_synthetic_cohort(
    n_studies: int = 4,
    slides_per_study: int = 2,
    grid_side: int = 14,
    spacing_um: float = 100.0,
    img_dim: int = 64,
    n_genes: int = 16,
    seed: int = 42,
) -> List[SlideSample]:
    """Generate synthetic 2D spatial slides with neighborhood biology, density, and study shift.

    Properties baked in to test every scientific claim in Phase 0:
    1. True gene composition depends on BOTH local morphology and 2D tissue
       neighborhood (tumor core vs boundary vs stroma), so spatial context helps.
    2. Total RNA mass (cell density) is driven by a separate smooth spatial field
       correlated with H&E density, creating a realistic density-shortcut confound.
    3. Each study/slide adds a low-rank gene-program shift so held-out slides have
       a genuine cross-study transfer gap that 4 calibration windows can help close.
    """
    rng = np.random.default_rng(seed)

    # Shared biological projection matrices across all studies.
    w_local = rng.normal(0.0, 0.35, size=(img_dim, n_genes))
    w_neighbor = rng.normal(0.0, 0.55, size=(img_dim, n_genes))
    w_density_img = rng.normal(0.0, 1.0, size=(img_dim,))
    w_density_img /= np.linalg.norm(w_density_img) + 1e-8
    base_gene_bias = rng.normal(0.0, 0.4, size=(n_genes,))

    # Low-rank basis for slide/study shift (so 4 windows on a new slide are informative).
    shift_rank = min(4, n_genes)
    shift_u = rng.normal(0.0, 0.4, size=(img_dim, shift_rank))
    shift_v = rng.normal(0.0, 0.5, size=(shift_rank, n_genes))

    gx, gy = np.meshgrid(
        np.arange(grid_side, dtype=np.float32) * spacing_um,
        np.arange(grid_side, dtype=np.float32) * spacing_um,
        indexing="ij",
    )
    base_coords = np.stack([gx.ravel(), gy.ravel()], axis=1)
    n_spots = len(base_coords)

    # Precompute neighbor averaging weights within 300 um for true tissue context.
    diff = base_coords[:, None, :] - base_coords[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    nbr_w = np.exp(-0.5 * (dist / 220.0) ** 2) * (dist <= 350.0)
    nbr_w /= nbr_w.sum(axis=1, keepdims=True)

    slides: List[SlideSample] = []
    for s_idx in range(n_studies):
        study_shift_scale = rng.normal(0.0, 0.7, size=(shift_rank,))
        study_gene_offset = rng.normal(0.0, 0.35, size=(n_genes,))

        for k_idx in range(slides_per_study):
            # Generate 3 smooth spatial tissue regions via random Gaussian centers.
            centers = rng.uniform(0.0, (grid_side - 1) * spacing_um, size=(3, 2))
            d_centers = np.linalg.norm(base_coords[:, None, :] - centers[None, :, :], axis=-1)
            region_logits = -d_centers / 350.0
            region_probs = np.exp(region_logits - region_logits.max(axis=1, keepdims=True))
            region_probs /= region_probs.sum(axis=1, keepdims=True)

            # Niche prototypes in image embedding space + local noise.
            niche_proto = rng.normal(0.0, 1.0, size=(3, img_dim))
            x_clean = region_probs @ niche_proto + rng.normal(0.0, 0.35, size=(n_spots, img_dim))

            # Independent smooth cell-density field encoded into H&E along w_density_img.
            dens_center = rng.uniform(0.0, (grid_side - 1) * spacing_um, size=(1, 2))
            dens_field = np.exp(
                -0.5 * (np.linalg.norm(base_coords - dens_center, axis=1) / 450.0) ** 2
            )
            dens_field = (dens_field - dens_field.mean()) / (dens_field.std() + 1e-6)
            x_img = x_clean + 0.8 * dens_field[:, None] * w_density_img[None, :]

            # Neighborhood-averaged morphology drives spatial biology.
            x_nbr = nbr_w @ x_clean

            # Slide-specific transfer shift (study shift + small slide perturbation).
            slide_shift = (
                shift_u @ np.diag(study_shift_scale + rng.normal(0.0, 0.15, size=(shift_rank,)))
                @ shift_v
            )
            gene_logits = (
                base_gene_bias[None, :]
                + study_gene_offset[None, :]
                + x_clean @ w_local
                + x_nbr @ w_neighbor
                + x_clean @ slide_shift
            )
            # Softmax composition probabilities
            gene_logits -= gene_logits.max(axis=1, keepdims=True)
            probs = np.exp(gene_logits)
            probs /= probs.sum(axis=1, keepdims=True)

            # Total RNA mass strongly coupled to density field (realistic Visium confound).
            expected_mass = np.exp(4.2 + 0.7 * dens_field + rng.normal(0.0, 0.15, size=(n_spots,)))
            counts = rng.poisson(np.clip(expected_mass[:, None] * probs, 1e-3, 1e5)).astype(
                np.float32
            )
            totals = np.maximum(counts.sum(axis=1), 1.0).astype(np.float32)
            he_density = (0.5 + 0.2 * dens_field + rng.normal(0.0, 0.05, size=(n_spots,))).astype(
                np.float32
            )

            slides.append(
                SlideSample(
                    slide_id=f"S{s_idx}_sec{k_idx}",
                    study_id=f"study_{s_idx}",
                    x_img=torch.from_numpy(x_img.astype(np.float32)),
                    coords_um=torch.from_numpy(base_coords.astype(np.float32)),
                    counts=torch.from_numpy(counts),
                    totals=torch.from_numpy(totals),
                    he_density=torch.from_numpy(he_density),
                )
            )
    return slides


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def train_model(
    model: MultimodalSpatialJEPA,
    slides: List[SlideSample],
    cfg: TrainConfig,
) -> List[Dict[str, float]]:
    """Train MultimodalSpatialJEPA (or its ablations) and return per-epoch history."""
    if cfg.mode not in ("jepa_sadl", "jepa_sigreg_only", "supervised_only"):
        raise ValueError(f"Unknown train mode: {cfg.mode}")

    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    device = torch.device(cfg.device)
    model.to(device)

    # Precompute spatial k-NN graphs once per slide on target device.
    graphs = [
        s.graph
        if s.graph is not None
        else build_knn_graph(
            s.coords_um.to(device),
            k=model.cfg.k_neighbors,
            max_radius_um=model.cfg.max_radius_um,
        )
        for s in slides
    ]

    sigreg_fn = SIGRegLoss(
        num_slices=cfg.sigreg_slices,
        num_points=cfg.sigreg_points,
    ).to(device)
    sadl_fn = SADLLoss().to(device)
    readout_fn = CompositionMassLoss().to(device)

    optimizer = torch.optim.AdamW(
        model.parameters(), lr=cfg.lr, weight_decay=cfg.weight_decay
    )
    total_steps = max(1, cfg.epochs * len(slides))
    warmup_steps = max(1, int(cfg.warmup_frac * total_steps))

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return 0.5 * (1.0 + math.cos(math.pi * prog))

    scheduler = torch.optim.lr_scheduler.LambdaLR(optimizer, lr_lambda)
    amp_enabled = bool(cfg.use_amp and device.type == "cuda")
    amp_dtype = (
        torch.bfloat16
        if (amp_enabled and torch.cuda.is_bf16_supported())
        else torch.float16
    )
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_enabled and amp_dtype == torch.float16))
    history: List[Dict[str, float]] = []

    for epoch in range(cfg.epochs):
        model.train()
        order = rng.permutation(len(slides))
        agg: Dict[str, List[float]] = {}

        for idx in order:
            slide = slides[int(idx)]
            graph = graphs[int(idx)]
            x_img = slide.x_img.to(device)
            coords = slide.coords_um.to(device)
            counts = slide.counts.to(device)
            totals = slide.totals.to(device)
            y_comp = normalize_composition_rna(counts, totals)

            # In purely supervised mode, train with 0-window or variable masking too,
            # keeping the comparison strictly fair to the JEPA modes.
            rna_mask, _ = sample_rna_mask(
                coords,
                regime="auto",
                p_zeroshot=cfg.p_zeroshot,
                num_windows=cfg.num_windows,
                window_radius_um=cfg.window_radius_um,
                max_anchor_frac=cfg.max_anchor_frac,
                rng=rng,
            )

            use_jepa = cfg.mode in ("jepa_sadl", "jepa_sigreg_only")
            anchor_idx = (~rna_mask).nonzero(as_tuple=False).flatten()
            c_anchors = counts[anchor_idx] if anchor_idx.numel() > 0 else None
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_img=x_img,
                    coords_um=coords,
                    y_comp=y_comp,
                    rna_mask=rna_mask,
                    graph=graph,
                    compute_targets=use_jepa,
                    counts_anchors=c_anchors,
                )

            # Focus 85% of readout loss on the 4-window calibrated output (15% base prior q_0).
            masked = rna_mask
            has_anchors = bool((~rna_mask).any())
            read_loss_0, read_stats = readout_fn(
                out["comp_logits_0"][masked],
                out["pred_mass"][masked],
                counts[masked],
                totals[masked],
            )
            if has_anchors:
                read_loss_cal, read_stats = readout_fn(
                    out["comp_logits"][masked],
                    out["pred_mass"][masked],
                    counts[masked],
                    totals[masked],
                )
                w_cal = float(cfg.cal_loss_weight)
                read_loss = (1.0 - w_cal) * read_loss_0 + w_cal * read_loss_cal
            else:
                read_loss = read_loss_0
            loss = cfg.lambda_read * read_loss

            step_stats: Dict[str, float] = {
                "loss_read": float(read_loss.detach().cpu()),
                **read_stats,
            }

            if use_jepa:
                z_target = out["z_rna"][masked]
                if model.cfg.stop_grad_target:
                    z_target = z_target.detach()
                jepa_loss = F.smooth_l1_loss(out["z_hat_0"][masked], z_target)

                d_img = sigreg_fn(out["z_img"])
                d_rna = sigreg_fn(out["z_rna"])
                d_total = d_img + d_rna

                loss = loss + cfg.lambda_jepa * jepa_loss + cfg.lambda_D * d_total
                step_stats["loss_jepa"] = float(jepa_loss.detach().cpu())
                step_stats["loss_sigreg"] = float(d_total.detach().cpu())

                if cfg.mode == "jepa_sadl":
                    s_img, s_img_stats = sadl_fn(out["h_img"], out["z_img"], d_img)
                    s_rna, s_rna_stats = sadl_fn(out["h_rna"], out["z_rna"], d_rna)
                    s_total = s_img + s_rna
                    loss = loss + cfg.lambda_S * s_total
                    step_stats["loss_sadl"] = float(s_total.detach().cpu())
                    step_stats["img_q"] = s_img_stats["sadl_q"]
                    step_stats["img_k"] = s_img_stats["sadl_k"]
                    step_stats["rna_q"] = s_rna_stats["sadl_q"]
                    step_stats["rna_k"] = s_rna_stats["sadl_k"]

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

            step_stats["loss_total"] = float(loss.detach().cpu())
            step_stats.update(collapse_telemetry(out["h_img"], prefix="H_img"))
            step_stats.update(collapse_telemetry(out["z_img"], prefix="Z_img"))
            if "h_rna" in out:
                step_stats.update(collapse_telemetry(out["h_rna"], prefix="H_rna"))
                step_stats.update(collapse_telemetry(out["z_rna"], prefix="Z_rna"))

            for k_name, v_val in step_stats.items():
                agg.setdefault(k_name, []).append(v_val)

        epoch_summary = {"epoch": float(epoch + 1)}
        for k_name, vals in agg.items():
            epoch_summary[k_name] = float(np.mean(vals))
        history.append(epoch_summary)
        if len(slides) >= 20 and ((epoch + 1) == 1 or (epoch + 1) % 5 == 0 or (epoch + 1) == cfg.epochs):
            print(
                f"  [epoch {epoch + 1:02d}/{cfg.epochs}] mode={cfg.mode} "
                f"loss={epoch_summary['loss_total']:.4f} "
                f"read={epoch_summary['loss_read']:.4f} "
                f"jepa={epoch_summary.get('loss_jepa', 0.0):.4f} "
                f"sadl={epoch_summary.get('loss_sadl', 0.0):.4f} "
                f"rankH={epoch_summary.get('H_img_eff_rank', 0.0):.1f}",
                flush=True,
            )

    return history
