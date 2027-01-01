"""JEPA-Zero Runner: Pure 0-Shot H&E -> Spatial Transcriptomics Shootout (Protocol v4.3).

Evaluates `ZeroShotSpatialJEPA` (Multi-Scale Spatial JEPA + Component-Guided Multinomial
Readout + SIGReg + SADL) on unsealed HEST Visium dev folds 0-2 (or synthetic pilot) with
ZERO target-slide RNA, head-to-head against the real 0-shot SOTA frontier:
- `public_ridge` & `public_ridge_oof` (wide-grid up to 1e7 + OOF spatial temperature)
- `cgl_linear`, `cgl_linear_oof`, `cgl_linear_clr` (closed-form CGL-Linear, arXiv:2609.32857)
- `cgl_smooth` & `cgl_smooth_oof` (k-NN spatial smoothing + CGL-Linear)
- `p3_mlp` (Phase 3 spot-wise MLP baseline)
- `supervised_only` (exact same Multi-Scale Spatial Transformer without JEPA/SIGReg/SADL)

All metrics use exact Protocol v4.3 matched weighting (`L_equal`, `L_matched`, `G_s`,
`G_const_mol`, `G_const_eq`, `panel_r`, `comp_delta_id_res`, `raw_r`, `shuf_r`,
`delta_id_res`) with zero `q_const` floor distortion.

Writes atomic per-(mode, fold, seed) checkpoints, cached fold baselines, OOF temperatures,
and float16 model weights so Spot GPU runs resume cleanly on preemption.
"""

from __future__ import annotations

import argparse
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
from scipy.stats import wilcoxon
from torch.nn import functional as F

try:
    from .hest_loader import ALLOWED_DEV_FOLDS, DEFAULT_MANIFEST, load_hest_dev_slides
    from .losses import (
        SADLLoss,
        SIGRegLoss,
        collapse_telemetry,
        normalize_composition_rna,
    )
    from .masking import build_knn_graph
    from .sota_competitors import CompetitorTrainConfig, evaluate_competitor_fold
    from .train import SlideSample, make_synthetic_cohort
    from .zero_shot_baselines import (
        ZEROSHOT_SCORER_VERSION,
        calibrate_macro_and_spatial_temperature,
        evaluate_zero_shot_predictions,
        precompute_zero_shot_baselines,
    )
    from .zero_shot_model import (
        CGLMultinomialLoss,
        ZeroShotJEPAConfig,
        ZeroShotSpatialJEPA,
    )
except ImportError:
    from hest_loader import ALLOWED_DEV_FOLDS, DEFAULT_MANIFEST, load_hest_dev_slides
    from losses import (
        SADLLoss,
        SIGRegLoss,
        collapse_telemetry,
        normalize_composition_rna,
    )
    from masking import build_knn_graph
    from sota_competitors import CompetitorTrainConfig, evaluate_competitor_fold
    from train import SlideSample, make_synthetic_cohort
    from zero_shot_baselines import (
        ZEROSHOT_SCORER_VERSION,
        calibrate_macro_and_spatial_temperature,
        evaluate_zero_shot_predictions,
        precompute_zero_shot_baselines,
    )
    from zero_shot_model import (
        CGLMultinomialLoss,
        ZeroShotJEPAConfig,
        ZeroShotSpatialJEPA,
    )


def auto_device(requested: str = "auto") -> str:
    if requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def _atomic_write_json(path: Path, obj: Dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _compute_p_ref(slides: Sequence[SlideSample]) -> np.ndarray:
    g_dim = int(slides[0].counts.shape[1])
    count_sum = np.zeros(g_dim, dtype=np.float64)
    for s in slides:
        count_sum += s.counts.detach().cpu().numpy().astype(np.float64).sum(axis=0)
    return (count_sum + 0.5) / (count_sum.sum() + 0.5 * g_dim)


def _study_balance_weights(slides: Sequence[SlideSample]) -> List[float]:
    """Mild inverse-sqrt study weighting (mean = 1.0) so large studies don't dominate."""
    counts_by_study: Dict[str, int] = {}
    for s in slides:
        counts_by_study[s.study_id] = counts_by_study.get(s.study_id, 0) + 1
    raw = [1.0 / math.sqrt(float(counts_by_study[s.study_id])) for s in slides]
    mean_w = float(np.mean(raw)) if raw else 1.0
    return [float(w / max(mean_w, 1e-8)) for w in raw]


@dataclass
class ZeroShotTrainConfig:
    mode: str = "jepa_sadl"  # "jepa_sadl" | "jepa_sigreg_only" | "supervised_only"
    model_version: str = "v2"  # "v1" (exact v1 resume compat) | "v2" (SOTA upgrades)
    epochs: int = 25
    lr: float = 3e-4
    weight_decay: float = 0.05
    macro_weight_decay: float = 0.25
    micro_linear_weight_decay: float = 2.0
    warmup_frac: float = 0.1
    sigreg_slices: int = 256
    sigreg_points: int = 17
    lambda_jepa: float = 1.0
    lambda_read: float = 1.0
    lambda_D: float = 0.05
    lambda_S: float = 0.2
    w_macro: float = 0.5
    w_within: float = 1.0
    w_joint: float = 0.5
    w_corr: float = 0.60
    w_cp_mse: float = 0.25
    w_orth: float = 0.15
    w_mass: float = 0.5
    w_gate_reg: float = 0.05
    study_balance: bool = True
    grad_clip: float = 1.0
    use_amp: bool = False
    seed: int = 0
    device: str = "cpu"


def _make_train_cfg(
    mode: str,
    model_version: str,
    epochs: int,
    lr: float,
    sigreg_slices: int,
    use_amp: bool,
    seed: int,
    device: str,
) -> ZeroShotTrainConfig:
    if model_version == "v1":
        return ZeroShotTrainConfig(
            mode=mode,
            model_version="v1",
            epochs=epochs,
            lr=lr,
            weight_decay=0.05,
            macro_weight_decay=0.25,
            micro_linear_weight_decay=0.25,
            sigreg_slices=sigreg_slices,
            w_corr=0.25,
            w_cp_mse=0.0,
            w_gate_reg=0.0,
            use_amp=use_amp,
            seed=seed,
            device=device,
        )
    if model_version == "v2":
        return ZeroShotTrainConfig(
            mode=mode,
            model_version="v2",
            epochs=epochs,
            lr=lr,
            weight_decay=0.05,
            macro_weight_decay=0.25,
            micro_linear_weight_decay=2.0,
            sigreg_slices=sigreg_slices,
            w_corr=0.60,
            w_cp_mse=0.25,
            w_gate_reg=0.05,
            use_amp=use_amp,
            seed=seed,
            device=device,
        )
    raise ValueError(f"Unknown model_version: {model_version}")


def train_zero_shot_model(
    model: ZeroShotSpatialJEPA,
    slides: List[SlideSample],
    cfg: ZeroShotTrainConfig,
    p_ref: Optional[np.ndarray] = None,
) -> List[Dict[str, float]]:
    """Train `ZeroShotSpatialJEPA` (or ablation) on `slides` and return epoch history."""
    if cfg.mode not in ("jepa_sadl", "jepa_sigreg_only", "supervised_only"):
        raise ValueError(f"Unknown zero-shot train mode: {cfg.mode}")

    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    device = torch.device(cfg.device)
    model.to(device)

    if p_ref is None:
        p_ref = _compute_p_ref(slides)
    model.set_p_ref(torch.as_tensor(p_ref, dtype=torch.float32, device=device))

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
    slide_weights = (
        _study_balance_weights(slides) if cfg.study_balance else [1.0] * len(slides)
    )

    sigreg_fn = SIGRegLoss(
        num_slices=cfg.sigreg_slices,
        num_points=cfg.sigreg_points,
    ).to(device)
    sadl_fn = SADLLoss().to(device)
    readout_fn = CGLMultinomialLoss(
        w_macro=cfg.w_macro,
        w_within=cfg.w_within,
        w_joint=cfg.w_joint,
        w_corr=cfg.w_corr,
        w_cp_mse=cfg.w_cp_mse,
        w_orth=cfg.w_orth,
        w_mass=cfg.w_mass,
        w_gate_reg=cfg.w_gate_reg,
    ).to(device)

    # Dedicated weight decay per component:
    # - macro head: strong WD (0.25) so ~12 training studies don't overfit G_const
    # - full-rank micro_linear skip: extra-strong WD in v2 (2.0), matching CGL-Linear's alpha=1e6
    macro_params, micro_lin_params, other_params = [], [], []
    for name, param in model.named_parameters():
        if not param.requires_grad:
            continue
        if name.startswith("micro_linear."):
            micro_lin_params.append(param)
        elif name.startswith(("macro_linear.", "macro_mlp.")):
            macro_params.append(param)
        else:
            other_params.append(param)

    param_groups = [{"params": other_params, "weight_decay": cfg.weight_decay}]
    if macro_params:
        param_groups.append({"params": macro_params, "weight_decay": cfg.macro_weight_decay})
    if micro_lin_params:
        param_groups.append(
            {"params": micro_lin_params, "weight_decay": cfg.micro_linear_weight_decay}
        )

    optimizer = torch.optim.AdamW(param_groups, lr=cfg.lr)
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
    use_jepa = cfg.mode in ("jepa_sadl", "jepa_sigreg_only")

    for epoch in range(cfg.epochs):
        model.train()
        order = rng.permutation(len(slides))
        agg: Dict[str, List[float]] = {}

        track_telem_epoch = (epoch == 0) or ((epoch + 1) % 5 == 0) or ((epoch + 1) == cfg.epochs)
        telem_start = max(0, len(order) - 16)

        for step_i, idx in enumerate(order):
            s_i = int(idx)
            slide = slides[s_i]
            graph = graphs[s_i]
            w_s = float(slide_weights[s_i])

            x_img = slide.x_img.to(device)
            coords = slide.coords_um.to(device)
            counts = slide.counts.to(device)
            totals = slide.totals.to(device)
            y_comp = normalize_composition_rna(counts, totals) if use_jepa else None

            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_img=x_img,
                    coords_um=coords,
                    y_comp=y_comp,
                    graph=graph,
                    compute_targets=use_jepa,
                )

            read_loss, read_stats = readout_fn(
                b_slide=out["b_slide"],
                scaled_delta=out["scaled_delta"],
                comp_logits=out["comp_logits"],
                pred_mass=out["pred_mass"],
                counts=counts,
                totals=totals,
                slide_gate=out["slide_gate"],
            )
            loss = cfg.lambda_read * read_loss

            step_stats: Dict[str, float] = {
                "loss_read": float(read_loss.detach().cpu()),
                "alpha_spatial": float(model.alpha_spatial.detach().cpu()),
                "slide_gate": float(out["slide_gate"].detach().cpu().mean()),
                **read_stats,
            }

            if use_jepa:
                z_target = out["z_rna"]
                if model.cfg.stop_grad_target:
                    z_target = z_target.detach()
                jepa_loss = F.smooth_l1_loss(out["z_hat_0"], z_target)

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

            loss = loss * w_s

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
            # Run expensive SVD collapse telemetry only on sampled slides of logging/final epochs (~4x faster, zero effect on weights).
            if track_telem_epoch and step_i >= telem_start:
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
                f"macro={epoch_summary.get('loss_macro', 0.0):.4f} "
                f"within={epoch_summary.get('loss_within', 0.0):.4f} "
                f"jepa={epoch_summary.get('loss_jepa', 0.0):.4f} "
                f"sadl={epoch_summary.get('loss_sadl', 0.0):.4f} "
                f"alpha={epoch_summary.get('alpha_spatial', 0.0):.3f} "
                f"gate={epoch_summary.get('slide_gate', 1.0):.3f} "
                f"rankH={epoch_summary.get('H_img_eff_rank', 0.0):.1f}",
                flush=True,
            )

    model.eval()
    return history


@torch.no_grad()
def predict_zero_shot_slide(
    model: ZeroShotSpatialJEPA,
    slide: SlideSample,
    device: str = "cpu",
    tau_macro: Optional[float] = None,
    tau_spatial: Optional[float] = None,
) -> Dict[str, np.ndarray]:
    """Pure 0-shot full-slide forward pass (zero target-slide RNA touched)."""
    model.eval()
    dev = torch.device(device)
    x_img = slide.x_img.to(dev)
    coords = slide.coords_um.to(dev)
    graph = (
        slide.graph
        if slide.graph is not None
        else build_knn_graph(
            coords, k=model.cfg.k_neighbors, max_radius_um=model.cfg.max_radius_um
        )
    )
    out = model(
        x_img=x_img,
        coords_um=coords,
        y_comp=None,
        graph=graph,
        compute_targets=False,
        tau_override=tau_spatial,
        tau_macro_override=tau_macro,
    )
    return {
        "pred_counts": out["pred_counts"].detach().cpu().numpy().astype(np.float64),
        "pred_probs": out["pred_probs"].detach().cpu().numpy().astype(np.float64),
        "b_slide_delta": out["b_slide_delta"].detach().cpu().numpy().astype(np.float64),
        "scaled_delta": out["scaled_delta"].detach().cpu().numpy().astype(np.float64),
        "slide_gate": float(out["slide_gate"].detach().cpu().mean()),
    }


def calibrate_zero_shot_oof(
    train_slides: List[SlideSample],
    jcfg: ZeroShotJEPAConfig,
    tcfg: ZeroShotTrainConfig,
    p_ref: np.ndarray,
    oof_folds: int = 2,
    oof_epochs: Optional[int] = None,
) -> Tuple[float, float]:
    """Strictly study-grouped inner OOF calibration of `(tau_macro, tau_spatial)`."""
    if oof_folds < 2:
        return 1.0, 1.0
    studies = sorted({s.study_id for s in train_slides})
    if len(studies) < 2:
        return 1.0, 1.0

    n_blocks = min(int(oof_folds), len(studies))
    blocks = [set(b.tolist()) for b in np.array_split(studies, n_blocks)]
    inner_epochs = int(oof_epochs) if oof_epochs is not None else max(1, min(tcfg.epochs, 15))

    oof_logit_items: List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []
    for bi in range(n_blocks):
        tr_in = [s for s in train_slides if s.study_id not in blocks[bi]]
        va_in = [s for s in train_slides if s.study_id in blocks[bi]]
        if not tr_in or not va_in:
            continue
        p_ref_in = _compute_p_ref(tr_in)
        m_in = ZeroShotSpatialJEPA(jcfg)
        cfg_in = ZeroShotTrainConfig(**asdict(tcfg))
        cfg_in.epochs = inner_epochs
        cfg_in.seed = int(tcfg.seed) + 100 + bi
        train_zero_shot_model(m_in, tr_in, cfg_in, p_ref=p_ref_in)
        for s in va_in:
            c = s.counts.detach().cpu().numpy().astype(np.float64)
            if c.sum() <= 0:
                continue
            pred = predict_zero_shot_slide(m_in, s, device=tcfg.device)
            oof_logit_items.append((s.study_id, c, pred["b_slide_delta"], pred["scaled_delta"]))

    return calibrate_macro_and_spatial_temperature(oof_logit_items, p_ref)


def evaluate_zero_shot_fold(
    model: ZeroShotSpatialJEPA,
    test_slides: List[SlideSample],
    baseline_cache: Dict,
    tau_macro_oof: float = 1.0,
    tau_spatial_oof: float = 1.0,
    model_version: str = "v2",
    device: str = "cpu",
) -> Tuple[Dict[str, Dict[str, float]], List[Dict]]:
    """Evaluate `ZeroShotSpatialJEPA` (unshrunk & OOF-calibrated) alongside cached baselines.

    In `v2`, primary `jepa_zero_oof` keeps full-fold `p_ref`-anchored `b_slide` (`tau_macro=1.0`)
    while calibrating within-slide `tau_spatial=tau_spatial_oof` (avoiding inner-fold macro
    under-shrinking observed in v1), and also records `jepa_zero_oof_2d` with `(tau_macro_oof, tau_spatial_oof)`.
    In `v1`, `jepa_zero_oof` uses `(tau_macro_oof, tau_spatial_oof)` for exact checkpoint compatibility.
    """
    p_ref = baseline_cache["p_ref"]
    base_summary = baseline_cache["baseline_summary"]
    base_per_slide = baseline_cache["baseline_per_slide"]

    raw_rows: List[Dict[str, float]] = []
    oof_rows: List[Dict[str, float]] = []
    oof2d_rows: List[Dict[str, float]] = []
    per_slide: List[Dict] = []

    use_macro_oof_primary = (model_version == "v1")
    valid_idx = 0
    for slide in test_slides:
        counts = slide.counts.detach().cpu().numpy().astype(np.float64)
        if counts.sum() <= 0:
            continue
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)

        p_raw = predict_zero_shot_slide(model, slide, device=device, tau_macro=1.0, tau_spatial=1.0)
        m_raw = evaluate_zero_shot_predictions(
            counts, p_raw["pred_counts"], p_ref, he_dens, pred_probs=p_raw["pred_probs"]
        )
        m_raw["slide_gate"] = float(p_raw["slide_gate"])
        raw_rows.append(m_raw)

        tm_primary = tau_macro_oof if use_macro_oof_primary else 1.0
        p_oof = predict_zero_shot_slide(
            model, slide, device=device, tau_macro=tm_primary, tau_spatial=tau_spatial_oof
        )
        m_oof = evaluate_zero_shot_predictions(
            counts, p_oof["pred_counts"], p_ref, he_dens, pred_probs=p_oof["pred_probs"]
        )
        m_oof["slide_gate"] = float(p_oof["slide_gate"])
        oof_rows.append(m_oof)

        arms_s = {arm: base_per_slide[arm][valid_idx] for arm in base_per_slide}
        arms_s["jepa_zero"] = m_raw
        arms_s["jepa_zero_oof"] = m_oof

        if not use_macro_oof_primary:
            p_oof2d = predict_zero_shot_slide(
                model, slide, device=device, tau_macro=tau_macro_oof, tau_spatial=tau_spatial_oof
            )
            m_oof2d = evaluate_zero_shot_predictions(
                counts, p_oof2d["pred_counts"], p_ref, he_dens, pred_probs=p_oof2d["pred_probs"]
            )
            m_oof2d["slide_gate"] = float(p_oof2d["slide_gate"])
            oof2d_rows.append(m_oof2d)
            arms_s["jepa_zero_oof_2d"] = m_oof2d

        per_slide.append(
            {
                "slide_id": slide.slide_id,
                "study_id": slide.study_id,
                "arms": arms_s,
            }
        )
        valid_idx += 1

    ladder = dict(base_summary)
    if raw_rows:
        ladder["jepa_zero"] = {
            k: float(np.mean([r[k] for r in raw_rows])) for k in raw_rows[0].keys()
        }
    if oof_rows:
        ladder["jepa_zero_oof"] = {
            k: float(np.mean([r[k] for r in oof_rows])) for k in oof_rows[0].keys()
        }
    if oof2d_rows:
        ladder["jepa_zero_oof_2d"] = {
            k: float(np.mean([r[k] for r in oof2d_rows])) for k in oof2d_rows[0].keys()
        }
    return ladder, per_slide


def _aggregate_zero_shot(records: List[Dict]) -> Dict:
    """Aggregate both fold-equal means and cluster-level study-equal means across records."""
    by_mode: Dict[str, List[Dict]] = {}
    for rec in records:
        by_mode.setdefault(rec["mode"], []).append(rec)

    summary: Dict[str, Dict] = {}
    for mode, recs in sorted(by_mode.items()):
        arms_fold: Dict[str, Dict[str, List[float]]] = {}
        telem: Dict[str, List[float]] = {}
        # Collect per-slide values averaged over seeds -> then study means.
        slide_arm_vals: Dict[str, Dict[str, Dict[str, Dict[str, List[float]]]]] = {}

        for rec in recs:
            for arm, metrics in rec["ladder"].items():
                for mk, mv in metrics.items():
                    arms_fold.setdefault(arm, {}).setdefault(mk, []).append(float(mv))
            for tk, tv in rec["final_epoch"].items():
                telem.setdefault(tk, []).append(float(tv))
            for srec in rec.get("per_slide", []):
                st = srec["study_id"]
                sid = srec["slide_id"]
                for arm, metrics in srec["arms"].items():
                    for mk, mv in metrics.items():
                        (
                            slide_arm_vals.setdefault(arm, {})
                            .setdefault(st, {})
                            .setdefault(sid, {})
                            .setdefault(mk, [])
                            .append(float(mv))
                        )

        study_means: Dict[str, Dict[str, float]] = {}
        study_vectors: Dict[str, Dict[str, Dict[str, float]]] = {}
        for arm, by_st in slide_arm_vals.items():
            mk_set = {
                mk
                for sdict in by_st.values()
                for mdict in sdict.values()
                for mk in mdict.keys()
            }
            for mk in sorted(mk_set):
                st_vals: Dict[str, float] = {}
                for st, sdict in sorted(by_st.items()):
                    per_sl = [float(np.mean(md[mk])) for md in sdict.values() if mk in md]
                    if per_sl:
                        st_vals[st] = float(np.mean(per_sl))
                study_vectors.setdefault(arm, {})[mk] = st_vals
                if st_vals:
                    study_means.setdefault(arm, {})[mk] = float(np.mean(list(st_vals.values())))

        summary[mode] = {
            "n_runs": len(recs),
            "n_studies": len(
                {srec["study_id"] for rec in recs for srec in rec.get("per_slide", [])}
            ),
            "n_slides_unique": len(
                {srec["slide_id"] for rec in recs for srec in rec.get("per_slide", [])}
            ),
            "ladder_mean": {
                arm: {mk: float(np.mean(vals)) for mk, vals in mdict.items()}
                for arm, mdict in sorted(arms_fold.items())
            },
            "ladder_std": {
                arm: {mk: float(np.std(vals)) for mk, vals in mdict.items()}
                for arm, mdict in sorted(arms_fold.items())
            },
            "study_mean": study_means,
            "study_vectors": study_vectors,
            "telemetry_mean": {tk: float(np.mean(vals)) for tk, vals in sorted(telem.items())},
        }
    return summary


def _paired_study_test(
    vec_a: Dict[str, float],
    vec_b: Dict[str, float],
    higher_is_better: bool = True,
) -> Optional[Dict[str, float]]:
    common = sorted(set(vec_a.keys()) & set(vec_b.keys()))
    if not common:
        return None
    diffs = np.array([vec_a[s] - vec_b[s] for s in common], dtype=np.float64)
    wins = int(np.sum(diffs > 0) if higher_is_better else np.sum(diffs < 0))
    n = len(diffs)
    p_val = 1.0
    if n >= 2 and np.any(np.abs(diffs) > 1e-12):
        try:
            p_val = float(wilcoxon(diffs, zero_method="wilcox", alternative="two-sided").pvalue)
        except Exception:
            p_val = 1.0
    return {
        "n_studies": float(n),
        "mean_diff": float(np.mean(diffs)),
        "median_diff": float(np.median(diffs)),
        "wins": float(wins),
        "wilcoxon_p": p_val,
    }


def _render_markdown(summary: Dict, meta: Dict) -> str:
    lines = [
        "# JEPA-Zero (Pure 0-Shot H&E -> Spatial Transcriptomics) Results",
        "",
        f"- **Scorer:** `{meta['scorer_version']}` (Protocol v4.3 matched weighting, zero `q_const` floor)",
        f"- **Mode:** `{meta['run_mode']}` | **Device:** `{meta['device']}` | **Slides:** {meta['n_slides']} | **Genes:** {meta['n_genes']}",
        f"- **Folds:** {meta['folds']} (reserved folds 3-4 untouched) | **Seeds:** {meta['seeds']}",
        "",
    ]

    arm_order = (
        "public_ridge",
        "public_ridge_oof",
        "cgl_linear",
        "cgl_linear_oof",
        "cgl_linear_clr",
        "cgl_smooth",
        "cgl_smooth_oof",
        "p3_mlp",
        "deepspot",
        "deepspot_oof",
        "triplex",
        "triplex_oof",
        "jepa_zero",
        "jepa_zero_oof",
        "jepa_zero_oof_2d",
    )

    for mode, blk in summary.items():
        t = blk["telemetry_mean"]
        lines.append(
            f"## Ablation: `{mode}` ({blk['n_runs']} runs, {blk['n_slides_unique']} slides, {blk['n_studies']} studies)"
        )
        lines.append(
            f"- `H_img_eff_rank`: {t.get('H_img_eff_rank', 0.0):.2f} | "
            f"`H_rna_eff_rank`: {t.get('H_rna_eff_rank', 0.0):.2f} | "
            f"`loss_sadl`: {t.get('loss_sadl', 0.0):.4f} | "
            f"`loss_sigreg`: {t.get('loss_sigreg', 0.0):.4f} | "
            f"`alpha_spatial`: {t.get('alpha_spatial', 0.0):.3f} | "
            f"`slide_gate`: {t.get('slide_gate', 1.0):.3f}"
        )
        lines.append("")
        lines.append("### Unweighted Study-Cluster Means (`n = " + str(blk["n_studies"]) + "` studies)")
        lines.append("| Arm | G_s ↑ | G_const_mol ↑ | L_matched ↑ | L_equal ↑ | comp_Δ_id ↑ | panel_r ↑ | raw_r | shuf_r ↓ |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for arm in arm_order:
            m = blk["study_mean"].get(arm, {})
            if not m:
                continue
            lines.append(
                f"| `{arm}` | {m.get('G_s', 0.0):+.4f} | {m.get('G_const_mol', 0.0):+.4f} | "
                f"{m.get('L_matched', 0.0):+.4f} | {m.get('L_equal', 0.0):+.4f} | "
                f"{m.get('comp_delta_id_res', 0.0):+.4f} | {m.get('panel_r', 0.0):+.4f} | "
                f"{m.get('raw_r', 0.0):+.4f} | {m.get('shuf_r', 0.0):+.4f} |"
            )
        lines.append("")

    # Head-to-head study-level tests for jepa_sadl if available.
    if "jepa_sadl" in summary:
        sv = summary["jepa_sadl"]["study_vectors"]
        lines.append("## Head-to-Head Study-Cluster Tests (`jepa_sadl`)")
        lines.append("| Comparison | Metric | Mean Δ | Study Wins | Wilcoxon p |")
        lines.append("|---|---|---:|---:|---:|")
        comparisons: List[Tuple[str, Dict[str, Dict[str, float]], str, Dict[str, Dict[str, float]], str]] = [
            ("jepa_zero_oof vs public_ridge_oof", sv, "jepa_zero_oof", sv, "public_ridge_oof"),
            ("jepa_zero_oof vs cgl_linear_oof", sv, "jepa_zero_oof", sv, "cgl_linear_oof"),
            ("jepa_zero_oof vs cgl_smooth_oof", sv, "jepa_zero_oof", sv, "cgl_smooth_oof"),
            ("jepa_zero_oof vs p3_mlp", sv, "jepa_zero_oof", sv, "p3_mlp"),
            ("jepa_zero_oof vs triplex_oof", sv, "jepa_zero_oof", sv, "triplex_oof"),
            ("jepa_zero_oof vs deepspot_oof", sv, "jepa_zero_oof", sv, "deepspot_oof"),
            ("jepa_zero (raw) vs cgl_linear", sv, "jepa_zero", sv, "cgl_linear"),
        ]
        if "supervised_only" in summary:
            sv_sup = summary["supervised_only"]["study_vectors"]
            comparisons.append(
                ("jepa_sadl vs supervised_only (oof)", sv, "jepa_zero_oof", sv_sup, "jepa_zero_oof")
            )
            comparisons.append(
                ("jepa_sadl vs supervised_only (raw)", sv, "jepa_zero", sv_sup, "jepa_zero")
            )
        for label, va_all, arm_a, vb_all, arm_b in comparisons:
            for mk, hib in (
                ("G_s", True),
                ("G_const_mol", True),
                ("L_equal", True),
                ("L_matched", True),
                ("comp_delta_id_res", True),
                ("shuf_r", False),
            ):
                va = va_all.get(arm_a, {}).get(mk, {})
                vb = vb_all.get(arm_b, {}).get(mk, {})
                st = _paired_study_test(va, vb, higher_is_better=hib)
                if st is None:
                    continue
                lines.append(
                    f"| {label} | `{mk}` | {st['mean_diff']:+.4f} | "
                    f"{int(st['wins'])}/{int(st['n_studies'])} | {st['wilcoxon_p']:.4g} |"
                )
        lines.append("")

    return "\n".join(lines)


def run_zero_shot(
    slides: List[SlideSample],
    fold_map: Dict[str, int],
    out_dir: Path,
    run_mode: str = "dev",
    model_version: str = "v2",
    modes: Sequence[str] = ("jepa_sadl", "supervised_only"),
    competitors: Sequence[str] = ("triplex", "deepspot"),
    seeds: Sequence[int] = (0, 1, 2),
    epochs: int = 25,
    comp_epochs: int = 20,
    oof_folds: int = 2,
    oof_epochs: Optional[int] = None,
    mlp_epochs: int = 15,
    d_model: int = 256,
    img_layers: int = 4,
    rna_layers: int = 2,
    pred_layers: int = 2,
    n_heads: int = 8,
    k_neighbors: int = 32,
    n_global_tokens: int = 4,
    lr: float = 3e-4,
    device: str = "auto",
    use_amp: bool = True,
) -> Dict:
    dev = auto_device(device)
    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    base_dir = out_dir / "baselines"
    weights_dir = out_dir / "weights"
    done_dir.mkdir(parents=True, exist_ok=True)
    base_dir.mkdir(parents=True, exist_ok=True)
    weights_dir.mkdir(parents=True, exist_ok=True)

    folds = sorted({fold_map[s.slide_id] for s in slides})
    img_dim = int(slides[0].x_img.shape[1])
    n_genes = int(slides[0].counts.shape[1])
    eff_k = min(int(k_neighbors), min(len(s.x_img) for s in slides))

    # 1. Precompute (or load cached) all 0-shot SOTA baselines ONCE per fold.
    fold_baselines: Dict[int, Dict] = {}
    for val_fold in folds:
        tr_f = [s for s in slides if fold_map[s.slide_id] != val_fold]
        va_f = [s for s in slides if fold_map[s.slide_id] == val_fold]
        if not tr_f or not va_f:
            continue
        val_ids = [s.slide_id for s in va_f]
        b_path = base_dir / f"fold{val_fold}.pt"
        loaded = None
        if b_path.is_file():
            try:
                cand = torch.load(b_path, map_location="cpu", weights_only=False)
                if (
                    isinstance(cand, dict)
                    and cand.get("scorer_version") == ZEROSHOT_SCORER_VERSION
                    and cand.get("val_slide_ids") == val_ids
                ):
                    loaded = cand
            except Exception:
                loaded = None

        t_b = time.time()
        if loaded is not None:
            fold_baselines[val_fold] = loaded
            tag = "[baselines-cache]"
        else:
            fb = precompute_zero_shot_baselines(
                train_slides=tr_f,
                test_slides=va_f,
                device=dev,
                mlp_epochs=mlp_epochs,
                seed=0,
            )
            fb["val_slide_ids"] = val_ids
            tmp_b = b_path.with_suffix(".pt.tmp")
            torch.save(fb, tmp_b)
            os.replace(tmp_b, b_path)
            fold_baselines[val_fold] = fb
            tag = "[baselines]"

        bs = fold_baselines[val_fold]["baseline_summary"]
        meta_b = fold_baselines[val_fold]["meta"]
        print(
            f"{tag} fold={val_fold} ({time.time() - t_b:.1f}s) "
            f"pub_ridge(a={meta_b['public_ridge_alpha']:.0e}) G={bs['public_ridge']['G_s']:+.4f} "
            f"Leq={bs['public_ridge_oof']['L_equal']:+.4f} | "
            f"cgl(a={meta_b['cgl_cp_alpha']:.0e},g={meta_b['cgl_cp_gamma']:.0f}) "
            f"G={bs['cgl_linear']['G_s']:+.4f} Leq_oof={bs['cgl_linear_oof']['L_equal']:+.4f} | "
            f"cgl_sm Leq_oof={bs['cgl_smooth_oof']['L_equal']:+.4f} | "
            f"p3_mlp G={bs['p3_mlp']['G_s']:+.4f} Leq={bs['p3_mlp']['L_equal']:+.4f}",
            flush=True,
        )

    # 2. Train & evaluate JEPA-Zero FIRST (priority runs land in GCS first; competitors follow & merge cleanly).
    records: List[Dict] = []
    for mode in modes:
        for val_fold in folds:
            train_slides = [s for s in slides if fold_map[s.slide_id] != val_fold]
            val_slides = [s for s in slides if fold_map[s.slide_id] == val_fold]
            if not train_slides or not val_slides:
                continue

            jcfg = ZeroShotJEPAConfig(
                img_dim=img_dim,
                n_genes=n_genes,
                d_model=d_model,
                d_proj=d_model,
                img_layers=img_layers,
                rna_layers=rna_layers,
                pred_layers=pred_layers,
                n_heads=n_heads,
                k_neighbors=eff_k,
                n_global_tokens=n_global_tokens,
                head_width=max(64, min(256, d_model)),
                dropout=0.15,
                macro_dropout=0.30,
                micro_lin_dropout=(0.30 if model_version == "v1" else 0.35),
            )

            # Calibrate OOF (tau_macro, tau_spatial) ONCE per (mode, fold) strictly on train_slides.
            tau_path = base_dir / f"tau_{mode}_fold{val_fold}.json"
            tau_macro_oof, tau_spatial_oof = 1.0, 1.0
            if tau_path.is_file():
                try:
                    t_obj = json.loads(tau_path.read_text(encoding="utf-8"))
                    if t_obj.get("scorer_version") == ZEROSHOT_SCORER_VERSION:
                        tau_macro_oof = float(t_obj["tau_macro_oof"])
                        tau_spatial_oof = float(t_obj["tau_spatial_oof"])
                    else:
                        t_obj = None
                except Exception:
                    t_obj = None
            else:
                t_obj = None

            if t_obj is None:
                t_cal = time.time()
                tcfg_cal = _make_train_cfg(
                    mode=mode,
                    model_version=model_version,
                    epochs=epochs,
                    lr=lr,
                    sigreg_slices=256 if run_mode == "dev" else 64,
                    use_amp=(use_amp and dev == "cuda"),
                    seed=0,
                    device=dev,
                )
                tau_macro_oof, tau_spatial_oof = calibrate_zero_shot_oof(
                    train_slides=train_slides,
                    jcfg=jcfg,
                    tcfg=tcfg_cal,
                    p_ref=fold_baselines[val_fold]["p_ref"],
                    oof_folds=oof_folds,
                    oof_epochs=oof_epochs,
                )
                _atomic_write_json(
                    tau_path,
                    {
                        "scorer_version": ZEROSHOT_SCORER_VERSION,
                        "model_version": model_version,
                        "mode": mode,
                        "fold": int(val_fold),
                        "oof_folds": int(oof_folds),
                        "tau_macro_oof": float(tau_macro_oof),
                        "tau_spatial_oof": float(tau_spatial_oof),
                        "elapsed_sec": round(time.time() - t_cal, 2),
                    },
                )
                print(
                    f"[oof-tau] {mode} ({model_version}) fold={val_fold} ({time.time() - t_cal:.1f}s) "
                    f"tau_macro={tau_macro_oof:.2f} tau_spatial={tau_spatial_oof:.2f}",
                    flush=True,
                )

            for seed in seeds:
                ckpt_path = done_dir / f"{mode}_fold{val_fold}_seed{seed}.json"
                if ckpt_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    if rec.get("scorer_version") == ZEROSHOT_SCORER_VERSION:
                        # Refresh competitor arms into resumed records if newly added.
                        for comp_arm in [a for c in competitors for a in (c, f"{c}_oof")]:
                            if comp_arm in fold_baselines[val_fold]["baseline_summary"]:
                                rec["ladder"][comp_arm] = fold_baselines[val_fold]["baseline_summary"][comp_arm]
                                for si, srec in enumerate(rec.get("per_slide", [])):
                                    srec["arms"][comp_arm] = fold_baselines[val_fold]["baseline_per_slide"][comp_arm][si]
                        records.append(rec)
                        print(f"[resume] {ckpt_path.name}", flush=True)
                        continue
                    print(
                        f"[ignore-legacy] {ckpt_path.name} "
                        f"(got {rec.get('scorer_version')!r}, need {ZEROSHOT_SCORER_VERSION!r})",
                        flush=True,
                    )

                t0 = time.time()
                model = ZeroShotSpatialJEPA(jcfg)
                tcfg = _make_train_cfg(
                    mode=mode,
                    model_version=model_version,
                    epochs=epochs,
                    lr=lr,
                    sigreg_slices=256 if run_mode == "dev" else 64,
                    use_amp=(use_amp and dev == "cuda"),
                    seed=int(seed),
                    device=dev,
                )
                hist = train_zero_shot_model(
                    model, train_slides, tcfg, p_ref=fold_baselines[val_fold]["p_ref"]
                )
                ladder, per_slide = evaluate_zero_shot_fold(
                    model=model,
                    test_slides=val_slides,
                    baseline_cache=fold_baselines[val_fold],
                    tau_macro_oof=tau_macro_oof,
                    tau_spatial_oof=tau_spatial_oof,
                    model_version=model_version,
                    device=dev,
                )

                w_path = weights_dir / f"{mode}_fold{val_fold}_seed{seed}.pt"
                tmp_w = w_path.with_suffix(".pt.tmp")
                state_f16 = {
                    k: (v.detach().cpu().half() if v.is_floating_point() else v.detach().cpu())
                    for k, v in model.state_dict().items()
                }
                torch.save(
                    {
                        "scorer_version": ZEROSHOT_SCORER_VERSION,
                        "mode": mode,
                        "fold": int(val_fold),
                        "seed": int(seed),
                        "jcfg": asdict(jcfg),
                        "tau_macro_oof": float(tau_macro_oof),
                        "tau_spatial_oof": float(tau_spatial_oof),
                        "state_dict": state_f16,
                    },
                    tmp_w,
                )
                os.replace(tmp_w, w_path)

                rec = {
                    "scorer_version": ZEROSHOT_SCORER_VERSION,
                    "model_version": model_version,
                    "mode": mode,
                    "fold": int(val_fold),
                    "seed": int(seed),
                    "n_train_slides": len(train_slides),
                    "n_val_slides": len(val_slides),
                    "tau_macro_oof": float(tau_macro_oof),
                    "tau_spatial_oof": float(tau_spatial_oof),
                    "elapsed_sec": round(time.time() - t0, 2),
                    "final_epoch": hist[-1],
                    "ladder": ladder,
                    "per_slide": per_slide,
                    "weights_file": f"weights/{w_path.name}",
                }
                _atomic_write_json(ckpt_path, rec)
                records.append(rec)

                jr = ladder.get("jepa_zero", {})
                jo = ladder.get("jepa_zero_oof", {})
                cg = ladder.get("cgl_linear_oof", {})
                print(
                    f"[done] {mode} ({model_version}) fold={val_fold} seed={seed} ({rec['elapsed_sec']}s) "
                    f"raw: G={jr.get('G_s', 0.0):+.4f} Leq={jr.get('L_equal', 0.0):+.4f} "
                    f"cid={jr.get('comp_delta_id_res', 0.0):+.4f} | "
                    f"oof: G={jo.get('G_s', 0.0):+.4f} Leq={jo.get('L_equal', 0.0):+.4f} "
                    f"Lmat={jo.get('L_matched', 0.0):+.4f} cid={jo.get('comp_delta_id_res', 0.0):+.4f} | "
                    f"cgl_oof: G={cg.get('G_s', 0.0):+.4f} Leq={cg.get('L_equal', 0.0):+.4f}",
                    flush=True,
                )

    # 3. Run (or load cached) STP-Bench neural SOTA competitors (TRIPLEX, DeepSpot) per fold,
    #    caching OOF spatial temperature ONCE per (arch, fold) (~3x faster), then merge into records.
    if competitors:
        comp_dir = out_dir / "competitors"
        comp_dir.mkdir(parents=True, exist_ok=True)
        for arch in competitors:
            for val_fold in folds:
                tr_f = [s for s in slides if fold_map[s.slide_id] != val_fold]
                va_f = [s for s in slides if fold_map[s.slide_id] == val_fold]
                if not tr_f or not va_f or val_fold not in fold_baselines:
                    continue
                p_ref_f = fold_baselines[val_fold]["p_ref"]
                cached_tau: Optional[float] = None
                seed_raw_lists: List[List[Dict[str, float]]] = []
                seed_oof_lists: List[List[Dict[str, float]]] = []
                for seed in seeds:
                    c_path = comp_dir / f"{arch}_fold{val_fold}_seed{seed}.json"
                    res_c = None
                    if c_path.is_file():
                        try:
                            cand_c = json.loads(c_path.read_text(encoding="utf-8"))
                            if cand_c.get("scorer_version") == ZEROSHOT_SCORER_VERSION:
                                res_c = cand_c
                                cached_tau = float(res_c["tau_oof"])
                                print(f"[comp-resume] {c_path.name} (tau={cached_tau:.2f})", flush=True)
                        except Exception:
                            res_c = None
                    if res_c is None:
                        t_c = time.time()
                        c_cfg = CompetitorTrainConfig(
                            arch=arch,
                            epochs=comp_epochs,
                            lr=lr,
                            d_model=d_model,
                            n_heads=n_heads,
                            k_neighbors=min(24, eff_k),
                            use_amp=(use_amp and dev == "cuda"),
                            seed=int(seed),
                            device=dev,
                        )
                        res_c = evaluate_competitor_fold(
                            arch=arch,
                            train_slides=tr_f,
                            test_slides=va_f,
                            p_ref=p_ref_f,
                            cfg=c_cfg,
                            oof_folds=oof_folds,
                            oof_epochs=oof_epochs,
                            tau_oof_override=cached_tau,
                        )
                        cached_tau = float(res_c["tau_oof"])
                        res_c["scorer_version"] = ZEROSHOT_SCORER_VERSION
                        res_c["fold"] = int(val_fold)
                        res_c["seed"] = int(seed)
                        res_c["elapsed_sec"] = round(time.time() - t_c, 2)
                        _atomic_write_json(c_path, res_c)
                        sr, so = res_c["summary_raw"], res_c["summary_oof"]
                        print(
                            f"[comp] {arch} fold={val_fold} seed={seed} ({res_c['elapsed_sec']}s, tau={cached_tau:.2f}) "
                            f"raw: G={sr.get('G_s', 0.0):+.4f} Leq={sr.get('L_equal', 0.0):+.4f} cid={sr.get('comp_delta_id_res', 0.0):+.4f} | "
                            f"oof: G={so.get('G_s', 0.0):+.4f} Leq={so.get('L_equal', 0.0):+.4f} Lmat={so.get('L_matched', 0.0):+.4f}",
                            flush=True,
                        )
                    seed_raw_lists.append(res_c["per_slide_raw"])
                    seed_oof_lists.append(res_c["per_slide_oof"])

                if seed_raw_lists and seed_raw_lists[0]:
                    n_sl = len(seed_raw_lists[0])
                    avg_raw = [
                        {
                            mk: float(np.mean([sr[si][mk] for sr in seed_raw_lists]))
                            for mk in seed_raw_lists[0][si].keys()
                        }
                        for si in range(n_sl)
                    ]
                    avg_oof = [
                        {
                            mk: float(np.mean([so[si][mk] for so in seed_oof_lists]))
                            for mk in seed_oof_lists[0][si].keys()
                        }
                        for si in range(n_sl)
                    ]
                    fold_baselines[val_fold]["baseline_per_slide"][arch] = avg_raw
                    fold_baselines[val_fold]["baseline_per_slide"][f"{arch}_oof"] = avg_oof
                    fold_baselines[val_fold]["baseline_summary"][arch] = {
                        mk: float(np.mean([r[mk] for r in avg_raw])) for mk in avg_raw[0].keys()
                    }
                    fold_baselines[val_fold]["baseline_summary"][f"{arch}_oof"] = {
                        mk: float(np.mean([r[mk] for r in avg_oof])) for mk in avg_oof[0].keys()
                    }

        # Merge competitor arms into all completed JEPA-Zero records & rewrite checkpoints cleanly.
        for rec in records:
            vf = int(rec["fold"])
            fb = fold_baselines[vf]
            for comp_arm in [a for c in competitors for a in (c, f"{c}_oof")]:
                if comp_arm in fb["baseline_summary"]:
                    rec["ladder"][comp_arm] = fb["baseline_summary"][comp_arm]
                    for si, srec in enumerate(rec.get("per_slide", [])):
                        srec["arms"][comp_arm] = fb["baseline_per_slide"][comp_arm][si]
            _atomic_write_json(done_dir / f"{rec['mode']}_fold{vf}_seed{rec['seed']}.json", rec)

    meta = {
        "scorer_version": ZEROSHOT_SCORER_VERSION,
        "model_version": model_version,
        "run_mode": run_mode,
        "device": dev,
        "n_slides": len(slides),
        "n_genes": n_genes,
        "img_dim": img_dim,
        "folds": folds,
        "seeds": list(seeds),
        "modes": list(modes),
        "competitors": list(competitors),
        "epochs": epochs,
        "comp_epochs": comp_epochs,
        "oof_folds": oof_folds,
        "d_model": d_model,
    }
    summary = _aggregate_zero_shot(records)
    # Strip verbose study_vectors from top-level JSON only? Keep compact: ~18 floats per arm/metric!
    payload = {"meta": meta, "summary": summary, "records": records}
    _atomic_write_json(out_dir / "results_zero_shot.json", payload)
    (out_dir / "SUMMARY.md").write_text(_render_markdown(summary, meta), encoding="utf-8")
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="JEPA-Zero 0-shot H&E -> ST runner")
    parser.add_argument("--mode", choices=["pilot", "dev"], default="pilot")
    parser.add_argument("--model-version", choices=["v1", "v2"], default="v2")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cache", type=str, default=None, help="Optional local/GCS cache root")
    parser.add_argument("--max-slides", type=int, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--comp-epochs", type=int, default=None)
    parser.add_argument("--oof-folds", type=int, default=2)
    parser.add_argument("--oof-epochs", type=int, default=None)
    parser.add_argument("--mlp-epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--seeds", type=str, default="0,1,2")
    parser.add_argument(
        "--ablations",
        type=str,
        default="jepa_sadl,supervised_only",
    )
    parser.add_argument(
        "--competitors",
        type=str,
        default="triplex,deepspot",
        help="Comma-separated STP-Bench neural competitors (triplex,deepspot or empty to skip)",
    )
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    args = parser.parse_args(argv)

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    modes = [x.strip() for x in args.ablations.split(",") if x.strip()]
    competitors = [x.strip() for x in args.competitors.split(",") if x.strip()]

    if args.mode == "pilot":
        slides = make_synthetic_cohort(
            n_studies=6, slides_per_study=2, grid_side=10, img_dim=32, n_genes=16, seed=42
        )
        fold_map = {s.slide_id: int(s.study_id.split("_")[1]) % 3 for s in slides}
        epochs = args.epochs or 6
        comp_epochs = args.comp_epochs or 5
        oof_epochs = args.oof_epochs or max(2, epochs // 2)
        mlp_epochs = args.mlp_epochs or 4
        d_model = args.d_model or 32
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 1, 1, 1, 4, 12
    else:
        slides, fold_map, _ = load_hest_dev_slides(
            manifest_path=args.manifest,
            cache_override=args.cache,
            allowed_folds=ALLOWED_DEV_FOLDS,
            max_slides=args.max_slides,
        )
        epochs = args.epochs or 25
        comp_epochs = args.comp_epochs or 20
        oof_epochs = args.oof_epochs or 15
        mlp_epochs = args.mlp_epochs or 15
        d_model = args.d_model or 256
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 4, 2, 2, 8, 32

    run_zero_shot(
        slides=slides,
        fold_map=fold_map,
        out_dir=args.out,
        run_mode=args.mode,
        model_version=args.model_version,
        modes=modes,
        competitors=competitors,
        seeds=seeds,
        epochs=epochs,
        comp_epochs=comp_epochs,
        oof_folds=args.oof_folds,
        oof_epochs=oof_epochs,
        mlp_epochs=mlp_epochs,
        d_model=d_model,
        img_layers=img_layers,
        rna_layers=rna_layers,
        pred_layers=pred_layers,
        n_heads=n_heads,
        k_neighbors=k_nbrs,
        device=args.device,
        use_amp=(not args.no_amp),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
