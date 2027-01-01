"""Unified MorphoJEPA Runner for Cross-Study HEST Visium (`hest-381` dev folds 0-2, 18 studies).

Uses the EXACT SAME `MorphoJEPAModel` backbone (`d_model=512`, dual uncentered/slide-centered
contrast, self-excluded `knn8`/`knn32` spatial graph, 8-head deep ensemble + full-rank linear
skip, zero-leakage True Masked Spatial JEPA) with `readout_type="cgl_multinomial"` and
Stratified Cross-Slide Mini-Batches (`4 slides x 64 spots = 256 spots`/step), evaluated with
exact Protocol v4.3 `v3_zeroshot_matched` metrics and two-sided 18-study Wilcoxon tests.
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
    from .losses import SADLLoss, SIGRegLoss, collapse_telemetry, normalize_composition_rna
    from .train import SlideSample, make_synthetic_cohort
    from .unified_model import (
        MorphoJEPAConfig,
        MorphoJEPAModel,
        compute_self_excluded_knn,
        extract_single_scale_density_cues,
    )
    from .zero_shot_baselines import (
        ZEROSHOT_SCORER_VERSION,
        calibrate_macro_and_spatial_temperature,
        evaluate_zero_shot_predictions,
        precompute_zero_shot_baselines,
    )
    from .zero_shot_model import CGLMultinomialLoss
except ImportError:
    from hest_loader import ALLOWED_DEV_FOLDS, DEFAULT_MANIFEST, load_hest_dev_slides
    from losses import SADLLoss, SIGRegLoss, collapse_telemetry, normalize_composition_rna
    from train import SlideSample, make_synthetic_cohort
    from unified_model import (
        MorphoJEPAConfig,
        MorphoJEPAModel,
        compute_self_excluded_knn,
        extract_single_scale_density_cues,
    )
    from zero_shot_baselines import (
        ZEROSHOT_SCORER_VERSION,
        calibrate_macro_and_spatial_temperature,
        evaluate_zero_shot_predictions,
        precompute_zero_shot_baselines,
    )
    from zero_shot_model import CGLMultinomialLoss


@dataclass
class HestSlidePrecomp:
    """Per-slide precomputed self-excluded spatial context + density cues for HEST Visium."""

    slide: SlideSample
    x_knn8: torch.Tensor        # (N, D) float16
    x_knn32: torch.Tensor       # (N, D) float16
    d_cues: torch.Tensor        # (N, 8) float32
    x_slide_mean: torch.Tensor  # (1, D) float32
    x_slide_std: torch.Tensor   # (1, D) float32
    y_comp: torch.Tensor        # (N, G) float32 log1p(CP10K)
    y_knn16: torch.Tensor       # (N, G) float32 spatial RNA neighborhood mean


def _precompute_hest_slide(slide: SlideSample) -> HestSlidePrecomp:
    xg = slide.x_img.float()
    n = int(xg.shape[0])
    x_knn8 = compute_self_excluded_knn(xg, slide.coords_um, k=8, sigma_um=180.0, exclude_self=True)
    x_knn32 = compute_self_excluded_knn(xg, slide.coords_um, k=32, sigma_um=450.0, exclude_self=True)
    d_cues = extract_single_scale_density_cues(xg, x_knn8, x_knn32)
    x_slide_mean = xg.mean(dim=0, keepdim=True)
    x_slide_std = xg.std(dim=0, unbiased=False, keepdim=True).clamp_min(1e-3) if n > 1 else torch.ones_like(x_slide_mean)

    y_comp = normalize_composition_rna(slide.counts.float())
    y_knn16 = compute_self_excluded_knn(y_comp, slide.coords_um, k=16, sigma_um=250.0, exclude_self=False)
    return HestSlidePrecomp(
        slide=slide,
        x_knn8=x_knn8.to(torch.float16),
        x_knn32=x_knn32.to(torch.float16),
        d_cues=d_cues,
        x_slide_mean=x_slide_mean,
        x_slide_std=x_slide_std,
        y_comp=y_comp,
        y_knn16=y_knn16,
    )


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


def _study_balance_probs(slides: List[HestSlidePrecomp]) -> np.ndarray:
    counts: Dict[str, int] = {}
    for s in slides:
        counts[s.slide.study_id] = counts.get(s.slide.study_id, 0) + 1
    w = np.array([1.0 / math.sqrt(float(counts[s.slide.study_id])) for s in slides], dtype=np.float64)
    return w / w.sum()


def _compute_hest_fold_stats(
    train_slides: List[HestSlidePrecomp],
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, np.ndarray]:
    # Sample up to 2048 spots per slide to keep stats exact & fast in RAM
    xs, ds, ys = [], [], []
    c_total = np.zeros(train_slides[0].slide.counts.shape[1], dtype=np.float64)
    for ps in train_slides:
        n = ps.slide.x_img.shape[0]
        step = max(1, n // 2048)
        xs.append(ps.slide.x_img[::step].float())
        ds.append(ps.d_cues[::step].float())
        ys.append(ps.y_comp[::step].float())
        c_total += ps.slide.counts.numpy().astype(np.float64).sum(axis=0)
    x_cat = torch.cat(xs, dim=0)
    d_cat = torch.cat(ds, dim=0)
    y_cat = torch.cat(ys, dim=0)
    p_ref = (c_total + 1.0) / (c_total.sum() + len(c_total))
    return (
        x_cat.mean(dim=0),
        x_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        d_cat.mean(dim=0),
        d_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        y_cat.mean(dim=0),
        y_cat.std(dim=0, unbiased=False).clamp_min(1e-3),
        p_ref,
    )


@dataclass
class UnifiedHestTrainConfig:
    mode: str = "masked_jepa"  # "masked_jepa" | "supervised_only"
    epochs: int = 20
    slides_per_batch: int = 4
    spots_per_slide: int = 64
    steps_per_epoch: int = 200
    lr: float = 2e-4
    weight_decay: float = 0.03
    lin_weight_decay: float = 1.5
    macro_weight_decay: float = 0.25
    warmup_frac: float = 0.08
    sigreg_slices: int = 256
    sigreg_points: int = 17
    lambda_jepa: float = 0.12
    lambda_D: float = 0.015
    lambda_S: float = 0.04
    w_macro: float = 0.25
    w_within: float = 1.0
    w_joint: float = 0.35
    w_corr: float = 0.50
    w_cp_mse: float = 0.20
    w_ens: float = 0.30
    w_gate_reg: float = 0.05
    grad_clip: float = 1.0
    use_amp: bool = True
    seed: int = 0
    device: str = "cpu"


def train_unified_hest_model(
    model: MorphoJEPAModel,
    train_slides: List[HestSlidePrecomp],
    cfg: UnifiedHestTrainConfig,
) -> Dict[str, float]:
    if cfg.mode not in ("masked_jepa", "supervised_only"):
        raise ValueError(f"Unknown mode: {cfg.mode}")
    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    dev = torch.device(cfg.device)
    model.to(dev)

    model.set_fold_stats(*_compute_hest_fold_stats(train_slides))

    sigreg_fn = SIGRegLoss(num_slices=cfg.sigreg_slices, num_points=cfg.sigreg_points).to(dev)
    sadl_fn = SADLLoss().to(dev)
    readout_fn = CGLMultinomialLoss(
        w_macro=cfg.w_macro,
        w_within=cfg.w_within,
        w_joint=cfg.w_joint,
        w_corr=cfg.w_corr,
        w_cp_mse=cfg.w_cp_mse,
        w_orth=0.05,
        w_mass=0.0,
        w_gate_reg=cfg.w_gate_reg,
    ).to(dev)

    macro_params, lin_params, other_params = [], [], []
    for name, param in model.named_parameters():
        if not param.requires_grad:
            continue
        if name.startswith("lin_skip."):
            lin_params.append(param)
        elif name.startswith(("macro_linear.", "macro_mlp.")):
            macro_params.append(param)
        else:
            other_params.append(param)
    param_groups = [{"params": other_params, "weight_decay": cfg.weight_decay}]
    if macro_params:
        param_groups.append({"params": macro_params, "weight_decay": cfg.macro_weight_decay})
    if lin_params:
        param_groups.append({"params": lin_params, "weight_decay": cfg.lin_weight_decay})

    optimizer = torch.optim.AdamW(param_groups, lr=cfg.lr)
    total_steps = max(1, cfg.epochs * cfg.steps_per_epoch)
    warmup_steps = max(1, int(cfg.warmup_frac * total_steps))

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return 0.03 + 0.97 * 0.5 * (1.0 + math.cos(math.pi * prog))

    scheduler = torch.optim.lr_scheduler.LambdaLR(optimizer, lr_lambda)
    amp_enabled = bool(cfg.use_amp and dev.type == "cuda")
    amp_dtype = torch.bfloat16 if (amp_enabled and torch.cuda.is_bf16_supported()) else torch.float16
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_enabled and amp_dtype == torch.float16))
    use_jepa = cfg.mode == "masked_jepa"
    slide_probs = _study_balance_probs(train_slides)
    k_slides = min(int(cfg.slides_per_batch), len(train_slides))
    last_stats: Dict[str, float] = {}

    for epoch in range(cfg.epochs):
        model.train()
        agg: Dict[str, List[float]] = {}
        track_telem = (epoch == 0) or ((epoch + 1) % 5 == 0) or ((epoch + 1) == cfg.epochs)

        for step_i in range(cfg.steps_per_epoch):
            chosen_s = rng.choice(len(train_slides), size=k_slides, replace=False, p=slide_probs)
            xg_l, k8_l, k32_l, dc_l, sm_l, ss_l = [], [], [], [], [], []
            c_l, t_l, yc_l, yk_l = [], [], [], []
            chunk_lens: List[int] = []

            for si in chosen_s:
                ps = train_slides[int(si)]
                n_s = int(ps.slide.x_img.shape[0])
                m = min(int(cfg.spots_per_slide), n_s)
                idx_np = rng.choice(n_s, size=m, replace=False) if n_s > m else np.arange(n_s)
                idx_t = torch.from_numpy(idx_np.astype(np.int64))
                chunk_lens.append(m)
                xg_l.append(ps.slide.x_img.index_select(0, idx_t))
                k8_l.append(ps.x_knn8.index_select(0, idx_t))
                k32_l.append(ps.x_knn32.index_select(0, idx_t))
                dc_l.append(ps.d_cues.index_select(0, idx_t))
                sm_l.append(ps.x_slide_mean.expand(m, -1))
                ss_l.append(ps.x_slide_std.expand(m, -1))
                c_l.append(ps.slide.counts.index_select(0, idx_t))
                t_l.append(ps.slide.totals.index_select(0, idx_t))
                if use_jepa:
                    yc_l.append(ps.y_comp.index_select(0, idx_t))
                    yk_l.append(ps.y_knn16.index_select(0, idx_t))

            non_block = dev.type == "cuda"
            xg_b = torch.cat(xg_l, dim=0).to(dev, non_blocking=non_block)
            k8_b = torch.cat(k8_l, dim=0).to(dev, non_blocking=non_block)
            k32_b = torch.cat(k32_l, dim=0).to(dev, non_blocking=non_block)
            dc_b = torch.cat(dc_l, dim=0).to(dev, non_blocking=non_block)
            sm_b = torch.cat(sm_l, dim=0).to(dev, non_blocking=non_block)
            ss_b = torch.cat(ss_l, dim=0).to(dev, non_blocking=non_block)
            c_b = torch.cat(c_l, dim=0).to(dev, non_blocking=non_block)
            t_b = torch.cat(t_l, dim=0).to(dev, non_blocking=non_block)
            yc_b = torch.cat(yc_l, dim=0).to(dev, non_blocking=non_block) if use_jepa else None
            yk_b = torch.cat(yk_l, dim=0).to(dev, non_blocking=non_block) if use_jepa else None

            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_global=xg_b,
                    d_cues_raw=dc_b,
                    x_knn8=k8_b,
                    x_knn32=k32_b,
                    x_slide_mean=sm_b,
                    x_slide_std=ss_b,
                    y_target=yc_b,
                    y_knn16=yk_b,
                    compute_targets=use_jepa,
                )

            # Exact within-slide CGLMultinomialLoss averaged over the K slides in the stratified batch
            readout_loss = xg_b.new_zeros(())
            stats: Dict[str, float] = {}
            pos = 0
            dummy_mass = torch.ones_like(t_b)
            for m in chunk_lens:
                end = pos + m
                b_sl = out["b_slide"][pos : pos + 1]
                u_sl = out["u_spatial"][pos:end]
                u_sl_c = u_sl - u_sl.mean(dim=0, keepdim=True)
                lg_sl = b_sl + u_sl_c
                g_sl = out["slide_gate"][pos : pos + 1]
                l_s, st_s = readout_fn(
                    b_sl, u_sl_c, lg_sl, dummy_mass[pos:end], c_b[pos:end], t_b[pos:end], g_sl
                )
                # Individual ensemble head within-slide supervision
                if cfg.w_ens > 0.0 and "head_u" in out:
                    hu = out["head_u"][:, pos:end, :]  # (E, m, G)
                    hu_c = hu - hu.mean(dim=1, keepdim=True)
                    c_sl = c_b[pos:end].float().clamp_min(0.0)
                    tp_sl = c_sl.sum(dim=1)
                    p_sl = (c_sl.sum(dim=0, keepdim=True) + 0.5) / (c_sl.sum() + 0.5 * float(c_sl.shape[1]))
                    lp_sl = torch.log(p_sl.clamp_min(1e-10)).detach()
                    ens_nll = 0.0
                    for e_i in range(hu_c.shape[0]):
                        ens_nll = ens_nll + CGLMultinomialLoss._equal_mult_nll(lp_sl + hu_c[e_i], c_sl, tp_sl)
                    l_s = l_s + cfg.w_ens * (ens_nll / float(hu_c.shape[0]))
                readout_loss = readout_loss + l_s / float(k_slides)
                for kk, vv in st_s.items():
                    stats[kk] = stats.get(kk, 0.0) + vv / float(k_slides)
                pos = end

            loss = readout_loss
            if use_jepa:
                z_target = out["z_rna"].detach() if model.cfg.stop_grad_target else out["z_rna"]
                jepa_loss = F.smooth_l1_loss(out["z_hat_masked"], z_target) + 0.25 * F.smooth_l1_loss(
                    out["z_hat_full"], z_target
                )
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

            stats["loss_total"] = float(loss.detach().cpu())
            stats["slide_gate"] = float(out["slide_gate"].detach().mean().cpu())
            if track_telem and step_i >= max(0, cfg.steps_per_epoch - 4):
                stats.update(collapse_telemetry(out["h_img"], prefix="H_img"))
                if "h_rna" in out:
                    stats.update(collapse_telemetry(out["h_rna"], prefix="H_rna"))
            for k, v in stats.items():
                agg.setdefault(k, []).append(v)

        ep_stats = {k: float(np.mean(v)) for k, v in agg.items()}
        if track_telem:
            last_stats = ep_stats
        if (epoch + 1) == 1 or (epoch + 1) % 5 == 0 or (epoch + 1) == cfg.epochs:
            print(
                f"  [epoch {epoch + 1:02d}/{cfg.epochs}] mode={cfg.mode} "
                f"tot={ep_stats['loss_total']:.4f} within={ep_stats['loss_within']:.4f} "
                f"corr={ep_stats['loss_corr']:.4f} jepa={ep_stats.get('loss_jepa', 0.0):.4f} "
                f"gate={ep_stats['slide_gate']:.2f} rankH={ep_stats.get('H_img_eff_rank', 0.0):.1f}",
                flush=True,
            )
    return last_stats


@torch.no_grad()
def predict_unified_hest_slide(
    model: MorphoJEPAModel,
    ps: HestSlidePrecomp,
    device: str = "cpu",
    chunk_size: int = 1024,
) -> Tuple[np.ndarray, np.ndarray]:
    """Pure 0-shot inference returning `(b_slide (G,), u_spatial_centered (N, G))`."""
    model.eval()
    dev = torch.device(device)
    n = int(ps.slide.x_img.shape[0])
    u_parts: List[np.ndarray] = []
    b_slide_np: Optional[np.ndarray] = None
    sm = ps.x_slide_mean.to(dev)
    ss = ps.x_slide_std.to(dev)
    for start in range(0, n, chunk_size):
        end = min(n, start + chunk_size)
        c = end - start
        out = model(
            x_global=ps.slide.x_img[start:end].to(dev),
            d_cues_raw=ps.d_cues[start:end].to(dev),
            x_knn8=ps.x_knn8[start:end].to(dev),
            x_knn32=ps.x_knn32[start:end].to(dev),
            x_slide_mean=sm.expand(c, -1),
            x_slide_std=ss.expand(c, -1),
            compute_targets=False,
        )
        if b_slide_np is None:
            b_slide_np = out["b_slide"][0].detach().cpu().numpy().astype(np.float64)
        u_parts.append(out["u_spatial"].detach().cpu().numpy().astype(np.float64))
    u = np.concatenate(u_parts, axis=0)
    u = u - u.mean(axis=0, keepdims=True)
    assert b_slide_np is not None
    return b_slide_np, u


def _eval_hest_slides(
    val_slides: List[SlideSample],
    b_list: List[np.ndarray],
    u_list: List[np.ndarray],
    p_ref: np.ndarray,
    log_p_ref: np.ndarray,
    tau_macro: float = 1.0,
    tau_spatial: float = 1.0,
) -> Dict:
    """Evaluate predicted `(b_slide, u_spatial)` across validation slides via exact Protocol v4.3."""
    per_slide: List[Dict] = []
    lp = log_p_ref.reshape(1, -1)
    for slide, b_s, u_s in zip(val_slides, b_list, u_list):
        counts = slide.counts.detach().cpu().numpy().astype(np.float64)
        if counts.sum() <= 0:
            continue
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)
        b_delta = b_s.reshape(1, -1) - lp
        logits = lp + float(tau_macro) * b_delta + float(tau_spatial) * u_s
        logits = logits - logits.max(axis=1, keepdims=True)
        q = np.exp(logits)
        q = q / np.maximum(q.sum(axis=1, keepdims=True), 1e-12)
        mean_mass = float(np.maximum(counts.sum(axis=1).mean(), 1.0))
        pc = q * mean_mass
        m = evaluate_zero_shot_predictions(counts, pc, p_ref, he_dens, pred_probs=q)
        m["slide_id"] = slide.slide_id
        m["study_id"] = slide.study_id
        per_slide.append(m)
    summary = (
        {
            k: float(np.mean([r[k] for r in per_slide]))
            for k in per_slide[0].keys()
            if isinstance(per_slide[0][k], (int, float))
        }
        if per_slide
        else {}
    )
    return {"summary": summary, "per_slide": per_slide}


def _calibrate_unified_hest_oof(
    train_slides: List[HestSlidePrecomp],
    p_ref: np.ndarray,
    mcfg: MorphoJEPAConfig,
    tcfg: UnifiedHestTrainConfig,
    oof_folds: int = 2,
    oof_epochs: int = 10,
) -> Tuple[float, float]:
    studies = sorted({s.slide.study_id for s in train_slides})
    if len(studies) < 2 or oof_folds < 2:
        return 1.0, 1.0
    study_to_bucket = {st: i % oof_folds for i, st in enumerate(studies)}
    lp = np.log(np.clip(np.asarray(p_ref, dtype=np.float64), 1e-10, None)).reshape(1, -1)
    lp = lp - lp.mean(axis=-1, keepdims=True)
    oof_items: List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []

    for b_idx in range(oof_folds):
        sub_tr = [s for s in train_slides if study_to_bucket[s.slide.study_id] != b_idx]
        sub_va = [s for s in train_slides if study_to_bucket[s.slide.study_id] == b_idx]
        if not sub_tr or not sub_va:
            continue
        sub_m = MorphoJEPAModel(mcfg)
        sub_cfg = UnifiedHestTrainConfig(**{**asdict(tcfg), "epochs": oof_epochs, "seed": 900 + b_idx})
        train_unified_hest_model(sub_m, sub_tr, sub_cfg)
        sub_lp = sub_m.log_p_ref.detach().cpu().numpy().astype(np.float64).reshape(1, -1)
        for ps in sub_va:
            c = ps.slide.counts.detach().cpu().numpy().astype(np.float64)
            if c.sum() <= 0:
                continue
            b_s, u_s = predict_unified_hest_slide(sub_m, ps, device=tcfg.device)
            oof_items.append((ps.slide.study_id, c, b_s.reshape(1, -1) - sub_lp, u_s))

    if not oof_items:
        return 1.0, 1.0
    _, tau_s = calibrate_macro_and_spatial_temperature(
        oof_items,
        p_ref,
        macro_grid=(1.0,),
        spatial_grid=(0.25, 0.4, 0.5, 0.65, 0.8, 1.0, 1.25),
    )
    return 1.0, float(tau_s)


def _aggregate_hest(records: List[Dict]) -> Dict:
    modes = sorted({r["mode"] for r in records})
    out: Dict[str, Dict] = {}
    metrics = ("G_s", "G_const_mol", "L_matched", "L_equal", "comp_delta_id_res", "panel_r", "raw_r", "shuf_r")
    for mode in modes:
        m_recs = [r for r in records if r["mode"] == mode]
        arms = sorted({a for r in m_recs for a in r["per_slide"].keys()})
        arm_study_vals: Dict[str, Dict[str, Dict[str, List[float]]]] = {}
        for r in m_recs:
            for arm, slide_list in r["per_slide"].items():
                for sm in slide_list:
                    st = sm["study_id"]
                    for mk in metrics:
                        if mk in sm:
                            arm_study_vals.setdefault(arm, {}).setdefault(mk, {}).setdefault(st, []).append(float(sm[mk]))
        arm_means: Dict[str, Dict[str, float]] = {}
        study_vecs: Dict[str, Dict[str, Dict[str, float]]] = {}
        for arm, md in arm_study_vals.items():
            arm_means[arm] = {}
            study_vecs[arm] = {}
            for mk, sd in md.items():
                st_means = {st: float(np.mean(vs)) for st, vs in sd.items()}
                study_vecs[arm][mk] = st_means
                arm_means[arm][mk] = float(np.mean(list(st_means.values())))
        out[mode] = {
            "n_runs": len(m_recs),
            "n_studies": len({sm["study_id"] for r in m_recs for sm in next(iter(r["per_slide"].values()))}),
            "H_img_eff_rank": float(np.mean([r["final_epoch"].get("H_img_eff_rank", 0.0) for r in m_recs])),
            "arm_means": arm_means,
            "study_vecs": study_vecs,
        }

    # Two-sided study-cluster Wilcoxon tests
    tests: List[Dict] = []
    if "masked_jepa" in out:
        sv = out["masked_jepa"]["study_vecs"]
        pairs = [
            ("morpho_jepa_oof", "public_ridge_oof"),
            ("morpho_jepa_oof", "cgl_linear_oof"),
            ("morpho_jepa_oof", "cgl_smooth_oof"),
            ("morpho_jepa_oof", "p3_mlp"),
        ]
        for a, b in pairs:
            if a not in sv or b not in sv:
                continue
            for mk in ("G_s", "L_equal", "L_matched", "comp_delta_id_res"):
                sts = sorted(set(sv[a].get(mk, {})) & set(sv[b].get(mk, {})))
                if len(sts) < 4:
                    continue
                diffs = np.array([sv[a][mk][st] - sv[b][mk][st] for st in sts], dtype=np.float64)
                p = 1.0 if np.allclose(diffs, 0.0) else float(wilcoxon(diffs, alternative="two-sided").pvalue)
                tests.append(
                    {
                        "comparison": f"{a} vs {b}",
                        "metric": mk,
                        "mean_delta": float(diffs.mean()),
                        "wins": f"{int((diffs > 0).sum())}/{len(sts)}",
                        "p": p,
                    }
                )
    if "masked_jepa" in out and "supervised_only" in out:
        sv_j = out["masked_jepa"]["study_vecs"]
        sv_s = out["supervised_only"]["study_vecs"]
        for arm in ("morpho_jepa", "morpho_jepa_oof"):
            if arm not in sv_j or arm not in sv_s:
                continue
            for mk in ("G_s", "L_equal", "L_matched", "comp_delta_id_res"):
                sts = sorted(set(sv_j[arm].get(mk, {})) & set(sv_s[arm].get(mk, {})))
                if len(sts) < 4:
                    continue
                diffs = np.array([sv_j[arm][mk][st] - sv_s[arm][mk][st] for st in sts], dtype=np.float64)
                p = 1.0 if np.allclose(diffs, 0.0) else float(wilcoxon(diffs, alternative="two-sided").pvalue)
                tests.append(
                    {
                        "comparison": f"masked_jepa vs supervised_only ({arm})",
                        "metric": mk,
                        "mean_delta": float(diffs.mean()),
                        "wins": f"{int((diffs > 0).sum())}/{len(sts)}",
                        "p": p,
                    }
                )
    return {"modes": out, "tests": tests}


def run_unified_hest_benchmark(
    slides: List[SlideSample],
    fold_map: Dict[str, int],
    out_dir: Path,
    modes: Sequence[str] = ("masked_jepa", "supervised_only"),
    seeds: Sequence[int] = (0, 1, 2),
    epochs: int = 20,
    steps_per_epoch: int = 200,
    oof_folds: int = 2,
    oof_epochs: int = 10,
    d_model: int = 512,
    n_ensemble: int = 8,
    device: str = "auto",
    use_amp: bool = True,
) -> Dict:
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"

    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    base_dir = out_dir / "baselines"
    weights_dir = out_dir / "weights"
    done_dir.mkdir(parents=True, exist_ok=True)
    base_dir.mkdir(parents=True, exist_ok=True)
    weights_dir.mkdir(parents=True, exist_ok=True)

    print("[unified-hest] Precomputing self-excluded multi-scale contexts per slide...", flush=True)
    t_pre = time.time()
    pre_map: Dict[str, HestSlidePrecomp] = {s.slide_id: _precompute_hest_slide(s) for s in slides}
    print(f"[unified-hest] Precomputed {len(pre_map)} slides in {time.time() - t_pre:.1f}s", flush=True)

    folds = sorted({fold_map[s.slide_id] for s in slides})
    img_dim = int(slides[0].x_img.shape[1])
    n_genes = int(slides[0].counts.shape[1])

    # Load or compute cached baselines per fold (compatible with jepa_zero_v2/out/baselines/fold*.pt!)
    fold_baselines: Dict[int, Dict] = {}
    for fold in folds:
        b_path = base_dir / f"fold{fold}.pt"
        if b_path.is_file():
            fold_baselines[fold] = torch.load(b_path, map_location="cpu", weights_only=False)
            print(f"[baselines-cache] loaded {b_path.name}", flush=True)
        else:
            tr = [s for s in slides if fold_map[s.slide_id] != fold]
            va = [s for s in slides if fold_map[s.slide_id] == fold]
            fb = precompute_zero_shot_baselines(
                tr, va, device=device, mlp_epochs=(12 if img_dim >= 256 else 4), seed=100 + fold
            )
            torch.save(fb, b_path)
            fold_baselines[fold] = fb

    records: List[Dict] = []
    for mode in modes:
        for fold in folds:
            tr_pre = [pre_map[s.slide_id] for s in slides if fold_map[s.slide_id] != fold]
            va_pre = [pre_map[s.slide_id] for s in slides if fold_map[s.slide_id] == fold]
            va_raw = [ps.slide for ps in va_pre]

            mcfg = MorphoJEPAConfig(
                img_dim=img_dim,
                n_genes=n_genes,
                d_model=d_model,
                d_proj=d_model,
                n_heads=(8 if d_model >= 256 else 4),
                has_tiles=False,
                n_ensemble=n_ensemble,
                ens_hidden=d_model,
                readout_type="cgl_multinomial",
            )
            tcfg_base = UnifiedHestTrainConfig(
                mode=mode,
                epochs=epochs,
                steps_per_epoch=steps_per_epoch,
                sigreg_slices=256 if img_dim >= 256 else 64,
                use_amp=(use_amp and device == "cuda"),
                device=device,
            )

            fb = fold_baselines[fold]
            p_ref_fold = np.asarray(fb["p_ref"], dtype=np.float64)

            # Per-(mode, fold) OOF spatial temperature calibration (cached atomically)
            tau_path = base_dir / f"tau_unified_{mode}_fold{fold}.json"
            if tau_path.is_file():
                td = json.loads(tau_path.read_text(encoding="utf-8"))
                tau_m, tau_s = float(td["tau_macro"]), float(td["tau_spatial"])
            else:
                tau_m, tau_s = _calibrate_unified_hest_oof(
                    tr_pre, p_ref_fold, mcfg, tcfg_base, oof_folds=oof_folds, oof_epochs=oof_epochs
                )
                _atomic_write_json(tau_path, {"tau_macro": tau_m, "tau_spatial": tau_s})
            print(f"[oof-tau] mode={mode} fold={fold} tau_m={tau_m:.2f} tau_s={tau_s:.2f}", flush=True)

            for seed in seeds:
                ckpt_path = done_dir / f"{mode}_fold{fold}_seed{seed}.json"
                if ckpt_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    if rec.get("scorer_version") == ZEROSHOT_SCORER_VERSION:
                        records.append(rec)
                        print(f"[resume] {ckpt_path.name}", flush=True)
                        continue

                t0 = time.time()
                model = MorphoJEPAModel(mcfg)
                tcfg = UnifiedHestTrainConfig(**{**asdict(tcfg_base), "seed": int(seed)})
                final_ep = train_unified_hest_model(model, tr_pre, tcfg)

                b_list, u_list = [], []
                for ps in va_pre:
                    b_s, u_s = predict_unified_hest_slide(model, ps, device=device)
                    b_list.append(b_s)
                    u_list.append(u_s)

                log_p_ref_np = model.log_p_ref.detach().cpu().numpy().astype(np.float64)
                ev_raw = _eval_hest_slides(va_raw, b_list, u_list, p_ref_fold, log_p_ref_np, 1.0, 1.0)
                ev_oof = _eval_hest_slides(va_raw, b_list, u_list, p_ref_fold, log_p_ref_np, tau_m, tau_s)

                ladder = dict(fb["baseline_summary"])
                slide_meta = fb["slide_meta"]
                per_slide: Dict[str, List[Dict]] = {}
                for arm_k, rows_k in fb["baseline_per_slide"].items():
                    per_slide[arm_k] = [{**row, **meta} for row, meta in zip(rows_k, slide_meta)]
                ladder["morpho_jepa"] = ev_raw["summary"]
                ladder["morpho_jepa_oof"] = ev_oof["summary"]
                per_slide["morpho_jepa"] = ev_raw["per_slide"]
                per_slide["morpho_jepa_oof"] = ev_oof["per_slide"]

                w_path = weights_dir / f"{mode}_fold{fold}_seed{seed}.pt"
                state_f16 = {k: (v.half() if v.is_floating_point() else v) for k, v in model.state_dict().items()}
                torch.save({"mcfg": asdict(mcfg), "state_dict": state_f16, "tau_m": tau_m, "tau_s": tau_s}, w_path)

                rec = {
                    "scorer_version": ZEROSHOT_SCORER_VERSION,
                    "mode": mode,
                    "fold": int(fold),
                    "seed": int(seed),
                    "elapsed_sec": round(time.time() - t0, 2),
                    "tau_macro_oof": tau_m,
                    "tau_spatial_oof": tau_s,
                    "final_epoch": final_ep,
                    "ladder": ladder,
                    "per_slide": per_slide,
                }
                _atomic_write_json(ckpt_path, rec)
                records.append(rec)
                print(
                    f"[done] {mode} fold={fold} seed={seed} ({rec['elapsed_sec']}s) "
                    f"oof G_s={ev_oof['summary']['G_s']:+.4f} L_eq={ev_oof['summary']['L_equal']:+.4f} "
                    f"L_mat={ev_oof['summary']['L_matched']:+.4f} comp_id={ev_oof['summary']['comp_delta_id_res']:+.4f}",
                    flush=True,
                )

    agg = _aggregate_hest(records)
    lines = [
        "# Unified MorphoJEPA — Cross-Study HEST Visium (`hest-381` dev folds 0-2, 18 unseen studies)",
        "",
    ]
    for mode, md in agg["modes"].items():
        lines.append(f"## Mode: `{mode}` ({md['n_runs']} runs, {md['n_studies']} studies, `rankH={md['H_img_eff_rank']:.1f}`)")
        lines.append("")
        lines.append("| Arm | `G_s` ↑ | `G_const_mol` ↑ | `L_matched` ↑ | `L_equal` ↑ | `comp_Δ_id` ↑ | `panel_r` ↑ | `shuf_r` |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
        for arm in ("public_ridge_oof", "p3_mlp", "cgl_linear_oof", "cgl_smooth_oof", "morpho_jepa", "morpho_jepa_oof"):
            if arm in md["arm_means"]:
                m = md["arm_means"][arm]
                lines.append(
                    f"| `{arm}` | {m['G_s']:+.4f} | {m['G_const_mol']:+.4f} | {m['L_matched']:+.4f} | "
                    f"{m['L_equal']:+.4f} | {m['comp_delta_id_res']:+.4f} | {m['panel_r']:+.4f} | {m['shuf_r']:+.4f} |"
                )
        lines.append("")

    if agg["tests"]:
        lines.append("## Head-to-Head Study-Cluster Wilcoxon Tests")
        lines.append("")
        lines.append("| Comparison | Metric | Mean Δ | Study Wins | Wilcoxon p |")
        lines.append("|---|---|---:|---:|---:|")
        for t in agg["tests"]:
            lines.append(
                f"| {t['comparison']} | `{t['metric']}` | {t['mean_delta']:+.4f} | {t['wins']} | {t['p']:.4g} |"
            )
        lines.append("")

    payload = {"summary": agg, "records": records}
    _atomic_write_json(out_dir / "results_unified_hest.json", payload)
    (out_dir / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Unified MorphoJEPA HEST Visium runner")
    parser.add_argument("--mode", choices=["pilot", "dev"], default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cache", type=str, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--steps-per-epoch", type=int, default=None)
    parser.add_argument("--oof-folds", type=int, default=2)
    parser.add_argument("--oof-epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--n-ensemble", type=int, default=None)
    parser.add_argument("--seeds", type=str, default="0,1,2")
    parser.add_argument("--ablations", type=str, default="masked_jepa,supervised_only")
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    args = parser.parse_args(argv)

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    modes = [x.strip() for x in args.ablations.split(",") if x.strip()]

    if args.mode == "pilot":
        slides = make_synthetic_cohort(
            n_studies=6, slides_per_study=2, grid_side=8, img_dim=32, n_genes=16, seed=42
        )
        fold_map = {s.slide_id: int(s.study_id.split("_")[1]) % 3 for s in slides}
        epochs = args.epochs or 4
        steps_per_epoch = args.steps_per_epoch or 12
        oof_epochs = args.oof_epochs or 2
        d_model = args.d_model or 48
        n_ensemble = args.n_ensemble or 4
    else:
        slides, fold_map, _ = load_hest_dev_slides(
            manifest_path=args.manifest,
            cache_override=args.cache,
            allowed_folds=ALLOWED_DEV_FOLDS,
        )
        epochs = args.epochs or 20
        steps_per_epoch = args.steps_per_epoch or 200
        oof_epochs = args.oof_epochs or 10
        d_model = args.d_model or 512
        n_ensemble = args.n_ensemble or 8

    run_unified_hest_benchmark(
        slides=slides,
        fold_map=fold_map,
        out_dir=args.out,
        modes=modes,
        seeds=seeds,
        epochs=epochs,
        steps_per_epoch=steps_per_epoch,
        oof_folds=args.oof_folds,
        oof_epochs=oof_epochs,
        d_model=d_model,
        n_ensemble=n_ensemble,
        device=args.device,
        use_amp=(not args.no_amp),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
