"""Unified MorphoJEPA Runner for Official STP-Bench (`ncche/xenium` dev + ablations).

Runs the unified `MorphoJEPAModel(readout_type="log1p", has_tiles=True)` on the exact pinned
5-fold `stp-ncche-xenium` dev benchmark (16 slides, 302 genes, frozen `UNI2-h` features) with:
- Smoother cross-slide mini-batching (`batch_size = 128`, `lr = 1.5e-4`, `epochs = 30`, EMA `0.995`)
- Multi-seed mean +/- SD across seeds (`0, 1, 2`) for `full_jepa` vs `supervised_only`
- Clean paper component ablations: `no_spatial`, `single_head`, `no_skip`
- Exact `score.py` per-gene Pearson + density-shuffle (`shuf_r`, `id_lift`) and pure-composition
  (`panel_r`) audit against official upstream `LinearProb`, `Path2Space`, `DeepSpot`, `TRIPLEX`.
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
from torch.nn import functional as F

try:
    from .losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from .stp_bench_jepa import (
        STPSlideSample,
        _atomic_write_json,
        _set_seed,
        evaluate_stp_slide,
        load_stp_ncche_xenium,
        make_synthetic_stp_cohort,
    )
    from .stp_bench_jepa_v4 import (
        STPV4Loss,
        SlidePrecompV4,
        _compute_fold_stats_v4,
        _gather_cross_slide_batch,
        _precompute_slide_context,
        _update_ema,
    )
    from .unified_model import MorphoJEPAConfig, MorphoJEPAModel
except ImportError:
    from losses import SADLLoss, SIGRegLoss, collapse_telemetry
    from stp_bench_jepa import (
        STPSlideSample,
        _atomic_write_json,
        _set_seed,
        evaluate_stp_slide,
        load_stp_ncche_xenium,
        make_synthetic_stp_cohort,
    )
    from stp_bench_jepa_v4 import (
        STPV4Loss,
        SlidePrecompV4,
        _compute_fold_stats_v4,
        _gather_cross_slide_batch,
        _precompute_slide_context,
        _update_ema,
    )
    from unified_model import MorphoJEPAConfig, MorphoJEPAModel


# Exact ablation registry: maps arm name -> (use_jepa, use_spatial_context, n_ensemble_override, use_linear_skip)
STP_ABLATION_SPECS: Dict[str, Tuple[bool, bool, Optional[int], bool]] = {
    "full_jepa": (True, True, None, True),
    "supervised_only": (False, True, None, True),
    "no_spatial": (True, False, None, True),
    "single_head": (True, True, 1, True),
    "no_skip": (True, True, None, False),
}


@dataclass
class UnifiedSTPTrainConfig:
    arm: str = "full_jepa"
    use_jepa: bool = True
    epochs: int = 30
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


@torch.no_grad()
def predict_unified_stp_slide(
    model: MorphoJEPAModel,
    slide: SlidePrecompV4,
    device: str = "cpu",
    chunk_size: int = 512,
) -> np.ndarray:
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
            d_cues_raw=slide.d_cues[start:end].to(dev),
            x_knn8=slide.x_knn8[start:end].to(dev),
            x_knn32=slide.x_knn32[start:end].to(dev),
            x_slide_mean=sm.expand(c, -1),
            x_slide_std=ss.expand(c, -1),
            x_target=slide.x_target[start:end].to(dev),
            x_neighbor=slide.x_neighbor[start:end].to(dev),
            mask_tb=slide.mask_tb[start:end].to(dev),
            compute_targets=False,
        )
        preds.append(out["pred"].detach().cpu().numpy().astype(np.float64))
    return np.concatenate(preds, axis=0)


def train_and_select_unified_stp_fold(
    model: MorphoJEPAModel,
    train_slides: List[SlidePrecompV4],
    val_slides: List[SlidePrecompV4],
    hmhvg_idx: np.ndarray,
    cfg: UnifiedSTPTrainConfig,
) -> Tuple[Dict[str, torch.Tensor], Dict]:
    _set_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)
    dev = torch.device(cfg.device)
    model.to(dev)

    model.set_fold_stats(*_compute_fold_stats_v4(train_slides))

    ema_model = copy.deepcopy(model).to(dev)
    ema_model.eval()
    for p in ema_model.parameters():
        p.requires_grad_(False)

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
        w_mse=cfg.w_mse,
        w_ens=cfg.w_ens,
        w_corr=cfg.w_corr,
        w_lin=(cfg.w_lin if model.cfg.use_linear_skip else 0.0),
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
    use_jepa = bool(cfg.use_jepa)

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
                continue
            sel = perm[start:end]
            batch = _gather_cross_slide_batch(
                train_slides, all_slide_ids[sel], all_spot_ids[sel], dev, include_targets=True
            )
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(
                    x_global=batch["x_global"],
                    d_cues_raw=batch["d_cues"],
                    x_knn8=batch["x_knn8"],
                    x_knn32=batch["x_knn32"],
                    x_slide_mean=batch["x_slide_mean"],
                    x_slide_std=batch["x_slide_std"],
                    x_target=batch["x_target"],
                    x_neighbor=batch["x_neighbor"],
                    mask_tb=batch["mask_tb"],
                    y_target=(batch["y_log1p"] if use_jepa else None),
                    y_knn16=(batch["y_knn16"] if use_jepa else None),
                    compute_targets=use_jepa,
                )

            loss, stats = loss_fn(out["pred"], out["head_preds"], out["pred_lin"], batch["y_log1p"])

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

        for is_ema, cand_m in ((False, model), (True, ema_model)):
            val_r_list, val_hm_list, val_gene_rows = [], [], []
            for vs in val_slides:
                pred_v = predict_unified_stp_slide(cand_m, vs, device=cfg.device)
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
        if (epoch + 1) == 1 or (epoch + 1) % 10 == 0 or (epoch + 1) == cfg.epochs:
            print(
                f"  [epoch {epoch + 1:02d}/{cfg.epochs}] arm={cfg.arm} "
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


def run_unified_stp_suite(
    slides: Dict[str, STPSlideSample],
    rows: List[Dict[str, str]],
    total_genes: List[str],
    hmhvg_idx: np.ndarray,
    out_dir: Path,
    arm_seeds: Sequence[Tuple[str, Sequence[int]]] = (
        ("full_jepa", (0, 1, 2)),
        ("supervised_only", (0, 1, 2)),
        ("no_spatial", (0,)),
        ("single_head", (0,)),
        ("no_skip", (0,)),
    ),
    epochs: int = 30,
    batch_size: int = 256,
    lr: float = 3e-4,
    d_model: int = 512,
    n_heads: int = 8,
    n_ensemble: int = 8,
    device: str = "auto",
    use_amp: bool = True,
    upstream_models_dir: Optional[Path] = None,
) -> Dict:
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"

    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    pred_dir = out_dir / "preds"
    weights_dir = out_dir / "weights"
    done_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)
    weights_dir.mkdir(parents=True, exist_ok=True)

    print("[unified-stp] Precomputing self-excluded multi-scale contexts per slide...", flush=True)
    t_pre = time.time()
    pre_slides: Dict[str, SlidePrecompV4] = {sid: _precompute_slide_context(s) for sid, s in slides.items()}
    print(f"[unified-stp] Precomputed {len(pre_slides)} slides in {time.time() - t_pre:.1f}s", flush=True)

    fold_cols = sorted(k for k in rows[0].keys() if k.startswith("fold_"))
    folds = [int(c.split("_")[1]) for c in fold_cols]
    sample0 = next(iter(pre_slides.values()))
    img_dim = int(sample0.x_global.shape[1])
    n_genes = len(total_genes)

    per_seed_summaries: Dict[str, Dict] = {}
    arm_aggregates: Dict[str, Dict] = {}

    for arm, seeds in arm_seeds:
        if arm not in STP_ABLATION_SPECS:
            raise ValueError(f"Unknown STP ablation arm: {arm}")
        use_jepa, use_spatial, ens_ovr, use_skip = STP_ABLATION_SPECS[arm]
        eff_ens = int(ens_ovr) if ens_ovr is not None else int(n_ensemble)

        seed_blks: List[Dict] = []
        for seed in seeds:
            tag = f"{arm}_seed{seed}"
            fold_records: List[Dict] = []
            test_gene_corrs: List[np.ndarray] = []

            for fold in folds:
                ckpt_path = done_dir / f"{arm}_fold{fold}_seed{seed}.json"
                r_path = pred_dir / f"{arm}_fold{fold}_seed{seed}_test_r.npy"
                if ckpt_path.is_file() and r_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    r_arr = np.load(r_path)
                    fold_records.append(rec)
                    for row_r in r_arr:
                        test_gene_corrs.append(row_r)
                    print(
                        f"[resume] {ckpt_path.name} hm200={rec['test']['hmhvg_200']:.4f} "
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
                mcfg = MorphoJEPAConfig(
                    img_dim=img_dim,
                    n_genes=n_genes,
                    d_model=d_model,
                    d_proj=d_model,
                    n_heads=n_heads,
                    has_tiles=True,
                    n_ensemble=eff_ens,
                    ens_hidden=d_model,
                    readout_type="log1p",
                    use_spatial_context=use_spatial,
                    use_linear_skip=use_skip,
                )
                model = MorphoJEPAModel(mcfg)
                tcfg = UnifiedSTPTrainConfig(
                    arm=arm,
                    use_jepa=use_jepa,
                    epochs=epochs,
                    batch_size=batch_size,
                    lr=lr,
                    sigreg_slices=256 if img_dim >= 256 else 64,
                    use_amp=(use_amp and device == "cuda"),
                    seed=int(seed),
                    device=device,
                )
                best_state, tr_meta = train_and_select_unified_stp_fold(
                    model, tr_slides, va_slides, hmhvg_idx, tcfg
                )

                test_slides_out: Dict[str, Dict[str, float]] = {}
                fold_r_rows: List[np.ndarray] = []
                for ts in te_slides:
                    pred_t = predict_unified_stp_slide(model, ts, device=device)
                    r_g, mt = evaluate_stp_slide(pred_t, ts.counts.numpy(), hmhvg_idx)
                    test_slides_out[ts.sample_id] = mt
                    fold_r_rows.append(r_g)
                    test_gene_corrs.append(r_g)
                    np.save(
                        pred_dir / f"{arm}_fold{fold}_seed{seed}_{ts.sample_id}.npy",
                        pred_t.astype(np.float16),
                    )

                val_slides_out: Dict[str, Dict[str, float]] = {}
                for vs in va_slides:
                    pred_v = predict_unified_stp_slide(model, vs, device=device)
                    _, mv = evaluate_stp_slide(pred_v, vs.counts.numpy(), hmhvg_idx)
                    val_slides_out[vs.sample_id] = mv

                np.save(r_path, np.stack(fold_r_rows, axis=0))
                w_path = weights_dir / f"{arm}_fold{fold}_seed{seed}.pt"
                state_f16 = {k: (v.half() if v.is_floating_point() else v) for k, v in best_state.items()}
                torch.save({"mcfg": asdict(mcfg), "state_dict": state_f16, **tr_meta}, w_path)

                def _avg_slide_dict(d: Dict[str, Dict[str, float]]) -> Dict[str, float]:
                    ks = list(next(iter(d.values())).keys())
                    return {k: float(np.mean([v[k] for v in d.values()])) for k in ks}

                rec = {
                    "arm": arm,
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
                    f"[done] {arm} fold={fold} seed={seed} ({rec['elapsed_sec']}s, ep={rec['selected_epoch']}"
                    f"{'E' if rec['selected_ema'] else 'R'}) "
                    f"hm200={rec['test']['hmhvg_200']:.4f} all302={rec['test']['all_302']:.4f} "
                    f"panel={rec['test']['panel_r']:.4f} shuf={rec['test']['shuf_r']:.4f} "
                    f"id={rec['test']['id_lift_raw']:.4f}",
                    flush=True,
                )

            per_gene = np.nanmean(np.stack(test_gene_corrs, axis=0), axis=0)
            blk = {
                "arm": arm,
                "seed": int(seed),
                "genewise_302_median": float(np.nanmedian(per_gene)),
                "genewise_302_count_ge_0.7": int((per_gene >= 0.7).sum()),
                "test_hmhvg_200_mean": float(np.mean([r["test"]["hmhvg_200"] for r in fold_records])),
                "test_all_302_mean": float(np.mean([r["test"]["all_302"] for r in fold_records])),
                "test_panel_r_mean": float(np.mean([r["test"]["panel_r"] for r in fold_records])),
                "test_shuf_r_mean": float(np.mean([r["test"]["shuf_r"] for r in fold_records])),
                "test_id_lift_mean": float(np.mean([r["test"]["id_lift_raw"] for r in fold_records])),
                "test_comp_id_lift_mean": float(np.mean([r["test"]["comp_id_lift"] for r in fold_records])),
                "H_img_eff_rank_mean": float(
                    np.mean([r.get("telemetry", {}).get("H_img_eff_rank", 0.0) for r in fold_records])
                ),
                "folds": fold_records,
            }
            per_seed_summaries[tag] = blk
            seed_blks.append(blk)

        # Aggregate across seeds (mean +/- SD)
        agg_metrics = [
            "genewise_302_median",
            "genewise_302_count_ge_0.7",
            "test_hmhvg_200_mean",
            "test_all_302_mean",
            "test_panel_r_mean",
            "test_shuf_r_mean",
            "test_id_lift_mean",
            "test_comp_id_lift_mean",
            "H_img_eff_rank_mean",
        ]
        arm_agg: Dict[str, object] = {"n_seeds": len(seed_blks), "seeds": list(seeds)}
        for mk in agg_metrics:
            vals = [float(b[mk]) for b in seed_blks]
            arm_agg[mk] = float(np.mean(vals))
            arm_agg[mk + "_sd"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
        arm_aggregates[arm] = arm_agg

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
        "# Unified MorphoJEPA — Official STP-Bench Lung (`ncche/xenium`, 16 dev slides, 302 genes, 5 folds)",
        "",
        "| Model | Seeds | `median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `all_302` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ | `rankH` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, blk in upstream_audit.items():
        lines.append(
            f"| `{name}` *(official)* | 1 | {blk['genewise_302_median']:.4f} | "
            f"{blk['genewise_302_count_ge_0.7']} | {blk['test_hmhvg_200_mean']:.4f} | "
            f"{blk['test_all_302_mean']:.4f} | {blk['test_panel_r_mean']:.4f} | "
            f"{blk['test_shuf_r_mean']:.4f} | {blk['test_id_lift_mean']:.4f} | — |"
        )
    for arm, blk in arm_aggregates.items():
        n_s = int(blk["n_seeds"])
        def _fmt(key: str, dec: int = 4) -> str:
            m = float(blk[key])
            sd = float(blk[key + "_sd"])
            return f"{m:.{dec}f} ± {sd:.{dec}f}" if n_s > 1 else f"{m:.{dec}f}"
        lines.append(
            f"| **`MorphoJEPA ({arm})`** | {n_s} | {_fmt('genewise_302_median')} | "
            f"{_fmt('genewise_302_count_ge_0.7', 1)} | {_fmt('test_hmhvg_200_mean')} | "
            f"{_fmt('test_all_302_mean')} | {_fmt('test_panel_r_mean')} | "
            f"{_fmt('test_shuf_r_mean')} | {_fmt('test_id_lift_mean')} | {float(blk['H_img_eff_rank_mean']):.1f} |"
        )
    lines.append("")

    payload = {
        "arm_aggregates": arm_aggregates,
        "per_seed": per_seed_summaries,
        "upstream_official": upstream_audit,
    }
    _atomic_write_json(out_dir / "results_unified_stp.json", payload)
    (out_dir / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    return payload


def _parse_arm_seeds(spec: str) -> List[Tuple[str, List[int]]]:
    """Parse e.g. 'full_jepa:0,1,2;supervised_only:0,1,2;no_spatial:0;single_head:0;no_skip:0'."""
    out: List[Tuple[str, List[int]]] = []
    for chunk in spec.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        arm, s_str = chunk.split(":")
        seeds = [int(x) for x in s_str.split(",") if x.strip()]
        out.append((arm.strip(), seeds))
    return out


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Unified MorphoJEPA STP-Bench runner + ablations")
    parser.add_argument("--mode", choices=["pilot", "ncche_xenium"], default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=Path("/data/stp_data"))
    parser.add_argument("--meta-dir", type=Path, default=Path("/data/stp_meta"))
    parser.add_argument("--upstream-models-dir", type=Path, default=None)
    parser.add_argument(
        "--arm-seeds",
        type=str,
        default="full_jepa:0,1,2;supervised_only:0,1,2;no_spatial:0;single_head:0;no_skip:0",
    )
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=None)
    parser.add_argument("--lr", type=float, default=3e-4)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--n-ensemble", type=int, default=None)
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    args = parser.parse_args(argv)

    arm_seeds = _parse_arm_seeds(args.arm_seeds)
    if args.mode == "pilot":
        slides, rows, total_genes, hmhvg_idx = make_synthetic_stp_cohort()
        epochs = args.epochs or 8
        batch_size = args.batch_size or 64
        d_model = args.d_model or 48
        n_heads = 4
        n_ensemble = args.n_ensemble or 4
    else:
        slides, rows, total_genes, hmhvg_idx = load_stp_ncche_xenium(
            data_dir=args.data_dir, meta_dir=args.meta_dir, verify_official_hashes=True
        )
        epochs = args.epochs or 30
        batch_size = args.batch_size or 256
        d_model = args.d_model or 512
        n_heads = 8
        n_ensemble = args.n_ensemble or 8

    run_unified_stp_suite(
        slides=slides,
        rows=rows,
        total_genes=total_genes,
        hmhvg_idx=hmhvg_idx,
        out_dir=args.out,
        arm_seeds=arm_seeds,
        epochs=epochs,
        batch_size=batch_size,
        lr=args.lr,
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
