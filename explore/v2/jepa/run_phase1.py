"""Phase 1 runner: 3-fold CV on unsealed HEST Visium folds 0-2 (or synthetic pilot).

Evaluates MultimodalSpatialJEPA across:
- Ablation modes: jepa_sadl, jepa_sigreg_only, supervised_only
- Baselines: public_ridge, smooth_ridge, slidecal_4win, same_slide_oracle
- Metrics: G_s, panel_r, raw_r, shuf_r, delta_id_res, plus collapse telemetry (eff_rank, SADL q/k/S)

Writes atomic per-(mode, fold, seed) JSON checkpoints under `<out>/done/` so Spot
GPU runs (L4 / T4) can resume cleanly if preempted.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np
import torch

try:
    from .eval_bridge import SCORER_VERSION, evaluate_slidecal_ladder, precompute_fold_baselines
    from .hest_loader import ALLOWED_DEV_FOLDS, DEFAULT_MANIFEST, load_hest_dev_slides
    from .model import JEPAConfig, MultimodalSpatialJEPA
    from .train import SlideSample, TrainConfig, make_synthetic_cohort, train_model
except ImportError:
    from eval_bridge import SCORER_VERSION, evaluate_slidecal_ladder, precompute_fold_baselines
    from hest_loader import ALLOWED_DEV_FOLDS, DEFAULT_MANIFEST, load_hest_dev_slides
    from model import JEPAConfig, MultimodalSpatialJEPA
    from train import SlideSample, TrainConfig, make_synthetic_cohort, train_model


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


def _aggregate_records(records: List[Dict]) -> Dict:
    """Average ladder metrics and final collapse telemetry across folds & seeds per mode."""
    by_mode: Dict[str, List[Dict]] = {}
    for rec in records:
        by_mode.setdefault(rec["mode"], []).append(rec)

    summary: Dict[str, Dict] = {}
    for mode, recs in sorted(by_mode.items()):
        arms: Dict[str, Dict[str, List[float]]] = {}
        telem: Dict[str, List[float]] = {}
        for rec in recs:
            for arm, metrics in rec["ladder"].items():
                for mk, mv in metrics.items():
                    arms.setdefault(arm, {}).setdefault(mk, []).append(float(mv))
            for tk, tv in rec["final_epoch"].items():
                telem.setdefault(tk, []).append(float(tv))

        summary[mode] = {
            "n_runs": len(recs),
            "ladder_mean": {
                arm: {mk: float(np.mean(vals)) for mk, vals in mdict.items()}
                for arm, mdict in sorted(arms.items())
            },
            "ladder_std": {
                arm: {mk: float(np.std(vals)) for mk, vals in mdict.items()}
                for arm, mdict in sorted(arms.items())
            },
            "telemetry_mean": {tk: float(np.mean(vals)) for tk, vals in sorted(telem.items())},
        }
    return summary


def _render_markdown(summary: Dict, meta: Dict) -> str:
    lines = [
        "# Phase 1 Multimodal Spatial JEPA Results",
        "",
        f"- **Mode:** `{meta['run_mode']}` | **Device:** `{meta['device']}` | **Slides:** {meta['n_slides']} | **Genes:** {meta['n_genes']}",
        f"- **Folds:** {meta['folds']} (holdout folds 3-4 untouched) | **Seeds:** {meta['seeds']}",
        "",
    ]
    for mode, blk in summary.items():
        t = blk["telemetry_mean"]
        lines.append(f"## Ablation: `{mode}` ({blk['n_runs']} runs)")
        lines.append(
            f"- `H_img_eff_rank`: {t.get('H_img_eff_rank', 0.0):.2f} | "
            f"`H_rna_eff_rank`: {t.get('H_rna_eff_rank', 0.0):.2f} | "
            f"`loss_sadl`: {t.get('loss_sadl', 0.0):.4f} | "
            f"`loss_sigreg`: {t.get('loss_sigreg', 0.0):.4f}"
        )
        lines.append("")
        lines.append("| Arm | G_s | G_const | ΔG_spatial | panel_r | comp_Δ_id | raw_r | shuf_r |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
        for arm in (
            "public_ridge",
            "smooth_ridge",
            "slidecal_4win",
            "jepa_0win",
            "jepa_4win",
            "jepa_4win_own",
            "same_slide_oracle",
        ):
            m = blk["ladder_mean"].get(arm, {})
            if not m:
                continue
            lines.append(
                f"| `{arm}` | {m.get('G_s', 0.0):+.4f} | {m.get('G_const', 0.0):+.4f} | "
                f"{m.get('delta_G_spatial', 0.0):+.4f} | {m.get('panel_r', 0.0):+.4f} | "
                f"{m.get('comp_delta_id_res', 0.0):+.4f} | {m.get('raw_r', 0.0):+.4f} | "
                f"{m.get('shuf_r', 0.0):+.4f} |"
            )
        lines.append("")
    return "\n".join(lines)


def run_phase1(
    slides: List[SlideSample],
    fold_map: Dict[str, int],
    out_dir: Path,
    run_mode: str = "dev",
    modes: Sequence[str] = ("jepa_sadl", "jepa_sigreg_only", "supervised_only"),
    seeds: Sequence[int] = (0, 1, 2),
    epochs: int = 40,
    d_model: int = 256,
    img_layers: int = 4,
    rna_layers: int = 2,
    pred_layers: int = 2,
    n_heads: int = 8,
    k_neighbors: int = 32,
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

    # Precompute (or load cached) fair CV-tuned linear baselines & 4-window SlideCal ONCE per fold.
    win_radius = 300.0 if run_mode == "dev" else 220.0
    fold_baselines: Dict[int, Dict] = {}
    for val_fold in folds:
        tr_f = [s for s in slides if fold_map[s.slide_id] != val_fold]
        va_f = [s for s in slides if fold_map[s.slide_id] == val_fold]
        if tr_f and va_f:
            val_ids = [s.slide_id for s in va_f]
            b_path = base_dir / f"fold{val_fold}.pt"
            loaded = None
            if b_path.is_file():
                try:
                    cand = torch.load(b_path, map_location="cpu", weights_only=False)
                    if (
                        isinstance(cand, dict)
                        and cand.get("scorer_version") == SCORER_VERSION
                        and cand.get("val_slide_ids") == val_ids
                        and float(cand.get("win_radius", -1.0)) == float(win_radius)
                    ):
                        loaded = cand
                except Exception:
                    loaded = None

            t_b = time.time()
            if loaded is not None:
                fold_baselines[val_fold] = loaded
                tag = "[baselines-cache]"
            else:
                fb = precompute_fold_baselines(
                    train_slides=tr_f,
                    test_slides=va_f,
                    window_counts=(4,),
                    window_radius_um=win_radius,
                    guard_um=200.0,
                )
                fb["val_slide_ids"] = val_ids
                fb["win_radius"] = float(win_radius)
                tmp_b = b_path.with_suffix(".pt.tmp")
                torch.save(fb, tmp_b)
                os.replace(tmp_b, b_path)
                fold_baselines[val_fold] = fb
                tag = "[baselines]"

            bs = fold_baselines[val_fold]["baseline_summary"]
            print(
                f"{tag} fold={val_fold} ({time.time() - t_b:.1f}s) "
                f"alpha_pub={fold_baselines[val_fold]['alpha_public']:.0f} | "
                f"pub r={bs['public_ridge']['panel_r']:+.4f} | "
                f"slidecal4 r={bs['slidecal_4win']['panel_r']:+.4f} "
                f"dG={bs['slidecal_4win']['delta_G_spatial']:+.4f} | "
                f"oracle r={bs['same_slide_oracle']['panel_r']:+.4f}",
                flush=True,
            )

    records: List[Dict] = []
    for mode in modes:
        for val_fold in folds:
            train_slides = [s for s in slides if fold_map[s.slide_id] != val_fold]
            val_slides = [s for s in slides if fold_map[s.slide_id] == val_fold]
            if not train_slides or not val_slides:
                continue
            for seed in seeds:
                ckpt_path = done_dir / f"{mode}_fold{val_fold}_seed{seed}.json"
                if ckpt_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    if rec.get("scorer_version") == SCORER_VERSION:
                        records.append(rec)
                        print(f"[resume] {ckpt_path.name}", flush=True)
                        continue
                    print(
                        f"[ignore-legacy] {ckpt_path.name} "
                        f"(got scorer_version={rec.get('scorer_version')!r}, need {SCORER_VERSION!r})",
                        flush=True,
                    )

                t0 = time.time()
                jcfg = JEPAConfig(
                    img_dim=img_dim,
                    n_genes=n_genes,
                    d_model=d_model,
                    d_proj=d_model,
                    img_layers=img_layers,
                    rna_layers=rna_layers,
                    pred_layers=pred_layers,
                    n_heads=n_heads,
                    k_neighbors=min(k_neighbors, min(len(s.x_img) for s in slides)),
                    head_width=max(64, min(256, d_model)),
                    dropout=0.1,
                )
                model = MultimodalSpatialJEPA(jcfg)
                tcfg = TrainConfig(
                    mode=mode,
                    epochs=epochs,
                    lr=lr,
                    weight_decay=0.05,
                    p_zeroshot=0.0,
                    num_windows=(2, 4),
                    cal_loss_weight=0.85,
                    sigreg_slices=256 if run_mode == "dev" else 64,
                    lambda_D=0.05,
                    lambda_S=0.2,
                    use_amp=(use_amp and dev == "cuda"),
                    seed=int(seed),
                    device=dev,
                )
                hist = train_model(model, train_slides, tcfg)
                ladder, per_slide = evaluate_slidecal_ladder(
                    model=model,
                    train_slides=train_slides,
                    test_slides=val_slides,
                    window_counts=(4,),
                    window_radius_um=win_radius,
                    guard_um=200.0,
                    device=dev,
                    baseline_cache=fold_baselines[val_fold],
                    return_per_slide=True,
                )

                # Save compact float16 weights for independent replay/auditing without retraining.
                w_path = weights_dir / f"{mode}_fold{val_fold}_seed{seed}.pt"
                tmp_w = w_path.with_suffix(".pt.tmp")
                state_f16 = {
                    k: (v.detach().cpu().half() if v.is_floating_point() else v.detach().cpu())
                    for k, v in model.state_dict().items()
                }
                torch.save(
                    {
                        "scorer_version": SCORER_VERSION,
                        "mode": mode,
                        "fold": int(val_fold),
                        "seed": int(seed),
                        "jcfg": jcfg.__dict__,
                        "state_dict": state_f16,
                    },
                    tmp_w,
                )
                os.replace(tmp_w, w_path)

                rec = {
                    "scorer_version": SCORER_VERSION,
                    "mode": mode,
                    "fold": int(val_fold),
                    "seed": int(seed),
                    "n_train_slides": len(train_slides),
                    "n_val_slides": len(val_slides),
                    "elapsed_sec": round(time.time() - t0, 2),
                    "final_epoch": hist[-1],
                    "ladder": ladder,
                    "per_slide": per_slide,
                    "weights_file": f"weights/{w_path.name}",
                }
                _atomic_write_json(ckpt_path, rec)
                records.append(rec)
                j4 = ladder.get("jepa_4win", {})
                j4o = ladder.get("jepa_4win_own", {})
                sc4 = ladder.get("slidecal_4win", {})
                print(
                    f"[done] {mode} fold={val_fold} seed={seed} ({rec['elapsed_sec']}s) "
                    f"jepa4 dG={j4.get('delta_G_spatial', 0.0):+.4f} r={j4.get('panel_r', 0.0):+.4f} | "
                    f"jepa4_own dG={j4o.get('delta_G_spatial', 0.0):+.4f} r={j4o.get('panel_r', 0.0):+.4f} | "
                    f"slidecal4 dG={sc4.get('delta_G_spatial', 0.0):+.4f} r={sc4.get('panel_r', 0.0):+.4f}",
                    flush=True,
                )

    meta = {
        "scorer_version": SCORER_VERSION,
        "run_mode": run_mode,
        "device": dev,
        "n_slides": len(slides),
        "n_genes": n_genes,
        "img_dim": img_dim,
        "folds": folds,
        "seeds": list(seeds),
        "modes": list(modes),
        "epochs": epochs,
        "d_model": d_model,
    }
    summary = _aggregate_records(records)
    payload = {"meta": meta, "summary": summary, "records": records}
    _atomic_write_json(out_dir / "results_phase1.json", payload)
    (out_dir / "SUMMARY.md").write_text(_render_markdown(summary, meta), encoding="utf-8")
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 1 Multimodal Spatial JEPA runner")
    parser.add_argument("--mode", choices=["pilot", "dev"], default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cache", type=str, default=None, help="Optional local/GCS cache root")
    parser.add_argument("--max-slides", type=int, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--seeds", type=str, default="0,1,2")
    parser.add_argument(
        "--ablations",
        type=str,
        default="jepa_sadl,jepa_sigreg_only,supervised_only",
    )
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    args = parser.parse_args(argv)

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    modes = [x.strip() for x in args.ablations.split(",") if x.strip()]

    if args.mode == "pilot":
        slides = make_synthetic_cohort(
            n_studies=6, slides_per_study=2, grid_side=10, img_dim=32, n_genes=16, seed=42
        )
        fold_map = {s.slide_id: int(s.study_id.split("_")[1]) % 3 for s in slides}
        epochs = args.epochs or 8
        d_model = args.d_model or 32
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 1, 1, 1, 4, 12
    else:
        slides, fold_map, _ = load_hest_dev_slides(
            manifest_path=args.manifest,
            cache_override=args.cache,
            allowed_folds=ALLOWED_DEV_FOLDS,
            max_slides=args.max_slides,
        )
        epochs = args.epochs or 40
        d_model = args.d_model or 256
        img_layers, rna_layers, pred_layers, n_heads, k_nbrs = 4, 2, 2, 8, 32

    run_phase1(
        slides=slides,
        fold_map=fold_map,
        out_dir=args.out,
        run_mode=args.mode,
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
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
