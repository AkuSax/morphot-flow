"""Evaluation bridge connecting MultimodalSpatialJEPA (JEPA-Cal) to MorphOT metrics and SlideCal.

Reuses read-only scoring utilities from:
- `explore/v2/phase3_shootout/metrics.py` (`gain`, `fractions`, `reference`, `pearson`)
- `explore/method.py` (`correct`, `pick_scale`, `normalize`, `standardize`)

Includes:
- Exact Phase 4 V2 spatial-specificity diagnostics: `G_s`, `G_const`, `delta_G_spatial = G_s - G_const`
- Pure-composition density-residualized gene identity lift (`comp_delta_id_res`)
- Study-grouped CV-tuned `public_ridge`, `smooth_ridge`, and `same_slide_oracle`
- Fair `SlideCal` (`explore/method.py` with `pick_scale`) across 1, 2, and 4 V-optimal windows
- Full 0 / 1 / 2 / 4 window head-to-head curve for `JEPA-Cal` vs `SlideCal`
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch

try:
    from .losses import normalize_composition_rna
    from .masking import build_knn_graph, select_physical_windows, split_slide_halves
    from .model import MultimodalSpatialJEPA
    from .train import SlideSample
except ImportError:
    from losses import normalize_composition_rna
    from masking import build_knn_graph, select_physical_windows, split_slide_halves
    from model import MultimodalSpatialJEPA
    from train import SlideSample


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_REPO_ROOT = Path(__file__).resolve().parents[3]
_P3_METRICS = _load_module(
    "_morphot_p3_metrics",
    _REPO_ROOT / "explore" / "v2" / "phase3_shootout" / "metrics.py",
)
_SLIDECAL = _load_module(
    "_morphot_slidecal_method",
    _REPO_ROOT / "explore" / "method.py",
)

# Log-spaced ridge and SlideCal grids spanning both 32-d synthetic and 1536-d real UNI2-h.
SCORER_VERSION: str = "v2_no_qconst_floor"
RIDGE_ALPHAS: Tuple[float, ...] = (10.0, 100.0, 1e3, 1e4, 1e5)
SLIDECAL_SCALES: Tuple[float, ...] = (
    0.0, 1e-6, 5e-6, 1.4e-5, 5e-5, 2e-4, 1e-3, 5e-3, 2e-2, 1e-1
)


def naive_spatial_smoothing(
    x_img: np.ndarray,
    coords_um: np.ndarray,
    k: int = 16,
    max_radius_um: float = 500.0,
) -> np.ndarray:
    """Mandatory 3-line spatial baseline: concatenate [X_spot, mean_kNN(X_neighbors)]."""
    graph = build_knn_graph(
        torch.as_tensor(coords_um, dtype=torch.float32),
        k=k,
        max_radius_um=max_radius_um,
    )
    x = np.asarray(x_img, dtype=np.float32)
    idx = graph.knn_idx.numpy()
    valid = graph.knn_valid.numpy().astype(np.float32)
    nbr = x[idx]
    weights = valid / np.maximum(valid.sum(axis=1, keepdims=True), 1.0)
    x_smooth = (nbr * weights[:, :, None]).sum(axis=1)
    return np.concatenate([x, x_smooth], axis=1)


def _mean_gene_corr(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    r = _P3_METRICS.pearson(y_true, y_pred)
    return float(np.mean(r))


def _wrong_gene_shuffle_corr(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Exact expectation over fixed-point-free gene permutations (matches density_decomp)."""
    a = _P3_METRICS.standard(y_true)
    b = _P3_METRICS.standard(y_pred)
    corr_mat = a.T @ b
    g = corr_mat.shape[0]
    if g < 2:
        return 0.0
    return float((corr_mat.sum() - np.trace(corr_mat)) / (g * (g - 1)))


def _he_residual_delta_id(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    he_density: np.ndarray,
) -> float:
    """Gene-identity lift after linear H&E density adjustment (correct minus wrong-gene)."""
    d = np.asarray(he_density, dtype=np.float64).reshape(-1, 1)
    design = np.hstack([np.ones((len(d), 1)), d])
    coef_t, *_ = np.linalg.lstsq(design, y_true, rcond=None)
    coef_p, *_ = np.linalg.lstsq(design, y_pred, rcond=None)
    rt = y_true - design @ coef_t
    rp = y_pred - design @ coef_p
    return _mean_gene_corr(rt, rp) - _wrong_gene_shuffle_corr(rt, rp)


def evaluate_predictions(
    counts: np.ndarray,
    pred_counts: np.ndarray,
    p_ref: np.ndarray,
    he_density: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Compute Phase 3/4 composition metrics (G_s, G_const, delta_G_spatial, panel_r) + audit."""
    c = np.asarray(counts, dtype=np.float64)
    rates = np.clip(np.asarray(pred_counts, dtype=np.float64), 1e-3, None)

    g_s, g_equal = _P3_METRICS.gain(c, rates, p_ref)

    # Spatial specificity diagnostic (PHASE4_PROTOCOL_V2.md §5):
    # Replace each spot's predicted composition with the unweighted slide mean composition.
    # Pass probability matrix q_const directly (no 1e-3 rate floor on probabilities,
    # which would flatten rare genes < 1/G and inflate delta_G_spatial on constant predictions).
    q = _P3_METRICS.fractions(rates)
    q_const = np.broadcast_to(q.mean(axis=0, keepdims=True), q.shape).copy()
    g_const, _ = _P3_METRICS.gain(c, q_const, p_ref)
    delta_g_spatial = float(g_s - g_const)

    # Pure-composition correlation (panel_r) — completely independent of total mass.
    c_cp = np.log1p(1e4 * c / np.maximum(c.sum(axis=1, keepdims=True), 1.0))
    r_cp = np.log1p(1e4 * q)
    panel_r = _mean_gene_corr(c_cp, r_cp)
    comp_shuf_r = _wrong_gene_shuffle_corr(c_cp, r_cp)

    # Raw log1p correlation + wrong-gene shuffle check.
    y_raw = np.log1p(c)
    p_raw = np.log1p(rates)
    raw_r = _mean_gene_corr(y_raw, p_raw)
    shuf_r = _wrong_gene_shuffle_corr(y_raw, p_raw)

    out = {
        "G_s": float(g_s),
        "G_const": float(g_const),
        "delta_G_spatial": delta_g_spatial,
        "G_equal": float(g_equal),
        "panel_r": float(panel_r),
        "comp_shuf_r": float(comp_shuf_r),
        "raw_r": float(raw_r),
        "shuf_r": float(shuf_r),
        "id_lift_raw": float(raw_r - shuf_r),
    }
    if he_density is not None:
        out["delta_id_res"] = float(_he_residual_delta_id(y_raw, p_raw, he_density))
        out["comp_delta_id_res"] = float(_he_residual_delta_id(c_cp, r_cp, he_density))
    return out


def _ridge_solve_fast(x: np.ndarray, y: np.ndarray, alpha: float) -> np.ndarray:
    """Exact primal/dual ridge solve in float64 (instant even when N << D)."""
    n, d = x.shape
    if n < d:
        k_mat = x @ x.T
        k_mat[np.diag_indices(n)] += float(alpha)
        return x.T @ np.linalg.solve(k_mat, y)
    g_mat = x.T @ x
    g_mat[np.diag_indices(d)] += float(alpha)
    return np.linalg.solve(g_mat, x.T @ y)


def _fit_public_ridge_cv(
    train_slides: List[SlideSample],
    alphas: Sequence[float] = RIDGE_ALPHAS,
    use_smooth: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Streaming study-grouped CV for public ridge W0 (<50 MB RAM, properly regularized)."""
    # Group training slides into up to 3 study-disjoint blocks for inner alpha CV.
    studies = sorted({s.study_id for s in train_slides})
    if len(studies) >= 3:
        blocks = [set(b.tolist()) for b in np.array_split(studies, 3)]
        slide_block = [
            next(bi for bi, b in enumerate(blocks) if s.study_id in b) for s in train_slides
        ]
    else:
        slide_block = [i % min(3, len(train_slides)) for i in range(len(train_slides))]

    n_blocks = len(set(slide_block))
    block_grams: List[Optional[np.ndarray]] = [None] * n_blocks
    block_cross: List[Optional[np.ndarray]] = [None] * n_blocks
    block_val_xy: List[List[Tuple[np.ndarray, np.ndarray]]] = [[] for _ in range(n_blocks)]
    count_sum = None
    gene_stds: List[np.ndarray] = []
    mass_means: List[float] = []

    for bi, s in zip(slide_block, train_slides):
        x = s.x_img.detach().cpu().numpy().astype(np.float64)
        if use_smooth:
            x = naive_spatial_smoothing(x, s.coords_um.detach().cpu().numpy()).astype(np.float64)
        x = x - x.mean(axis=0, keepdims=True)
        c = s.counts.detach().cpu().numpy().astype(np.float64)
        y_norm = _SLIDECAL.normalize(c)
        gene_stds.append(y_norm.std(axis=0))
        y = _SLIDECAL.standardize(y_norm)

        if block_grams[bi] is None:
            block_grams[bi] = np.zeros((x.shape[1], x.shape[1]), dtype=np.float64)
            block_cross[bi] = np.zeros((x.shape[1], y.shape[1]), dtype=np.float64)
        block_grams[bi] += x.T @ x
        block_cross[bi] += x.T @ y
        # Subsample up to 256 spots per slide for fast inner CV MSE scoring.
        if len(x) > 256:
            step = max(1, len(x) // 256)
            block_val_xy[bi].append((x[::step], y[::step]))
        else:
            block_val_xy[bi].append((x, y))

        if count_sum is None:
            count_sum = np.zeros((c.shape[1],), dtype=np.float64)
        count_sum += c.sum(axis=0)
        mass_means.append(float(c.sum(axis=1).mean()))

    total_gram = sum(g for g in block_grams if g is not None)
    total_cross = sum(cr for cr in block_cross if cr is not None)
    d = total_gram.shape[0]

    best_alpha = float(alphas[0])
    if n_blocks >= 2:
        best_mse = np.inf
        for alpha in alphas:
            mses = []
            for bi in range(n_blocks):
                if block_grams[bi] is None or not block_val_xy[bi]:
                    continue
                g_tr = (total_gram - block_grams[bi]).copy()
                c_tr = total_cross - block_cross[bi]
                g_tr[np.diag_indices(d)] += float(alpha)
                w_tr = np.linalg.solve(g_tr, c_tr)
                for xv, yv in block_val_xy[bi]:
                    mses.append(float(np.mean((xv @ w_tr - yv) ** 2)))
            mean_mse = float(np.mean(mses))
            if mean_mse < best_mse:
                best_mse = mean_mse
                best_alpha = float(alpha)

    g_full = total_gram.copy()
    g_full[np.diag_indices(d)] += best_alpha
    w0 = np.linalg.solve(g_full, total_cross)
    assert count_sum is not None
    p_ref = (count_sum + 0.5) / (count_sum.sum() + 0.5 * len(count_sum))
    mean_gene_std = np.mean(gene_stds, axis=0)
    mean_mass = float(np.mean(mass_means))
    return w0, p_ref, mean_gene_std, mean_mass, best_alpha


def _fit_same_slide_oracle_cv(
    xa: np.ndarray,
    ya: np.ndarray,
    alphas: Sequence[float] = RIDGE_ALPHAS,
) -> np.ndarray:
    """3-fold CV ridge on the acquisition half so the 100% oracle ceiling is properly tuned."""
    n = len(xa)
    if n < 9:
        return _ridge_solve_fast(xa, ya, alpha=float(alphas[1]))
    folds = np.array_split(np.arange(n), 3)
    best_alpha = float(alphas[0])
    best_mse = np.inf
    for alpha in alphas:
        mses = []
        for fi, val_ix in enumerate(folds):
            tr_ix = np.concatenate([folds[j] for j in range(3) if j != fi])
            w_f = _ridge_solve_fast(xa[tr_ix], ya[tr_ix], alpha=float(alpha))
            mses.append(float(np.mean((xa[val_ix] @ w_f - ya[val_ix]) ** 2)))
        m_val = float(np.mean(mses))
        if m_val < best_mse:
            best_mse = m_val
            best_alpha = float(alpha)
    return _ridge_solve_fast(xa, ya, alpha=best_alpha)


def _scores_to_rates(
    z_pred: np.ndarray,
    p_base: np.ndarray,
    mean_mass: float,
    gene_std: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Invert standardized linear predictions to positive rates without blowing up rare genes."""
    scale = 0.5 if gene_std is None else np.clip(gene_std, 0.0, 2.0)[None, :]
    logits = scale * z_pred + np.log(np.clip(p_base, 1e-6, None))[None, :]
    logits -= logits.max(axis=1, keepdims=True)
    probs = np.exp(logits)
    probs /= probs.sum(axis=1, keepdims=True)
    return np.clip(mean_mass * probs, 1e-3, None)


def _fit_slidecal_fair(
    w0: np.ndarray,
    x_win: np.ndarray,
    counts_win: np.ndarray,
    seed: int = 0,
) -> np.ndarray:
    """Run real SlideCal (`explore/method.py` with CV `pick_scale`, Gamma = I)."""
    n_win, d = x_win.shape
    gamma = np.eye(d, dtype=np.float64)
    c_int = np.rint(np.clip(counts_win, 0.0, None)).astype(np.int64)
    if n_win < 5:
        return _SLIDECAL.correct(w0, x_win, c_int, gamma, scale=_SLIDECAL.SCALE)

    rng = np.random.default_rng(seed)
    perm = rng.permutation(n_win)
    folds = [f for f in np.array_split(perm, min(5, n_win)) if len(f) > 0]
    halves = _SLIDECAL.thin(c_int, seed=seed)
    best_scale = _SLIDECAL.pick_scale(
        w0, x_win, c_int, gamma, folds=folds, scales=SLIDECAL_SCALES, halves=halves, limit=400
    )
    return _SLIDECAL.correct(w0, x_win, c_int, gamma, scale=best_scale, halves=halves, limit=400)


@torch.no_grad()
def predict_slide_jepa(
    model: MultimodalSpatialJEPA,
    slide: SlideSample,
    anchor_idx: Optional[np.ndarray] = None,
    device: str = "cpu",
) -> np.ndarray:
    """Run inference on one slide in 0-window mode (anchor_idx=None) or N-window mode."""
    model.eval()
    dev = torch.device(device)
    x_img = slide.x_img.to(dev)
    coords = slide.coords_um.to(dev)
    n = x_img.shape[0]

    rna_mask = torch.ones(n, dtype=torch.bool, device=dev)
    y_comp = None
    c_anchors = None
    if anchor_idx is not None and len(anchor_idx) > 0:
        a_t = torch.as_tensor(anchor_idx, dtype=torch.long, device=dev)
        rna_mask[a_t] = False
        y_full = torch.zeros_like(slide.counts, device=dev)
        c_a = slide.counts.to(dev)[a_t]
        t_a = slide.totals.to(dev)[a_t]
        y_full[a_t] = normalize_composition_rna(c_a, t_a)
        y_comp = y_full
        c_anchors = c_a

    out = model(
        x_img=x_img,
        coords_um=coords,
        y_comp=y_comp,
        rna_mask=rna_mask,
        compute_targets=False,
        counts_anchors=c_anchors,
    )
    return out["pred_counts"].detach().cpu().numpy()


def precompute_fold_baselines(
    train_slides: List[SlideSample],
    test_slides: List[SlideSample],
    window_counts: Sequence[int] = (1, 2, 4),
    window_radius_um: float = 300.0,
    guard_um: float = 200.0,
) -> Dict:
    """Compute CV-tuned linear baselines & SlideCal windows ONCE per fold (reused across runs)."""
    w0, p_ref, gene_std, mean_mass, alpha_pub = _fit_public_ridge_cv(train_slides, use_smooth=False)
    w0_sm, _, _, _, alpha_sm = _fit_public_ridge_cv(train_slides, use_smooth=True)

    bucket: Dict[str, List[Dict[str, float]]] = {
        "public_ridge": [],
        "smooth_ridge": [],
        "same_slide_oracle": [],
        **{f"slidecal_{nw}win": [] for nw in window_counts},
    }
    slide_specs: List[Dict] = []

    for s_idx, slide in enumerate(test_slides):
        coords = slide.coords_um.detach().cpu().numpy()
        x = slide.x_img.detach().cpu().numpy().astype(np.float64)
        x_sm = naive_spatial_smoothing(x, coords).astype(np.float64)
        counts = slide.counts.detach().cpu().numpy().astype(np.float64)
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)

        acq_idx, test_idx = split_slide_halves(coords, guard_um=guard_um, axis=0)
        if len(acq_idx) < 8 or len(test_idx) < 8:
            continue

        c_test = counts[test_idx]
        d_test = he_dens[test_idx]
        x_c = x - x.mean(axis=0, keepdims=True)
        x_sm_c = x_sm - x_sm.mean(axis=0, keepdims=True)

        # 1. Public Ridge (CV-tuned alpha, 0 windows)
        pred_pub = _scores_to_rates(x_c[test_idx] @ w0, p_ref, mean_mass, gene_std=gene_std)
        bucket["public_ridge"].append(evaluate_predictions(c_test, pred_pub, p_ref, d_test))

        # 2. Naive Spatial Smoothing + Ridge (CV-tuned alpha, 0 windows)
        pred_sm = _scores_to_rates(x_sm_c[test_idx] @ w0_sm, p_ref, mean_mass, gene_std=gene_std)
        bucket["smooth_ridge"].append(evaluate_predictions(c_test, pred_sm, p_ref, d_test))

        # 3. Real SlideCal (pick_scale + V-optimal windows) across 1, 2, 4 windows
        win_map: Dict[int, np.ndarray] = {}
        for nw in window_counts:
            win_idx = select_physical_windows(
                coords_um=coords,
                features=x,
                acq_idx=acq_idx,
                test_idx=test_idx,
                num_windows=int(nw),
                window_radius_um=window_radius_um,
                method="v_optimal",
                seed=s_idx,
            )
            win_map[int(nw)] = win_idx
            w_cal = _fit_slidecal_fair(w0, x[win_idx], counts[win_idx], seed=s_idx)
            p_win = _P3_METRICS.reference(counts[win_idx])
            win_std = _SLIDECAL.normalize(counts[win_idx]).std(axis=0)
            pred_cal = _scores_to_rates(x_c[test_idx] @ w_cal, p_win, mean_mass, gene_std=win_std)
            bucket[f"slidecal_{nw}win"].append(
                evaluate_predictions(c_test, pred_cal, p_ref, d_test)
            )

        # 4. Same-slide Oracle (CV-tuned ridge on full acquisition half, 100% ceiling)
        xa = x_c[acq_idx]
        ya_norm = _SLIDECAL.normalize(counts[acq_idx])
        ya = _SLIDECAL.standardize(ya_norm)
        w_ora = _fit_same_slide_oracle_cv(xa, ya)
        p_acq = _P3_METRICS.reference(counts[acq_idx])
        pred_ora = _scores_to_rates(
            x_c[test_idx] @ w_ora, p_acq, mean_mass, gene_std=ya_norm.std(axis=0)
        )
        bucket["same_slide_oracle"].append(evaluate_predictions(c_test, pred_ora, p_ref, d_test))

        slide_specs.append(
            {
                "slide_idx": s_idx,
                "slide_id": slide.slide_id,
                "study_id": slide.study_id,
                "acq_idx": acq_idx,
                "test_idx": test_idx,
                "win_map": win_map,
            }
        )

    baseline_summary = {
        arm: (
            {k: float(np.mean([r[k] for r in rows])) for k in rows[0].keys()}
            if rows
            else {}
        )
        for arm, rows in bucket.items()
    }
    return {
        "scorer_version": SCORER_VERSION,
        "p_ref": p_ref,
        "alpha_public": alpha_pub,
        "alpha_smooth": alpha_sm,
        "window_counts": list(window_counts),
        "baseline_summary": baseline_summary,
        "baseline_per_slide": bucket,
        "slide_specs": slide_specs,
    }


def evaluate_slidecal_ladder(
    model: MultimodalSpatialJEPA,
    train_slides: List[SlideSample],
    test_slides: List[SlideSample],
    num_windows: int = 4,
    window_counts: Optional[Sequence[int]] = None,
    window_radius_um: float = 250.0,
    guard_um: float = 200.0,
    device: str = "cpu",
    baseline_cache: Optional[Dict] = None,
    return_per_slide: bool = False,
):
    """Head-to-head 4-window benchmark: SlideCal vs JEPA-Cal (same windows & JEPA's own picks)."""
    if window_counts is None:
        window_counts = (int(num_windows),)

    if baseline_cache is None:
        baseline_cache = precompute_fold_baselines(
            train_slides=train_slides,
            test_slides=test_slides,
            window_counts=window_counts,
            window_radius_um=window_radius_um,
            guard_um=guard_um,
        )

    p_ref = baseline_cache["p_ref"]
    win_list = baseline_cache["window_counts"]
    jepa_bucket: Dict[str, List[Dict[str, float]]] = {
        "jepa_0win": [],
        **{f"jepa_{nw}win": [] for nw in win_list},
        **{f"jepa_{nw}win_own": [] for nw in win_list},
    }

    dev = torch.device(device)
    model.eval()
    for spec in baseline_cache["slide_specs"]:
        slide = test_slides[spec["slide_idx"]]
        acq_idx = spec["acq_idx"]
        test_idx = spec["test_idx"]
        coords = slide.coords_um.detach().cpu().numpy()
        counts = slide.counts.detach().cpu().numpy().astype(np.float64)
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)
        c_test = counts[test_idx]
        d_test = he_dens[test_idx]

        # Extract JEPA's H&E-only calibration basis Phi (zero RNA) for JEPA's own greedy picker.
        with torch.no_grad():
            phi = (
                model.extract_cal_basis(slide.x_img.to(dev), slide.coords_um.to(dev))
                .detach()
                .cpu()
                .numpy()
            )

        # 0-window base prior
        jepa_0 = predict_slide_jepa(model, slide, anchor_idx=None, device=device)[test_idx]
        jepa_bucket["jepa_0win"].append(evaluate_predictions(c_test, jepa_0, p_ref, d_test))

        # Calibrated predictions: (a) exact same windows as SlideCal, (b) JEPA's own greedy picks
        for nw in win_list:
            win_same = spec["win_map"][nw]
            jepa_same = predict_slide_jepa(model, slide, anchor_idx=win_same, device=device)[test_idx]
            jepa_bucket[f"jepa_{nw}win"].append(
                evaluate_predictions(c_test, jepa_same, p_ref, d_test)
            )

            win_own = select_physical_windows(
                coords_um=coords,
                features=phi,
                acq_idx=acq_idx,
                test_idx=test_idx,
                num_windows=int(nw),
                window_radius_um=window_radius_um,
                method="v_optimal",
                ridge_reg=0.05,
                seed=spec["slide_idx"],
                scale_invariant=True,
                include_intercept=True,
            )
            jepa_own = predict_slide_jepa(model, slide, anchor_idx=win_own, device=device)[test_idx]
            jepa_bucket[f"jepa_{nw}win_own"].append(
                evaluate_predictions(c_test, jepa_own, p_ref, d_test)
            )

    summary: Dict[str, Dict[str, float]] = dict(baseline_cache["baseline_summary"])
    for arm, rows in jepa_bucket.items():
        summary[arm] = (
            {k: float(np.mean([r[k] for r in rows])) for k in rows[0].keys()}
            if rows
            else {}
        )
    if not return_per_slide:
        return summary

    keep_keys = ("G_s", "G_const", "delta_G_spatial", "panel_r", "comp_delta_id_res", "shuf_r")
    base_ps = baseline_cache.get("baseline_per_slide", {})
    per_slide: List[Dict] = []
    for idx, spec in enumerate(baseline_cache["slide_specs"]):
        slide = test_slides[spec["slide_idx"]]
        arms_row: Dict[str, Dict[str, float]] = {}
        for arm, rows in base_ps.items():
            if idx < len(rows):
                arms_row[arm] = {k: round(float(rows[idx][k]), 6) for k in keep_keys if k in rows[idx]}
        for arm, rows in jepa_bucket.items():
            if idx < len(rows):
                arms_row[arm] = {k: round(float(rows[idx][k]), 6) for k in keep_keys if k in rows[idx]}
        per_slide.append(
            {
                "slide_id": spec.get("slide_id", slide.slide_id),
                "study_id": spec.get("study_id", slide.study_id),
                "arms": arms_row,
            }
        )
    return summary, per_slide
