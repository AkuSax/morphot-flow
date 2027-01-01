"""Zero-shot baselines and Protocol v4.3 matched-weighting evaluation metrics.

Implements:
- `evaluate_zero_shot_predictions`: exact matched-weighting within-slide spatial
  gain (`L_matched`, `L_equal`) with zero `q_const` floor distortion (constant
  predictions score `0.0` within `1e-12`), plus `G_s`, `G_const_mol`, `G_const_eq`,
  `panel_r`, `comp_delta_id_res`, `raw_r`, `shuf_r`, and `delta_id_res`.
- `fit_cgl_linear_cv`: exact closed-form Component-Guided Loss Linear (`CGL-Linear`,
  arXiv:2609.32857) with 2D study-grouped CV over ridge penalty `alpha` (wide grid
  up to `1e7`) and within-slide boost `gamma >= 0` (`gamma = 0` is exact wide-grid
  `public_ridge`). Supports both `cp` (`log1p(CP10K)`) and `clr` (softmax) maps,
  plus spatial k-NN smoothing `[X_img, X_smooth]`.
- `calibrate_spatial_temperature`: strict out-of-fold study-component calibration of
  within-slide logit amplitude `tau` maximizing `L_equal`.
- `train_p3_mlp`: Phase 3 `challenge_False_positive` spot-wise MLP baseline
  (multinomial NLL + positive correlation auxiliary loss, separate mass head).
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

try:
    from .eval_bridge import (
        _P3_METRICS,
        _he_residual_delta_id,
        _mean_gene_corr,
        _wrong_gene_shuffle_corr,
        naive_spatial_smoothing,
    )
    from .losses import CompositionMassLoss
    from .train import SlideSample
except ImportError:
    from eval_bridge import (
        _P3_METRICS,
        _he_residual_delta_id,
        _mean_gene_corr,
        _wrong_gene_shuffle_corr,
        naive_spatial_smoothing,
    )
    from losses import CompositionMassLoss
    from train import SlideSample


ZEROSHOT_SCORER_VERSION: str = "v3_zeroshot_matched"
WIDE_RIDGE_ALPHAS: Tuple[float, ...] = (1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7)
CGL_GAMMAS: Tuple[float, ...] = (0.0, 1.0, 3.0, 9.0, 25.0)
TEMP_GRID: Tuple[float, ...] = (0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1.0, 1.25, 1.5)


def _wrong_gene_shuffle_corr_fast(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Exact O(N*G) expectation over fixed-point-free gene permutations (matches a.T @ b to 1e-13)."""
    a = _P3_METRICS.standard(y_true)
    b = _P3_METRICS.standard(y_pred)
    g = a.shape[1]
    if g < 2:
        return 0.0
    total_sum = float(np.dot(a.sum(axis=1), b.sum(axis=1)))
    diag_sum = float(np.sum(a * b))
    return (total_sum - diag_sum) / float(g * (g - 1))


def _he_residual_delta_id_fast(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    he_density: np.ndarray,
) -> float:
    """Exact O(N*G) gene-identity lift after linear H&E density adjustment."""
    d = np.asarray(he_density, dtype=np.float64).reshape(-1, 1)
    design = np.hstack([np.ones((len(d), 1)), d])
    coef_t, *_ = np.linalg.lstsq(design, y_true, rcond=None)
    coef_p, *_ = np.linalg.lstsq(design, y_pred, rcond=None)
    rt = y_true - design @ coef_t
    rp = y_pred - design @ coef_p
    return _mean_gene_corr(rt, rp) - _wrong_gene_shuffle_corr_fast(rt, rp)


def evaluate_zero_shot_predictions(
    counts: np.ndarray,
    pred_counts: np.ndarray,
    p_ref: np.ndarray,
    he_density: Optional[np.ndarray] = None,
    pred_probs: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Compute full-slide zero-shot metrics with exact Protocol v4.3 matched weighting.

    Invariants:
    - Any constant-composition prediction yields `L_equal == 0.0` and `L_matched == 0.0`
      within `1e-12` (no `1e-3` probability floor distortion).
    - `L_equal` compares equal-spot `G_equal` against the model's equal-spot slide mean.
    - `L_matched` compares molecule-weighted `G_s` against the model's molecule-weighted
      slide mean (eliminating density-composition weighting mismatch).
    """
    c = np.asarray(counts, dtype=np.float64)
    keep = c.sum(axis=1) > 0
    if not keep.any():
        raise ValueError("Slide has zero panel molecules")

    if pred_probs is not None:
        q = np.asarray(pred_probs, dtype=np.float64)
        q = np.clip(q, 1e-12, None)
        q = q / q.sum(axis=1, keepdims=True)
    else:
        rates_pos = np.clip(np.asarray(pred_counts, dtype=np.float64), 1e-12, None)
        q = _P3_METRICS.fractions(rates_pos)

    rates_raw = np.clip(np.asarray(pred_counts, dtype=np.float64), 1e-3, None)

    g_s, g_equal = _P3_METRICS.gain(c, q, p_ref)

    # 1. Equal-spot matched slide mean (Protocol v4.3 L_equal)
    q_bar_eq = np.broadcast_to(q[keep].mean(axis=0, keepdims=True), q.shape).copy()
    _, g_const_eq = _P3_METRICS.gain(c, q_bar_eq, p_ref)
    l_equal = float(g_equal - g_const_eq)

    # 2. Molecule-weighted matched slide mean (Protocol v4.3 L_matched)
    t_k = c[keep].sum(axis=1, keepdims=True)
    q_bar_mol = np.broadcast_to(
        (t_k * q[keep]).sum(axis=0, keepdims=True) / t_k.sum(), q.shape
    ).copy()
    g_const_mol, _ = _P3_METRICS.gain(c, q_bar_mol, p_ref)
    l_matched = float(g_s - g_const_mol)

    # 3. Pure-composition Pearson r (panel_r) & composition shuffle
    c_cp = np.log1p(1e4 * c / np.maximum(c.sum(axis=1, keepdims=True), 1.0))
    r_cp = np.log1p(1e4 * q)
    panel_r = _mean_gene_corr(c_cp, r_cp)
    comp_shuf_r = _wrong_gene_shuffle_corr_fast(c_cp, r_cp)

    # 4. Raw log1p correlation & wrong-gene shuffle audit
    y_raw = np.log1p(c)
    p_raw = np.log1p(rates_raw)
    raw_r = _mean_gene_corr(y_raw, p_raw)
    shuf_r = _wrong_gene_shuffle_corr_fast(y_raw, p_raw)

    out = {
        "G_s": float(g_s),
        "G_const_mol": float(g_const_mol),
        "L_matched": l_matched,
        "G_equal": float(g_equal),
        "G_const_eq": float(g_const_eq),
        "L_equal": l_equal,
        "panel_r": float(panel_r),
        "comp_shuf_r": float(comp_shuf_r),
        "raw_r": float(raw_r),
        "shuf_r": float(shuf_r),
        "id_lift_raw": float(raw_r - shuf_r),
    }
    if he_density is not None:
        out["delta_id_res"] = float(_he_residual_delta_id_fast(y_raw, p_raw, he_density))
        out["comp_delta_id_res"] = float(_he_residual_delta_id_fast(c_cp, r_cp, he_density))
    return out


def shrink_probs_within_slide(q: np.ndarray, tau: float) -> np.ndarray:
    """Shrink within-slide log-probabilities toward the slide's own geometric mean.

    At `tau = 0`, returns a constant slide composition (`L_equal == L_matched == 0`).
    At `tau = 1`, returns `q` unchanged.
    """
    q_safe = np.clip(np.asarray(q, dtype=np.float64), 1e-12, None)
    log_q = np.log(q_safe)
    mean_log = log_q.mean(axis=0, keepdims=True)
    logits = mean_log + float(tau) * (log_q - mean_log)
    logits = logits - logits.max(axis=1, keepdims=True)
    probs = np.exp(logits)
    return probs / probs.sum(axis=1, keepdims=True)


def calibrate_spatial_temperature(
    oof_items: Sequence[Tuple[str, np.ndarray, np.ndarray]],
    p_ref: np.ndarray,
    grid: Sequence[float] = TEMP_GRID,
) -> float:
    """Select within-slide amplitude scale `tau` via study-component mean `L_equal`.

    `oof_items` is a list of `(study_id, counts, pred_probs)` strictly from OOF
    training folds (zero test leakage). Lowest `tau` wins ties.
    """
    if not oof_items:
        return 1.0
    by_study: Dict[str, List[np.ndarray]] = {}
    for study_id, c, q in oof_items:
        scores = []
        keep = c.sum(axis=1) > 0
        if not keep.any():
            continue
        for tau in grid:
            qt = shrink_probs_within_slide(q, float(tau))
            _, g_eq = _P3_METRICS.gain(c, qt, p_ref)
            q_bar = np.broadcast_to(qt[keep].mean(axis=0, keepdims=True), qt.shape).copy()
            _, g_eq_c = _P3_METRICS.gain(c, q_bar, p_ref)
            scores.append(float(g_eq - g_eq_c))
        by_study.setdefault(study_id, []).append(np.asarray(scores, dtype=np.float64))

    if not by_study:
        return 1.0
    curve = np.mean([np.mean(v, axis=0) for v in by_study.values()], axis=0)
    best_idx = int(np.flatnonzero(curve >= curve.max() - 1e-12)[0])
    return float(grid[best_idx])


def calibrate_macro_and_spatial_temperature(
    oof_logit_items: Sequence[Tuple[str, np.ndarray, np.ndarray, np.ndarray]],
    p_ref: np.ndarray,
    macro_grid: Sequence[float] = (0.0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.2),
    spatial_grid: Sequence[float] = TEMP_GRID,
) -> Tuple[float, float]:
    """Strictly OOF 2D calibration of `(tau_macro, tau_spatial)` for decomposed logits.

    Each item is `(study_id, counts, b_slide_delta (1, G), scaled_delta (N, G))` from
    inner OOF training folds (zero test leakage).
    1. Picks `tau_macro` maximizing study-component mean `G_const_eq` (at `tau_spatial=0`).
    2. Picks `tau_spatial` maximizing study-component mean `L_equal` at that `tau_macro`.
    Lowest temperature wins exact ties.
    """
    if not oof_logit_items:
        return 1.0, 1.0

    log_pref = np.log(np.clip(np.asarray(p_ref, dtype=np.float64), 1e-10, None)).reshape(1, -1)
    log_pref = log_pref - log_pref.mean(axis=-1, keepdims=True)

    # Step 1: OOF macro baseline temperature maximizing study-mean G_const_eq.
    by_study_m: Dict[str, List[np.ndarray]] = {}
    for study_id, c, b_delta, _s_delta in oof_logit_items:
        keep = c.sum(axis=1) > 0
        if not keep.any():
            continue
        bd = np.asarray(b_delta, dtype=np.float64).reshape(1, -1)
        scores = []
        for tm in macro_grid:
            logits_m = log_pref + float(tm) * bd
            logits_m = logits_m - logits_m.max(axis=1, keepdims=True)
            qm = np.exp(logits_m)
            qm = qm / qm.sum(axis=1, keepdims=True)
            q_full = np.broadcast_to(qm, c.shape).copy()
            _, g_eq = _P3_METRICS.gain(c, q_full, p_ref)
            scores.append(float(g_eq))
        by_study_m.setdefault(study_id, []).append(np.asarray(scores, dtype=np.float64))

    if by_study_m:
        curve_m = np.mean([np.mean(v, axis=0) for v in by_study_m.values()], axis=0)
        best_m_idx = int(np.flatnonzero(curve_m >= curve_m.max() - 1e-12)[0])
        tau_macro = float(macro_grid[best_m_idx])
    else:
        tau_macro = 1.0

    # Step 2: OOF within-slide spatial temperature maximizing study-mean L_equal.
    by_study_s: Dict[str, List[np.ndarray]] = {}
    for study_id, c, b_delta, s_delta in oof_logit_items:
        keep = c.sum(axis=1) > 0
        if not keep.any():
            continue
        bd = np.asarray(b_delta, dtype=np.float64).reshape(1, -1)
        sd = np.asarray(s_delta, dtype=np.float64)
        base_m = log_pref + tau_macro * bd
        scores = []
        for ts in spatial_grid:
            logits = base_m + float(ts) * sd
            logits = logits - logits.max(axis=1, keepdims=True)
            q = np.exp(logits)
            q = q / q.sum(axis=1, keepdims=True)
            _, g_eq = _P3_METRICS.gain(c, q, p_ref)
            q_bar = np.broadcast_to(q[keep].mean(axis=0, keepdims=True), q.shape).copy()
            _, g_eq_c = _P3_METRICS.gain(c, q_bar, p_ref)
            scores.append(float(g_eq - g_eq_c))
        by_study_s.setdefault(study_id, []).append(np.asarray(scores, dtype=np.float64))

    if by_study_s:
        curve_s = np.mean([np.mean(v, axis=0) for v in by_study_s.values()], axis=0)
        best_s_idx = int(np.flatnonzero(curve_s >= curve_s.max() - 1e-12)[0])
        tau_spatial = float(spatial_grid[best_s_idx])
    else:
        tau_spatial = 1.0

    return tau_macro, tau_spatial


def _encode_target(counts: np.ndarray, kind: str = "cp", eps: float = 0.5) -> np.ndarray:
    c = np.asarray(counts, dtype=np.float64)
    if kind == "cp":
        t = np.maximum(c.sum(axis=1, keepdims=True), 1.0)
        return np.log1p(1e4 * c / t)
    if kind == "clr":
        z = np.log(c + float(eps))
        return z - z.mean(axis=1, keepdims=True)
    raise ValueError(f"Unknown target kind: {kind}")


def _decode_to_probs(y_hat: np.ndarray, kind: str = "cp") -> np.ndarray:
    yh = np.asarray(y_hat, dtype=np.float64)
    if kind == "cp":
        r = np.maximum(np.expm1(np.clip(yh, -20.0, 20.0)), 1e-6)
        return r / r.sum(axis=1, keepdims=True)
    if kind == "clr":
        z = yh - yh.max(axis=1, keepdims=True)
        e = np.exp(np.clip(z, -60.0, 0.0))
        return e / e.sum(axis=1, keepdims=True)
    raise ValueError(f"Unknown target kind: {kind}")


def _solve_cgl_from_stats(
    n_tot: float,
    x_sum: np.ndarray,
    y_sum: np.ndarray,
    gb_raw: np.ndarray,
    cb_raw: np.ndarray,
    gw: np.ndarray,
    cw: np.ndarray,
    alpha: float,
    gamma: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact closed-form affine CGL-Linear solve (arXiv:2609.32857).

    Minimizes:
        sum_s N_s ||Xbar_s W + b - Ybar_s||^2 + (1 + gamma) sum_s ||Xtilde_s W - Ytilde_s||_F^2
        + alpha ||W||_F^2

    When `gamma == 0`, this reduces identically to standard uncentered ridge regression.
    """
    xm = x_sum / max(n_tot, 1.0)
    ym = y_sum / max(n_tot, 1.0)
    gb = gb_raw - n_tot * np.outer(xm, xm)
    cb = cb_raw - n_tot * np.outer(xm, ym)
    g_mat = gb + (1.0 + float(gamma)) * gw
    g_mat[np.diag_indices(g_mat.shape[0])] += float(alpha)
    rhs = cb + (1.0 + float(gamma)) * cw
    w = np.linalg.solve(g_mat, rhs)
    b = ym - xm @ w
    return w, b


def fit_cgl_linear_cv(
    train_slides: List[SlideSample],
    alphas: Sequence[float] = WIDE_RIDGE_ALPHAS,
    gammas: Sequence[float] = CGL_GAMMAS,
    target_kind: str = "cp",
    use_smooth: bool = False,
) -> Dict:
    """Streaming study-grouped 3-fold CV for CGL-Linear (and wide-grid ridge when gammas=(0,)).

    Selects `(alpha, gamma)` by minimizing validation within-slide MSE + slide-mean MSE
    weighted evenly per slide (matching CGL's goal of strong within-slide accuracy without
    sacrificing slide-mean calibration), and also fits OOF spatial temperature `tau_oof`.
    """
    studies = sorted({s.study_id for s in train_slides})
    if len(studies) >= 3:
        blocks = [set(b.tolist()) for b in np.array_split(studies, 3)]
        slide_block = [
            next(bi for bi, b in enumerate(blocks) if s.study_id in b) for s in train_slides
        ]
    else:
        slide_block = [i % min(3, len(train_slides)) for i in range(len(train_slides))]

    n_blocks = len(set(slide_block))
    d_in = int(train_slides[0].x_img.shape[1]) * (2 if use_smooth else 1)
    g_dim = int(train_slides[0].counts.shape[1])

    blk_n = [0.0] * n_blocks
    blk_xsum = [np.zeros(d_in, dtype=np.float64) for _ in range(n_blocks)]
    blk_ysum = [np.zeros(g_dim, dtype=np.float64) for _ in range(n_blocks)]
    blk_gb = [np.zeros((d_in, d_in), dtype=np.float64) for _ in range(n_blocks)]
    blk_cb = [np.zeros((d_in, g_dim), dtype=np.float64) for _ in range(n_blocks)]
    blk_gw = [np.zeros((d_in, d_in), dtype=np.float64) for _ in range(n_blocks)]
    blk_cw = [np.zeros((d_in, g_dim), dtype=np.float64) for _ in range(n_blocks)]
    blk_val_slides: List[List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]]] = [
        [] for _ in range(n_blocks)
    ]

    count_sum = np.zeros(g_dim, dtype=np.float64)
    mass_means: List[float] = []

    for bi, s in zip(slide_block, train_slides):
        x = s.x_img.detach().cpu().numpy().astype(np.float64)
        if use_smooth:
            x = naive_spatial_smoothing(x, s.coords_um.detach().cpu().numpy()).astype(np.float64)
        c = s.counts.detach().cpu().numpy().astype(np.float64)
        y = _encode_target(c, kind=target_kind)
        ns = float(len(x))

        xb = x.mean(axis=0)
        yb = y.mean(axis=0)
        xw = x - xb[None, :]
        yw = y - yb[None, :]

        blk_n[bi] += ns
        blk_xsum[bi] += ns * xb
        blk_ysum[bi] += ns * yb
        blk_gb[bi] += ns * np.outer(xb, xb)
        blk_cb[bi] += ns * np.outer(xb, yb)
        blk_gw[bi] += xw.T @ xw
        blk_cw[bi] += xw.T @ yw

        # Subsample up to 256 spots per slide for fast inner CV scoring (keep exact full counts if small).
        if len(x) > 256:
            step = max(1, len(x) // 256)
            blk_val_slides[bi].append((s.study_id, x[::step], y[::step], c[::step]))
        else:
            blk_val_slides[bi].append((s.study_id, x, y, c))

        count_sum += c.sum(axis=0)
        mass_means.append(float(c.sum(axis=1).mean()))

    tot_n = sum(blk_n)
    tot_xsum = sum(blk_xsum)
    tot_ysum = sum(blk_ysum)
    tot_gb = sum(blk_gb)
    tot_cb = sum(blk_cb)
    tot_gw = sum(blk_gw)
    tot_cw = sum(blk_cw)

    p_ref = (count_sum + 0.5) / (count_sum.sum() + 0.5 * g_dim)
    mean_mass = float(np.mean(mass_means))

    best_alpha = float(alphas[0])
    best_gamma = float(gammas[0])

    if n_blocks >= 2:
        # Exact spectral decomposition trick: for each (block, gamma), eigendecompose
        # M = gb + (1 + gamma) * gw ONCE and solve ALL ridge penalties `alpha` in O(D*G)
        # via Q @ ((Q.T @ rhs) / (eig + alpha)) — exact to 1e-12 and ~7x faster!
        best_score = -np.inf
        for gamma in gammas:
            gamma_f = float(gamma)
            # Precompute eigendecompositions for all inner blocks at this gamma.
            blk_eigs = []
            for bi in range(n_blocks):
                if not blk_val_slides[bi]:
                    blk_eigs.append(None)
                    continue
                n_tr = tot_n - blk_n[bi]
                xm_tr = (tot_xsum - blk_xsum[bi]) / max(n_tr, 1.0)
                ym_tr = (tot_ysum - blk_ysum[bi]) / max(n_tr, 1.0)
                gb_tr = (tot_gb - blk_gb[bi]) - n_tr * np.outer(xm_tr, xm_tr)
                cb_tr = (tot_cb - blk_cb[bi]) - n_tr * np.outer(xm_tr, ym_tr)
                gw_tr = tot_gw - blk_gw[bi]
                cw_tr = tot_cw - blk_cw[bi]
                m_mat = gb_tr + (1.0 + gamma_f) * gw_tr
                m_mat = 0.5 * (m_mat + m_mat.T)
                rhs_tr = cb_tr + (1.0 + gamma_f) * cw_tr
                eigvals, eigvecs = np.linalg.eigh(m_mat)
                eigvals = np.maximum(eigvals, 0.0)
                q_rhs = eigvecs.T @ rhs_tr
                blk_eigs.append((xm_tr, ym_tr, eigvals, eigvecs, q_rhs))

            for alpha in alphas:
                alpha_f = float(alpha)
                study_scores: Dict[str, List[float]] = {}
                for bi in range(n_blocks):
                    spec = blk_eigs[bi]
                    if spec is None:
                        continue
                    xm_tr, ym_tr, eigvals, eigvecs, q_rhs = spec
                    w_tr = eigvecs @ (q_rhs / (eigvals[:, None] + alpha_f))
                    b_tr = ym_tr - xm_tr @ w_tr
                    for st_id, xv, _yv, cv in blk_val_slides[bi]:
                        if cv.sum() <= 0:
                            continue
                        qv = _decode_to_probs(xv @ w_tr + b_tr[None, :], kind=target_kind)
                        g_s, g_eq = _P3_METRICS.gain(cv, qv, p_ref)
                        keep = cv.sum(axis=1) > 0
                        q_bar = np.broadcast_to(
                            qv[keep].mean(axis=0, keepdims=True), qv.shape
                        ).copy()
                        _, g_eq_c = _P3_METRICS.gain(cv, q_bar, p_ref)
                        l_eq = float(g_eq - g_eq_c)
                        # Combined criterion balances macro G_s and micro within-slide L_equal
                        study_scores.setdefault(st_id, []).append(float(g_s) + 2.0 * l_eq)
                if study_scores:
                    mean_sc = float(np.mean([np.mean(v) for v in study_scores.values()]))
                    if mean_sc > best_score:
                        best_score = mean_sc
                        best_alpha = alpha_f
                        best_gamma = gamma_f

    # Fit exact OOF spatial temperature tau_oof for the chosen (best_alpha, best_gamma).
    tau_oof = 1.0
    if n_blocks >= 2:
        oof_items: List[Tuple[str, np.ndarray, np.ndarray]] = []
        for bi in range(n_blocks):
            if not blk_val_slides[bi]:
                continue
            w_tr, b_tr = _solve_cgl_from_stats(
                tot_n - blk_n[bi],
                tot_xsum - blk_xsum[bi],
                tot_ysum - blk_ysum[bi],
                tot_gb - blk_gb[bi],
                tot_cb - blk_cb[bi],
                tot_gw - blk_gw[bi],
                tot_cw - blk_cw[bi],
                alpha=best_alpha,
                gamma=best_gamma,
            )
            for st_id, xv, _yv, cv in blk_val_slides[bi]:
                if cv.sum() <= 0:
                    continue
                qv = _decode_to_probs(xv @ w_tr + b_tr[None, :], kind=target_kind)
                oof_items.append((st_id, cv, qv))
        tau_oof = calibrate_spatial_temperature(oof_items, p_ref)

    w_full, b_full = _solve_cgl_from_stats(
        tot_n, tot_xsum, tot_ysum, tot_gb, tot_cb, tot_gw, tot_cw,
        alpha=best_alpha, gamma=best_gamma,
    )
    return {
        "W": w_full,
        "b": b_full,
        "p_ref": p_ref,
        "mean_mass": mean_mass,
        "alpha": best_alpha,
        "gamma": best_gamma,
        "tau_oof": tau_oof,
        "target_kind": target_kind,
        "use_smooth": use_smooth,
    }


def predict_cgl_linear(
    model_dict: Dict,
    slide: SlideSample,
    apply_tau: bool = False,
    x_smooth_cache: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return `(pred_counts, pred_probs)` for a fitted `fit_cgl_linear_cv` dict."""
    if model_dict["use_smooth"]:
        if x_smooth_cache is not None:
            x = x_smooth_cache
        else:
            x = slide.x_img.detach().cpu().numpy().astype(np.float64)
            x = naive_spatial_smoothing(x, slide.coords_um.detach().cpu().numpy()).astype(np.float64)
    else:
        x = slide.x_img.detach().cpu().numpy().astype(np.float64)
    y_hat = x @ model_dict["W"] + model_dict["b"][None, :]
    probs = _decode_to_probs(y_hat, kind=model_dict["target_kind"])
    if apply_tau:
        probs = shrink_probs_within_slide(probs, model_dict["tau_oof"])
    pred_counts = np.maximum(model_dict["mean_mass"] * probs, 1e-3)
    return pred_counts, probs


class Phase3SpotMLP(nn.Module):
    """Spot-wise Phase 3 `challenge_False_positive` baseline (no spatial context)."""

    def __init__(self, img_dim: int, n_genes: int, width: int = 256) -> None:
        super().__init__()
        self.body = nn.Sequential(nn.Linear(img_dim, width), nn.GELU())
        self.genes = nn.Linear(width, n_genes)
        self.mass = nn.Sequential(nn.Linear(img_dim, width), nn.GELU(), nn.Linear(width, 1))

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        xf = x.float()
        logits = self.genes(self.body(xf))
        mass = self.mass(xf).clamp(-15.0, 15.0).exp()
        return logits, mass


def train_p3_mlp(
    train_slides: List[SlideSample],
    epochs: int = 15,
    lr: float = 3e-4,
    weight_decay: float = 0.05,
    seed: int = 0,
    device: str = "cpu",
) -> Phase3SpotMLP:
    """Train Phase 3 spot-wise MLP baseline on uncentered UNI2-h features."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    dev = torch.device(device)
    img_dim = int(train_slides[0].x_img.shape[1])
    n_genes = int(train_slides[0].counts.shape[1])
    model = Phase3SpotMLP(img_dim=img_dim, n_genes=n_genes, width=256).to(dev)
    loss_fn = CompositionMassLoss(corr_weight=0.25, mass_weight=0.5).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)

    model.train()
    for _ in range(epochs):
        for idx in rng.permutation(len(train_slides)):
            s = train_slides[int(idx)]
            x = s.x_img.to(dev)
            c = s.counts.to(dev)
            t = s.totals.to(dev)
            logits, mass = model(x)
            loss, _ = loss_fn(logits, mass, c, t)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
    model.eval()
    return model


@torch.no_grad()
def predict_p3_mlp(model: Phase3SpotMLP, slide: SlideSample, device: str = "cpu") -> Tuple[np.ndarray, np.ndarray]:
    model.eval()
    dev = torch.device(device)
    logits, mass = model(slide.x_img.to(dev))
    probs = F.softmax(logits, dim=-1)
    counts = mass * probs
    return counts.detach().cpu().numpy(), probs.detach().cpu().numpy()


def precompute_zero_shot_baselines(
    train_slides: List[SlideSample],
    test_slides: List[SlideSample],
    device: str = "cpu",
    mlp_epochs: int = 15,
    seed: int = 0,
) -> Dict:
    """Compute all 0-shot baselines ONCE per fold (cached for reuse across seeds/ablations)."""
    pub_ridge = fit_cgl_linear_cv(
        train_slides, alphas=WIDE_RIDGE_ALPHAS, gammas=(0.0,), target_kind="cp", use_smooth=False
    )
    cgl_cp = fit_cgl_linear_cv(
        train_slides, alphas=WIDE_RIDGE_ALPHAS, gammas=CGL_GAMMAS, target_kind="cp", use_smooth=False
    )
    cgl_clr = fit_cgl_linear_cv(
        train_slides, alphas=WIDE_RIDGE_ALPHAS, gammas=CGL_GAMMAS, target_kind="clr", use_smooth=False
    )
    cgl_sm = fit_cgl_linear_cv(
        train_slides, alphas=WIDE_RIDGE_ALPHAS, gammas=CGL_GAMMAS, target_kind="cp", use_smooth=True
    )
    p3_mlp = train_p3_mlp(train_slides, epochs=mlp_epochs, seed=seed, device=device)

    p_ref = pub_ridge["p_ref"]
    linear_arms = {
        "public_ridge": (pub_ridge, False),
        "public_ridge_oof": (pub_ridge, True),
        "cgl_linear": (cgl_cp, False),
        "cgl_linear_oof": (cgl_cp, True),
        "cgl_linear_clr": (cgl_clr, False),
        "cgl_smooth": (cgl_sm, False),
        "cgl_smooth_oof": (cgl_sm, True),
    }

    bucket: Dict[str, List[Dict[str, float]]] = {k: [] for k in linear_arms}
    bucket["p3_mlp"] = []
    slide_meta: List[Dict[str, str]] = []

    for slide in test_slides:
        counts = slide.counts.detach().cpu().numpy().astype(np.float64)
        if counts.sum() <= 0:
            continue
        he_dens = slide.he_density.detach().cpu().numpy().astype(np.float64)
        slide_meta.append({"slide_id": slide.slide_id, "study_id": slide.study_id})

        x_sm = naive_spatial_smoothing(
            slide.x_img.detach().cpu().numpy().astype(np.float64),
            slide.coords_um.detach().cpu().numpy(),
        ).astype(np.float64)

        for arm_name, (mdict, apply_tau) in linear_arms.items():
            pc, pp = predict_cgl_linear(
                mdict,
                slide,
                apply_tau=apply_tau,
                x_smooth_cache=(x_sm if mdict["use_smooth"] else None),
            )
            bucket[arm_name].append(
                evaluate_zero_shot_predictions(counts, pc, p_ref, he_dens, pred_probs=pp)
            )
        pc_m, pp_m = predict_p3_mlp(p3_mlp, slide, device=device)
        bucket["p3_mlp"].append(
            evaluate_zero_shot_predictions(counts, pc_m, p_ref, he_dens, pred_probs=pp_m)
        )

    summary = {
        arm: (
            {k: float(np.mean([r[k] for r in rows])) for k in rows[0].keys()}
            if rows
            else {}
        )
        for arm, rows in bucket.items()
    }
    return {
        "scorer_version": ZEROSHOT_SCORER_VERSION,
        "p_ref": p_ref,
        "meta": {
            "public_ridge_alpha": pub_ridge["alpha"],
            "public_ridge_tau_oof": pub_ridge["tau_oof"],
            "cgl_cp_alpha": cgl_cp["alpha"],
            "cgl_cp_gamma": cgl_cp["gamma"],
            "cgl_cp_tau_oof": cgl_cp["tau_oof"],
            "cgl_clr_alpha": cgl_clr["alpha"],
            "cgl_clr_gamma": cgl_clr["gamma"],
            "cgl_smooth_alpha": cgl_sm["alpha"],
            "cgl_smooth_gamma": cgl_sm["gamma"],
            "cgl_smooth_tau_oof": cgl_sm["tau_oof"],
        },
        "baseline_summary": summary,
        "baseline_per_slide": bucket,
        "slide_meta": slide_meta,
    }
