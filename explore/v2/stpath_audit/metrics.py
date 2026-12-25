"""Pure NumPy/SciPy scoring metrics for Phase 2 Stream 2B (STPath + 4-Encoder Audit).

Includes:
- Vectorized Pearson r (NaN-safe, strict constant detection)
- Linear & 4-df natural cubic spline exact decomposition r = r_shared + r_residual
- Exact expectation over unrestricted and expression-matched wrong-gene derangements (Delta_id, Delta_id,res)
- Full-assay CP100/CP10K and panel-fraction CP10K
- Astra's conditional composition gain G_s (nats/panel molecule) with constant-composition & shuffled controls
- Yield-swap 2x2 factorial transform
- S(t) diagnostic wrapper (delegates to frozen allocation_audit/allocation.py read-only)
"""
import hashlib
import sys
from pathlib import Path

import numpy as np

TOL = 1e-12
PRIMARY_FLOOR = 1e-3
RETENTION_MIN_DENOM = 0.02


def stable_seed(*parts):
    """Deterministic SHA-256 derived integer seed (immune to PYTHONHASHSEED)."""
    key = "|".join(str(p) for p in parts).encode("utf-8")
    return int.from_bytes(hashlib.sha256(key).digest()[:8], "little")


def ratio_retention_summary(raw_vals, shuf_vals, weights=None, min_denom=RETENTION_MIN_DENOM):
    """Exact ratio-of-means wrong-gene retention: 100 * mean(shuf_r) / mean(raw_r).

    Uses identical paired finite mask for both means. Suppresses pct (None) when mean(raw_r) <= min_denom.
    """
    r = np.asarray(raw_vals, np.float64)
    s = np.asarray(shuf_vals, np.float64)
    ok = np.isfinite(r) & np.isfinite(s)
    if not ok.any():
        return {"raw_mean": float("nan"), "shuf_mean": float("nan"), "diff": float("nan"), "ret_pct": None, "n_paired": 0, "suppressed": True}
    if weights is None:
        rm = float(np.mean(r[ok]))
        sm = float(np.mean(s[ok]))
    else:
        w = np.asarray(weights, np.float64)[ok]
        ws = float(np.sum(w))
        if ws <= 0:
            return {"raw_mean": float("nan"), "shuf_mean": float("nan"), "diff": float("nan"), "ret_pct": None, "n_paired": 0, "suppressed": True}
        rm = float(np.sum(w * r[ok]) / ws)
        sm = float(np.sum(w * s[ok]) / ws)
    suppressed = bool(rm <= min_denom)
    return {
        "raw_mean": rm,
        "shuf_mean": sm,
        "diff": float(rm - sm),
        "ret_pct": None if suppressed else float(100.0 * sm / rm),
        "n_paired": int(ok.sum()),
        "suppressed": suppressed,
    }


def marginal_bias_diagnostics(P, Y_raw, R_pos=None, floor=PRIMARY_FLOOR):
    """Floor-frequency and marginal-bias diagnostics on log1p scale."""
    P = np.asarray(P, np.float64)
    Y = np.asarray(Y_raw, np.float64)
    valid = np.isfinite(P) & np.isfinite(Y)
    if not valid.any():
        return {
            "frac_at_floor_1e3": float("nan"),
            "mean_pred_log1p": float("nan"),
            "mean_true_log1p": float("nan"),
            "gene_mean_corr": float("nan"),
        }
    if R_pos is None:
        R_pos = rates_from_log1p(np.where(valid, P, 0.0), floor=floor)
    else:
        R_pos = np.asarray(R_pos, np.float64)
    frac_floor = float(np.mean(R_pos[valid] <= floor + 1e-15))
    with np.errstate(invalid="ignore"):
        mp = np.nanmean(np.where(valid, P, np.nan), axis=0)
        my = np.nanmean(np.where(valid, Y, np.nan), axis=0)
    gok = np.isfinite(mp) & np.isfinite(my)
    gmc = float(pearson(mp[gok], my[gok])[0]) if gok.sum() >= 2 else float("nan")
    return {
        "frac_at_floor_1e3": frac_floor,
        "mean_pred_log1p": float(np.mean(P[valid])),
        "mean_true_log1p": float(np.mean(Y[valid])),
        "gene_mean_corr": gmc,
    }

_HERE = Path(__file__).resolve().parent
_ALLOC_DIR = _HERE.parent / "allocation_audit"
if (_HERE / "allocation.py").exists():
    if str(_HERE) not in sys.path:
        sys.path.insert(0, str(_HERE))
elif str(_ALLOC_DIR) not in sys.path:
    sys.path.insert(0, str(_ALLOC_DIR))
import allocation as ALLOC  # noqa: E402


def is_const(x, axis=0):
    x = np.asarray(x, np.float64)
    sd = x.std(axis=axis)
    scale = np.maximum(1.0, np.abs(x).max(axis=axis))
    return (sd <= TOL * scale) | ~np.isfinite(sd)


def pearson(p, y):
    p = np.asarray(p, np.float64)
    y = np.asarray(y, np.float64)
    if p.ndim == 1:
        p = p[:, None]
    if y.ndim == 1:
        y = y[:, None]
    pc = p - p.mean(0, keepdims=True)
    yc = y - y.mean(0, keepdims=True)
    den = np.sqrt((pc * pc).sum(0) * (yc * yc).sum(0))
    out = (pc * yc).sum(0) / np.where(den > 0, den, 1.0)
    bad = is_const(p) | is_const(y)
    out[bad] = np.nan
    return out


def natural_spline_columns(x, interior_q=(0.25, 0.50, 0.75)):
    x = np.asarray(x, np.float64)
    kn = np.unique(np.r_[x.min(), np.quantile(x, interior_q), x.max()])
    K = len(kn)
    if K < 3:
        return x[:, None]
    d = lambda k: (np.maximum(x - kn[k], 0.0) ** 3 - np.maximum(x - kn[-1], 0.0) ** 3) / (kn[-1] - kn[k])
    cols = [x] + [d(k) - d(K - 2) for k in range(K - 2)]
    return np.column_stack(cols)


def projector_basis(covariates, smoother="spline"):
    """Orthonormal basis Q (n x k) containing the constant vector."""
    C = np.asarray(covariates, np.float64)
    if C.ndim == 1:
        C = C[:, None]
    if smoother == "linear":
        A = np.column_stack([np.ones(len(C)), C])
    elif smoother == "spline":
        A = np.column_stack([np.ones(len(C))] + [natural_spline_columns(C[:, j]) for j in range(C.shape[1])])
    else:
        raise ValueError(f"Unknown smoother: {smoother}")
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    return U[:, s > s[0] * 1e-10]


def decompose(P, Y, Q):
    """Exact orthogonal decomposition r = r_shared + r_residual on original norms."""
    P = np.asarray(P, np.float64)
    Y = np.asarray(Y, np.float64)
    if P.ndim == 1:
        P, Y = P[:, None], Y[:, None]
    pc = P - P.mean(0, keepdims=True)
    yc = Y - Y.mean(0, keepdims=True)
    den = np.sqrt((pc * pc).sum(0) * (yc * yc).sum(0))
    den1 = np.where(den > 0, den, 1.0)
    Ph = Q @ (Q.T @ P)
    Yh = Q @ (Q.T @ Y)
    Pp = P - Ph
    Yp = Y - Yh
    sh = ((Ph - Ph.mean(0, keepdims=True)) * (Yh - Yh.mean(0, keepdims=True))).sum(0)
    rs = (Pp * Yp).sum(0)
    bad = is_const(P) | is_const(Y)
    npp = np.sqrt((Pp * Pp).sum(0))
    nyp = np.sqrt((Yp * Yp).sum(0))
    partial = np.where((npp > TOL) & (nyp > TOL), rs / np.where(npp * nyp > 0, npp * nyp, 1.0), np.nan)
    out = {
        "r": (pc * yc).sum(0) / den1,
        "shared": sh / den1,
        "residual": rs / den1,
        "partial": partial,
    }
    for k in out:
        out[k] = np.where(bad, np.nan, out[k])
    return out


def cross_scores(P, Y, Q):
    """R[g', g] = corr(P_g', Y_g) and R_res[g', g] on original norms."""
    P = np.asarray(P, np.float64)
    Y = np.asarray(Y, np.float64)
    pc = P - P.mean(0, keepdims=True)
    yc = Y - Y.mean(0, keepdims=True)
    npc = np.sqrt((pc * pc).sum(0))
    nyc = np.sqrt((yc * yc).sum(0))
    Pp = P - Q @ (Q.T @ P)
    Yp = Y - Q @ (Q.T @ Y)
    den = np.outer(npc, nyc)
    den = np.where(den > 0, den, np.nan)
    return (pc.T @ yc) / den, (Pp.T @ Yp) / den


def shuffle_expectation(R, ok, strata=None):
    """Exact E over uniform derangements within each stratum."""
    G = R.shape[0]
    E = np.full(G, np.nan)
    idx = np.flatnonzero(ok)
    if strata is None:
        groups = [idx]
    else:
        st = np.asarray(strata, dtype=object)
        groups = [idx[st[idx] == v] for v in sorted({s for s in st[idx]}, key=str)]
    for gi in groups:
        if len(gi) < 2:
            continue
        sub = R[np.ix_(gi, gi)].copy()
        np.fill_diagonal(sub, np.nan)
        E[gi] = np.nanmean(sub, axis=0)
    return E


def merge_small_groups(labels, ok, min_size=2):
    lab = np.array(labels, dtype=object)
    out = lab.copy()
    vals = sorted({l for l, o in zip(lab, ok) if o}, key=str)
    for v in vals:
        n = sum(1 for l, o in zip(out, ok) if o and l == v)
        if n < min_size:
            alive = sorted({l for l, o in zip(out, ok) if o and l != v}, key=str)
            if alive:
                nxt = next((a for a in alive if str(a) > str(v)), alive[-1])
                out[out == v] = nxt
    return out


def rates_from_log1p(pred, floor=PRIMARY_FLOOR):
    """Convert log1p prediction -> strictly positive finite rate matrix."""
    return ALLOC.rates_from_log1p(pred, floor=floor)


def composition_from_rates(rates):
    """Row-normalize positive rates to probability simplex over panel genes."""
    R = np.asarray(rates, np.float64)
    if (R <= 0).any() or not np.isfinite(R).all():
        raise ValueError("rates must be strictly positive and finite")
    tot = R.sum(axis=1, keepdims=True)
    return R / tot


def smoothed_reference_composition(counts_ref, alpha=0.5):
    """Smoothed pooled reference composition p_g > 0, sum_g p_g = 1."""
    c = np.asarray(counts_ref, np.float64)
    if c.ndim == 2:
        gsum = c.sum(axis=0)
    elif c.ndim == 1:
        gsum = c
    else:
        raise ValueError("counts_ref must be 1D or 2D")
    gsum = np.maximum(gsum, 0.0)
    p = (gsum + alpha) / (gsum.sum() + alpha * len(gsum))
    return p


def conditional_composition_gain(counts, q_pred, p_ref, eps=1e-15):
    """Astra's conditional composition gain G_s (nats / panel molecule).

    G_s = sum_{i,g} C_{i,g} log(q_{i,g} / p_ref_g) / sum_{i,g} C_{i,g}

    Invariants:
    - Exact scale invariance: scaling any spot's rate vector R_{i,:} by a_i > 0 leaves G_s identical.
    - Exact zero at reference: q_{i,g} = p_ref_g gives G_s == 0 identically.
    """
    C = np.asarray(counts, np.float64)
    Q = np.asarray(q_pred, np.float64)
    p = np.asarray(p_ref, np.float64)
    if C.shape != Q.shape:
        raise ValueError(f"shape mismatch: counts {C.shape} vs q_pred {Q.shape}")
    if p.shape != (C.shape[1],):
        raise ValueError(f"p_ref shape {p.shape} != ({C.shape[1]},)")
    # Enforce row simplex normalization numerically
    Q = np.maximum(Q, eps)
    Q = Q / Q.sum(axis=1, keepdims=True)
    p = np.maximum(p, eps)
    p = p / p.sum()
    tot = C.sum()
    if tot <= 0:
        return float("nan")
    ll_diff = np.sum(C * (np.log(Q) - np.log(p)[None, :]))
    return float(ll_diff / tot)


def gs_with_controls(counts, rates_pred, p_ref, seed=0):
    """Compute G_s along with constant-composition & spatially-shuffled controls,
    plus optimal-temperature G_s(T*) sensitivity."""
    C = np.asarray(counts, np.float64)
    R = np.asarray(rates_pred, np.float64)
    Q = composition_from_rates(R)
    g_raw = conditional_composition_gain(C, Q, p_ref)

    # Constant-composition control 1: predictor's own pooled composition (same for every spot)
    q_bar = R.sum(axis=0)
    q_bar = q_bar / q_bar.sum()
    Q_const_pooled = np.broadcast_to(q_bar[None, :], Q.shape)
    g_const_pooled = conditional_composition_gain(C, Q_const_pooled, p_ref)

    # Constant-composition control 2: mean of spot compositions (same for every spot)
    q_mean = Q.mean(axis=0)
    q_mean = q_mean / q_mean.sum()
    Q_const_mean = np.broadcast_to(q_mean[None, :], Q.shape)
    g_const_mean = conditional_composition_gain(C, Q_const_mean, p_ref)

    # Reference self-check: constant composition equal to p_ref
    g_ref_zero = conditional_composition_gain(C, np.broadcast_to(p_ref[None, :], Q.shape), p_ref)

    # Spatially-shuffled control: permute spot rows of Q (average 5 deterministic shuffles)
    rng = np.random.default_rng(seed)
    n = len(C)
    shufs = []
    if n >= 2:
        for _ in range(5):
            perm = rng.permutation(n)
            shufs.append(conditional_composition_gain(C, Q[perm], p_ref))
        g_shuf = float(np.mean(shufs))
    else:
        g_shuf = float("nan")

    # Temperature-calibrated sensitivity: q_i(T) proportional to R_i^T (exact softmax of T * log(R))
    logR = np.log(np.maximum(R, 1e-15))
    logR_c = logR - logR.max(axis=1, keepdims=True)
    best_t, best_g = 1.0, g_raw
    for T in (0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0):
        if T == 0.0:
            gt = conditional_composition_gain(C, np.full_like(Q, 1.0 / Q.shape[1]), p_ref)
        else:
            z = T * logR_c
            ez = np.exp(z)
            gt = conditional_composition_gain(C, ez / ez.sum(axis=1, keepdims=True), p_ref)
        if np.isfinite(gt) and gt > best_g:
            best_g, best_t = float(gt), float(T)

    return {
        "G_s": float(g_raw),
        "G_s_const_pooled": float(g_const_pooled),
        "G_s_const_mean": float(g_const_mean),
        "G_s_ref_check": float(g_ref_zero),
        "G_s_shuf": float(g_shuf),
        "delta_G_s_spatial": float(g_raw - g_shuf) if np.isfinite(g_shuf) else float("nan"),
        "delta_G_s_vs_const": float(g_raw - g_const_mean) if np.isfinite(g_const_mean) else float("nan"),
        "G_s_best_T": float(best_g),
        "G_s_best_T_val": float(best_t),
    }


def yield_swap_matrix(rates_comp, rates_yield):
    """Construct log1p(T_yield * q_comp) where q_comp comes from rates_comp and T_yield from rates_yield."""
    Qc = composition_from_rates(rates_comp)
    Ty = np.asarray(rates_yield, np.float64).sum(axis=1, keepdims=True)
    R_swap = Ty * Qc
    return R_swap, np.log1p(R_swap)


def yield_swap_analysis(counts, pred_a, pred_b, p_ref, tables=None, floor=PRIMARY_FLOOR):
    """2x2 factorial yield swap between models A and B.
    Reports raw log1p r, G_s, and (if tables provided) S(t) for (qA,TA), (qA,TB), (qB,TA), (qB,TB)."""
    Ra = rates_from_log1p(pred_a, floor=floor)
    Rb = rates_from_log1p(pred_b, floor=floor)
    Y_raw = np.log1p(np.asarray(counts, np.float64))
    out = {}
    for qname, Rq in (("A", Ra), ("B", Rb)):
        for tname, Rt in (("A", Ra), ("B", Rb)):
            Rsw, Ysw = yield_swap_matrix(Rq, Rt)
            cell = {
                "raw_r": float(np.nanmean(pearson(Ysw, Y_raw))),
                "G_s": conditional_composition_gain(counts, composition_from_rates(Rsw), p_ref),
                "mean_log1p_pred": float(Ysw.mean()),
            }
            if tables is not None:
                F = ALLOC.log_rates(Rsw)
                t = tables.log_odds(F)
                cell["S_t"] = float(tables.score(t).mean())
                cell["concordance"] = float(np.nanmean(tables.concordance(t)))
            out[f"q{qname}_T{tname}"] = cell
    return out


def panel_cp10k(counts):
    C = np.asarray(counts, np.float64)
    tot = np.maximum(C.sum(axis=1, keepdims=True), 1.0)
    return np.log1p(1e4 * C / tot)


def full_cp(counts, full_total, scale=100.0):
    C = np.asarray(counts, np.float64)
    tot = np.maximum(np.asarray(full_total, np.float64)[:, None], 1.0)
    return np.log1p(scale * C / tot)


def build_alloc_tables(counts, um, half_group, n_total=1500, seed=0):
    """Build stratified 2x2 allocation tables for a section/half (random + matched pairs)."""
    n, G = counts.shape
    if n < 4 or G < 2:
        return None
    means = np.asarray(counts, np.float64).mean(0)
    order = np.argsort(means, kind="stable")
    strata = np.empty(G, dtype=np.int64)
    for b, chunk in enumerate(np.array_split(order, max(1, min(5, G // 4)))):
        strata[chunk] = b
    rng = np.random.default_rng(seed)
    halves = [v for v in np.unique(half_group) if v >= 0]
    if not halves:
        return None
    per = max(1, int(np.ceil(n_total / (len(halves) * 2))))
    cols = {k: [] for k in ("i", "j", "g", "h")}
    for v in halves:
        idx = np.flatnonzero(half_group == v)
        if len(idx) < 2:
            continue
        # Sample spot pairs within 2500 um via cKDTree
        pools = ALLOC.spot_pair_pool(um, np.where(half_group == v, v, -1))
        valid_pools = [p for p in pools if len(p) > 0]
        if not valid_pools:
            # Fallback to uniform pairs inside half
            a = rng.choice(idx, size=per, replace=True)
            b = rng.choice(idx, size=per, replace=True)
            m = a != b
            pair_pool = np.c_[a[m], b[m]]
            if not len(pair_pool):
                continue
        else:
            pair_pool = np.concatenate(valid_pools, axis=0)
        for kind in ("random", "matched"):
            g, h = ALLOC.sample_gene_pairs(kind, per, rng, G, strata=strata, partners=None)
            if not len(g):
                continue
            pr = pair_pool[rng.integers(0, len(pair_pool), len(g))]
            flip = rng.random(len(g)) < 0.5
            cols["i"].append(np.where(flip, pr[:, 1], pr[:, 0]))
            cols["j"].append(np.where(flip, pr[:, 0], pr[:, 1]))
            cols["g"].append(g)
            cols["h"].append(h)
    if not cols["i"]:
        return None
    return ALLOC.Tables(
        counts,
        np.concatenate(cols["i"]),
        np.concatenate(cols["j"]),
        np.concatenate(cols["g"]),
        np.concatenate(cols["h"]),
    )


def score_allocation(tables, pred_log1p, floor=PRIMARY_FLOOR):
    if tables is None or tables.n == 0:
        return {"S_t": float("nan"), "S_t_best": float("nan"), "best_T": float("nan"), "concordance": float("nan"), "frac_informative": 0.0}
    F = ALLOC.log_rates(rates_from_log1p(pred_log1p, floor=floor))
    t = tables.log_odds(F)
    s1 = float(tables.score(t).mean())
    curve = ALLOC.temperature_curve(tables, t)
    bt = ALLOC.best_temperature(curve)
    return {
        "S_t": s1,
        "S_t_best": float(curve.max()),
        "best_T": float(bt),
        "concordance": float(np.nanmean(tables.concordance(t))),
        "frac_informative": float(tables.informative.mean()),
    }


def score_section_arm(P, Y_raw, Y_cp_full, Y_cp_panel, D, strata_matched, mask_genes=None, p_ref=None, counts=None, tables=None, seed=0):
    """Comprehensive score of one predictor arm on one (section, half) matrix."""
    P = np.asarray(P, np.float64)
    Y_raw = np.asarray(Y_raw, np.float64)
    if mask_genes is not None:
        P = P[:, mask_genes]
        Y_raw = Y_raw[:, mask_genes]
        Y_cp_full = Y_cp_full[:, mask_genes]
        Y_cp_panel = Y_cp_panel[:, mask_genes]
        if counts is not None:
            counts = counts[:, mask_genes]
        if p_ref is not None:
            p_ref = p_ref[mask_genes]
            p_ref = p_ref / p_ref.sum()
        if strata_matched is not None:
            strata_matched = np.asarray(strata_matched, dtype=object)[mask_genes]
    Q_lin = projector_basis(D, smoother="linear")
    Q_spl = projector_basis(D, smoother="spline")
    d_lin = decompose(P, Y_raw, Q_lin)
    d_spl = decompose(P, Y_raw, Q_spl)

    ok = ~is_const(P) & ~is_const(Y_raw)
    out = {
        "n_genes_ok": int(ok.sum()),
        "raw_r": float(np.nanmean(d_lin["r"])),
        "cp_full_r": float(np.nanmean(pearson(P, Y_cp_full))),
        "cp_panel_r": float(np.nanmean(pearson(P, Y_cp_panel))),
        "lin_shared": float(np.nanmean(d_lin["shared"])),
        "lin_residual": float(np.nanmean(d_lin["residual"])),
        "lin_partial": float(np.nanmean(d_lin["partial"])),
        "spl_shared": float(np.nanmean(d_spl["shared"])),
        "spl_residual": float(np.nanmean(d_spl["residual"])),
        "spl_partial": float(np.nanmean(d_spl["partial"])),
        "lin_id_gap": float(np.nanmax(np.abs(d_lin["r"] - d_lin["shared"] - d_lin["residual"]))) if ok.any() else 0.0,
        "spl_id_gap": float(np.nanmax(np.abs(d_spl["r"] - d_spl["shared"] - d_spl["residual"]))) if ok.any() else 0.0,
    }
    # Panel-fraction CP10K comparing predicted panel composition vs observed panel composition
    R_pos = rates_from_log1p(P, floor=PRIMARY_FLOOR)
    Q_pos = composition_from_rates(R_pos)
    P_panel_cp10k = np.log1p(1e4 * Q_pos)
    out["cp_panel_pred_r"] = float(np.nanmean(pearson(P_panel_cp10k, Y_cp_panel)))
    out.update(marginal_bias_diagnostics(P, Y_raw, R_pos=R_pos, floor=PRIMARY_FLOOR))

    # Wrong-gene scores (linear and spline, unrestricted and expression-matched)
    if ok.sum() >= 2:
        R_lin, Rr_lin = cross_scores(P, Y_raw, Q_lin)
        _, Rr_spl = cross_scores(P, Y_raw, Q_spl)
        e_tot_u = shuffle_expectation(R_lin, ok, None)
        e_lin_u = shuffle_expectation(Rr_lin, ok, None)
        e_spl_u = shuffle_expectation(Rr_spl, ok, None)
        out["shuf_unres_r"] = float(np.nanmean(e_tot_u))
        out["shuf_unres_retention_pct"] = (100.0 * out["shuf_unres_r"] / out["raw_r"]) if abs(out["raw_r"]) > 1e-9 else float("nan")
        out["lin_delta_id_unres"] = float(np.nanmean(d_lin["r"] - e_tot_u))
        out["lin_delta_id_res_unres"] = float(np.nanmean(d_lin["residual"] - e_lin_u))
        out["spl_delta_id_res_unres"] = float(np.nanmean(d_spl["residual"] - e_spl_u))

        if strata_matched is not None:
            sm = merge_small_groups(strata_matched, ok, min_size=2)
            e_tot_m = shuffle_expectation(R_lin, ok, sm)
            e_lin_m = shuffle_expectation(Rr_lin, ok, sm)
            e_spl_m = shuffle_expectation(Rr_spl, ok, sm)
            out["shuf_match_r"] = float(np.nanmean(e_tot_m))
            out["shuf_match_retention_pct"] = (100.0 * out["shuf_match_r"] / out["raw_r"]) if abs(out["raw_r"]) > 1e-9 else float("nan")
            out["lin_delta_id_match"] = float(np.nanmean(d_lin["r"] - e_tot_m))
            out["lin_delta_id_res_match"] = float(np.nanmean(d_lin["residual"] - e_lin_m))
            out["spl_delta_id_res_match"] = float(np.nanmean(d_spl["residual"] - e_spl_m))
        else:
            for k in ("shuf_match_r", "shuf_match_retention_pct", "lin_delta_id_match", "lin_delta_id_res_match", "spl_delta_id_res_match"):
                out[k] = float("nan")
    else:
        for k in ("shuf_unres_r", "shuf_unres_retention_pct", "lin_delta_id_unres", "lin_delta_id_res_unres", "spl_delta_id_res_unres",
                  "shuf_match_r", "shuf_match_retention_pct", "lin_delta_id_match", "lin_delta_id_res_match", "spl_delta_id_res_match"):
            out[k] = float("nan")

    if counts is not None and p_ref is not None:
        out.update(gs_with_controls(counts, R_pos, p_ref, seed=seed))
    if tables is not None:
        sc = score_allocation(tables, P, floor=PRIMARY_FLOOR)
        out["S_t"] = sc["S_t"]
        out["S_t_best"] = sc["S_t_best"]
        out["S_t_best_T"] = sc["best_T"]
        out["S_t_concordance"] = sc["concordance"]
    return out


def signflip_p(d):
    """Exact two-sided sign-flip p-value for n <= 22."""
    d = np.asarray(d, np.float64)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return float("nan")
    obs = abs(d.sum())
    if n <= 20:
        s = 1 - 2 * ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)
        return float((np.abs(s @ d) >= obs - 1e-12).mean())
    rng = np.random.default_rng(0)
    s = rng.choice((-1.0, 1.0), size=(200000, n))
    return float((1 + np.sum(np.abs(s @ d) >= obs - 1e-12)) / 200001.0)


def bootstrap_ci(v, draws=10000, seed=0):
    v = np.asarray(v, np.float64)
    v = v[np.isfinite(v)]
    if len(v) < 2:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    m = v[rng.integers(0, len(v), size=(draws, len(v)))].mean(axis=1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
