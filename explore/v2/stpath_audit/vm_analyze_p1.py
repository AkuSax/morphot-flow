"""Priority 1 analysis (Phase 2 v2 repaired): STPath vs MoLF + 4-Encoder Audit (8 studies, 39 sections).

Repairs applied per review-astra-phase2.md:
- P0: Strict LOSO Public Ridge refit directly on unstandardized log1p(count) targets WITH
  study-equal source-only intercepts (zero leakage!). Original Z-score correlation metrics are
  preserved separately under `public_zscore_corr`.
- P0: Common-support panel sensitivity for P1 p_ref (genes shared across >= 4 training studies).
- P0: Floor-frequency & marginal-bias diagnostics (`frac_at_floor_1e3`, `mean_pred_log1p`,
  `mean_true_log1p`, `gene_mean_corr`) for all arms.
- P1: PCA-768 centered WITHOUT per-PC Z-scaling (sd=1.0 / sx=1.0), PCA refit strictly INSIDE
  each inner CV fold as well as outer train split, numerical rank cap (`evals > 1e-10 * max(evals)`),
  scale-appropriate penalty grids, and rank < 768 logging.
- P1: Deterministic SHA-256 seeds (`M.stable_seed`) replacing salted Python `hash()`.
- P1: Ratio-of-means wrong-gene retention `100 * mean(shuf_r) / mean(raw_r)` from full precision,
  suppressed when `mean(raw_r) <= 0.02`.
"""
import json
import multiprocessing as mp
import os
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import solve

from audit_config import P1_STUDY_PROVENANCE
import metrics as M

P1_CACHE = Path("/ssd/p1_cache")
P1_STORED = Path("/ssd/p1_stored")
WORK_P1 = Path("/ssd/work/p1")
OUT_PATH = Path("/ssd/work/p1_results.json")

# Historical Z-score correlation grid (matches v1 exactly)
LAM_ZSCORE = (1.0, 10.0 ** 0.5, 10.0)
# Unstandardized log1p(count) Public Ridge grid (full-dim standardized features)
LAM_LOG1P = (1.0, 10.0 ** 0.5, 10.0, 10.0 ** 1.5, 100.0, 1000.0)
# Unscaled centered PCA-768 penalty grids
LAM_PCA_PUBLIC = (1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5)
LAM_LOCAL = (1.0, 10.0, 1e2, 1e3, 1e4)
# Local ridge forms G = Za.T @ Za (not divided by n), so include 1e6 upper bound
LAM_LOCAL_PCA = (1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5, 1e6)

ENCODERS = ("dinov2", "phikon", "uni2h", "gigapath")
ENC_MODELS = ("dinov2", "phikon", "uni2h", "gigapath", "uni2h_pca768", "gigapath_pca768")
GAP = 200.0


def log(*a):
    print(time.strftime("%H:%M:%S"), "p1_analyze", *a, flush=True)


def far_halves(um, gap=GAP):
    p = np.asarray(um, np.float64)
    ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
    cut = float(np.median(p[:, ax]))
    a = np.flatnonzero(p[:, ax] < cut - gap / 2.0)
    b = np.flatnonzero(p[:, ax] > cut + gap / 2.0)
    return [(a, b), (b, a)], ax, cut


def blocks_for_sections(rows):
    comp = {r["id"]: r["id"] for r in rows}
    for a in rows:
        for b in rows:
            if a["study"] == b["study"] and a["id"] < b["id"]:
                if (a["donor"] and a["donor"] == b["donor"]) or (a["slide"] and a["slide"] == b["slide"]):
                    x, y = comp[a["id"]], comp[b["id"]]
                    comp = {k: (x if v == y else v) for k, v in comp.items()}
    return comp


def study_weights(keys, block_of, study_of):
    """keys: list of (sid, half_idx). Returns dict {study: np.array weights over keys}."""
    studies = sorted({study_of[k[0]] for k in keys})
    W = {}
    for st in studies:
        st_blocks = defaultdict(lambda: defaultdict(list))
        for j, (sid, h) in enumerate(keys):
            if study_of[sid] == st:
                st_blocks[block_of[sid]][sid].append(j)
        w = np.zeros(len(keys), np.float64)
        nb = len(st_blocks)
        for b_secs in st_blocks.values():
            ns = len(b_secs)
            for js in b_secs.values():
                nh = len(js)
                for j in js:
                    w[j] += 1.0 / (nb * ns * nh)
        W[st] = w
    return studies, W


def prepare_section_stats(study, x, counts, genes, total):
    """Sufficient statistics for zero-leakage study-equal ridge (both unstandardized log1p and Z-score)."""
    x = np.asarray(x, np.float64)
    mean = x.mean(0)
    xc = x - mean
    y_raw = np.log1p(counts)
    y_cp = M.full_cp(counts, total, scale=100.0)
    y_raw_mean = y_raw.mean(0)
    y_cp_mean = y_cp.mean(0)
    y_raw_c = y_raw - y_raw_mean
    y_cp_c = y_cp - y_cp_mean
    z = [
        y_raw_c / np.maximum(y_raw.std(0), 1e-9),
        y_cp_c / np.maximum(y_cp.std(0), 1e-9),
    ]
    n = len(x)
    gram = (xc.T @ xc) / n
    cross_log1p = (xc.T @ np.hstack([y_raw_c, y_cp_c])) / n
    cross_z = (xc.T @ np.hstack(z)) / n
    y_mean = np.stack([y_raw_mean, y_cp_mean], axis=1)
    stats = np.stack([counts.mean(0), (counts > 0).mean(0)], axis=1)
    return {
        "study": study, "x": x, "mean": mean, "var": x.var(0),
        "gram": gram,
        "cross": cross_z,
        "cross_z": cross_z,
        "cross_log1p": cross_log1p,
        "y_mean": y_mean,
        "y_raw": y_raw, "y_cp": y_cp,
        "counts_sum": counts.sum(0), "stats": stats,
        "col": {g: j for j, g in enumerate(genes)}, "n": n,
    }


def _weighted_pca_basis(train, pca_dim=768, return_info=False):
    """Training-only PCA projection matrix (D, k) computed strictly from training studies.

    Caps k = min(pca_dim, rank) where rank = count(evals > 1e-10 * max(evals)).
    """
    studies = Counter(s["study"] for s in train.values())
    d = next(iter(train.values()))["gram"].shape[0]
    if d <= pca_dim:
        proj = np.eye(d, dtype=np.float64)
        return (proj, d, d) if return_info else proj
    w_mean = np.zeros(d, np.float64)
    for s in train.values():
        w = 1.0 / len(studies) / studies[s["study"]]
        w_mean += w * s["mean"]
    cov = np.zeros((d, d), np.float64)
    for s in train.values():
        w = 1.0 / len(studies) / studies[s["study"]]
        dm = s["mean"] - w_mean
        cov += w * (s["gram"] + np.outer(dm, dm))
    eigvals, eigvecs = np.linalg.eigh(cov)
    order = np.argsort(eigvals)[::-1]
    ev_sorted = eigvals[order]
    max_ev = float(ev_sorted[0]) if len(ev_sorted) else 0.0
    rank = int(np.sum(ev_sorted > 1e-10 * max(max_ev, 0.0)))
    k = max(1, min(pca_dim, rank))
    proj = eigvecs[:, order[:k]].astype(np.float64)
    return (proj, rank, k) if return_info else proj


def fit_public_ridge(train, genes, penalties, proj=None, target_mode="log1p", scale_pcs=False):
    """Zero-leakage study-equal public ridge.

    - target_mode="log1p": unstandardized log1p(count) & CP100 targets WITH source-only intercepts.
      pred = ((xr - mean) / sd) @ W + intercept == ((xr - mu_x_group) / sd) @ W + mu_y_group.
    - target_mode="zscore": original Z-score targets (no intercept, for historical correlation continuity).
    - When proj is not None and not scale_pcs: center WITHOUT per-PC Z-scaling (sd = 1.0).
    """
    if target_mode not in ("log1p", "zscore"):
        raise ValueError(f"Unknown target_mode: {target_mode}")
    d_orig = next(iter(train.values()))["mean"].shape[0]
    if proj is None:
        means = [s["mean"] for s in train.values()]
        vars_ = [s["var"] for s in train.values()]
        d = d_orig
    else:
        means = [s["mean"] @ proj for s in train.values()]
        d = proj.shape[1]
        if scale_pcs:
            vars_ = [np.diag(proj.T @ s["gram"] @ proj) for s in train.values()]
        else:
            vars_ = None
    mean = np.mean(means, axis=0)
    if proj is not None and not scale_pcs:
        sd = np.ones(d, dtype=np.float64)
    else:
        sd = np.maximum(np.sqrt(np.mean(vars_, axis=0)), 1e-6)

    cross_key = "cross_log1p" if target_mode == "log1p" else "cross_z"

    groups = defaultdict(list)
    for j, g in enumerate(genes):
        who = tuple(i for i, s in train.items() if g in s["col"])
        if not who:
            raise ValueError(f"Gene missing in train: {g}")
        groups[who].append(j)

    weights = np.empty((len(penalties), 2, d, len(genes)), dtype=np.float64)
    intercepts = np.zeros((len(penalties), 2, len(genes)), dtype=np.float64)
    stats = np.empty((len(genes), 2), dtype=np.float64)

    for who, jj in groups.items():
        n_st = Counter(train[i]["study"] for i in who)
        gram = np.zeros((d, d), dtype=np.float64)
        cross = np.zeros((d, 2 * len(jj)), dtype=np.float64)
        info = np.zeros((len(jj), 2), dtype=np.float64)
        mu_x = np.zeros(d, dtype=np.float64)
        mu_y = np.zeros((len(jj), 2), dtype=np.float64)
        for i in who:
            s = train[i]
            w = 1.0 / len(n_st) / n_st[s["study"]]
            c = np.array([s["col"][genes[j]] for j in jj])
            if proj is None:
                gram += w * s["gram"]
                cross += w * s[cross_key][:, np.r_[c, c + len(s["col"])]]
                mu_x += w * s["mean"]
            else:
                gram += w * (proj.T @ s["gram"] @ proj)
                cross += w * (proj.T @ s[cross_key][:, np.r_[c, c + len(s["col"])]])
                mu_x += w * (s["mean"] @ proj)
            info += w * s["stats"][c]
            mu_y += w * s["y_mean"][c]
        stats[jj] = info
        gram = gram / np.outer(sd, sd)
        cross = cross / sd[:, None]
        dx = (mu_x - mean) / sd
        for lam in sorted(set(np.ravel(penalties))):
            A = gram.copy()
            A.flat[:: d + 1] += lam
            coef = np.hsplit(solve(A, cross, assume_a="pos"), 2)
            for l_i, pair in enumerate(penalties):
                for t in range(2):
                    if pair[t] == lam:
                        weights[l_i, t][:, jj] = coef[t]
                        if target_mode == "log1p":
                            intercepts[l_i, t, jj] = mu_y[:, t] - (dx @ coef[t])
    return mean, sd, weights, intercepts, stats, proj


def outer_loso_ridge(
    data,
    held_study,
    genes,
    use_pca768=False,
    target_mode="log1p",
    scale_pcs=False,
    lams=None,
    select_by=None,
    rank_log=None,
):
    """Strict nested LOSO outer fit: excludes held_study completely from PCA, standardization, CV, intercepts, and fitting."""
    if lams is None:
        if use_pca768 and not scale_pcs:
            lams = LAM_PCA_PUBLIC
        elif target_mode == "log1p":
            lams = LAM_LOG1P
        else:
            lams = LAM_ZSCORE
    if select_by is None:
        select_by = "centered_mse" if target_mode == "log1p" else "pearson_r"

    train = {i: s for i, s in data.items() if s["study"] != held_study}
    val_studies = sorted({s["study"] for s in train.values()})
    curves_r = {}
    curves_cmse = {}
    for val in val_studies:
        inner = {i: s for i, s in train.items() if s["study"] != val}
        valid = [s for s in train.values() if s["study"] == val]
        avail = set().union(*(s["col"] for s in inner.values()))
        gg = sorted(avail.intersection(set().union(*(s["col"] for s in valid))))
        if not gg:
            continue
        if use_pca768:
            proj_in, r_in, k_in = _weighted_pca_basis(inner, 768, return_info=True)
            if r_in < 768 and rank_log is not None:
                rank_log.append({"stage": "public_inner", "held": held_study, "val": val, "rank": r_in, "k": k_in})
        else:
            proj_in = None
        m, sd, W, B, _, pj = fit_public_ridge(
            inner, gg, [(l, l) for l in lams], proj=proj_in, target_mode=target_mode, scale_pcs=scale_pcs
        )
        scores_r = []
        scores_cmse = []
        for s in valid:
            cols = [(j, s["col"][g]) for j, g in enumerate(gg) if g in s["col"]]
            if not cols:
                continue
            a, b = map(list, zip(*cols))
            xr = s["x"] if pj is None else (s["x"] @ pj)
            x = (xr - m) / sd
            yr = s["y_raw"][:, b]
            yc = s["y_cp"][:, b]
            yrc = yr - yr.mean(0, keepdims=True)
            ycc = yc - yc.mean(0, keepdims=True)
            row_r, row_cm = [], []
            for w, bias in zip(W, B):
                pr = x @ w[0][:, a] + bias[0, a]
                pc = x @ w[1][:, a] + bias[1, a]
                row_r.append([
                    float(np.nanmean(M.pearson(pr, yr))),
                    float(np.nanmean(M.pearson(pc, yc))),
                ])
                prc = pr - pr.mean(0, keepdims=True)
                pcc = pc - pc.mean(0, keepdims=True)
                # Negative centered MSE so argmax selects best
                row_cm.append([
                    float(-np.mean((prc - yrc) ** 2)),
                    float(-np.mean((pcc - ycc) ** 2)),
                ])
            scores_r.append(row_r)
            scores_cmse.append(row_cm)
        curves_r[val] = np.mean(scores_r, axis=0).tolist()
        curves_cmse[val] = np.mean(scores_cmse, axis=0).tolist()

    curves = curves_cmse if select_by == "centered_mse" else curves_r
    pick = np.asarray(lams)[np.mean(list(curves.values()), axis=0).argmax(axis=0)].tolist()
    pick_r = np.asarray(lams)[np.mean(list(curves_r.values()), axis=0).argmax(axis=0)].tolist()
    if use_pca768:
        proj_out, r_out, k_out = _weighted_pca_basis(train, 768, return_info=True)
        if r_out < 768 and rank_log is not None:
            rank_log.append({"stage": "public_outer", "held": held_study, "val": None, "rank": r_out, "k": k_out})
    else:
        proj_out = None
    fit_res = fit_public_ridge(train, genes, [pick], proj=proj_out, target_mode=target_mode, scale_pcs=scale_pcs)
    info = {
        "pick": pick,
        "pick_by_r": pick_r,
        "select_by": select_by,
        "lams": list(lams),
        "curves": curves,
        "curves_r": curves_r,
        "curves_centered_mse": curves_cmse,
    }
    return pick, info, fit_res


def local_same_section_ridge(X, Y_raw, Y_cp, tr, te, other, pca768=False, rank_log=None, tag=""):
    """Same-section ridge fit strictly on training half `tr`, predicting `te`.

    When pca768=True:
    - PCA is refit strictly INSIDE each inner spatial CV fold AND on the outer training half.
    - Projected PCs are centered WITHOUT per-PC Z-scaling (sx = 1.0).
    - Dimension is capped at numerical rank (evals > 1e-10 * max(evals)).
    """
    Xtr = np.asarray(X[tr], np.float64)
    Xte = np.asarray(X[te], np.float64)
    is_pca = bool(pca768 and Xtr.shape[1] > 768)
    lams = LAM_LOCAL_PCA if is_pca else LAM_LOCAL

    oth_tr = other[tr]
    edges = np.quantile(oth_tr, np.linspace(0, 1, 6))
    cv_scores_raw, cv_scores_cp = [], []

    def fit_pred(Xa, Ya_r, Ya_c, Xb, fold_tag):
        if is_pca:
            mu0 = Xa.mean(0)
            Xc = Xa - mu0
            cov = (Xc.T @ Xc) / max(len(Xc), 1)
            evals, evecs = np.linalg.eigh(cov)
            order = np.argsort(evals)[::-1]
            ev_s = evals[order]
            max_ev = float(ev_s[0]) if len(ev_s) else 0.0
            rank = int(np.sum(ev_s > 1e-10 * max(max_ev, 0.0)))
            k = max(1, min(768, rank))
            if rank < 768 and rank_log is not None:
                rank_log.append({"stage": fold_tag, "tag": tag, "rank": rank, "k": k, "n": int(len(Xa))})
            proj = evecs[:, order[:k]]
            # Center WITHOUT per-PC Z-scaling (sx = 1.0)
            Za = Xc @ proj
            Zb = (Xb - mu0) @ proj
        else:
            mx = Xa.mean(0)
            sx = np.maximum(Xa.std(0), 1e-8)
            Za = (Xa - mx) / sx
            Zb = (Xb - mx) / sx
        my_r, my_c = Ya_r.mean(0), Ya_c.mean(0)
        G = Za.T @ Za
        evals_g, V = np.linalg.eigh(G)
        evals_g = np.maximum(evals_g, 0.0)
        br = V.T @ (Za.T @ (Ya_r - my_r))
        bc = V.T @ (Za.T @ (Ya_c - my_c))
        ZbV = Zb @ V
        return (
            {l: (ZbV @ (br / (evals_g + l)[:, None]) + my_r) for l in lams},
            {l: (ZbV @ (bc / (evals_g + l)[:, None]) + my_c) for l in lams},
        )

    for k in range(5):
        lo, hi = edges[k], edges[k + 1]
        vm = (oth_tr >= lo) & ((oth_tr < hi) if k < 4 else (oth_tr <= hi))
        fm = (oth_tr < lo - GAP) | (oth_tr > hi + GAP)
        if vm.sum() < 10 or fm.sum() < 50:
            continue
        pr, pc = fit_pred(Xtr[fm], Y_raw[tr][fm], Y_cp[tr][fm], Xtr[vm], f"local_inner_{k}")
        cv_scores_raw.append([float(np.nanmean(M.pearson(pr[l], Y_raw[tr][vm]))) for l in lams])
        cv_scores_cp.append([float(np.nanmean(M.pearson(pc[l], Y_cp[tr][vm]))) for l in lams])

    lam_r = lams[int(np.nanargmax(np.nanmean(cv_scores_raw, axis=0)))] if cv_scores_raw else 1e3
    lam_c = lams[int(np.nanargmax(np.nanmean(cv_scores_cp, axis=0)))] if cv_scores_cp else 1e3
    pr_f, pc_f = fit_pred(Xtr, Y_raw[tr], Y_cp[tr], Xte, "local_outer")
    return pr_f[lam_r], pc_f[lam_c], float(lam_r), float(lam_c)


def make_matched_strata(stats_arr):
    """Balanced 5x4 rank strata from strictly training-study mean & prevalence."""
    order = np.argsort(stats_arr[:, 0], kind="stable")
    labels = np.empty(len(stats_arr), dtype=object)
    b_idx = 0
    for a in np.array_split(order, max(1, min(5, len(order) // 8))):
        for sub in np.array_split(a[np.argsort(stats_arr[a, 1], kind="stable")], max(1, min(4, len(a) // 2))):
            labels[sub] = f"b{b_idx}"
            b_idx += 1
    return labels


# Fork-shared globals for parallel P1 LOSO & section scoring
_G_ENC_DATA = None
_G_MOLF_VOCAB = None
_G_SEC_RAW = None
_G_PUB_PREDS = None
_G_PUB_Z_PREDS = None
_G_STUDY_OF = None
_G_TRAINING_STATS = None
_G_STUDY_GENES = None
_G_SIDS = None


def _fit_one_loso_job(job):
    model_name, st = job
    use_pca = model_name.endswith("_pca768")
    base_enc = model_name.replace("_pca768", "")
    out_sids = [i for i in _G_SIDS if _G_STUDY_OF[i] == st]
    avail = set().union(*(_G_ENC_DATA[base_enc][i]["col"] for i in _G_SIDS if _G_STUDY_OF[i] != st))
    genes = sorted(avail.intersection(_G_MOLF_VOCAB))
    rank_log = []

    pick, info, (m, sd, W, B, stats, proj) = outer_loso_ridge(
        _G_ENC_DATA[base_enc], st, genes,
        use_pca768=use_pca, target_mode="log1p", scale_pcs=False,
        select_by="centered_mse", rank_log=rank_log,
    )
    g2j = {g: j for j, g in enumerate(genes)}
    preds_raw_cp = {}
    for i in out_sids:
        c = [g2j[g] for g in _G_SEC_RAW[i]["genes"]]
        xr = _G_SEC_RAW[i]["feats"][base_enc].astype(np.float64)
        if proj is not None:
            xr = xr @ proj
        x = (xr - m) / sd
        preds_raw_cp[i] = (
            (x @ W[0, 0][:, c] + B[0, 0, c]).astype(np.float64),
            (x @ W[0, 1][:, c] + B[0, 1, c]).astype(np.float64),
        )

    pick_z, info_z, (mz, sdz, Wz, Bz, _, pjz) = outer_loso_ridge(
        _G_ENC_DATA[base_enc], st, genes,
        use_pca768=use_pca, target_mode="zscore", scale_pcs=False,
        select_by="pearson_r",
    )
    preds_z = {}
    for i in out_sids:
        c = [g2j[g] for g in _G_SEC_RAW[i]["genes"]]
        xr = _G_SEC_RAW[i]["feats"][base_enc].astype(np.float64)
        if pjz is not None:
            xr = xr @ pjz
        xz = (xr - mz) / sdz
        preds_z[i] = (xz @ Wz[0, 0][:, c]).astype(np.float64)

    log(f"  {model_name} held={st} pick_log1p(cmse)={pick} pick_log1p(r)={info['pick_by_r']} pick_z={pick_z}")
    tr_stat = (g2j, stats) if model_name == "uni2h" else None
    return model_name, st, info, info_z, preds_raw_cp, preds_z, tr_stat, rank_log


def _score_one_p1_section(i):
    sr = _G_SEC_RAW[i]
    st = sr["study"]
    orig_idx = sr["orig_idx"]
    genes_paired = [sr["genes"][k] for k in orig_idx]
    cov_rec = {"sid": i, "study": st, "n_ridge": len(sr["genes"]), "n_paired": len(genes_paired)}

    # Strictly out-of-study pooled gene counts for G_s reference p_g
    ref_counts = np.zeros(len(genes_paired), dtype=np.float64)
    n_tr_studies = np.zeros(len(genes_paired), dtype=np.int32)
    other_studies = sorted({s for s in _G_STUDY_GENES if s != st})
    for j, g in enumerate(genes_paired):
        for ost in other_studies:
            if g in _G_STUDY_GENES[ost]:
                n_tr_studies[j] += 1
    for o_sid in _G_SIDS:
        if _G_STUDY_OF[o_sid] == st:
            continue
        o_map = {g: k for k, g in enumerate(_G_SEC_RAW[o_sid]["genes"])}
        o_cs = _G_SEC_RAW[o_sid]["C"].sum(axis=0)
        for j, g in enumerate(genes_paired):
            if g in o_map:
                ref_counts[j] += o_cs[o_map[g]]
    p_ref = M.smoothed_reference_composition(ref_counts, alpha=0.5)

    # Common-support panel sensitivity: genes shared across >= 4 training P1 studies
    common4_mask = n_tr_studies >= 4
    cov_rec["n_genes_common4"] = int(common4_mask.sum())
    p_ref_common4 = M.smoothed_reference_composition(ref_counts[common4_mask], alpha=0.5) if common4_mask.sum() >= 2 else None

    # Matched wrong-gene strata strictly from outer training studies
    g2j_tr, tr_st = _G_TRAINING_STATS[st]
    st_arr = tr_st[[g2j_tr[g] for g in genes_paired]]
    strata_matched = make_matched_strata(st_arr)

    C_p = sr["C"][:, orig_idx]
    Y_raw = np.log1p(C_p)
    Y_cp_full = M.full_cp(C_p, sr["total"], scale=100.0)
    Y_cp_panel = M.panel_cp10k(C_p)

    splits, ax, _ = far_halves(sr["um"], gap=GAP)
    other_coord = sr["um"][:, 1 - ax]

    local_raw = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
    local_cp = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
    local_rank_log = []
    local_picks = {}
    for h_idx, (tr, te) in enumerate(splits):
        for mn in ENC_MODELS:
            use_pca = mn.endswith("_pca768")
            base_e = mn.replace("_pca768", "")
            X_enc = sr["feats"][base_e]
            pr, pc, lam_r, lam_c = local_same_section_ridge(
                X_enc, Y_raw, Y_cp_full, tr, te, other_coord,
                pca768=use_pca, rank_log=local_rank_log, tag=f"{i}|h{h_idx}|{mn}",
            )
            local_raw[mn][te] = pr
            local_cp[mn][te] = pc
            local_picks[f"h{h_idx}_{mn}"] = {"lam_raw": lam_r, "lam_cp": lam_c}

    all_preds = {
        "stpath": sr["stpath"],
        "stpath_others": sr["stpath_others"],
        "molf_5draws": sr["molf_5"][:, orig_idx],
        "molf_1draw": sr["molf_1"][:, orig_idx],
        "hne_density": np.broadcast_to(sr["nuc_frac"][:, None], Y_raw.shape),
        "tissue": np.broadcast_to(sr["tissue"][:, None], Y_raw.shape),
    }
    for mn in ENC_MODELS:
        all_preds[f"{mn}_public"] = _G_PUB_PREDS[i][f"{mn}_raw"][:, orig_idx]
        all_preds[f"{mn}_public_cp"] = _G_PUB_PREDS[i][f"{mn}_cp"][:, orig_idx]
        all_preds[f"{mn}_local"] = local_raw[mn]
        all_preds[f"{mn}_local_cp"] = local_cp[mn]

    sec_halves = []
    sec_ys = defaultdict(list)
    sec_zscore_halves = []

    for h_idx, (tr, te) in enumerate(splits):
        if len(te) < 50:
            continue
        tables = M.build_alloc_tables(
            C_p[te], sr["um"][te], np.zeros(len(te), dtype=np.int64),
            n_total=1200, seed=M.stable_seed("p1_tables", i, h_idx),
        )
        D_te = sr["nuc_frac"][te]
        h_scores = {}
        for arm_name, P_full in all_preds.items():
            if arm_name.endswith("_cp"):
                h_scores[arm_name] = {
                    "cp_full_r": float(np.nanmean(M.pearson(P_full[te], Y_cp_full[te]))),
                    "cp_panel_r": float(np.nanmean(M.pearson(P_full[te], Y_cp_panel[te]))),
                }
                continue
            sc = M.score_section_arm(
                P_full[te], Y_raw[te], Y_cp_full[te], Y_cp_panel[te],
                D_te, strata_matched, p_ref=p_ref, counts=C_p[te], tables=tables,
                seed=M.stable_seed("p1_gs", i, h_idx, arm_name),
            )
            # Common-support (>= 4 training studies) G_s sensitivity
            if p_ref_common4 is not None:
                R_c4 = M.rates_from_log1p(P_full[te][:, common4_mask], floor=M.PRIMARY_FLOOR)
                gs_c4 = M.gs_with_controls(
                    C_p[te][:, common4_mask], R_c4, p_ref_common4,
                    seed=M.stable_seed("p1_gs_c4", i, h_idx, arm_name),
                )
                sc["G_s_common4"] = gs_c4["G_s"]
                sc["G_s_common4_shuf"] = gs_c4["G_s_shuf"]
                sc["delta_G_s_spatial_common4"] = gs_c4["delta_G_s_spatial"]
                sc["G_s_common4_const_mean"] = gs_c4["G_s_const_mean"]
                sc["n_genes_common4"] = int(common4_mask.sum())
            else:
                for k in ("G_s_common4", "G_s_common4_shuf", "delta_G_s_spatial_common4", "G_s_common4_const_mean"):
                    sc[k] = float("nan")
                sc["n_genes_common4"] = int(common4_mask.sum())
            h_scores[arm_name] = sc

        # Historical Z-score Public Ridge correlations (preserved separately for audit continuity)
        zh_scores = {}
        Q_lin = M.projector_basis(D_te, smoother="linear")
        Q_spl = M.projector_basis(D_te, smoother="spline")
        for mn in ENC_MODELS:
            Pz = _G_PUB_Z_PREDS[i][f"{mn}_raw"][:, orig_idx][te]
            dl = M.decompose(Pz, Y_raw[te], Q_lin)
            ds = M.decompose(Pz, Y_raw[te], Q_spl)
            zh_scores[f"{mn}_public_zscore"] = {
                "raw_r": float(np.nanmean(dl["r"])),
                "cp_full_r": float(np.nanmean(M.pearson(Pz, Y_cp_full[te]))),
                "cp_panel_r": float(np.nanmean(M.pearson(Pz, Y_cp_panel[te]))),
                "lin_shared": float(np.nanmean(dl["shared"])),
                "lin_residual": float(np.nanmean(dl["residual"])),
                "spl_residual": float(np.nanmean(ds["residual"])),
            }
        sec_zscore_halves.append({"sid": i, "h": h_idx, "study": st, "arms": zh_scores})

        for pair_name, a_name, b_name in (
            ("stpath_vs_molf5", "stpath", "molf_5draws"),
            ("stpath_vs_uni2h_public", "stpath", "uni2h_public"),
            ("molf5_vs_uni2h_public", "molf_5draws", "uni2h_public"),
            ("stpath_vs_gigapath_public", "stpath", "gigapath_public"),
        ):
            ys = M.yield_swap_analysis(C_p[te], all_preds[a_name][te], all_preds[b_name][te], p_ref, tables=tables)
            sec_ys[pair_name].append({"sid": i, "h": h_idx, "study": st, "cells": ys})

        sec_halves.append({
            "sid": i, "h": h_idx, "study": st,
            "n_spots": int(len(te)), "n_genes": int(len(genes_paired)),
            "n_genes_common4": int(common4_mask.sum()), "arms": h_scores,
        })

    log(f"  scored {i} ({st}) n_genes_paired={len(genes_paired)}/{len(sr['genes'])} common4={int(common4_mask.sum())}")
    return i, cov_rec, sec_halves, dict(sec_ys), sec_zscore_halves, local_rank_log, local_picks


def main():
    t0 = time.time()
    a1 = {r["id"]: r for r in json.loads((P1_STORED / "a1_manifest.json").read_text())["retained_sections"]
          if r["sets"] == "external (gate keep)"}
    sids = sorted(a1.keys())
    assert len(sids) == 39, f"Expected 39 P1 sections, got {len(sids)}"
    meta_rows = [{"id": i, "study": a1[i]["study"], "donor": a1[i]["donor"], "slide": a1[i]["glass_slide_key"]} for i in sids]
    block_of = blocks_for_sections(meta_rows)
    study_of = {i: a1[i]["study"] for i in sids}
    studies = sorted(set(study_of.values()))
    assert len(studies) == 8

    import yaml
    molf_yaml_path = Path("/ssd/repo/morphot_flow/explore/v2/molf_audit/molf_genes.yaml")
    if not molf_yaml_path.exists():
        molf_yaml_path = Path("/ssd/molf_genes.yaml")
    molf_vocab = yaml.safe_load(molf_yaml_path.read_text())["genes"]
    molf_idx = {g: j for j, g in enumerate(molf_vocab)}

    log("Loading all 39 P1 sections (spots, counts, MoLF, STPath, 4 encoders)...")
    sec_raw = {}
    study_genes = defaultdict(set)
    for i in sids:
        sp = np.load(P1_CACHE / "spots" / f"{i}.npz")
        X = sparse.load_npz(P1_CACHE / "spots" / f"{i}.counts.npz")
        rd = np.load(P1_CACHE / "ridge" / f"{i}.npz")
        mo = np.load(P1_CACHE / "molf" / f"{i}.npz")
        st = np.load(WORK_P1 / i / "stpath.npz")
        sto = np.load(WORK_P1 / i / "stpath_others.npz")

        genes_r = [str(g) for g in rd["genes"]]
        study_genes[study_of[i]].update(genes_r)
        sp_genes = [str(g) for g in sp["genes"]]
        sp_pos = {g: k for k, g in enumerate(sp_genes)}
        C_all = X[:, [sp_pos[g] for g in genes_r]].toarray().astype(np.float64)

        orig_idx = st["orig_indices"].astype(np.int64)
        st_genes = [str(g) for g in st["genes"]]
        assert st_genes == [genes_r[k] for k in orig_idx], f"{i}: STPath gene misalignment"

        feats = {
            "uni2h": np.load(P1_CACHE / "features" / f"{i}.npy").astype(np.float32),
            "gigapath": np.load(WORK_P1 / i / "gigapath.npy").astype(np.float32),
            "dinov2": np.load(WORK_P1 / i / "dinov2.npy").astype(np.float32),
            "phikon": np.load(WORK_P1 / i / "phikon.npy").astype(np.float32),
        }
        for e, arr in feats.items():
            assert arr.shape[0] == len(C_all) and np.isfinite(arr).all(), f"{i}/{e}: bad shape/nan"

        molf_cols = [molf_idx[g] for g in genes_r]
        molf_5 = 0.5 * (mo["m0"][:, molf_cols].astype(np.float64) + mo["m1"][:, molf_cols].astype(np.float64))
        molf_1 = 0.5 * (mo["s0"][:, molf_cols].astype(np.float64) + mo["s1"][:, molf_cols].astype(np.float64))

        sec_raw[i] = {
            "study": study_of[i],
            "genes": genes_r,
            "orig_idx": orig_idx,
            "C": C_all,
            "total": sp["total"].astype(np.float64),
            "um": sp["um"].astype(np.float64),
            "nuc_frac": sp["nuc_frac"].astype(np.float64),
            "tissue": sp["tissue"].astype(np.float64),
            "molf_5": molf_5,
            "molf_1": molf_1,
            "stpath": st["preds"].astype(np.float64),
            "stpath_others": sto["preds"].astype(np.float64),
            "feats": feats,
        }

    log("Preparing LOSO sufficient stats for 4 encoders...")
    enc_data = {}
    for e in ENCODERS:
        enc_data[e] = {
            i: prepare_section_stats(sec_raw[i]["study"], sec_raw[i]["feats"][e], sec_raw[i]["C"], sec_raw[i]["genes"], sec_raw[i]["total"])
            for i in sids
        }

    # Primary: strict LOSO Public Ridge directly on unstandardized log1p(count) targets WITH source-only intercepts
    # PCA-768: centered WITHOUT per-PC Z-scaling, numerical rank cap — parallelized across all 48 (encoder, study) fits!
    pub_preds = {i: {} for i in sids}
    pub_z_preds = {i: {} for i in sids}
    nested_info = {mn: {} for mn in ENC_MODELS}
    nested_info_zscore = {mn: {} for mn in ENC_MODELS}
    training_stats = {}
    pca_rank_below_768 = []

    global _G_ENC_DATA, _G_MOLF_VOCAB, _G_SEC_RAW, _G_STUDY_OF, _G_SIDS
    _G_ENC_DATA = enc_data
    _G_MOLF_VOCAB = set(molf_vocab)
    _G_SEC_RAW = sec_raw
    _G_STUDY_OF = study_of
    _G_SIDS = sids

    loso_jobs = [(mn, st) for mn in ENC_MODELS for st in studies]
    n_loso = min(int(os.environ.get("P1_LOSO_WORKERS", "12")), len(loso_jobs))
    log(f"Running all {len(loso_jobs)} strict LOSO Public Ridge fits in parallel with {n_loso} CPU workers...")
    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=n_loso, mp_context=ctx) as ex:
        for model_name, st, info, info_z, preds_rc, preds_z, tr_stat, rlog in ex.map(_fit_one_loso_job, loso_jobs):
            nested_info[model_name][st] = info
            nested_info_zscore[model_name][st] = info_z
            pca_rank_below_768.extend(rlog)
            if tr_stat is not None:
                training_stats[st] = tr_stat
            for i, (pr, pc) in preds_rc.items():
                pub_preds[i][f"{model_name}_raw"] = pr
                pub_preds[i][f"{model_name}_cp"] = pc
            for i, pz in preds_z.items():
                pub_z_preds[i][f"{model_name}_raw"] = pz

    # Parallelize P1 section scoring across CPU workers
    global _G_PUB_PREDS, _G_PUB_Z_PREDS, _G_TRAINING_STATS, _G_STUDY_GENES
    _G_PUB_PREDS = pub_preds
    _G_PUB_Z_PREDS = pub_z_preds
    _G_TRAINING_STATS = training_stats
    _G_STUDY_GENES = dict(study_genes)

    n_workers = min(int(os.environ.get("P1_WORKERS", "12")), len(sids))
    log(f"Scoring all 39 P1 sections & halves with {n_workers} CPU workers...")
    halves_out = []
    zscore_halves = []
    yield_swaps = defaultdict(list)
    pair_gene_coverage = []
    local_picks_all = {}
    with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        results_by_sid = {}
        for i_r, cov_rec, sec_halves, sec_ys, sec_zh, l_ranks, l_picks in ex.map(_score_one_p1_section, sids):
            results_by_sid[i_r] = (cov_rec, sec_halves, sec_ys, sec_zh, l_ranks, l_picks)
    for i in sids:
        cov_rec, sec_halves, sec_ys, sec_zh, l_ranks, l_picks = results_by_sid[i]
        pair_gene_coverage.append(cov_rec)
        halves_out.extend(sec_halves)
        zscore_halves.extend(sec_zh)
        pca_rank_below_768.extend(l_ranks)
        local_picks_all[i] = l_picks
        for pn, rows in sec_ys.items():
            yield_swaps[pn].extend(rows)

    keys = [(h["sid"], h["h"]) for h in halves_out]
    studies_s, W = study_weights(keys, block_of, study_of)

    def st_vec_from_halves(hlist, arm, metric):
        vals = np.array([h["arms"][arm].get(metric, np.nan) for h in hlist], np.float64)
        out = []
        for st in studies_s:
            w = W[st]
            ok = np.isfinite(vals) & (w > 0)
            if ok.any():
                out.append(float(np.sum(w[ok] * vals[ok]) / np.sum(w[ok])))
            else:
                out.append(float("nan"))
        return np.array(out, np.float64)

    def agg_metric(arm, metric):
        st_vals = st_vec_from_halves(halves_out, arm, metric)
        return {
            "mean": float(np.nanmean(st_vals)),
            "ci95": M.bootstrap_ci(st_vals, seed=0),
            "p_signflip": M.signflip_p(st_vals),
            "positive_studies": int(np.sum(st_vals > 0)),
            "n_studies": int(np.sum(np.isfinite(st_vals))),
            "studies": {st: float(v) for st, v in zip(studies_s, st_vals)},
        }

    def agg_ratio_retention(arm, shuf_key="shuf_unres_r"):
        rv = np.array([h["arms"][arm].get("raw_r", np.nan) for h in halves_out], np.float64)
        sv = np.array([h["arms"][arm].get(shuf_key, np.nan) for h in halves_out], np.float64)
        st_r, st_s = [], []
        for st in studies_s:
            w = W[st]
            ok = np.isfinite(rv) & np.isfinite(sv) & (w > 0)
            if ok.any():
                ws = np.sum(w[ok])
                st_r.append(float(np.sum(w[ok] * rv[ok]) / ws))
                st_s.append(float(np.sum(w[ok] * sv[ok]) / ws))
            else:
                st_r.append(float("nan"))
                st_s.append(float("nan"))
        return M.ratio_retention_summary(st_r, st_s)

    def agg_diff(arm_a, arm_b, metric):
        st_a = st_vec_from_halves(halves_out, arm_a, metric)
        st_b = st_vec_from_halves(halves_out, arm_b, metric)
        d = st_a - st_b
        return {
            "mean": float(np.nanmean(d)),
            "ci95": M.bootstrap_ci(d, seed=1),
            "p_signflip": M.signflip_p(d),
            "positive_studies": int(np.sum(d > 0)),
            "studies": {st: float(v) for st, v in zip(studies_s, d)},
        }

    PRIMARY_METRICS = (
        "raw_r", "cp_full_r", "cp_panel_r", "cp_panel_pred_r",
        "lin_shared", "lin_residual", "lin_partial",
        "spl_shared", "spl_residual", "spl_partial",
        "shuf_unres_r", "shuf_unres_retention_pct",
        "shuf_match_r", "shuf_match_retention_pct",
        "lin_delta_id_unres", "lin_delta_id_res_unres", "spl_delta_id_res_unres",
        "lin_delta_id_match", "lin_delta_id_res_match", "spl_delta_id_res_match",
        "G_s", "G_s_const_pooled", "G_s_const_mean", "G_s_ref_check", "G_s_shuf",
        "delta_G_s_spatial", "delta_G_s_vs_const", "G_s_best_T", "G_s_best_T_val",
        "G_s_common4", "G_s_common4_shuf", "delta_G_s_spatial_common4", "G_s_common4_const_mean",
        "frac_at_floor_1e3", "mean_pred_log1p", "mean_true_log1p", "gene_mean_corr",
        "S_t", "S_t_best", "S_t_best_T", "S_t_concordance",
    )
    ARM_LIST = ["stpath", "stpath_others", "molf_5draws", "molf_1draw", "hne_density", "tissue"] + [
        f"{mn}_{kind}" for mn in ENC_MODELS for kind in ("public", "local")
    ]
    summary = {}
    retention_ratio = {}
    for arm in ARM_LIST:
        summary[arm] = {mt: agg_metric(arm, mt) for mt in PRIMARY_METRICS}
        retention_ratio[arm] = {
            "unres": agg_ratio_retention(arm, "shuf_unres_r"),
            "match": agg_ratio_retention(arm, "shuf_match_r"),
        }

    # Historical Z-score Public Ridge correlations (preserved separately)
    public_zscore_corr = {}
    for mn in ENC_MODELS:
        arm_z = f"{mn}_public_zscore"
        public_zscore_corr[arm_z] = {}
        for mt in ("raw_r", "cp_full_r", "cp_panel_r", "lin_shared", "lin_residual", "spl_residual"):
            st_vals = st_vec_from_halves(zscore_halves, arm_z, mt)
            public_zscore_corr[arm_z][mt] = {
                "mean": float(np.nanmean(st_vals)),
                "ci95": M.bootstrap_ci(st_vals, seed=0),
                "studies": {st: float(v) for st, v in zip(studies_s, st_vals)},
            }

    cp_summary = {
        f"{mn}_{kind}_cp": {mt: agg_metric(f"{mn}_{kind}_cp", mt) for mt in ("cp_full_r", "cp_panel_r")}
        for mn in ENC_MODELS for kind in ("public", "local")
    }

    contrasts = {}
    for a, b in (
        ("stpath", "molf_5draws"), ("stpath", "uni2h_public"), ("stpath", "gigapath_public"),
        ("stpath", "hne_density"), ("stpath", "stpath_others"),
        ("molf_5draws", "uni2h_public"), ("molf_5draws", "hne_density"),
        ("gigapath_public", "dinov2_public"), ("uni2h_public", "dinov2_public"),
        ("phikon_public", "dinov2_public"), ("gigapath_public", "uni2h_public"),
        ("gigapath_local", "dinov2_local"), ("uni2h_local", "dinov2_local"),
        ("phikon_local", "dinov2_local"), ("gigapath_local", "uni2h_local"),
        ("gigapath_pca768_local", "dinov2_local"), ("uni2h_pca768_local", "dinov2_local"),
        ("gigapath_pca768_local", "uni2h_pca768_local"),
    ):
        contrasts[f"{a}__minus__{b}"] = {
            mt: agg_diff(a, b, mt)
            for mt in ("raw_r", "cp_full_r", "cp_panel_r", "lin_residual", "spl_residual", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "G_s_common4", "delta_G_s_spatial", "S_t")
        }

    dissociation = {}
    DISSOC_METRICS = ("raw_r", "cp_full_r", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "S_t")
    DISSOC_PAIRS = [
        ("gigapath", "dinov2"), ("uni2h", "dinov2"), ("phikon", "dinov2"),
        ("gigapath", "phikon"), ("uni2h", "phikon"), ("gigapath", "uni2h"),
        ("gigapath_pca768", "dinov2"), ("uni2h_pca768", "dinov2"),
        ("gigapath_pca768", "uni2h_pca768"),
    ]
    for e, f in DISSOC_PAIRS:
        row = {}
        for mt in DISSOC_METRICS:
            gap_e = st_vec_from_halves(halves_out, f"{e}_local", mt) - st_vec_from_halves(halves_out, f"{e}_public", mt)
            gap_f = st_vec_from_halves(halves_out, f"{f}_local", mt) - st_vec_from_halves(halves_out, f"{f}_public", mt)
            dd = gap_e - gap_f
            row[mt] = {
                "mean_gap_e": float(np.nanmean(gap_e)),
                "mean_gap_f": float(np.nanmean(gap_f)),
                "diff_in_diff": float(np.nanmean(dd)),
                "ci95": M.bootstrap_ci(dd, seed=7),
                "p_signflip": M.signflip_p(dd),
                "positive_studies": int(np.sum(dd > 0)),
                "studies": {st: float(v) for st, v in zip(studies_s, dd)},
            }
        dissociation[f"{e}_vs_{f}"] = row

    ys_summary = {}
    for pair_name, rows in yield_swaps.items():
        pair_out = {}
        for cell in ("qA_TA", "qA_TB", "qB_TA", "qB_TB"):
            cell_out = {}
            for mt in ("raw_r", "G_s", "S_t", "concordance", "mean_log1p_pred"):
                v = np.array([r["cells"][cell].get(mt, np.nan) for r in rows], np.float64)
                st_v = np.array([float(np.nansum(W[st] * v) / np.maximum(np.sum(W[st][np.isfinite(v)]), 1e-12)) for st in studies_s])
                cell_out[mt] = float(np.nanmean(st_v))
            pair_out[cell] = cell_out
        ys_summary[pair_name] = pair_out

    result = {
        "schema_version": 2,
        "repairs": [
            "p1_public_ridge_unstandardized_log1p_with_intercepts",
            "p1_public_zscore_corr_preserved_separately",
            "p1_common_support_pref_ge4_studies",
            "marginal_bias_and_floor_1e3_diagnostics",
            "pca768_centered_unscaled_nested_inner_cv_rank_capped",
            "sha256_deterministic_seeds",
            "ratio_of_means_retention_pct",
        ],
        "cohort": "P1_Xenium_external",
        "provenance": "PROVEN_DISJOINT",
        "n_studies": len(studies_s),
        "n_sections": len(sids),
        "n_halves": len(halves_out),
        "studies": studies_s,
        "study_provenance": P1_STUDY_PROVENANCE,
        "gene_coverage": pair_gene_coverage,
        "nested_loso_cv": nested_info,
        "nested_loso_cv_zscore": nested_info_zscore,
        "local_picks": local_picks_all,
        "pca_rank_below_768": pca_rank_below_768,
        "summary": summary,
        "retention_ratio": retention_ratio,
        "public_zscore_corr": public_zscore_corr,
        "cp_trained_ridge": cp_summary,
        "contrasts": contrasts,
        "scaling_transfer_dissociation": dissociation,
        "yield_swap": ys_summary,
        "elapsed_s": round(time.time() - t0, 1),
    }
    OUT_PATH.write_text(json.dumps(result, indent=1))
    log(f"P1_ANALYSIS_DONE elapsed={result['elapsed_s']}s pca_rank<768_events={len(pca_rank_below_768)} -> {OUT_PATH}")


if __name__ == "__main__":
    main()
