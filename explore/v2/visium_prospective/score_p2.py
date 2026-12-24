"""Frozen Priority 2 scorer (PROTOCOL.md P2-v1.1).  Pure numpy / scipy / scikit-learn; reads arrays handed to it and
nothing else, so it can be exercised end to end on synthetic data before any count matrix of the three cohorts is opened.

Sections of the module
  1. Pearson with an explicit "undefined" convention
  2. Exact projector decomposition  r = r_shared + r_residual  (covariate sets: H&E density, retrospective RNA, tissue
     fraction alone, joint tissue fraction + density)
  3. Common valid-map mask (A0 never vetoes) and zero-score sensitivity
  4. Correct-gene vs shuffled-gene scores: exact expectation over unrestricted and expression-matched derangements
  5. Spot sets: E_full, tissue_fraction >= 0.90 / 0.95, eroded interior, identical rows for every model
  6. Donor aggregation, exact sign-flip test, donor-cluster bootstrap, Holm
  7. Hypotheses H1-H4
  8. Trust gate with the four Batique controls
"""
import hashlib
import itertools
import zlib

import numpy as np

TOL = 1e-12
SANITY_TOL = 1e-9


def seed_for(section, purpose):
    return int(hashlib.sha256(f"P2-v1|{section}|{purpose}".encode()).hexdigest()[:8], 16)


# ----------------------------------------------------------------------------- 1. Pearson
def is_const(x, axis=0):
    """True where a column has (numerically) zero variance."""
    x = np.asarray(x, float)
    sd = x.std(axis=axis)
    scale = np.maximum(1.0, np.abs(x).max(axis=axis))
    return (sd <= TOL * scale) | ~np.isfinite(sd)


def pearson(p, y):
    """Vectorised over columns; NaN (undefined) if either column is constant. Never returns 0 or 1 for a constant."""
    p = np.asarray(p, float)
    y = np.asarray(y, float)
    if p.ndim == 1:
        p = p[:, None]
    if y.ndim == 1:
        y = y[:, None]
    pc, yc = p - p.mean(0), y - y.mean(0)
    den = np.sqrt((pc ** 2).sum(0) * (yc ** 2).sum(0))
    out = (pc * yc).sum(0) / np.where(den > 0, den, 1.0)
    bad = is_const(p) | is_const(y)
    out[bad] = np.nan
    return out


# ----------------------------------------------------------------------------- 2. decomposition
def natural_spline_columns(x, interior_q=(0.25, 0.50, 0.75)):
    """Natural cubic spline basis (Hastie-Tibshirani-Friedman 5.2.1) without the constant: 4 columns for 3 interior knots.
    Knots: min, section quantiles, max.  Falls back to fewer knots if quantiles tie."""
    x = np.asarray(x, float)
    kn = np.unique(np.r_[x.min(), np.quantile(x, interior_q), x.max()])
    K = len(kn)
    if K < 3:
        return x[:, None]
    d = lambda k: (np.maximum(x - kn[k], 0) ** 3 - np.maximum(x - kn[-1], 0) ** 3) / (kn[-1] - kn[k])
    cols = [x] + [d(k) - d(K - 2) for k in range(K - 2)]
    return np.column_stack(cols)


def binned_columns(x, nbins=20):
    x = np.asarray(x, float)
    edges = np.unique(np.quantile(x, np.linspace(0, 1, nbins + 1)[1:-1]))
    b = np.searchsorted(edges, x, side="right")
    return np.eye(len(edges) + 1)[b][:, 1:]


def projector_basis(covariates, smoother="spline"):
    """Orthonormal basis Q (n x k) of span{1, smooth(covariate_1), ..., smooth(covariate_c)}.  covariates: (n,) or (n, c)."""
    C = np.asarray(covariates, float)
    if C.ndim == 1:
        C = C[:, None]
    f = natural_spline_columns if smoother == "spline" else binned_columns
    A = np.column_stack([np.ones(len(C))] + [f(C[:, j]) for j in range(C.shape[1])])
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    return U[:, s > s[0] * 1e-10]


def decompose(P, Y, Q):
    """r = r_shared + r_residual, both divided by the ORIGINAL norms ||P-mean||, ||Y-mean||.
    P, Y: (n,) or (n, G) same shape.  Returns dict of (G,) arrays; NaN where P or Y is constant."""
    P = np.asarray(P, float)
    Y = np.asarray(Y, float)
    if P.ndim == 1:
        P, Y = P[:, None], Y[:, None]
    pc, yc = P - P.mean(0), Y - Y.mean(0)
    den = np.sqrt((pc ** 2).sum(0) * (yc ** 2).sum(0))
    den1 = np.where(den > 0, den, 1.0)
    Ph, Yh = Q @ (Q.T @ P), Q @ (Q.T @ Y)
    Pp, Yp = P - Ph, Y - Yh                       # zero-mean because the constant lies in span(Q)
    sh = ((Ph - Ph.mean(0)) * (Yh - Yh.mean(0))).sum(0)
    rs = (Pp * Yp).sum(0)
    bad = is_const(P) | is_const(Y)
    npp, nyp = np.sqrt((Pp ** 2).sum(0)), np.sqrt((Yp ** 2).sum(0))
    partial = np.where((npp > TOL) & (nyp > TOL), rs / np.where(npp * nyp > 0, npp * nyp, 1.0), np.nan)
    out = {"r": (pc * yc).sum(0) / den1, "shared": sh / den1, "residual": rs / den1, "partial": partial}
    for k in out:
        out[k] = np.where(bad, np.nan, out[k])
    return out


def identity_gap(d):
    return np.nanmax(np.abs(d["r"] - d["shared"] - d["residual"]))


def decompose_retrospective(P, Y, T, c_bg=None, smoother="spline"):
    """Covariate (b): D_g = log1p(T_b - c_bg), different for every gene, so one projector per gene."""
    P, Y = np.asarray(P, float), np.asarray(Y, float)
    G = Y.shape[1]
    out = {k: np.full(G, np.nan) for k in ("r", "shared", "residual", "partial")}
    for g in range(G):
        D = np.log1p(np.maximum(T - c_bg[:, g], 0)) if c_bg is not None else np.log1p(T)
        d = decompose(P[:, g], Y[:, g], projector_basis(D, smoother))
        for k in out:
            out[k][g] = d[k][0]
    return out


# ----------------------------------------------------------------------------- 3. valid-map mask
def common_valid_mask(outcome_ok, pred_ok, exclude=("A0",), veto_cap=0.01):
    """outcome_ok: (G,) bool.  pred_ok: {arm: (G,) bool}.  A0 (constant predictor) is never part of the mask.
    Primary mask = outcome-defined genes AND defined for every other arm in the comparison.  An arm whose constant
    predictions remove more than `veto_cap` of the outcome-defined universe loses its veto (and is listed), so one failing
    learned model cannot silently delete hard genes for all competitors."""
    arms = [a for a in pred_ok if a not in exclude]
    n_out = max(int(outcome_ok.sum()), 1)
    vetoing, dropped = [], []
    mask = outcome_ok.copy()
    for a in arms:
        lost = int((outcome_ok & ~pred_ok[a]).sum())
        if lost / n_out > veto_cap:
            dropped.append((a, lost))
        else:
            vetoing.append(a)
            mask &= pred_ok[a]
    report = {a: int((outcome_ok & ~pred_ok[a]).sum()) for a in arms}
    return mask, {"constant_prediction_failures": report, "veto_removed_for": dropped, "n_universe": int(outcome_ok.sum()),
                  "n_common": int(mask.sum())}


def zero_score(values, outcome_ok):
    """Priority 1 convention: an undefined map of an outcome-defined gene scores 0."""
    v = np.where(np.isfinite(values), values, 0.0)
    return np.where(outcome_ok, v, np.nan)


# ----------------------------------------------------------------------------- 4. shuffled genes
def cross_scores(P, Y, Q):
    """R[g', g] = corr(P_g', Y_g), R_res[g', g] = residual contribution with ORIGINAL norms.  Covariate-(a) style (one Q)."""
    P, Y = np.asarray(P, float), np.asarray(Y, float)
    pc, yc = P - P.mean(0), Y - Y.mean(0)
    npc, nyc = np.sqrt((pc ** 2).sum(0)), np.sqrt((yc ** 2).sum(0))
    Pp, Yp = P - Q @ (Q.T @ P), Y - Q @ (Q.T @ Y)
    den = np.outer(npc, nyc)
    den = np.where(den > 0, den, np.nan)
    return (pc.T @ yc) / den, (Pp.T @ Yp) / den


def merge_small_groups(labels, genes_ok, min_size=2):
    """Strata with < min_size valid genes are merged into the nearest stratum by label order (deterministic)."""
    lab = np.array(labels, dtype=object)
    ok = np.asarray(genes_ok)
    out = lab.copy()
    vals = sorted({l for l, o in zip(lab, ok) if o}, key=str)
    for v in vals:
        n = sum(1 for l, o in zip(out, ok) if o and l == v)
        if n < min_size:
            alive = sorted({l for l, o in zip(out, ok) if o and l != v}, key=str)
            if alive:
                nxt = next((a for a in alive if str(a) > str(v)), alive[-1])
                out[(out == v)] = nxt
    return out


def shuffle_expectation(R, ok, strata=None):
    """E over uniformly random derangements of the correct-gene score: for a uniform derangement pi, pi(g) is uniform over the
    other genes of the stratum, so E_pi R[pi(g), g] = mean_{g' != g in stratum} R[g', g] EXACTLY.  strata=None: unrestricted."""
    G = R.shape[0]
    E = np.full(G, np.nan)
    idx = np.where(ok)[0]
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


def derangement(n, rng):
    while True:
        p = rng.permutation(n)
        if not np.any(p == np.arange(n)):
            return p


def shuffle_mc(R, ok, strata, draws=200, seed=0):
    """Monte-Carlo check of shuffle_expectation (200 draws, derangement within strata)."""
    rng = np.random.default_rng(seed)
    idx = np.where(ok)[0]
    st = np.zeros(len(R), dtype=object) if strata is None else np.asarray(strata, dtype=object)
    acc = np.zeros(len(R))
    for _ in range(draws):
        for v in {s for s in st[idx]}:
            gi = idx[st[idx] == v]
            if len(gi) < 2:
                continue
            acc[gi] += R[gi[derangement(len(gi), rng)], gi]
    out = acc / draws
    out[~ok] = np.nan
    return out


def delta_identity(Rtot, Rres, ok, strata=None):
    """Delta_id (total) and Delta_id,res (residual contribution) per gene: correct-gene score minus the expected shuffled one."""
    d_tot = np.diag(Rtot) - shuffle_expectation(Rtot, ok, strata)
    d_res = np.diag(Rres) - shuffle_expectation(Rres, ok, strata)
    d_tot[~ok], d_res[~ok] = np.nan, np.nan
    return d_tot, d_res


# ----------------------------------------------------------------------------- 5. spot sets
def spot_sets(tissue_fraction, interior_eroded, eligible=None, split_gap_ok=None):
    """Row selections that are computed ONCE per section and applied identically to every model and every statistic."""
    tf = np.asarray(tissue_fraction, float)
    el = np.ones(len(tf), bool) if eligible is None else np.asarray(eligible, bool)
    sets = {"E_full": el & (tf >= 0.50), "tf90": el & (tf >= 0.90), "tf95": el & (tf >= 0.95),
            "interior_eroded": el & np.asarray(interior_eroded, bool) & (tf >= 0.50)}
    if split_gap_ok is not None:
        g = np.asarray(split_gap_ok, bool)
        sets = {**sets, **{k + "_gap": v & g for k, v in list(sets.items())}}
    return sets


def covariate_variants(density, tissue_fraction):
    """The five covariate sets of the interior analysis (PROTOCOL 5.3)."""
    return {"density": np.asarray(density, float), "tissue_fraction": np.asarray(tissue_fraction, float),
            "joint": np.column_stack([density, tissue_fraction])}


def score_section(Y, preds, covariates, rows, strata=None, smoother="spline"):
    """Score every arm on identical rows and the common valid-map mask.
    Y (n,G) targets; preds {arm: (n,G)}; covariates {name: (n,) or (n,c)}; rows (n,) bool; strata (G,) labels or None.
    Returns per-arm dict of per-gene arrays for every covariate, plus mask report."""
    Y = np.asarray(Y, float)[rows]
    pr = {a: np.asarray(p, float)[rows] for a, p in preds.items()}
    out_ok = ~is_const(Y)
    pred_ok = {a: ~is_const(p) for a, p in pr.items()}
    mask, rep = common_valid_mask(out_ok, pred_ok)
    res = {"mask": mask, "mask_report": rep, "arms": {}, "n_rows": int(rows.sum())}
    for cname, C in covariates.items():
        Cr = np.asarray(C, float)[rows]
        Q = projector_basis(Cr, smoother)
        for a, p in pr.items():
            if a == "A0":
                continue
            d = decompose(p, Y, Q)
            d["identity_gap"] = float(identity_gap(d)) if np.isfinite(d["r"]).any() else 0.0
            res["arms"].setdefault(a, {})[cname] = d
            if cname == "density" and mask.sum() >= 2:
                R, Rr = cross_scores(p[:, mask], Y[:, mask], Q)
                sub_strata = None if strata is None else np.asarray(strata, dtype=object)[mask]
                ok = np.ones(mask.sum(), bool)
                dt_u, dr_u = delta_identity(R, Rr, ok, None)
                res["arms"][a]["shuffle_unrestricted"] = {"expected_r": shuffle_expectation(R, ok, None), "delta_total": dt_u, "delta_residual": dr_u}
                if sub_strata is not None:
                    sm = merge_small_groups(sub_strata, ok)
                    dt_m, dr_m = delta_identity(R, Rr, ok, sm)
                    res["arms"][a]["shuffle_matched"] = {"expected_r": shuffle_expectation(R, ok, sm), "delta_total": dt_m, "delta_residual": dr_m}
    return res


# ----------------------------------------------------------------------------- 6. inference
def donor_means(section_values, section_donor):
    """Equal weight over sections inside a donor, equal weight over donors."""
    by = {}
    for s, v in section_values.items():
        by.setdefault(section_donor[s], []).append(v)
    return {d: float(np.mean(v)) for d, v in by.items()}


def sign_flip_p(x, max_exact=22, seed=0, mc=200000):
    """Two-sided exact sign-flip test of mean(x)=0 (enumerates 2^n signs for n <= 22; else Monte Carlo)."""
    x = np.asarray(x, float)
    n = len(x)
    obs = abs(x.mean())
    if n <= max_exact:
        signs = np.array(list(itertools.product((-1, 1), repeat=n)), float)
        m = np.abs(signs @ x) / n
        return float(np.mean(m >= obs - 1e-12))
    rng = np.random.default_rng(seed)
    s = rng.choice((-1.0, 1.0), size=(mc, n))
    return float((1 + np.sum(np.abs(s @ x) / n >= obs - 1e-12)) / (mc + 1))


def min_attainable_p(n):
    return 2.0 ** (1 - n)


def cluster_bootstrap_ci(x, cohort_id, draws=10000, alpha=0.05):
    x = np.asarray(x, float)
    rng = np.random.default_rng(zlib.crc32(cohort_id.encode()))
    m = x[rng.integers(0, len(x), size=(draws, len(x)))].mean(1)
    return float(np.quantile(m, alpha / 2)), float(np.quantile(m, 1 - alpha / 2))


def holm(pvals, alpha=0.05):
    names = sorted(pvals, key=pvals.get)
    out, still = {}, True
    for i, k in enumerate(names):
        thr = alpha / (len(names) - i)
        still = still and pvals[k] <= thr
        out[k] = {"p": pvals[k], "threshold": thr, "reject": bool(still)}
    return out


# ----------------------------------------------------------------------------- 7. hypotheses
def h1_donor_stat(r_shuffle, r_correct):
    """d_i = r_shuffle,i - 0.5 * r_correct,i  (unrestricted shuffle of the A3 maps, raw target, E_full)."""
    return {d: r_shuffle[d] - 0.5 * r_correct[d] for d in r_correct}


def test_contrast(donor_values, cohort_id):
    d = sorted(donor_values)
    x = np.array([donor_values[k] for k in d])
    lo, hi = cluster_bootstrap_ci(x, cohort_id)
    return {"n_donors": len(x), "mean": float(x.mean()), "p_signflip": sign_flip_p(x), "min_p": min_attainable_p(len(x)),
            "ci95_cluster_bootstrap": [lo, hi], "positive_donors": int((x > 0).sum())}


def hypotheses(donor_stats, cohort_id):
    """donor_stats: {'H1': {donor: d_i}, 'H2': {...}, 'H3': {...}, 'H4': {...}}.  Holm family of four, alpha 0.05."""
    res = {h: test_contrast(v, cohort_id) for h, v in donor_stats.items()}
    res["holm"] = holm({h: res[h]["p_signflip"] for h in donor_stats})
    return res


# ----------------------------------------------------------------------------- 8. trust gate + Batique controls
RUNGS = {"G-i": ["hist_mean"], "G-ii": ["pred_mean", "pred_prev"], "G-iii": ["pred_sd"],
         "G-iv": ["hist_mean", "pred_sd"], "G-iv'": ["hist_mean", "pred_sd", "pred_mean", "pred_prev"],
         "G-v": ["hist_mean", "pred_sd", "pred_mean", "pred_prev", "disagree"]}       # G-v is exploratory only (no clean ensemble holdout)
CONFIRMATORY_RUNGS = ("G-i", "G-iv", "G-iv'")


def auac(score, r):
    """Area under the accuracy-coverage curve: mean over k of the mean r of the k best-scored maps (ties keep input order)."""
    score, r = np.asarray(score, float), np.asarray(r, float)
    ok = np.isfinite(score) & np.isfinite(r)
    order = np.argsort(-score[ok], kind="stable")
    c = np.cumsum(r[ok][order]) / np.arange(1, ok.sum() + 1)
    return float(c.mean()) if ok.any() else float("nan")


def leave_group_out_history(records):
    """Fold-clean historical features.  records: list of dict(gene, group, r) from HISTORICAL sections only.
    For record i the table is built from records whose group differs from group_i, so a map never sees its own donor / study
    (nor the held-out group inside an inner validation fold, when the caller passes only the inner-training records).
    Returns arrays hist_mean, hist_n aligned with records (NaN where no other group measured the gene)."""
    genes = np.array([r["gene"] for r in records])
    grp = np.array([r["group"] for r in records])
    rr = np.array([r["r"] for r in records], float)
    hm, hn = np.full(len(records), np.nan), np.zeros(len(records), int)
    for g in np.unique(genes):
        ig = np.where(genes == g)[0]
        for i in ig:
            o = ig[grp[ig] != grp[i]]
            o = o[np.isfinite(rr[o])]
            if len(o):
                hm[i], hn[i] = rr[o].mean(), len(o)
    return hm, hn


def history_for_target(records, gene_list, exclude_groups=()):
    """History for a NEW cohort or held-out group: only records from groups not in exclude_groups."""
    ex = set(exclude_groups)
    by = {}
    for r in records:
        if r["group"] not in ex and np.isfinite(r["r"]):
            by.setdefault(r["gene"], []).append(r["r"])
    return np.array([np.mean(by[g]) if g in by else np.nan for g in gene_list])


def _estimator(task, seed=0):
    from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
    kw = dict(max_depth=3, max_iter=150, learning_rate=0.08, random_state=seed, min_samples_leaf=20)
    return HistGradientBoostingClassifier(**kw) if task == "clf" else HistGradientBoostingRegressor(**kw)


class Gate:
    """One rung, one checkpoint.  Every rung uses the SAME flexible estimator (gradient-boosted trees), so a nonlinear
    dependence on the predicted mean is controlled in the baseline too (Batique control 2)."""

    def __init__(self, rung, task="reg", names=None, seed=0):
        self.rung, self.task, self.names, self.seed = rung, task, names, seed

    def _x(self, F):
        return np.column_stack([np.asarray(F[c], float) for c in RUNGS[self.rung]])

    def fit(self, F, y):
        X, y = self._x(F), np.asarray(y, float)
        ok = np.isfinite(y)
        self.m = _estimator(self.task, self.seed).fit(X[ok], (y[ok] >= 0.15).astype(int) if self.task == "clf" else y[ok])
        return self

    def score(self, F):
        X = self._x(F)
        ok = np.all(np.isfinite(X), 1)
        s = np.full(len(X), np.nan)
        if ok.any():
            s[ok] = self.m.predict_proba(X[ok])[:, 1] if self.task == "clf" else self.m.predict(X[ok])
        return s


def checkpoint_training_target(molf_r_by_checkpoint, checkpoint):
    """Trust-gate target = the MoLF checkpoint's OWN outcome r(MoLF_c, raw target) on that checkpoint's clean holdout.
    The public-ridge default of trust_gate/evaluate.py (label 'public') is never used for P2."""
    assert checkpoint in molf_r_by_checkpoint and checkpoint in (0, 1)
    return molf_r_by_checkpoint[checkpoint]


def calibration_report(prob, z, donor, tau, min_donors=5, min_maps=100, max_donor_share=0.25, min_coverage=0.01, bins=10):
    """Calibration of the probability gate with every failure mode defined in advance:
    missing probabilities -> rejected and counted; ties at tau -> accepted (>=) and counted; donors with zero accepted maps ->
    listed, excluded from the donor-weighted precision; ECE: 10 equal-width bins on [0,1], accepted-or-not all maps;
    a calibration FAILURE is declared if accepted donors < min_donors, accepted maps < min_maps, one donor holds more than
    max_donor_share of the accepted maps, or coverage < min_coverage."""
    p, z, donor = np.asarray(prob, float), np.asarray(z, float), np.asarray(donor)
    miss = ~np.isfinite(p)
    acc = (~miss) & (p >= tau)
    n, na = len(p), int(acc.sum())
    out = {"tau": tau, "n_maps": n, "n_missing_probability": int(miss.sum()), "n_ties_at_tau": int((~miss & (np.abs(p - tau) < 1e-12)).sum()),
           "n_accepted": na, "coverage": na / max(n, 1)}
    donors = sorted(set(donor))
    per = {}
    for d in donors:
        m = donor == d
        a = acc & m
        per[d] = {"n_maps": int(m.sum()), "n_accepted": int(a.sum()), "precision": float(z[a].mean()) if a.any() else None,
                  "share_of_accepted": float(a.sum() / na) if na else 0.0}
    out["per_donor"] = per
    out["zero_acceptance_donors"] = [d for d in donors if per[d]["n_accepted"] == 0]
    out["accepted_donors"] = sum(1 for d in donors if per[d]["n_accepted"] > 0)
    prec = [v["precision"] for v in per.values() if v["precision"] is not None]
    out["precision_pooled"] = float(z[acc].mean()) if na else None
    out["precision_donor_weighted"] = float(np.mean(prec)) if prec else None
    out["mean_predicted_prob_accepted"] = float(p[acc].mean()) if na else None
    out["shortfall_pred_minus_obs"] = (out["mean_predicted_prob_accepted"] - out["precision_pooled"]) if na else None
    ok = ~miss
    b = np.minimum((p[ok] * bins).astype(int), bins - 1)
    ece = 0.0
    for k in range(bins):
        m = b == k
        if m.any():
            ece += m.mean() * abs(p[ok][m].mean() - z[ok][m].mean())
    out["ece"] = float(ece)
    out["brier"] = float(np.mean((p[ok] - z[ok]) ** 2)) if ok.any() else None
    out["max_donor_share"] = max([v["share_of_accepted"] for v in per.values()] or [0.0])
    reasons = []
    if out["accepted_donors"] < min_donors:
        reasons.append("accepted_donors<min")
    if na < min_maps:
        reasons.append("accepted_maps<min")
    if out["max_donor_share"] > max_donor_share:
        reasons.append("one_donor_dominates")
    if out["coverage"] < min_coverage:
        reasons.append("coverage<1%")
    out["calibration_failure"] = reasons
    out["absolute_precision_transfers"] = (not reasons) and out["precision_pooled"] is not None and out["precision_pooled"] >= tau - 0.05
    return out


def rung_table(F, r, checkpoint_gates):
    """AUAC of every confirmatory rung for one checkpoint on one cohort (raw r as the outcome)."""
    return {rung: auac(checkpoint_gates[rung].score(F), r) for rung in CONFIRMATORY_RUNGS}


def mean_isolation_contrast(auac_iv_prime, auac_iv):
    """Batique control 1: G-iv' vs G-iv (the predicted mean/prevalence contribution alone), not G-iv' vs G-i."""
    return {d: auac_iv_prime[d] - auac_iv[d] for d in auac_iv}


# ----------------------------------------------------------------------------- sanity checks that halt the run
def sanity_checks(rng_seed=0, n=400, G=12):
    """Run on synthetic arrays before every real run; raises AssertionError on any failure (PROTOCOL 5)."""
    rng = np.random.default_rng(rng_seed)
    D = rng.normal(size=n)
    Y = 0.6 * D[:, None] + rng.normal(size=(n, G))
    P = 0.4 * D[:, None] + rng.normal(size=(n, G))
    Q = projector_basis(D)
    d = decompose(P, Y, Q)
    assert identity_gap(d) < SANITY_TOL, "identity"
    assert np.isnan(pearson(np.full(n, 3.0), Y[:, 0])[0]), "A0 must be undefined"
    d1 = decompose(Y, Y, Q)
    assert np.allclose(d1["r"], 1) and np.allclose(d1["shared"] + d1["residual"], 1), "P=Y"
    dA1 = decompose(np.repeat(D[:, None], G, 1), Y, Q)
    assert np.nanmax(np.abs(dA1["residual"])) < SANITY_TOL, "A1 residual with covariate (a)"
    T = np.exp(rng.normal(size=n))
    c = rng.poisson(1.0, size=(n, G)).astype(float)
    dA2 = decompose_retrospective(np.log1p(np.maximum(T[:, None] - c, 0)), np.log1p(c), T, c)
    assert np.nanmax(np.abs(dA2["residual"])) < SANITY_TOL, "A2 residual with covariate (b)"
    return True
