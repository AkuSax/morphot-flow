"""Donor-disjoint slide classification probe, LOSO feasibility, and confounding diagnostics (s03).

Implements Requirements 12–15 of ``features-s03``:
- Donor-disjoint leave-one-donor-out cross-validated slide classification probe.
- Disease-stratified (``IPF``-only and ``Control``-only) donor-disjoint slide diagnostics with
  explicit underpowered/empty cell reporting.
- Slide x disease donor/sample/tile imbalance quantification (including coded ``b1-s01`` metadata)
  and explicit identification of infeasible leave-one-slide-out (LOSO) comparisons (e.g., ``TMA2``
  for balanced ``k=8`` draws).
- ``assess_harmful_slide_dependence`` combining (a) donor-disjoint slide probe accuracy,
  (b) cross-slide within-sample PCC residual permutation test, and (c) training-fitted linear
  slide-subspace projection ablation — ensuring slide predictability alone is never misread as
  invalidating within-sample RNA prediction (``challenge-s02`` ``C04``).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.types import (
    ROOT,
    validate_1d_id_array,
    validate_2d_float_array,
)


def _balanced_accuracy(y_true: Sequence[str], y_pred: Sequence[str], classes: Sequence[str]) -> float:
    recalls: list[float] = []
    for cls in classes:
        idx = [i for i, y in enumerate(y_true) if y == cls]
        if not idx:
            continue
        recalls.append(sum(1 for i in idx if y_pred[i] == cls) / len(idx))
    return float(np.mean(recalls)) if recalls else 0.0


def _lodo_nearest_centroid_predictions(
    X: np.ndarray,
    slides: np.ndarray,
    donors: np.ndarray,
    unique_donors: list[str],
    unique_slides: list[str],
) -> tuple[list[str], list[str], list[str], list[str]]:
    """Run leave-one-donor-out nearest-centroid classification with in-fold standardization.

    Returns ``(tile_y_true, tile_y_pred, donor_y_true, donor_y_pred)``.
    No donor ever spans train and test of any fold.
    """
    tile_true: list[str] = []
    tile_pred: list[str] = []
    donor_true: list[str] = []
    donor_pred: list[str] = []

    for held_donor in unique_donors:
        test_mask = donors == held_donor
        train_mask = ~test_mask
        train_slides = slides[train_mask]
        present_train_slides = [sl for sl in unique_slides if np.any(train_slides == sl)]
        if len(present_train_slides) < 2:
            # Cannot evaluate slide discrimination if held-out donor is the only donor on its slide
            # or fewer than 2 classes remain in train.
            continue

        X_tr = X[train_mask]
        X_te = X[test_mask]
        mu = np.mean(X_tr, axis=0, keepdims=True)
        sd = np.std(X_tr, axis=0, keepdims=True)
        sd_safe = np.where(sd > 1e-8, sd, 1.0)
        Z_tr = (X_tr - mu) / sd_safe
        Z_te = (X_te - mu) / sd_safe

        centroids = np.vstack(
            [np.mean(Z_tr[train_slides == sl], axis=0) for sl in present_train_slides]
        )
        # Squared Euclidean distance to each centroid: [n_test, n_classes]
        dists = np.sum((Z_te[:, None, :] - centroids[None, :, :]) ** 2, axis=2)
        pred_idx = np.argmin(dists, axis=1)
        preds = [present_train_slides[int(j)] for j in pred_idx]
        trues = slides[test_mask].tolist()

        tile_true.extend(trues)
        tile_pred.extend(preds)

        # Donor-level majority vote (deterministic tie-break by sorted slide name).
        true_donor_slide = Counter(trues).most_common(1)[0][0]
        counts = Counter(preds)
        best_count = max(counts.values())
        pred_donor_slide = sorted(k for k, v in counts.items() if v == best_count)[0]
        donor_true.append(true_donor_slide)
        donor_pred.append(pred_donor_slide)

    return tile_true, tile_pred, donor_true, donor_pred


def run_donor_disjoint_slide_probe(
    X: Any,
    slide: Sequence[str] | np.ndarray,
    donor: Sequence[str] | np.ndarray,
    *,
    n_permutations: int = 99,
    seed: int = 20261219,
) -> dict[str, Any]:
    """Leave-one-donor-out nearest-centroid slide probe with donor-level permutation null."""
    X_arr = validate_2d_float_array(X, "X", dtype=np.float64)
    n = X_arr.shape[0]
    slides = validate_1d_id_array(slide, "slide", n_rows=n)
    donors = validate_1d_id_array(donor, "donor", n_rows=n)

    unique_donors = sorted(set(donors.tolist()))
    unique_slides = sorted(set(slides.tolist()))
    donor_to_slide: dict[str, str] = {}
    for d, sl in zip(donors.tolist(), slides.tolist()):
        if d in donor_to_slide and donor_to_slide[d] != sl:
            # Record first slide only for permutation mapping; donor-disjoint grouping stays exact.
            continue
        donor_to_slide.setdefault(d, sl)

    slide_donor_counts = Counter(donor_to_slide.values())
    evaluable_slides = [sl for sl in unique_slides if slide_donor_counts[sl] >= 2]

    if len(unique_slides) < 2 or len(evaluable_slides) < 2 or len(unique_donors) < 4:
        return {
            "status": "underpowered",
            "reason": "fewer than 2 slides with >= 2 donors each (or < 4 total donors)",
            "n_tiles": int(n),
            "n_donors": len(unique_donors),
            "n_slides": len(unique_slides),
            "slide_donor_counts": dict(sorted(slide_donor_counts.items())),
            "donor_balanced_accuracy": None,
            "tile_balanced_accuracy": None,
            "chance_level": (1.0 / len(unique_slides)) if unique_slides else None,
            "permutation_p_value": None,
        }

    # Filter strictly to slides that have >= 2 donors so every fold retains all classes.
    keep_mask = np.isin(slides, evaluable_slides)
    X_eval = X_arr[keep_mask]
    s_eval = slides[keep_mask]
    d_eval = donors[keep_mask]
    d_list = sorted(set(d_eval.tolist()))

    t_true, t_pred, d_true, d_pred = _lodo_nearest_centroid_predictions(
        X_eval, s_eval, d_eval, d_list, evaluable_slides
    )
    if not d_true:
        return {
            "status": "underpowered",
            "reason": "no valid leave-one-donor-out folds",
            "n_tiles": int(n),
            "n_donors": len(unique_donors),
            "n_slides": len(unique_slides),
            "slide_donor_counts": dict(sorted(slide_donor_counts.items())),
            "donor_balanced_accuracy": None,
            "tile_balanced_accuracy": None,
            "chance_level": 1.0 / len(evaluable_slides),
            "permutation_p_value": None,
        }

    obs_donor_bal = _balanced_accuracy(d_true, d_pred, evaluable_slides)
    obs_tile_bal = _balanced_accuracy(t_true, t_pred, evaluable_slides)
    obs_donor_acc = float(np.mean([a == b for a, b in zip(d_true, d_pred)]))

    # Donor-level slide label permutation null (never permutes individual tiles independently).
    p_value: float | None = None
    null_mean: float | None = None
    if n_permutations > 0:
        rng = np.random.default_rng(seed)
        base_labels = [donor_to_slide[d] for d in d_list]
        ge_count = 0
        null_scores: list[float] = []
        for _ in range(n_permutations):
            perm_labels = rng.permutation(base_labels).tolist()
            perm_map = dict(zip(d_list, perm_labels))
            s_perm = np.asarray([perm_map[d] for d in d_eval.tolist()], dtype=str)
            _, _, pd_true, pd_pred = _lodo_nearest_centroid_predictions(
                X_eval, s_perm, d_eval, d_list, evaluable_slides
            )
            score = _balanced_accuracy(pd_true, pd_pred, evaluable_slides)
            null_scores.append(score)
            if score >= obs_donor_bal - 1e-12:
                ge_count += 1
        p_value = float((ge_count + 1) / (n_permutations + 1))
        null_mean = float(np.mean(null_scores))

    return {
        "status": "evaluated",
        "n_tiles": int(X_eval.shape[0]),
        "n_donors": len(d_list),
        "n_slides": len(evaluable_slides),
        "evaluable_slides": evaluable_slides,
        "dropped_underpowered_slides": [sl for sl in unique_slides if sl not in evaluable_slides],
        "slide_donor_counts": dict(sorted(slide_donor_counts.items())),
        "donor_accuracy": obs_donor_acc,
        "donor_balanced_accuracy": obs_donor_bal,
        "tile_balanced_accuracy": obs_tile_bal,
        "chance_level": 1.0 / len(evaluable_slides),
        "null_mean_donor_balanced_accuracy": null_mean,
        "permutation_p_value": p_value,
        "n_permutations": int(n_permutations),
    }


def run_disease_stratified_slide_probe(
    X: Any,
    slide: Sequence[str] | np.ndarray,
    donor: Sequence[str] | np.ndarray,
    disease_group: Sequence[str] | np.ndarray,
    *,
    groups: Sequence[str] = ("IPF", "Control"),
    n_permutations: int = 49,
    seed: int = 20261219,
) -> dict[str, Any]:
    """Run donor-disjoint slide probes strictly within each disease stratum."""
    X_arr = validate_2d_float_array(X, "X", dtype=np.float64)
    n = X_arr.shape[0]
    slides = validate_1d_id_array(slide, "slide", n_rows=n)
    donors = validate_1d_id_array(donor, "donor", n_rows=n)
    grps = validate_1d_id_array(disease_group, "disease_group", n_rows=n)

    out: dict[str, Any] = {}
    for idx, g in enumerate(groups):
        mask = grps == g
        if not np.any(mask):
            out[g] = {
                "status": "empty",
                "n_tiles": 0,
                "n_donors": 0,
                "n_slides": 0,
                "donor_balanced_accuracy": None,
                "permutation_p_value": None,
            }
            continue
        out[g] = run_donor_disjoint_slide_probe(
            X_arr[mask],
            slides[mask],
            donors[mask],
            n_permutations=n_permutations,
            seed=seed + 101 * (idx + 1),
        )
    return out


def cramers_v_from_table(table: np.ndarray) -> dict[str, float]:
    """Compute chi-square and Cramér's V from a nonnegative contingency table."""
    obs = np.asarray(table, dtype=np.float64)
    if obs.ndim != 2 or obs.size == 0 or np.any(obs < 0):
        raise ValueError("table must be a non-empty 2D nonnegative matrix")
    total = float(np.sum(obs))
    if total <= 0.0:
        return {"chi2": 0.0, "cramers_v": 0.0}
    row_sums = obs.sum(axis=1, keepdims=True)
    col_sums = obs.sum(axis=0, keepdims=True)
    expected = (row_sums @ col_sums) / total
    valid = expected > 0.0
    chi2 = float(np.sum(((obs[valid] - expected[valid]) ** 2) / expected[valid]))
    min_dim = min(obs.shape[0] - 1, obs.shape[1] - 1)
    v = float(np.sqrt(chi2 / (total * min_dim))) if min_dim > 0 else 0.0
    return {"chi2": chi2, "cramers_v": v}


def quantify_slide_disease_imbalance(
    sample: Sequence[str] | np.ndarray,
    donor: Sequence[str] | np.ndarray,
    slide: Sequence[str] | np.ndarray,
    disease_group: Sequence[str] | np.ndarray,
    *,
    budgets: Sequence[int] = (4, 8),
    primary_groups: tuple[str, str] = ("IPF", "Control"),
) -> dict[str, Any]:
    """Quantify slide x disease donor/sample/tile imbalance and LOSO feasibility."""
    samples = validate_1d_id_array(sample, "sample")
    n = len(samples)
    donors = validate_1d_id_array(donor, "donor", n_rows=n)
    slides = validate_1d_id_array(slide, "slide", n_rows=n)
    groups = validate_1d_id_array(disease_group, "disease_group", n_rows=n)

    all_slides = sorted(set(slides.tolist()))
    all_groups = sorted(set(groups.tolist()))

    donor_by_cell: dict[tuple[str, str], set[str]] = defaultdict(set)
    sample_by_cell: dict[tuple[str, str], set[str]] = defaultdict(set)
    tile_by_cell: Counter[tuple[str, str]] = Counter()
    donor_group: dict[str, str] = {}
    donor_slides: dict[str, set[str]] = defaultdict(set)

    for s, d, sl, g in zip(samples.tolist(), donors.tolist(), slides.tolist(), groups.tolist()):
        donor_by_cell[(sl, g)].add(d)
        sample_by_cell[(sl, g)].add(s)
        tile_by_cell[(sl, g)] += 1
        donor_group[d] = g
        donor_slides[d].add(sl)

    donor_table = np.array(
        [[len(donor_by_cell[(sl, g)]) for g in all_groups] for sl in all_slides],
        dtype=np.float64,
    )
    sample_table = np.array(
        [[len(sample_by_cell[(sl, g)]) for g in all_groups] for sl in all_slides],
        dtype=np.float64,
    )
    tile_table = np.array(
        [[tile_by_cell[(sl, g)] for g in all_groups] for sl in all_slides],
        dtype=np.float64,
    )

    cross_slide_donors = sorted(d for d, sls in donor_slides.items() if len(sls) > 1)

    # Evaluate leave-one-slide-out feasibility for each requested balanced budget k (k/2 per group).
    g_a, g_b = primary_groups
    loso_summary: list[dict[str, Any]] = []
    infeasible_loso: list[dict[str, Any]] = []
    for held_slide in all_slides:
        # Strict donor-level exclusion: exclude any donor that has a sample on held_slide.
        excluded_donors = {d for d, sls in donor_slides.items() if held_slide in sls}
        train_a = sum(1 for d, g in donor_group.items() if g == g_a and d not in excluded_donors)
        train_b = sum(1 for d, g in donor_group.items() if g == g_b and d not in excluded_donors)
        max_per_arm = min(train_a, train_b)
        feasibility = {f"k{k}": bool(max_per_arm >= k // 2) for k in budgets}
        rec = {
            "held_out_slide": held_slide,
            "excluded_donors": len(excluded_donors),
            "train_donors_by_group": {g_a: train_a, g_b: train_b},
            "max_balanced_per_arm": max_per_arm,
            "feasible": feasibility,
        }
        loso_summary.append(rec)
        for k in budgets:
            if not feasibility[f"k{k}"]:
                infeasible_loso.append(
                    {
                        "held_out_slide": held_slide,
                        "budget": int(k),
                        "required_per_arm": int(k // 2),
                        "available_per_arm": int(max_per_arm),
                        "limiting_group": g_a if train_a < train_b else g_b,
                    }
                )

    return {
        "slides": all_slides,
        "groups": all_groups,
        "donor_counts": donor_table.astype(int).tolist(),
        "sample_counts": sample_table.astype(int).tolist(),
        "tile_counts": tile_table.astype(int).tolist(),
        "donor_imbalance": cramers_v_from_table(donor_table),
        "sample_imbalance": cramers_v_from_table(sample_table),
        "cross_slide_donors": cross_slide_donors,
        "loso": loso_summary,
        "infeasible_loso": infeasible_loso,
    }


def load_b1_coded_slide_summary(
    evidence_path: Path | None = None,
    *,
    budgets: Sequence[int] = (4, 8),
) -> dict[str, Any]:
    """Summarize coded B1 slide x disease sample/tile table and LOSO infeasibility from evidence.json.

    Uses strictly coded IDs (``B01..B24``) and never reads private donor maps. For donor-level
    multi-sample counts, explicitly cites ``alignment-s01``'s verified donor-level LOSO table.
    """
    path = evidence_path or (ROOT / "phase2" / "runs" / "b1-s01" / "evidence.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    samples = data["samples"]

    slides = sorted({f"TMA{s['tma']}" for s in samples})
    groups = sorted({s["group"] for s in samples})
    sample_table = np.zeros((len(slides), len(groups)), dtype=int)
    tile_table = np.zeros((len(slides), len(groups)), dtype=int)
    for s in samples:
        si = slides.index(f"TMA{s['tma']}")
        gi = groups.index(s["group"])
        sample_table[si, gi] += 1
        tile_table[si, gi] += int(s["tiles_kept"])

    # Verified donor-level counts per slide from phase2/validity/alignment/alignment-s01/REPORT.md
    # (all 5 multi-sample donors lie on the same slide: 2 on TMA1, 3 on TMA4).
    donor_counts_per_slide = {
        "TMA1": {"IPF": 2, "Control": 1, "Other ILD": 1},
        "TMA2": {"IPF": 2, "Control": 3, "Other ILD": 1},
        "TMA3": {"IPF": 1, "Control": 1, "Other ILD": 2},
        "TMA4": {"IPF": 2, "Control": 1, "Other ILD": 2},
    }
    total_ipf = sum(v["IPF"] for v in donor_counts_per_slide.values())
    total_ctrl = sum(v["Control"] for v in donor_counts_per_slide.values())

    loso = []
    infeasible_loso = []
    for sl in slides:
        tr_ipf = total_ipf - donor_counts_per_slide[sl]["IPF"]
        tr_ctrl = total_ctrl - donor_counts_per_slide[sl]["Control"]
        max_arm = min(tr_ipf, tr_ctrl)
        feas = {f"k{k}": bool(max_arm >= k // 2) for k in budgets}
        loso.append(
            {
                "held_out_slide": sl,
                "train_donors_ipf": tr_ipf,
                "train_donors_control": tr_ctrl,
                "max_balanced_per_arm": max_arm,
                "feasible": feas,
            }
        )
        for k in budgets:
            if not feas[f"k{k}"]:
                infeasible_loso.append(
                    {
                        "held_out_slide": sl,
                        "budget": int(k),
                        "required_per_arm": int(k // 2),
                        "available_per_arm": int(max_arm),
                        "limiting_group": "Control" if tr_ctrl < tr_ipf else "IPF",
                    }
                )

    return {
        "source": "phase2/runs/b1-s01/evidence.json",
        "slides": slides,
        "groups": groups,
        "sample_counts": sample_table.tolist(),
        "tile_counts": tile_table.tolist(),
        "sample_imbalance_all_groups": cramers_v_from_table(sample_table),
        "donor_counts_per_slide": donor_counts_per_slide,
        "loso": loso,
        "infeasible_loso": infeasible_loso,
    }


def _mean_within_sample_gene_pcc(Y_true: np.ndarray, Y_pred: np.ndarray, sample: np.ndarray) -> dict[str, float]:
    """Compute within-sample gene PCC per sample (mean over non-degenerate genes)."""
    sample_scores: dict[str, float] = {}
    for s in sorted(set(sample.tolist())):
        mask = sample == s
        yt = Y_true[mask]
        yp = Y_pred[mask]
        if yt.shape[0] < 3:
            continue
        yt_c = yt - np.mean(yt, axis=0, keepdims=True)
        yp_c = yp - np.mean(yp, axis=0, keepdims=True)
        num = np.sum(yt_c * yp_c, axis=0)
        den = np.sqrt(np.sum(yt_c**2, axis=0) * np.sum(yp_c**2, axis=0))
        valid = den > 1e-12
        if np.any(valid):
            sample_scores[s] = float(np.mean(num[valid] / den[valid]))
    return sample_scores


def _donor_equal_pcc(sample_scores: Mapping[str, float], sample_to_donor: Mapping[str, str]) -> float:
    by_donor: dict[str, list[float]] = defaultdict(list)
    for s, val in sample_scores.items():
        by_donor[sample_to_donor[s]].append(val)
    if not by_donor:
        return 0.0
    return float(np.mean([float(np.mean(vals)) for vals in by_donor.values()]))


def _fit_predict_ridge(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    X_te: np.ndarray,
    *,
    alpha: float = 1.0,
) -> np.ndarray:
    """Closed-form standardized ridge regression fitted strictly on training donors."""
    mu_x = np.mean(X_tr, axis=0, keepdims=True)
    sd_x = np.std(X_tr, axis=0, keepdims=True)
    sd_x = np.where(sd_x > 1e-8, sd_x, 1.0)
    Z_tr = (X_tr - mu_x) / sd_x
    Z_te = (X_te - mu_x) / sd_x
    mu_y = np.mean(Y_tr, axis=0, keepdims=True)
    Y_c = Y_tr - mu_y
    d = Z_tr.shape[1]
    W = np.linalg.solve(Z_tr.T @ Z_tr + alpha * np.eye(d), Z_tr.T @ Y_c)
    return Z_te @ W + mu_y


def _slide_projection_matrix(X_tr: np.ndarray, slides_tr: np.ndarray, max_rank: int | None = None) -> np.ndarray:
    """Fit orthonormal projector removing top slide-discriminative directions on training data only."""
    unique_slides = sorted(set(slides_tr.tolist()))
    if len(unique_slides) < 2:
        return np.eye(X_tr.shape[1], dtype=np.float64)
    grand_mean = np.mean(X_tr, axis=0, keepdims=True)
    means = np.vstack([np.mean(X_tr[slides_tr == sl], axis=0) - grand_mean[0] for sl in unique_slides])
    _, s, vt = np.linalg.svd(means, full_matrices=False)
    rank = int(np.sum(s > 1e-8))
    if max_rank is not None:
        rank = min(rank, int(max_rank))
    if rank == 0:
        return np.eye(X_tr.shape[1], dtype=np.float64)
    U = vt[:rank].T  # [D, rank]
    return np.eye(X_tr.shape[1], dtype=np.float64) - U @ U.T


def assess_harmful_slide_dependence(
    X: Any,
    Y: Any,
    sample: Sequence[str] | np.ndarray,
    donor: Sequence[str] | np.ndarray,
    slide: Sequence[str] | np.ndarray,
    *,
    ridge_alpha: float = 1.0,
    n_permutations: int = 199,
    seed: int = 20261219,
    ablation_drop_threshold: float = 0.05,
    disparity_alpha: float = 0.05,
) -> dict[str, Any]:
    """Assess whether slide predictability actually harms within-sample RNA prediction (C04).

    Combines three orthogonal pieces of evidence:
    (a) Donor-disjoint slide classification probe accuracy.
    (b) Cross-slide within-sample PCC residual range/variance test against a donor-permutation null.
    (c) Training-fitted linear slide-subspace projection ablation comparing donor-equal
        within-sample PCC before vs after projecting out slide-discriminative directions.

    Crucially, high slide probe accuracy **alone** returns ``harmful_slide_dependence=False``
    if within-sample RNA PCC shows no excess cross-slide disparity and survives ablation.
    """
    X_arr = validate_2d_float_array(X, "X", dtype=np.float64)
    Y_arr = validate_2d_float_array(Y, "Y", dtype=np.float64)
    n = X_arr.shape[0]
    if Y_arr.shape[0] != n:
        raise ValueError(f"Y row count {Y_arr.shape[0]} != X row count {n}")
    samples = validate_1d_id_array(sample, "sample", n_rows=n)
    donors = validate_1d_id_array(donor, "donor", n_rows=n)
    slides = validate_1d_id_array(slide, "slide", n_rows=n)

    sample_to_donor = {s: d for s, d in zip(samples.tolist(), donors.tolist())}
    donor_to_slide = {d: sl for d, sl in zip(donors.tolist(), slides.tolist())}
    unique_donors = sorted(set(donors.tolist()))

    # (a) Donor-disjoint slide classification probe.
    probe = run_donor_disjoint_slide_probe(
        X_arr, slides, donors, n_permutations=min(99, n_permutations), seed=seed
    )

    # (b) & (c) Leave-one-donor-out ridge evaluation: raw vs slide-subspace-projected features.
    pred_raw = np.zeros_like(Y_arr)
    pred_abl = np.zeros_like(Y_arr)
    for held_donor in unique_donors:
        te = donors == held_donor
        tr = ~te
        X_tr, X_te = X_arr[tr], X_arr[te]
        Y_tr = Y_arr[tr]
        pred_raw[te] = _fit_predict_ridge(X_tr, Y_tr, X_te, alpha=ridge_alpha)

        # Fit slide-subspace projector strictly on training donors only.
        mu_tr = np.mean(X_tr, axis=0, keepdims=True)
        P = _slide_projection_matrix(X_tr - mu_tr, slides[tr])
        X_tr_abl = (X_tr - mu_tr) @ P
        X_te_abl = (X_te - mu_tr) @ P
        pred_abl[te] = _fit_predict_ridge(X_tr_abl, Y_tr, X_te_abl, alpha=ridge_alpha)

    raw_sample_pcc = _mean_within_sample_gene_pcc(Y_arr, pred_raw, samples)
    abl_sample_pcc = _mean_within_sample_gene_pcc(Y_arr, pred_abl, samples)

    raw_mean_pcc = _donor_equal_pcc(raw_sample_pcc, sample_to_donor)
    abl_mean_pcc = _donor_equal_pcc(abl_sample_pcc, sample_to_donor)
    ablation_drop = float(raw_mean_pcc - abl_mean_pcc)

    # Compute donor-level PCC residuals grouped by slide.
    donor_pcc: dict[str, float] = {}
    for d in unique_donors:
        d_scores = [val for s, val in raw_sample_pcc.items() if sample_to_donor[s] == d]
        if d_scores:
            donor_pcc[d] = float(np.mean(d_scores))

    eval_donors = sorted(donor_pcc.keys())
    eval_slides = [donor_to_slide[d] for d in eval_donors]
    eval_vals = np.array([donor_pcc[d] for d in eval_donors], dtype=np.float64)
    unique_eval_slides = sorted(set(eval_slides))

    def _slide_disparity_stat(vals: np.ndarray, s_labels: list[str]) -> float:
        means = [
            float(np.mean([v for v, sl in zip(vals.tolist(), s_labels) if sl == u]))
            for u in unique_eval_slides
            if u in s_labels
        ]
        return float(max(means) - min(means)) if len(means) >= 2 else 0.0

    obs_disparity = _slide_disparity_stat(eval_vals, eval_slides)
    rng = np.random.default_rng(seed + 7)
    ge_count = 0
    for _ in range(n_permutations):
        perm_labels = rng.permutation(eval_slides).tolist()
        if _slide_disparity_stat(eval_vals, perm_labels) >= obs_disparity - 1e-12:
            ge_count += 1
    disparity_p = float((ge_count + 1) / (n_permutations + 1))

    slide_predictable = bool(
        probe.get("status") == "evaluated"
        and probe.get("permutation_p_value") is not None
        and probe["permutation_p_value"] <= disparity_alpha
    )
    excess_disparity = bool(disparity_p <= disparity_alpha)
    ablation_material_drop = bool(ablation_drop > ablation_drop_threshold)

    # C04 rule: slide predictability alone is NOT harmful slide dependence.
    harmful = bool(excess_disparity or ablation_material_drop)
    if harmful:
        classification = "harmful_slide_dependence_detected"
    elif slide_predictable:
        classification = "benign_slide_predictability_only"
    else:
        classification = "no_slide_dependence_detected"

    return {
        "classification": classification,
        "slide_predictable": slide_predictable,
        "harmful_slide_dependence": harmful,
        "excess_cross_slide_disparity": excess_disparity,
        "ablation_material_drop": ablation_material_drop,
        "slide_probe": probe,
        "cross_slide_pcc_disparity": obs_disparity,
        "cross_slide_disparity_p_value": disparity_p,
        "raw_donor_equal_pcc": raw_mean_pcc,
        "ablated_donor_equal_pcc": abl_mean_pcc,
        "ablation_pcc_drop": ablation_drop,
        "ablation_drop_threshold": ablation_drop_threshold,
    }
