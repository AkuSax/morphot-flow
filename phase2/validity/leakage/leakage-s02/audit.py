"""Offline leakage verification utilities for leakage-s02.

Strictly separates:
- Production Phase 2 interfaces (`phase2.data.make_batch`, `phase2.design.draw`,
  `phase2.design.score`, `phase2.models.fit_predict`,
  `phase2.integration.benchmark.{predict,schedule}`,
  `phase2.integration.linkage.audit`, `phase2.b1.splits.assemble`).
- Clearly labeled synthetic integration harness functions standing in for
  pipeline components not yet implemented in production code.
- Missing production interfaces reported as unverified end-to-end.

Never loads real patient data, never trains real image-to-RNA models, and
contains synthetic identifiers only.
"""

from __future__ import annotations

import re
import numpy as np

from phase2 import data, design, models
from phase2.b1 import splits
from phase2.integration import benchmark, linkage

SYNTHETIC_SEED = 202602


def interface_inventory() -> dict[str, list[str]]:
    """Classify Phase 2 leakage-relevant components by actual code presence."""
    return {
        "production": [
            "phase2.data.make_batch",
            "phase2.design.draw",
            "phase2.design.score",
            "phase2.models.fit_predict",
            "phase2.integration.benchmark.predict",
            "phase2.integration.benchmark.schedule",
            "phase2.integration.linkage.audit",
            "phase2.b1.splits.assemble",
        ],
        "missing": [
            "per_niche_10k_normalization_and_zero_total_reporting",
            "paired_and_atlas_rank16_pca_basis_with_50_50_weighting",
            "atlas_100cell_mixture_sampler_and_gene_permutation_control",
            "feature_selection_interface",
            "loss_weighting_interface",
            "inner_cv_hyperparameter_tuning_loop",
            "early_stopping_training_loop",
            "cosine_retrieval_baseline",
            "exposure_ledger_within_run_vs_development_wide",
            "canonical_identifier_normalization_and_alias_collision_check",
            "explicit_sealed_donor_guard_in_draw_assemble_and_predict",
        ],
    }


def make_synthetic_cohort(seed: int = SYNTHETIC_SEED) -> dict:
    """Create a deterministic offline synthetic cohort with fake IDs only.

    Layout: 12 paired synthetic donors (6 healthy, 6 fibrotic):
      - 0..7: training pool (8 donors; draws of 4 leave unselected training donors)
      - 8..9: evaluation (dev) donors
      - 10..11: sealed (final) donors
    Donor 0 and donor 8 each have 2 distinct samples to test duplicate-donor
    sample handling. Atlas donors are synthetic and separate.
    """
    rng = np.random.default_rng(seed)
    genes = ["SG_A", "SG_B", "SG_C", "SG_D", "SG_E", "SG_F"]
    rows, donors, strata = [], {}, {}
    for i in range(12):
        pid = f"syn_d{i:02d}"
        strata[pid] = "healthy" if i % 2 == 0 else "fibrotic"
        n_samples = 2 if i in (0, 8) else 1
        for s in range(n_samples):
            sid = f"syn_s{i:02d}_{s}"
            donors[sid] = pid
            for p in range(6):
                x = rng.integers(0, 2, size=4).astype(np.float32)
                y = np.array(
                    [
                        1 + 6 * x[0],
                        1 + 5 * x[1],
                        2 + 4 * x[2],
                        1 + 3 * x[3],
                        2 + 4 * x[0],
                        1 + 5 * x[2],
                    ],
                    dtype=np.int32,
                )
                rows.append(
                    {
                        "name": sid,
                        "row_id": f"{sid}_p{p}",
                        "img_embed": x,
                        "spot_gexp": y,
                    }
                )
    batch = data.make_batch(rows, donors, genes)
    atlas_donors = [f"atl_d{j:02d}" for j in range(4)]
    atlas_y = rng.integers(1, 30, size=(24, len(genes))).astype(np.float64)
    atlas_row_donor = np.repeat(atlas_donors, 6)
    return {
        "rows": rows,
        "donors": donors,
        "genes": genes,
        "strata": strata,
        "batch": batch,
        "pool": [f"syn_d{i:02d}" for i in range(8)],
        "eval_donors": ["syn_d08", "syn_d09"],
        "sealed_donors": ["syn_d10", "syn_d11"],
        "atlas_donors": atlas_donors,
        "atlas_y": atlas_y,
        "atlas_row_donor": atlas_row_donor,
    }


def harness_normalize_log1p(counts: np.ndarray, target_sum: float = 10000.0) -> tuple[np.ndarray, np.ndarray]:
    """HARNESS ONLY: per-niche count normalization to target_sum + log1p.

    Returns (normalized_log1p, zero_total_mask).
    """
    arr = np.asarray(counts, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError("counts must be 2D")
    totals = arr.sum(axis=1, keepdims=True)
    zero_mask = (totals[:, 0] == 0.0)
    safe_totals = np.where(totals == 0.0, 1.0, totals)
    normed = np.where(zero_mask[:, None], 0.0, arr * (target_sum / safe_totals))
    return np.log1p(normed), zero_mask


def harness_fit_pca_basis(
    paired_train_y: np.ndarray,
    atlas_y: np.ndarray | None = None,
    rank: int = 3,
) -> dict:
    """HARNESS ONLY: paired-only or 50/50 atlas-assisted SVD basis."""
    p = np.asarray(paired_train_y, dtype=np.float64)
    paired_mean = p.mean(axis=0)
    p_centered = p - paired_mean
    if atlas_y is not None:
        a = np.asarray(atlas_y, dtype=np.float64)
        a_centered = a - a.mean(axis=0)
        wp = np.sqrt(0.5 / max(len(p_centered), 1))
        wa = np.sqrt(0.5 / max(len(a_centered), 1))
        combined = np.vstack([p_centered * wp, a_centered * wa])
    else:
        combined = p_centered
    _, _, vt = np.linalg.svd(combined, full_matrices=False)
    k = min(rank, vt.shape[0])
    return {
        "paired_mean": paired_mean,
        "components": vt[:k].copy(),
        "rank": k,
    }


def harness_select_features(y_train: np.ndarray, top_k: int = 4) -> np.ndarray:
    """HARNESS ONLY: select top-variance genes strictly from training targets."""
    arr = np.asarray(y_train, dtype=np.float64)
    if arr.ndim != 2 or not (1 <= top_k <= arr.shape[1]):
        raise ValueError("invalid y_train or top_k")
    variances = arr.var(axis=0)
    return np.argsort(-variances, kind="mergesort")[:top_k]


def harness_weighted_ridge_fit_predict(
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_query: np.ndarray,
    *,
    alphas: tuple[float, ...] = (0.1, 1.0, 10.0),
    loss_weights: np.ndarray | None = None,
    early_stop_patience: int = 2,
    max_iter: int = 10,
) -> dict:
    """HARNESS ONLY: train-only scaling, inner-split tuning, loss weights, and early stopping."""
    x_tr = np.asarray(x_train, dtype=np.float64)
    y_tr = np.asarray(y_train, dtype=np.float64)
    x_q = np.asarray(x_query, dtype=np.float64)
    n, d = x_tr.shape
    g = y_tr.shape[1]

    # Train-only normalization parameters
    x_mean = x_tr.mean(axis=0)
    x_std = np.where(x_tr.std(axis=0) == 0.0, 1.0, x_tr.std(axis=0))
    xz_tr = (x_tr - x_mean) / x_std
    xz_q = (x_q - x_mean) / x_std

    if loss_weights is None:
        w = np.ones(n, dtype=np.float64)
    else:
        w = np.asarray(loss_weights, dtype=np.float64)
        if w.shape != (n,) or np.any(w < 0) or w.sum() == 0:
            raise ValueError("invalid loss_weights")

    # Deterministic inner train/val split using training rows only
    split_idx = max(1, (n * 3) // 4)
    xi, xv = xz_tr[:split_idx], xz_tr[split_idx:]
    yi, yv = y_tr[:split_idx], y_tr[split_idx:]
    wi = w[:split_idx]
    if len(xv) == 0:
        xi, xv, yi, yv, wi = xz_tr, xz_tr, y_tr, y_tr, w

    def _fit_w(x_sub, y_sub, w_sub, alpha):
        sw = np.sqrt(w_sub)[:, None]
        xw = x_sub * sw
        yw = y_sub * sw
        ym = y_sub.mean(axis=0)
        coef = np.linalg.solve(xw.T @ xw + alpha * np.eye(d), xw.T @ (yw - ym * sw))
        return coef, ym

    best_alpha, best_mse = alphas[0], float("inf")
    for alpha in alphas:
        coef, ym = _fit_w(xi, yi, wi, alpha)
        pred_v = xv @ coef + ym
        mse = float(np.mean((yv - pred_v) ** 2))
        if mse < best_mse:
            best_mse = mse
            best_alpha = alpha

    # Simple deterministic gradient-descent early stopping on inner val rows
    y_mean = yi.mean(axis=0)
    w_gd = np.zeros((d, g), dtype=np.float64)
    best_gd = w_gd.copy()
    best_val = float("inf")
    best_epoch = 0
    bad = 0
    lr = 0.05
    for epoch in range(1, max_iter + 1):
        grad = (2.0 / len(xi)) * (xi.T @ ((xi @ w_gd + y_mean - yi) * wi[:, None])) + 2.0 * best_alpha * w_gd / len(xi)
        w_gd = w_gd - lr * grad
        val_mse = float(np.mean((yv - (xv @ w_gd + y_mean)) ** 2))
        if val_mse < best_val - 1e-12:
            best_val = val_mse
            best_gd = w_gd.copy()
            best_epoch = epoch
            bad = 0
        else:
            bad += 1
            if bad >= early_stop_patience:
                break

    coef, ym = _fit_w(xz_tr, y_tr, w, best_alpha)
    pred = xz_q @ coef + ym
    return {
        "x_mean": x_mean,
        "x_std": x_std,
        "best_alpha": best_alpha,
        "early_stop_epoch": best_epoch,
        "loss_weights": w.copy(),
        "coef": coef,
        "intercept": ym,
        "pred": pred,
        "early_stop_pred": xz_q @ best_gd + y_mean,
    }


class ExposureLedger:
    """HARNESS ONLY: separates within-run paired donor budget from dev-wide exposure."""

    def __init__(self, max_paired_donors: int, sealed_donors: set[str] | None = None):
        if max_paired_donors < 0:
            raise ValueError("max_paired_donors must be nonnegative")
        self.max_paired_donors = max_paired_donors
        self.sealed_donors = set(sealed_donors or ())
        self._run_by_stage: dict[str, set[str]] = {}
        self._dev_exposure: set[str] = set()

    def record(self, stage: str, donors: set[str] | list[str] | tuple[str, ...]) -> None:
        used = set(donors)
        if used & self.sealed_donors:
            raise ValueError(f"sealed donor exposed in stage '{stage}'")
        current = self.within_run_donors | used
        if len(current) > self.max_paired_donors:
            raise ValueError(
                f"budget exceeded in stage '{stage}': {len(current)} > {self.max_paired_donors}"
            )
        self._run_by_stage.setdefault(stage, set()).update(used)
        self._dev_exposure.update(used)

    def start_new_run(self) -> None:
        """Reset within-run counters while retaining development-wide exposure."""
        self._run_by_stage.clear()

    @property
    def within_run_donors(self) -> set[str]:
        out: set[str] = set()
        for vals in self._run_by_stage.values():
            out.update(vals)
        return out

    @property
    def dev_exposure_donors(self) -> set[str]:
        return set(self._dev_exposure)

    def summary(self) -> dict:
        return {
            "max_paired_donors": self.max_paired_donors,
            "within_run_count": len(self.within_run_donors),
            "dev_exposure_count": len(self._dev_exposure),
            "stages": {k: sorted(v) for k, v in sorted(self._run_by_stage.items())},
        }


def normalize_identifier(raw: str) -> str:
    """HARNESS ONLY: canonicalize donor/source IDs for alias-collision checks."""
    if not isinstance(raw, str):
        raise ValueError("identifier must be a string")
    return re.sub(r"[^a-z0-9]+", "", raw.strip().casefold())


def check_identity_isolation(
    spatial_donors: list[str],
    atlas_donors: list[str],
    linkage_evidence: str | None = None,
) -> dict:
    """HARNESS ONLY: detect exact duplicates, normalized alias collisions, and unknown independence."""
    raw_spatial_dups = len(spatial_donors) - len(set(spatial_donors))
    raw_atlas_dups = len(atlas_donors) - len(set(atlas_donors))
    norm_spatial = [normalize_identifier(d) for d in spatial_donors]
    norm_atlas = [normalize_identifier(d) for d in atlas_donors]
    norm_spatial_dups = len(norm_spatial) - len(set(norm_spatial))
    norm_atlas_dups = len(norm_atlas) - len(set(norm_atlas))
    exact_overlap = sorted(set(spatial_donors) & set(atlas_donors))
    alias_overlap = sorted(set(norm_spatial) & set(norm_atlas))
    has_evidence = bool(isinstance(linkage_evidence, str) and linkage_evidence.strip())
    return {
        "raw_spatial_duplicates": raw_spatial_dups,
        "raw_atlas_duplicates": raw_atlas_dups,
        "normalized_spatial_duplicates": norm_spatial_dups,
        "normalized_atlas_duplicates": norm_atlas_dups,
        "exact_overlap_count": len(exact_overlap),
        "normalized_overlap_count": len(alias_overlap),
        "linkage_evidence_present": has_evidence,
        "atlas_independence_status": "documented_only" if (has_evidence and not alias_overlap) else "unknown_or_overlapping",
        # Computational checks can detect collisions but never prove biological independence.
        "biological_independence_proven": False,
    }


def build_verification_matrix() -> list[dict]:
    """Return structured leakage verification matrix separating production, harness, and missing items."""
    return [
        {
            "id": "L-PROD-01",
            "component": "phase2.data.make_batch",
            "status": "production_verified",
            "perturbation": "duplicate row_id, panel ordering, unknown placeholder donor IDs",
            "note": "Preserves caller panel order and builds X solely from img_embed; rejects duplicate row_id and unknown placeholders.",
        },
        {
            "id": "L-PROD-02",
            "component": "phase2.design.draw",
            "status": "production_verified",
            "perturbation": "eval/sealed RNA absence, patient input order",
            "note": "Uses patient IDs, strata, heldout, k, seed only; no RNA inputs accepted.",
        },
        {
            "id": "L-PROD-03",
            "component": "phase2.design.score",
            "status": "production_verified",
            "perturbation": "eval sample ordering, cross-patient sample ownership",
            "note": "Invariant to row order; rejects sample shared across two patients.",
        },
        {
            "id": "L-PROD-04",
            "component": "phase2.models.fit_predict",
            "status": "production_verified",
            "perturbation": "X_train/Y_train isolation, query independence, no donor ID features",
            "note": "StandardScaler and estimator fit strictly on X_train/Y_train.",
        },
        {
            "id": "L-PROD-05",
            "component": "phase2.integration.benchmark.predict",
            "status": "production_verified",
            "perturbation": "eval RNA, sealed RNA, unselected training RNA, eval ordering, gene ordering",
            "note": "Applies training mask before log1p; rejects overlapping train/test sets.",
        },
        {
            "id": "L-PROD-06",
            "component": "phase2.b1.splits.assemble",
            "status": "production_verified",
            "perturbation": "train/test overlap, unknown donor, duplicate donor samples stay together",
            "note": "Separates model_inputs from scoring_only Y_test.",
        },
        {
            "id": "L-PROD-07",
            "component": "phase2.integration.linkage.audit",
            "status": "production_verified",
            "perturbation": "atlas donor overlap, missing linkage evidence, spatial panel order",
            "note": "Reports overlapping_donors=None when linkage absent; exact string match only.",
        },
        {
            "id": "L-HARN-01",
            "component": "harness_normalize_log1p",
            "status": "harness_verified",
            "perturbation": "eval/sealed/unselected RNA perturbation",
            "note": "Stand-in for missing 10k per-niche normalization and zero-total reporting.",
        },
        {
            "id": "L-HARN-02",
            "component": "harness_fit_pca_basis",
            "status": "harness_verified",
            "perturbation": "eval/sealed/unselected RNA and atlas donor ID perturbation",
            "note": "Stand-in for missing rank-16 paired/atlas PCA basis fit.",
        },
        {
            "id": "L-HARN-03",
            "component": "harness_select_features",
            "status": "harness_verified",
            "perturbation": "eval/sealed/unselected RNA perturbation",
            "note": "Stand-in for missing train-only feature selection.",
        },
        {
            "id": "L-HARN-04",
            "component": "harness_weighted_ridge_fit_predict",
            "status": "harness_verified",
            "perturbation": "eval/sealed/unselected RNA, loss weights, alpha tuning, early stopping",
            "note": "Stand-in for missing tuning, loss-weighting, and early-stopping loops.",
        },
        {
            "id": "L-HARN-05",
            "component": "ExposureLedger",
            "status": "harness_verified",
            "perturbation": "5th donor admission across fitting/preprocessing/selection/tuning/early stopping",
            "note": "Separates within-run budget from development-wide cumulative exposure.",
        },
        {
            "id": "L-HARN-06",
            "component": "check_identity_isolation",
            "status": "harness_verified",
            "perturbation": "case/punctuation aliases, duplicate donors, unknown atlas independence",
            "note": "Never claims computational isolation proves biological donor independence.",
        },
        {
            "id": "L-MISS-01",
            "component": "production 10k normalization + atlas PCA + gene-shuffle negative control",
            "status": "missing_interface",
            "perturbation": "n/a (not implemented in production)",
            "note": "EXPERIMENT.md specifies 10k normalization, rank-16 basis, 100-cell mixtures, and negative control; none exist in production code yet.",
        },
        {
            "id": "L-MISS-02",
            "component": "production tuning / early stopping / loss-weighting / feature selection",
            "status": "missing_interface",
            "perturbation": "n/a (not implemented in production)",
            "note": "phase2.models.fit_predict uses fixed hyperparameters only.",
        },
        {
            "id": "L-MISS-03",
            "component": "production sealed-donor guard & exposure ledger",
            "status": "missing_interface",
            "perturbation": "n/a (not implemented in production)",
            "note": "design.draw, benchmark.predict, and b1.splits.assemble do not track or cap cumulative donor exposure.",
        },
        {
            "id": "L-MISS-04",
            "component": "production canonical ID normalization & biological independence evidence",
            "status": "missing_interface",
            "perturbation": "n/a (not implemented in production)",
            "note": "linkage.audit performs exact string matching only; atlas biological independence remains unverified.",
        },
    ]


__all__ = [
    "ExposureLedger",
    "build_verification_matrix",
    "check_identity_isolation",
    "harness_fit_pca_basis",
    "harness_normalize_log1p",
    "harness_select_features",
    "harness_weighted_ridge_fit_predict",
    "interface_inventory",
    "make_synthetic_cohort",
    "normalize_identifier",
    "benchmark",
    "data",
    "design",
    "linkage",
    "models",
    "splits",
]
