"""Double-run reproducibility comparator for qualification runs (Phase 2 s04)."""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np


def _extract_method_counts(run_result: Mapping[str, Any]) -> dict[str, int]:
    """Count completed vs unresolved/missing method entries in a runner result dict."""
    completed = 0
    missing_or_unresolved = 0
    by_budget = run_result.get("aggregated", {}).get("methods_by_budget", {})
    if isinstance(by_budget, Mapping):
        for _b, methods in by_budget.items():
            if not isinstance(methods, Mapping):
                continue
            for _m, info in methods.items():
                status = info.get("status") if isinstance(info, Mapping) else None
                if status == "completed":
                    completed += 1
                else:
                    missing_or_unresolved += 1
    return {
        "completed": completed,
        "missing_or_unresolved": missing_or_unresolved,
    }


def _compare_numeric_tree(
    a: Any,
    b: Any,
    path: str,
    *,
    rtol: float,
    atol: float,
    mismatches: list[str],
) -> None:
    """Recursively compare nested dicts/lists/scalars with bitwise or tolerance mode."""
    if isinstance(a, Mapping) and isinstance(b, Mapping):
        keys_a = set(a.keys())
        keys_b = set(b.keys())
        if keys_a != keys_b:
            mismatches.append(
                f"{path}: key mismatch only_in_run1={sorted(keys_a - keys_b)} "
                f"only_in_run2={sorted(keys_b - keys_a)}"
            )
        for k in sorted(keys_a & keys_b):
            _compare_numeric_tree(
                a[k], b[k], f"{path}.{k}", rtol=rtol, atol=atol, mismatches=mismatches
            )
        return
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            mismatches.append(f"{path}: length mismatch {len(a)} != {len(b)}")
            return
        for i, (va, vb) in enumerate(zip(a, b)):
            _compare_numeric_tree(va, vb, f"{path}[{i}]", rtol=rtol, atol=atol, mismatches=mismatches)
        return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        fa, fb = float(a), float(b)
        if rtol == 0.0 and atol == 0.0:
            if fa != fb:
                mismatches.append(f"{path}: exact mismatch {fa!r} != {fb!r}")
        else:
            if not np.isclose(fa, fb, rtol=rtol, atol=atol, equal_nan=True):
                mismatches.append(
                    f"{path}: tolerance mismatch {fa!r} vs {fb!r} (rtol={rtol}, atol={atol})"
                )
        return
    if a != b:
        mismatches.append(f"{path}: value mismatch {a!r} != {b!r}")


def _extract_claim_eligibility(run_result: Mapping[str, Any]) -> dict[str, Any]:
    claims = run_result.get("claims", {})
    if not isinstance(claims, Mapping):
        return {}
    out: dict[str, Any] = {}
    for cid, cinfo in sorted(claims.items()):
        if isinstance(cinfo, Mapping):
            out[cid] = {
                "synthetic_supported": cinfo.get("synthetic_supported"),
                "status_detail": cinfo.get("status_detail"),
            }
    return out


def compare_qualification_runs(
    run1_result: Mapping[str, Any],
    run2_result: Mapping[str, Any],
    *,
    rtol: float = 0.0,
    atol: float = 0.0,
) -> dict[str, Any]:
    """Compare two independent qualification runs across all reproducibility axes.

    When ``rtol == 0.0`` and ``atol == 0.0``, runs in bitwise-exact mode. When either
    tolerance is positive, numeric donor-level metrics are checked with ``np.isclose``
    while digests, manifests, mixture identities, and claim eligibility remain exact.
    """
    if rtol < 0.0 or atol < 0.0:
        raise ValueError("rtol and atol must be nonnegative")
    exact_mode = rtol == 0.0 and atol == 0.0

    mismatches: dict[str, list[str]] = {}

    def _check_exact(field: str, v1: Any, v2: Any) -> bool:
        issues: list[str] = []
        _compare_numeric_tree(v1, v2, field, rtol=0.0, atol=0.0, mismatches=issues)
        mismatches[field] = issues
        return len(issues) == 0

    def _check_numeric(field: str, v1: Any, v2: Any) -> bool:
        issues: list[str] = []
        _compare_numeric_tree(v1, v2, field, rtol=rtol, atol=atol, mismatches=issues)
        mismatches[field] = issues
        return len(issues) == 0

    checks: dict[str, bool] = {}

    # 1. Prediction digests
    checks["prediction_digests_match"] = _check_exact(
        "prediction_digests",
        run1_result.get("prediction_digests", {}),
        run2_result.get("prediction_digests", {}),
    )

    # 2. Transformed-feature / PCA basis digests (exact)
    checks["transform_digests_match"] = _check_exact(
        "serialized_transform_digests",
        run1_result.get("serialized_transform_digests", {}),
        run2_result.get("serialized_transform_digests", {}),
    )

    # 3. PCA basis digests & fitted transform parameters
    checks["pca_basis_digests_match"] = _check_exact(
        "pca_basis_digests",
        run1_result.get("pca_basis_digests", {}),
        run2_result.get("pca_basis_digests", {}),
    )
    checks["fitted_transform_parameters_match"] = _check_exact(
        "fitted_transform_parameters",
        run1_result.get("fitted_transform_parameters", {}),
        run2_result.get("fitted_transform_parameters", {}),
    )

    # 4. Mixture identities
    checks["mixture_identities_match"] = _check_exact(
        "atlas_mixture_digests",
        run1_result.get("atlas_mixture_digests", {}),
        run2_result.get("atlas_mixture_digests", {}),
    )

    # 5. Fold & draw manifests
    checks["fold_draw_manifests_match"] = _check_exact(
        "split_manifest_digest",
        run1_result.get("split_manifest_digest"),
        run2_result.get("split_manifest_digest"),
    )

    # 6. Exposure ledgers
    checks["exposure_ledgers_match"] = _check_exact(
        "exposure_ledger_digest",
        run1_result.get("exposure_ledger_digest"),
        run2_result.get("exposure_ledger_digest"),
    )

    # 7. Donor-level metrics (bitwise exact or documented numerical tolerance)
    checks["donor_metrics_match"] = _check_numeric(
        "donor_metrics",
        run1_result.get("aggregated", {}).get("methods_by_budget", {}),
        run2_result.get("aggregated", {}).get("methods_by_budget", {}),
    )

    # 8. Scientific claim eligibility
    checks["claim_eligibility_match"] = _check_exact(
        "claim_eligibility",
        _extract_claim_eligibility(run1_result),
        _extract_claim_eligibility(run2_result),
    )

    # 9. Completed vs missing/unresolved method counts
    c1 = _extract_method_counts(run1_result)
    c2 = _extract_method_counts(run2_result)
    checks["method_counts_match"] = _check_exact("method_counts", c1, c2)

    all_match = all(checks.values())
    return {
        "mode": "bitwise_exact" if exact_mode else "numerical_tolerance",
        "rtol": float(rtol),
        "atol": float(atol),
        "all_match": bool(all_match),
        "checks": checks,
        "method_counts_run1": c1,
        "method_counts_run2": c2,
        "mismatches": {k: v for k, v in mismatches.items() if v},
    }
