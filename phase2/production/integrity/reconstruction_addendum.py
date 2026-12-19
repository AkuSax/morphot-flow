"""Exact vs floating-point tolerance classification and reconstruction reporting audit (s03).

Offline, read-only helper distinguishing:
- ``bitwise_identical``: identical dtype, shape, and raw memory bytes (SHA-256)
- ``exact_value_equal``: identical shape and exact elementwise equality (max abs diff == 0.0,
  e.g. differing only in dtype or signed zero `-0.0` vs `+0.0`)
- ``within_float_tolerance``: not exact, but all finite elements within ``atol``
- ``exceeds_tolerance``: shape mismatch, non-finite mismatch, or max abs diff > ``atol``
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

DEFAULT_FLOAT_ATOL = 1e-6


def classify_array_comparison(
    a: Any,
    b: Any,
    *,
    atol: float = DEFAULT_FLOAT_ATOL,
) -> dict[str, Any]:
    """Classify comparison between array-like ``a`` and ``b`` into four strict tiers."""
    if atol < 0 or not np.isfinite(atol):
        raise ValueError(f"atol must be finite and >= 0, got {atol!r}")

    arr_a = np.asarray(a)
    arr_b = np.asarray(b)

    if arr_a.shape != arr_b.shape:
        return {
            "classification": "exceeds_tolerance",
            "shape_match": False,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": False,
            "exact_value_equal": False,
            "within_tolerance": False,
            "max_abs_diff": None,
            "atol": float(atol),
        }

    if arr_a.dtype == arr_b.dtype and arr_a.size == 0:
        return {
            "classification": "bitwise_identical",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": True,
            "exact_value_equal": True,
            "within_tolerance": True,
            "max_abs_diff": 0.0,
            "atol": float(atol),
        }

    bytes_a = np.ascontiguousarray(arr_a).tobytes()
    bytes_b = np.ascontiguousarray(arr_b).tobytes()
    bitwise = (
        arr_a.dtype == arr_b.dtype
        and hashlib.sha256(bytes_a).digest() == hashlib.sha256(bytes_b).digest()
    )
    if bitwise:
        return {
            "classification": "bitwise_identical",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": True,
            "exact_value_equal": True,
            "within_tolerance": True,
            "max_abs_diff": 0.0,
            "atol": float(atol),
        }

    # Handle numeric vs non-numeric cleanly
    is_numeric = (
        np.issubdtype(arr_a.dtype, np.number) or np.issubdtype(arr_a.dtype, np.bool_)
    ) and (
        np.issubdtype(arr_b.dtype, np.number) or np.issubdtype(arr_b.dtype, np.bool_)
    )
    if not is_numeric:
        exact = bool(np.array_equal(arr_a, arr_b))
        return {
            "classification": "exact_value_equal" if exact else "exceeds_tolerance",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": False,
            "exact_value_equal": exact,
            "within_tolerance": exact,
            "max_abs_diff": 0.0 if exact else None,
            "atol": float(atol),
        }

    # Promote to float64 for diff measurement (preserve NaN matching semantics).
    fa = arr_a.astype(np.float64, copy=False)
    fb = arr_b.astype(np.float64, copy=False)
    exact_equal = bool(np.array_equal(arr_a, arr_b, equal_nan=True)) if (
        np.issubdtype(arr_a.dtype, np.floating) or np.issubdtype(arr_b.dtype, np.floating)
    ) else bool(np.array_equal(arr_a, arr_b))

    if exact_equal:
        return {
            "classification": "exact_value_equal",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": False,
            "exact_value_equal": True,
            "within_tolerance": True,
            "max_abs_diff": 0.0,
            "atol": float(atol),
        }

    nan_a = np.isnan(fa)
    nan_b = np.isnan(fb)
    if not np.array_equal(nan_a, nan_b):
        return {
            "classification": "exceeds_tolerance",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": False,
            "exact_value_equal": False,
            "within_tolerance": False,
            "max_abs_diff": float("inf"),
            "atol": float(atol),
        }

    valid = ~nan_a
    if not np.any(valid):
        return {
            "classification": "exact_value_equal",
            "shape_match": True,
            "dtype_a": str(arr_a.dtype),
            "dtype_b": str(arr_b.dtype),
            "bitwise_identical": False,
            "exact_value_equal": True,
            "within_tolerance": True,
            "max_abs_diff": 0.0,
            "atol": float(atol),
        }

    diff = np.abs(fa[valid] - fb[valid])
    max_diff = float(np.max(diff))
    within = bool(np.isfinite(max_diff) and max_diff <= atol)
    return {
        "classification": "within_float_tolerance" if within else "exceeds_tolerance",
        "shape_match": True,
        "dtype_a": str(arr_a.dtype),
        "dtype_b": str(arr_b.dtype),
        "bitwise_identical": False,
        "exact_value_equal": False,
        "within_tolerance": within,
        "max_abs_diff": max_diff,
        "atol": float(atol),
    }


def summarize_reconstruction_discrepancy(
    panel_dir: Path,
    *,
    atol: float = DEFAULT_FLOAT_ATOL,
) -> dict[str, Any]:
    """Summarize exact vs float-tolerance reconstruction checks from panel-s02 JSON files.

    Expects ``existing_s01_verification.json`` and ``comparisons.json`` under ``panel_dir``.
    Never returns private donor or sample identifiers (only anonymized aggregates).
    """
    panel_dir = Path(panel_dir)
    existing_path = panel_dir / "existing_s01_verification.json"
    comparisons_path = panel_dir / "comparisons.json"
    all24_path = panel_dir / "all24_summary.json"

    if not existing_path.is_file() or not comparisons_path.is_file():
        raise FileNotFoundError(
            f"expected existing_s01_verification.json and comparisons.json in {panel_dir}"
        )

    existing = json.loads(existing_path.read_text(encoding="utf-8"))
    comparisons = json.loads(comparisons_path.read_text(encoding="utf-8"))
    merged: dict[str, dict[str, Any]] = {}
    merged.update(existing)
    merged.update(comparisons)

    n = len(merged)
    if n == 0:
        raise ValueError("no reconstruction records found")

    y_exact = sum(1 for v in merged.values() if v.get("Y_exact") is True)
    y_exact_v1 = sum(1 for v in merged.values() if v.get("Y_mode") == "exact_v1")
    y_v1_plus_zero = sum(1 for v in merged.values() if v.get("Y_mode") == "v1_plus_zero_VPREB3")
    x_exact = sum(1 for v in merged.values() if v.get("X_exact") is True)
    row_ids_exact = sum(1 for v in merged.values() if v.get("row_ids_exact") is True)
    tile_coords_exact = sum(1 for v in merged.values() if v.get("tile_coords_exact") is True)
    reg_discrete_exact = sum(1 for v in merged.values() if v.get("reg_discrete_exact") is True)
    reg_bitwise_exact = sum(1 for v in merged.values() if v.get("reg_bitwise_exact") is True)
    reg_flag_exact = sum(1 for v in merged.values() if v.get("reg_exact") is True)

    reg_diffs = [float(v["reg_max_abs_diff"]) for v in merged.values() if "reg_max_abs_diff" in v]
    reg_min_diff = min(reg_diffs) if reg_diffs else None
    reg_max_diff = max(reg_diffs) if reg_diffs else None
    reg_within_tol = sum(1 for d in reg_diffs if d <= atol)

    all24_counts = None
    if all24_path.is_file():
        a24 = json.loads(all24_path.read_text(encoding="utf-8"))
        all24_counts = {
            "n_total": a24.get("n_total"),
            "n_pass": a24.get("n_pass"),
            "n_fail": a24.get("n_fail"),
            "n_unresolved": a24.get("n_unresolved"),
        }

    discrepancy_detected = reg_bitwise_exact < reg_flag_exact
    return {
        "n_reconstructed": n,
        "all24_counts": all24_counts,
        "atol": float(atol),
        "exact_counts": {
            "Y_exact": y_exact,
            "Y_exact_v1": y_exact_v1,
            "Y_v1_plus_zero_VPREB3": y_v1_plus_zero,
            "X_exact": x_exact,
            "row_ids_exact": row_ids_exact,
            "tile_coords_exact": tile_coords_exact,
            "reg_discrete_exact": reg_discrete_exact,
        },
        "registration_float_diagnostics": {
            "reg_exact_flag_true": reg_flag_exact,
            "reg_bitwise_exact_true": reg_bitwise_exact,
            "reg_within_tolerance_count": reg_within_tol,
            "reg_min_abs_diff": reg_min_diff,
            "reg_max_abs_diff": reg_max_diff,
            "all_within_tolerance": reg_within_tol == len(reg_diffs) and len(reg_diffs) == n,
        },
        "reporting_discrepancy_detected": discrepancy_detected,
        "accurate_classification": (
            "within_float_tolerance"
            if discrepancy_detected and reg_within_tol == n
            else ("bitwise_identical" if reg_bitwise_exact == n else "exceeds_tolerance")
        ),
    }
