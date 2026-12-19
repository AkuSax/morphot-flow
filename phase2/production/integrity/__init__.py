"""Unified receipt integrity verification and reconstruction reporting accuracy (s03)."""
from __future__ import annotations

from importlib import import_module
from typing import Any

_EXPORTS = {
    "DEFAULT_FLOAT_ATOL": "phase2.production.integrity.reconstruction_addendum",
    "classify_array_comparison": "phase2.production.integrity.reconstruction_addendum",
    "summarize_reconstruction_discrepancy": "phase2.production.integrity.reconstruction_addendum",
    "FEASIBILITY_RUNS": "phase2.production.integrity.unified_verifier",
    "VALIDITY_S01_RUNS": "phase2.production.integrity.unified_verifier",
    "VALIDITY_S02_RUNS": "phase2.production.integrity.unified_verifier",
    "discover_s03_runs": "phase2.production.integrity.unified_verifier",
    "verify_all_receipts": "phase2.production.integrity.unified_verifier",
    "verify_single_receipt": "phase2.production.integrity.unified_verifier",
}

__all__ = list(_EXPORTS.keys())


def __getattr__(name: str) -> Any:
    mod_name = _EXPORTS.get(name)
    if mod_name is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(import_module(mod_name), name)
    globals()[name] = value
    return value
