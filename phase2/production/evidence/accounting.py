"""Strict prediction accounting, method requirement policy, and forensic audit helpers (s04).

Separates actual finite prediction array SHA-256 digests from method execution status strings,
separates reproducibility from experimental completeness, and provides read-only forensic
reconciliation for saved experiment directories.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.types import sha256_hex

ALL_PROTOCOL_METHODS_13: tuple[str, ...] = (
    "training_mean",
    "low_level_image_density",
    "image_cell_composition",
    "frozen_embedding_ridge",
    "frozen_embedding_mlp",
    "knn5_cosine",
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca_global",
    "gene_shuffled_atlas_pca_abundance_stratified",
    "lineage_stratified_atlas_pca",
    "within_slide_permutation",
    "spatial_registration_sensitivity",
)

LEGACY_GENE_SHUFFLED_ALIAS = "gene_shuffled_atlas_pca"

DEFAULT_OPTIONAL_METHODS: frozenset[str] = frozenset({"image_cell_composition"})

CORE_REQUIRED_METHODS: frozenset[str] = frozenset(
    (set(ALL_PROTOCOL_METHODS_13) - set(DEFAULT_OPTIONAL_METHODS))
    | {LEGACY_GENE_SHUFFLED_ALIAS}
)

_HEX_LOWER = frozenset("0123456789abcdef")


def is_valid_sha256_hex(value: Any) -> bool:
    """Return True iff ``value`` is a lowercase 64-character hexadecimal SHA-256 digest."""
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(ch in _HEX_LOWER for ch in value)
    )


def _digest_finite_array(arr: Any) -> str | None:
    """Compute SHA-256 hex of a finite float64 C-contiguous array, or None if invalid."""
    try:
        a = np.ascontiguousarray(np.asarray(arr, dtype=np.float64))
    except (TypeError, ValueError):
        return None
    if a.size == 0 or not np.isfinite(a).all():
        return None
    return sha256_hex(a.tobytes())


@dataclass(frozen=True)
class MethodRequirementPolicy:
    """Explicit classification of required vs. optional methods for an evaluation protocol."""

    required_methods: frozenset[str]
    optional_methods: frozenset[str]
    default_unknown_tier: str = "required"

    def __post_init__(self) -> None:
        overlap = self.required_methods & self.optional_methods
        if overlap:
            raise ValueError(
                f"methods cannot be both required and optional: {sorted(overlap)}"
            )
        if self.default_unknown_tier not in ("required", "optional"):
            raise ValueError(
                f"default_unknown_tier must be 'required' or 'optional', got {self.default_unknown_tier!r}"
            )

    def requirement_tier(self, method_id: str) -> str:
        if method_id in self.required_methods:
            return "required"
        if method_id in self.optional_methods:
            return "optional"
        return self.default_unknown_tier

    def to_dict(self) -> dict[str, Any]:
        return {
            "required_methods": sorted(self.required_methods),
            "optional_methods": sorted(self.optional_methods),
            "default_unknown_tier": self.default_unknown_tier,
        }


def default_protocol_policy(
    declared_methods: Sequence[str] | None = None,
    *,
    composition_optional: bool = True,
) -> MethodRequirementPolicy:
    """Return the default s04 requirement policy for the 13-method protocol matrix.

    When ``composition_optional=True``, ``image_cell_composition`` is explicitly optional
    so missing verified image-only composition estimators do not block unrelated runs
    (while still blocking claim C2 and never counting as a matching prediction).
    """
    base_all = set(CORE_REQUIRED_METHODS) | set(DEFAULT_OPTIONAL_METHODS)
    if declared_methods is not None:
        base_all |= set(declared_methods)

    optional: set[str] = set()
    if composition_optional and "image_cell_composition" in base_all:
        optional.add("image_cell_composition")

    required = base_all - optional
    return MethodRequirementPolicy(
        required_methods=frozenset(required),
        optional_methods=frozenset(optional),
    )


@dataclass(frozen=True)
class MethodStatusRecord:
    """Per-run-key accounting entry separating prediction validity from status metadata."""

    run_key: str
    method_id: str
    status: str
    reason: str | None
    requirement_tier: str
    has_prediction_array: bool
    has_valid_prediction_hash: bool
    prediction_sha256: str | None
    has_scoring_record: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_key": self.run_key,
            "method_id": self.method_id,
            "status": self.status,
            "reason": self.reason,
            "requirement_tier": self.requirement_tier,
            "has_prediction_array": self.has_prediction_array,
            "has_valid_prediction_hash": self.has_valid_prediction_hash,
            "prediction_sha256": self.prediction_sha256,
            "has_scoring_record": self.has_scoring_record,
        }


@dataclass(frozen=True)
class PredictionAccountingSummary:
    """Aggregated run accounting separating valid prediction hashes from execution statuses."""

    prediction_digests: dict[str, str]
    method_status_records: dict[str, MethodStatusRecord]
    artifact_registration_count: int
    successful_prediction_count: int
    completed_scoring_count: int
    requested_runs: int
    successful_predictions: int
    valid_prediction_hashes: int
    missing_dependencies: int
    failed_runs: int
    skipped_optional: int
    skipped_required: int
    completed_scoring_records: int
    missing_dependency_reasons: dict[str, int]
    missing_required_run_keys: tuple[str, ...]
    status_counts: dict[str, int]
    policy: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "requested_runs": self.requested_runs,
            "artifact_registration_count": self.artifact_registration_count,
            "successful_predictions": self.successful_predictions,
            "successful_prediction_count": self.successful_prediction_count,
            "valid_prediction_hashes": self.valid_prediction_hashes,
            "completed_scoring_records": self.completed_scoring_records,
            "completed_scoring_count": self.completed_scoring_count,
            "missing_dependencies": self.missing_dependencies,
            "failed_runs": self.failed_runs,
            "skipped_optional": self.skipped_optional,
            "skipped_required": self.skipped_required,
            "missing_dependency_reasons": dict(sorted(self.missing_dependency_reasons.items())),
            "missing_required_run_keys": list(self.missing_required_run_keys),
            "status_counts": dict(sorted(self.status_counts.items())),
            "prediction_digests": dict(sorted(self.prediction_digests.items())),
            "method_status_count": len(self.method_status_records),
            "policy": self.policy,
        }


def _classify_non_completed_status(status: str) -> str:
    lowered = status.casefold()
    if "unresolved_dependency" in lowered or "missing_dependency" in lowered:
        return "missing_dependency"
    if lowered.startswith("failed") or lowered.startswith("error") or lowered in ("failed", "error"):
        return "failed"
    return "skipped"


def _has_completed_scoring(record: Mapping[str, Any]) -> bool:
    per_donor = record.get("per_donor")
    if isinstance(per_donor, Mapping) and len(per_donor) > 0:
        return True
    if record.get("mean_pcc") is not None or record.get("mean_mse") is not None:
        return True
    return False


def _infer_method_id(record: Mapping[str, Any], run_key: str) -> str:
    for field_name in ("method_id", "method"):
        val = record.get(field_name)
        if isinstance(val, str) and val:
            return val
    # Fallback for standard run_key format: fold|budget|draw|method|seed
    parts = run_key.split("|")
    if len(parts) >= 4 and parts[3]:
        return parts[3]
    return "unknown_method"


def summarize_run_accounting(
    cell_records: Mapping[str, Mapping[str, Any]] | Sequence[Mapping[str, Any]],
    *,
    policy: MethodRequirementPolicy | None = None,
    artifact_registration_count: int | None = None,
) -> PredictionAccountingSummary:
    """Build a strict ``PredictionAccountingSummary`` from per-cell run records.

    Guarantees:
    - ``prediction_digests`` contains ONLY valid 64-lowercase-hex SHA-256 digests of finite
      prediction arrays. Status strings such as ``"status:unresolved_dependency_..."`` are
      strictly excluded from ``prediction_digests`` and recorded only in
      ``method_status_records``.
    - Missing/skipped/failed runs are counted under ``skipped_optional`` or
      ``skipped_required`` according to ``policy``.
    """
    active_policy = policy if policy is not None else default_protocol_policy()

    if isinstance(cell_records, Mapping):
        items = [
            (str(rk), rec)
            for rk, rec in sorted(cell_records.items(), key=lambda kv: str(kv[0]))
        ]
    else:
        items = []
        for idx, rec in enumerate(cell_records):
            rk = str(rec.get("run_key") or f"record_{idx:06d}")
            items.append((rk, rec))
        items.sort(key=lambda kv: kv[0])

    prediction_digests: dict[str, str] = {}
    status_records: dict[str, MethodStatusRecord] = {}
    status_counts: dict[str, int] = {}
    missing_dep_reasons: dict[str, int] = {}
    missing_required_keys: list[str] = []

    successful_predictions = 0
    missing_dependencies = 0
    failed_runs = 0
    skipped_optional = 0
    skipped_required = 0
    completed_scoring_records = 0

    for run_key, rec in items:
        method_id = _infer_method_id(rec, run_key)
        raw_status = str(rec.get("status") or rec.get("execution_status") or "unknown")
        reason_raw = rec.get("reason")
        reason = str(reason_raw) if reason_raw is not None else None
        tier = active_policy.requirement_tier(method_id)

        status_counts[raw_status] = status_counts.get(raw_status, 0) + 1

        raw_pred = rec.get("predictions")
        has_pred_array = raw_pred is not None
        raw_hash = rec.get("prediction_sha256")

        valid_hash: str | None = None
        if raw_status == "completed":
            if is_valid_sha256_hex(raw_hash):
                valid_hash = raw_hash
            elif has_pred_array:
                valid_hash = _digest_finite_array(raw_pred)
            # Note: even if caller passed a non-hex string like "status:...", reject it!

        has_valid_hash = valid_hash is not None
        has_scoring = raw_status == "completed" and has_valid_hash and _has_completed_scoring(rec)

        if raw_status == "completed" and has_valid_hash:
            assert valid_hash is not None
            prediction_digests[run_key] = valid_hash
            successful_predictions += 1
            if has_scoring:
                completed_scoring_records += 1
        elif raw_status == "completed" and not has_valid_hash:
            # Malformed completed record lacking a valid 64-hex prediction hash counts as failed!
            failed_runs += 1
            if tier == "optional":
                skipped_optional += 1
            else:
                skipped_required += 1
                missing_required_keys.append(run_key)
        else:
            kind = _classify_non_completed_status(raw_status)
            if kind == "missing_dependency":
                missing_dependencies += 1
                reason_key = raw_status if reason is None else f"{raw_status}:{reason}"
                missing_dep_reasons[reason_key] = missing_dep_reasons.get(reason_key, 0) + 1
            elif kind == "failed":
                failed_runs += 1
            if tier == "optional":
                skipped_optional += 1
            else:
                skipped_required += 1
                missing_required_keys.append(run_key)

        status_records[run_key] = MethodStatusRecord(
            run_key=run_key,
            method_id=method_id,
            status=raw_status,
            reason=reason,
            requirement_tier=tier,
            has_prediction_array=has_pred_array or has_valid_hash,
            has_valid_prediction_hash=has_valid_hash,
            prediction_sha256=valid_hash,
            has_scoring_record=has_scoring,
        )

    requested_runs = len(items)
    reg_count = (
        int(artifact_registration_count)
        if artifact_registration_count is not None
        else requested_runs
    )
    return PredictionAccountingSummary(
        prediction_digests=prediction_digests,
        method_status_records=status_records,
        artifact_registration_count=reg_count,
        successful_prediction_count=successful_predictions,
        completed_scoring_count=completed_scoring_records,
        requested_runs=requested_runs,
        successful_predictions=successful_predictions,
        valid_prediction_hashes=len(prediction_digests),
        missing_dependencies=missing_dependencies,
        failed_runs=failed_runs,
        skipped_optional=skipped_optional,
        skipped_required=skipped_required,
        completed_scoring_records=completed_scoring_records,
        missing_dependency_reasons=missing_dep_reasons,
        missing_required_run_keys=tuple(missing_required_keys),
        status_counts=status_counts,
        policy=active_policy.to_dict(),
    )


def _completeness_snapshot(acc: PredictionAccountingSummary) -> dict[str, Any]:
    req_total = sum(
        1 for rec in acc.method_status_records.values() if rec.requirement_tier == "required"
    )
    req_completed = sum(
        1
        for rec in acc.method_status_records.values()
        if rec.requirement_tier == "required" and rec.has_valid_prediction_hash
    )
    return {
        "requested_runs": acc.requested_runs,
        "valid_prediction_hashes": acc.valid_prediction_hashes,
        "overall_completion_rate": (
            acc.valid_prediction_hashes / acc.requested_runs if acc.requested_runs > 0 else 0.0
        ),
        "required_total": req_total,
        "required_completed": req_completed,
        "required_completion_rate": (
            req_completed / req_total if req_total > 0 else 0.0
        ),
        "missing_dependencies": acc.missing_dependencies,
        "failed_runs": acc.failed_runs,
        "skipped_optional": acc.skipped_optional,
        "skipped_required": acc.skipped_required,
        "missing_required_run_keys": list(acc.missing_required_run_keys),
    }


def compare_two_runs_accounting(
    run1_accounting: PredictionAccountingSummary,
    run2_accounting: PredictionAccountingSummary,
) -> dict[str, Any]:
    """Compare two runs with strict separation between reproducibility and completeness.

    Missing dependencies and status-only entries are NEVER counted as matching predictions.
    """
    d1 = run1_accounting.prediction_digests
    d2 = run2_accounting.prediction_digests
    all_hash_keys = sorted(set(d1.keys()) | set(d2.keys()))
    only_1 = [k for k in all_hash_keys if k in d1 and k not in d2]
    only_2 = [k for k in all_hash_keys if k in d2 and k not in d1]
    shared_hash_keys = [k for k in all_hash_keys if k in d1 and k in d2]

    matching_hashes = sum(1 for k in shared_hash_keys if d1[k] == d2[k])
    mismatched_hashes = [k for k in shared_hash_keys if d1[k] != d2[k]]

    s1 = run1_accounting.method_status_records
    s2 = run2_accounting.method_status_records
    all_status_keys = sorted(set(s1.keys()) | set(s2.keys()))
    status_matches = sum(
        1 for k in all_status_keys if k in s1 and k in s2 and s1[k].status == s2[k].status
    )
    status_only_excluded = sum(
        1
        for k in all_status_keys
        if (k in s1 and not s1[k].has_valid_prediction_hash)
        or (k in s2 and not s2[k].has_valid_prediction_hash)
    )

    c1 = _completeness_snapshot(run1_accounting)
    c2 = _completeness_snapshot(run2_accounting)

    return {
        "reproducibility": {
            "matching_valid_prediction_hashes": matching_hashes,
            "total_valid_prediction_hashes_union": len(all_hash_keys),
            "total_valid_prediction_hashes_run1": len(d1),
            "total_valid_prediction_hashes_run2": len(d2),
            "mismatched_prediction_hashes": mismatched_hashes,
            "only_in_run1_prediction_hashes": only_1,
            "only_in_run2_prediction_hashes": only_2,
            "prediction_hash_match_rate": (
                matching_hashes / len(all_hash_keys) if all_hash_keys else None
            ),
            "status_parity_matches": status_matches,
            "status_parity_total": len(all_status_keys),
            "status_parity_exact": status_matches == len(all_status_keys),
            "status_only_entries_excluded_from_prediction_match": status_only_excluded,
        },
        "experimental_completeness": {
            "run1": c1,
            "run2": c2,
            "both_complete_required": (
                c1["skipped_required"] == 0 and c2["skipped_required"] == 0
            ),
            "both_fully_complete": (
                c1["valid_prediction_hashes"] == c1["requested_runs"]
                and c2["valid_prediction_hashes"] == c2["requested_runs"]
                and c1["requested_runs"] == c2["requested_runs"]
            ),
        },
    }


def audit_saved_experiment_dir(
    run_dir: str | Path,
    *,
    policy: MethodRequirementPolicy | None = None,
) -> dict[str, Any]:
    """Read-only forensic audit of a saved experiment directory (e.g. s03-integration/run1).

    Reconciles reported ``prediction_digests`` entries against per-artifact JSON records,
    strictly distinguishing valid 64-hex prediction hashes from status strings.
    """
    base = Path(run_dir)
    result_path = base / "experiment_result.json"
    if not result_path.is_file():
        raise FileNotFoundError(f"missing experiment_result.json in {base}")

    exp = json.loads(result_path.read_text(encoding="utf-8"))
    declared_methods = list(exp.get("config", {}).get("methods", ()))
    active_policy = (
        policy if policy is not None else default_protocol_policy(declared_methods)
    )

    artifacts_dir = base / "artifacts"
    records: list[Mapping[str, Any]] = []
    if artifacts_dir.is_dir():
        for ap in sorted(artifacts_dir.glob("*.json")):
            records.append(json.loads(ap.read_text(encoding="utf-8")))

    accounting = summarize_run_accounting(
        records,
        policy=active_policy,
        artifact_registration_count=len(records),
    )

    reported_digests = exp.get("prediction_digests", {})
    reported_total = len(reported_digests) if isinstance(reported_digests, Mapping) else 0
    reported_valid_hex = 0
    reported_status_strings: dict[str, int] = {}
    reported_other = 0
    if isinstance(reported_digests, Mapping):
        for val in reported_digests.values():
            if is_valid_sha256_hex(val):
                reported_valid_hex += 1
            elif isinstance(val, str) and val.startswith("status:"):
                reported_status_strings[val] = reported_status_strings.get(val, 0) + 1
            else:
                reported_other += 1

    return {
        "run_dir": str(base),
        "reproducibility_digest": exp.get("reproducibility_digest"),
        "config_digest": exp.get("config_digest"),
        "requested_method_runs": accounting.requested_runs,
        "artifact_registration_count": accounting.artifact_registration_count,
        "successful_predictions": accounting.successful_predictions,
        "valid_prediction_hashes": accounting.valid_prediction_hashes,
        "missing_dependencies": accounting.missing_dependencies,
        "missing_dependency_reasons": dict(sorted(accounting.missing_dependency_reasons.items())),
        "failed_runs": accounting.failed_runs,
        "skipped_optional": accounting.skipped_optional,
        "skipped_required": accounting.skipped_required,
        "completed_scoring_records": accounting.completed_scoring_records,
        "reported_prediction_digests_reconciliation": {
            "reported_total_entries": reported_total,
            "valid_64hex_prediction_hashes": reported_valid_hex,
            "non_hash_status_strings_total": sum(reported_status_strings.values()),
            "non_hash_status_strings_by_value": dict(sorted(reported_status_strings.items())),
            "other_malformed_entries": reported_other,
            "matches_artifact_valid_hashes": reported_valid_hex == accounting.valid_prediction_hashes,
        },
        "accounting": accounting.to_dict(),
    }
