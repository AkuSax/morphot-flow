"""Deterministic validation and ranking for external human lung spatial cohorts.

Offline only. Never contacts repositories or infers donor independence from
institution differences alone.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Literal

INDEPENDENCE_VOCAB = frozenset(
    {"overlap_observed", "no_observed_overlap", "independence_documented", "unknown"}
)
EVIDENCE_CLASSES = frozenset(
    {"measured", "documented", "inferred", "assumption", "proposed"}
)
SAME_COHORT_MARKERS = frozenset(
    {"GSE250346", "GSE276934", "GSE276945", "CAMEO-LUNG", "THEISLAB/CAMEO-LUNG"}
)
EXTERNAL_ROLES = frozenset(
    {"external_validation", "same_cohort_cross_check", "cohort_expansion", "excluded"}
)


@dataclass(frozen=True)
class CandidateRecord:
    """Metadata record for a single candidate spatial lung cohort."""

    accession: str
    organism: str
    has_paired_histology: bool
    has_spatial_rna: bool
    has_ipf: bool
    has_controls: bool
    access: Literal["public_ungated", "gated", "restricted"]
    independence: str
    evidence_class: str
    same_cohort_as_b1: bool = False
    is_cohort_expansion: bool = False
    has_fullres_he: bool = False
    documented_donor_counts: bool = False
    assay: str = "unknown"
    exclusion_reason: str = ""


def _require_nonempty(value: str, field: str) -> None:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"missing or empty {field}")


def validate_candidate(record: CandidateRecord) -> CandidateRecord:
    """Validate candidate vocabulary and required fields."""
    _require_nonempty(record.accession, "accession")
    _require_nonempty(record.organism, "organism")
    if record.independence not in INDEPENDENCE_VOCAB:
        raise ValueError(f"invalid independence status: {record.independence!r}")
    if record.evidence_class not in EVIDENCE_CLASSES:
        raise ValueError(f"invalid evidence class: {record.evidence_class!r}")
    if record.access not in {"public_ungated", "gated", "restricted"}:
        raise ValueError(f"invalid access status: {record.access!r}")
    if record.same_cohort_as_b1 and record.independence == "independence_documented":
        raise ValueError("same-cohort record cannot claim independence_documented")
    return record


def classify_external_role(record: CandidateRecord) -> str:
    """Classify a candidate strictly per phase2/validity/CONTRACT.md rules.

    CAMEO-Lung and GSE276934 are same-cohort cross-checks; additional GSE250346
    donors are cohort expansion. Neither can qualify as external validation.
    """
    validate_candidate(record)
    key = record.accession.strip().upper()
    if record.is_cohort_expansion:
        return "cohort_expansion"
    if record.same_cohort_as_b1 or key in SAME_COHORT_MARKERS:
        return "same_cohort_cross_check"
    if record.organism.strip().lower() not in {"homo sapiens", "human"}:
        return "excluded"
    if not (record.has_paired_histology and record.has_spatial_rna and record.has_ipf):
        return "excluded"
    if record.independence == "overlap_observed":
        return "excluded"
    if record.exclusion_reason.strip():
        return "excluded"
    return "external_validation"


def _rank_key(record: CandidateRecord) -> tuple[int, int, int, int, int, int, str]:
    role = classify_external_role(record)
    return (
        0 if role == "external_validation" else 1,
        0 if record.has_controls else 1,
        0 if record.access == "public_ungated" else 1,
        0 if record.has_fullres_he else 1,
        0 if record.documented_donor_counts else 1,
        0 if record.independence == "independence_documented" else 1,
        record.accession.upper(),
    )


def rank_candidates(
    records: Iterable[CandidateRecord], limit: int = 3
) -> list[CandidateRecord]:
    """Return up to ``limit`` eligible external validation candidates, ranked."""
    if not isinstance(limit, int) or limit < 1:
        raise ValueError("limit must be a positive integer")
    eligible = [
        validate_candidate(r)
        for r in records
        if classify_external_role(r) == "external_validation"
    ]
    return sorted(eligible, key=_rank_key)[:limit]


def summarize_search_log(queries: Iterable[dict]) -> dict[str, int]:
    """Validate and summarize a negative search record."""
    total_queries = 0
    total_screened = 0
    total_excluded = 0
    for entry in queries:
        if not isinstance(entry, dict):
            raise ValueError("search query entry must be a dict")
        _require_nonempty(entry.get("repository", ""), "repository")
        _require_nonempty(entry.get("query", ""), "query")
        _require_nonempty(entry.get("date", ""), "date")
        screened = entry.get("screened")
        excluded = entry.get("excluded")
        if (
            not isinstance(screened, int)
            or not isinstance(excluded, int)
            or screened < 0
            or excluded < 0
            or excluded > screened
        ):
            raise ValueError("screened and excluded must be ints with 0 <= excluded <= screened")
        total_queries += 1
        total_screened += screened
        total_excluded += excluded
    return {
        "queries": total_queries,
        "screened": total_screened,
        "excluded": total_excluded,
        "retained": total_screened - total_excluded,
    }
