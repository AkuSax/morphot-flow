"""Source-specific donor canonicalization, 5-axis identity separation, and partition disjointness."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import re
from typing import Any
import unicodedata

from phase2.production.types import ATLAS_INDEPENDENCE_STATES, UNKNOWN_ID_TOKENS

_SEPARATOR_RE = re.compile(r"[-_./\s]+")
_REQUIRED_RECORD_AXES = ("donor", "sample", "source", "slide", "row_id")


class IdentityCollisionError(ValueError):
    """Raised on malformed identifiers, placeholder tokens, or within/cross-source ID collisions."""


class PartitionOverlapError(ValueError):
    """Raised when exact or alias-normalized donors overlap across prohibited partitions."""


def _validate_clean_token(value: Any, field_name: str, *, allow_colon: bool = True) -> str:
    if not isinstance(value, str):
        raise IdentityCollisionError(f"{field_name} must be a string, got {type(value).__name__}")
    if not value:
        raise IdentityCollisionError(f"{field_name} must not be empty")
    if value != value.strip():
        raise IdentityCollisionError(f"{field_name} has leading or trailing whitespace: {value!r}")
    if any(ord(ch) < 32 for ch in value):
        raise IdentityCollisionError(f"{field_name} contains control characters: {value!r}")
    if not allow_colon and ":" in value:
        raise IdentityCollisionError(f"{field_name} must not contain ':': {value!r}")
    nfc = unicodedata.normalize("NFC", value)
    folded = nfc.casefold()
    stripped_key = _SEPARATOR_RE.sub("", folded)
    if folded in UNKNOWN_ID_TOKENS or stripped_key in UNKNOWN_ID_TOKENS or not stripped_key:
        raise IdentityCollisionError(f"{field_name} uses placeholder or empty token: {value!r}")
    return nfc


def _normalize_source(source: str) -> str:
    return _validate_clean_token(source, "source", allow_colon=False).casefold()


def donor_collision_key(raw_id: str) -> str:
    """Compute case-folded, separator-collapsed collision key preserving digits and prefixes."""
    nfc = _validate_clean_token(raw_id, "donor_id", allow_colon=True)
    if ":" in nfc:
        _, suffix = nfc.split(":", 1)
        nfc = _validate_clean_token(suffix, "donor_id", allow_colon=False)
    return _SEPARATOR_RE.sub("", nfc.casefold())


def canonicalize_donor_id(raw_id: str, *, source: str) -> str:
    """Canonicalize a donor identifier within a source namespace.

    Enforces:
    - Non-empty string without leading/trailing whitespace or control characters.
    - Rejection of placeholder tokens (``unknown``, ``na``, ``n/a``, ``none``, ``null``, ``?``, etc.).
    - Unicode NFC normalization.
    - Source-specific namespacing ``<normalized_source>:<donor_part>`` preserving legitimate
      distinct digits/prefixes (e.g., ``syn_ipf_d01`` vs ``syn_ipf_d10``, ``IPF_01`` vs ``CTRL_01``).
    - Rejection of embedded cross-source prefixes (e.g., passing ``atlas:D01`` with ``source='spatial'``).
    """
    norm_source = _normalize_source(source)
    nfc = _validate_clean_token(raw_id, "donor_id", allow_colon=True)
    if ":" in nfc:
        prefix, suffix = nfc.split(":", 1)
        norm_prefix = _normalize_source(prefix)
        if norm_prefix != norm_source:
            raise IdentityCollisionError(
                f"donor_id {raw_id!r} carries prefix {prefix!r} conflicting with source {source!r}"
            )
        donor_part = _validate_clean_token(suffix, "donor_id", allow_colon=False)
    else:
        donor_part = nfc
    return f"{norm_source}:{donor_part}"


def _extract_axis(record: Mapping[str, Any], axis: str, index: int) -> str:
    if axis == "row_id":
        if "row_id" in record:
            raw = record["row_id"]
        elif "tile" in record:
            raw = record["tile"]
        else:
            raise IdentityCollisionError(f"record[{index}] missing required axis 'row_id' (or 'tile')")
    elif axis in record:
        raw = record[axis]
    else:
        raise IdentityCollisionError(f"record[{index}] missing required axis {axis!r}")
    return _validate_clean_token(raw, f"record[{index}].{axis}", allow_colon=(axis == "donor"))


def audit_canonical_identities(
    records: Sequence[Mapping[str, str]],
    *,
    crosswalk: Mapping[tuple[str, str], str] | None = None,
    crosswalk_evidence: str | None = None,
    enforce_namespace_separation: bool = True,
    strict_cross_source_collision: bool = True,
) -> dict[str, Any]:
    """Audit donor canonicalization, 5-axis distinctness, and crosswalk independence status.

    Computational checks never prove biological donor independence;
    ``biological_independence_proven`` is always ``False``.
    """
    if isinstance(records, (str, bytes)) or not isinstance(records, Sequence) or not records:
        raise IdentityCollisionError("records must be a non-empty sequence of mappings")

    seen_row_ids: set[str] = set()
    sample_meta: dict[str, tuple[str, str, str]] = {}
    within_source_by_key: dict[tuple[str, str], tuple[str, str]] = {}
    cross_source_by_key: dict[str, dict[str, set[str]]] = {}

    donor_keys_all: set[str] = set()
    sample_keys_all: set[str] = set()
    row_keys_all: set[str] = set()
    sources_seen: set[str] = set()
    slides_seen: set[str] = set()
    canonical_donors_by_source: dict[str, set[str]] = {}
    source_donor_pairs: set[tuple[str, str]] = set()
    source_donor_canon_pairs: set[tuple[str, str]] = set()

    within_source_collisions: list[dict[str, str]] = []
    cross_source_collisions: list[dict[str, Any]] = []

    for idx, rec in enumerate(records):
        if not isinstance(rec, Mapping):
            raise IdentityCollisionError(f"record[{idx}] must be a mapping")
        raw_donor = _extract_axis(rec, "donor", idx)
        raw_sample = _extract_axis(rec, "sample", idx)
        raw_source = _extract_axis(rec, "source", idx)
        raw_slide = _extract_axis(rec, "slide", idx)
        raw_row = _extract_axis(rec, "row_id", idx)

        norm_source = _normalize_source(raw_source)
        canon_donor = canonicalize_donor_id(raw_donor, source=norm_source)
        d_key = donor_collision_key(canon_donor)
        s_key = _SEPARATOR_RE.sub("", raw_sample.casefold())
        r_key = _SEPARATOR_RE.sub("", raw_row.casefold())

        if raw_row in seen_row_ids:
            raise IdentityCollisionError(f"duplicate row_id detected: {raw_row!r}")
        seen_row_ids.add(raw_row)

        meta = (canon_donor, norm_source, raw_slide)
        prev_meta = sample_meta.get(raw_sample)
        if prev_meta is not None and prev_meta != meta:
            raise IdentityCollisionError(
                f"sample {raw_sample!r} mapped inconsistently: {prev_meta!r} vs {meta!r}"
            )
        sample_meta[raw_sample] = meta

        # Within-source collision check (case, punctuation, whitespace/NFC variants)
        ws_slot = (norm_source, d_key)
        prev_donor = within_source_by_key.get(ws_slot)
        if prev_donor is not None and prev_donor[0] != raw_donor:
            collision = {
                "source": norm_source,
                "collision_key": d_key,
                "first_raw": prev_donor[0],
                "second_raw": raw_donor,
            }
            within_source_collisions.append(collision)
            raise IdentityCollisionError(
                f"within-source donor collision in {norm_source!r}: "
                f"{prev_donor[0]!r} vs {raw_donor!r} (key={d_key!r})"
            )
        within_source_by_key[ws_slot] = (raw_donor, canon_donor)

        cross_source_by_key.setdefault(d_key, {}).setdefault(norm_source, set()).add(canon_donor)
        sources_seen.add(norm_source)
        slides_seen.add(raw_slide)
        canonical_donors_by_source.setdefault(norm_source, set()).add(canon_donor)
        source_donor_pairs.add((norm_source, raw_donor))
        source_donor_canon_pairs.add((norm_source, canon_donor))
        donor_keys_all.add(d_key)
        sample_keys_all.add(s_key)
        row_keys_all.add(r_key)

    if enforce_namespace_separation:
        row_donor_clash = sorted(row_keys_all & donor_keys_all)
        if row_donor_clash:
            raise IdentityCollisionError(
                f"row_id namespace collides with donor namespace: {row_donor_clash[:5]}"
            )
        row_sample_clash = sorted(row_keys_all & sample_keys_all)
        if row_sample_clash:
            raise IdentityCollisionError(
                f"row_id namespace collides with sample namespace: {row_sample_clash[:5]}"
            )
        donor_sample_clash = sorted(donor_keys_all & sample_keys_all)
        if donor_sample_clash:
            raise IdentityCollisionError(
                f"donor namespace collides with sample namespace: {donor_sample_clash[:5]}"
            )

    for d_key, by_source in sorted(cross_source_by_key.items()):
        if len(by_source) > 1:
            cross_source_collisions.append(
                {
                    "collision_key": d_key,
                    "sources": {src: sorted(vals) for src, vals in sorted(by_source.items())},
                }
            )

    crosswalk_provided = crosswalk is not None
    evidence_present = bool(isinstance(crosswalk_evidence, str) and crosswalk_evidence.strip())
    crosswalk_complete = False
    crosswalk_overlaps: list[dict[str, Any]] = []

    if crosswalk is not None:
        if not isinstance(crosswalk, Mapping):
            raise IdentityCollisionError("crosswalk must be a mapping of (source, raw_donor) -> subject_id")
        cw_by_key: dict[tuple[str, str], str] = {}
        subject_to_sources: dict[str, dict[str, set[str]]] = {}
        for k, subj_raw in crosswalk.items():
            if not isinstance(k, tuple) or len(k) != 2:
                raise IdentityCollisionError(f"crosswalk key must be a (source, donor) tuple, got {k!r}")
            cw_src = _normalize_source(k[0])
            cw_donor_canon = canonicalize_donor_id(k[1], source=cw_src)
            cw_key = (cw_src, donor_collision_key(cw_donor_canon))
            subj = _validate_clean_token(subj_raw, "crosswalk.subject_id", allow_colon=True)
            prev_subj = cw_by_key.get(cw_key)
            if prev_subj is not None and prev_subj != subj:
                raise IdentityCollisionError(
                    f"ambiguous crosswalk mapping for {cw_key!r}: {prev_subj!r} vs {subj!r}"
                )
            cw_by_key[cw_key] = subj
            subject_to_sources.setdefault(subj, {}).setdefault(cw_src, set()).add(cw_donor_canon)

        needed_keys = {(src, donor_collision_key(cd)) for src, cd in source_donor_canon_pairs}
        crosswalk_complete = needed_keys.issubset(cw_by_key.keys())

        for subj, by_src in sorted(subject_to_sources.items()):
            if len(by_src) > 1:
                crosswalk_overlaps.append(
                    {
                        "canonical_subject": subj,
                        "sources": {s: sorted(v) for s, v in sorted(by_src.items())},
                    }
                )

    if cross_source_collisions and strict_cross_source_collision and crosswalk is None:
        first = cross_source_collisions[0]
        raise IdentityCollisionError(
            f"cross-source donor namespace collision for key {first['collision_key']!r}: "
            f"{first['sources']}"
        )

    if crosswalk_provided and evidence_present and crosswalk_complete:
        status = "documented_overlap_excluded" if crosswalk_overlaps else "documented_disjoint"
    else:
        status = "unknown"
    assert status in ATLAS_INDEPENDENCE_STATES

    return {
        "n_records": len(records),
        "n_sources": len(sources_seen),
        "n_donors": sum(len(v) for v in canonical_donors_by_source.values()),
        "n_samples": len(sample_meta),
        "n_slides": len(slides_seen),
        "n_rows": len(seen_row_ids),
        "sources": sorted(sources_seen),
        "canonical_donors": {src: sorted(vals) for src, vals in sorted(canonical_donors_by_source.items())},
        "within_source_collisions": within_source_collisions,
        "cross_source_collisions": cross_source_collisions,
        "crosswalk_provided": crosswalk_provided,
        "crosswalk_complete": crosswalk_complete,
        "crosswalk_evidence_present": evidence_present,
        "crosswalk_overlaps": crosswalk_overlaps,
        "atlas_independence_status": status,
        "biological_independence_proven": False,
        "five_axes_verified": True,
    }


def verify_disjoint_partitions(
    partitions: Mapping[str, Sequence[str]],
    *,
    source: str = "spatial",
) -> dict[str, tuple[str, ...]]:
    """Verify exact and alias-normalized donor disjointness across prohibited partitions."""
    if not isinstance(partitions, Mapping) or not partitions:
        raise PartitionOverlapError("partitions must be a non-empty mapping")

    result: dict[str, tuple[str, ...]] = {}
    seen_key_to_partition: dict[str, tuple[str, str]] = {}

    for part_name, raw_donors in partitions.items():
        _validate_clean_token(part_name, "partition_name", allow_colon=False)
        if isinstance(raw_donors, (str, bytes)) or not isinstance(raw_donors, Sequence):
            raise PartitionOverlapError(f"partition {part_name!r} must be a sequence of donor IDs")

        local_by_key: dict[str, tuple[str, str]] = {}
        canon_set: set[str] = set()

        for raw in raw_donors:
            canon = canonicalize_donor_id(raw, source=source)
            key = donor_collision_key(canon)

            prev_local = local_by_key.get(key)
            if prev_local is not None and prev_local[0] != raw:
                raise IdentityCollisionError(
                    f"alias collision within partition {part_name!r}: {prev_local[0]!r} vs {raw!r}"
                )
            local_by_key[key] = (raw, canon)

            prev_part = seen_key_to_partition.get(key)
            if prev_part is not None and prev_part[0] != part_name:
                raise PartitionOverlapError(
                    f"donor overlap between partitions {prev_part[0]!r} ({prev_part[1]!r}) "
                    f"and {part_name!r} ({canon!r}) via key {key!r}"
                )
            seen_key_to_partition[key] = (part_name, canon)
            canon_set.add(canon)

        result[part_name] = tuple(sorted(canon_set))

    return result
