"""reference feasibility utilities. Owned by the reference worker.

Offline helpers for checking whether a single-cell atlas can serve as an
independent reference for the paired spatial benchmark. Identity is exact
string equality; every other match is reported as a normalized match with its
rule. Nothing is silently dropped or reordered.
"""
import math
import re

from phase2.integration.linkage import donor_ids

__all__ = ["normalize_ids", "intersect_features", "participant_overlap",
           "missing_metadata", "donor_groups",
           # reference-s02: streaming panel detection (see panel_detection.py)
           "mtx_header", "mtx_orientation", "stream_mtx", "parse_sha256sums", "sha256_file",
           "group_detection", "panel_share", "low_detection", "allocate_quota",
           "sample_mixtures", "mixture_summary"]

KINDS = ("ensembl", "symbol")
RULES = ("exact", "ensembl_version", "casefold", "alias")
ENSEMBL = re.compile(r"^(ENS[A-Z]*[GTPE]\d{11})(?:\.(\d+))?$")
MISSING_TOKENS = frozenset({"", "na", "n/a", "nan", "none", "null", "missing", "unknown", "unk", "?"})
INDEPENDENCE = ("overlap_observed", "no_observed_overlap", "independence_documented", "unknown")


def _ids(ids, name, allow_empty=False):
    """Validate an ordered identifier sequence and return it as a list."""
    if not isinstance(ids, (list, tuple)):
        raise ValueError(f"{name}: expected a list or tuple of strings")
    if not ids and not allow_empty:
        raise ValueError(f"{name}: empty identifier list")
    for value in ids:
        if not isinstance(value, str) or not value:
            raise ValueError(f"{name}: empty or non-string identifier")
        if value != value.strip():
            raise ValueError(f"{name}: identifier with leading or trailing whitespace")
    return list(ids)


def _key(value, rule):
    if rule == "ensembl_version":
        match = ENSEMBL.match(value)
        return match.group(1) if match else None
    if rule == "casefold":
        return value.casefold()
    return value


def normalize_ids(ids, kind):
    """Return normalized keys for ``ids`` and the rule applied to each entry.

    kind="ensembl" strips a version suffix; kind="symbol" case-folds.
    ``rules[i]`` lists the rules that changed entry ``i`` (empty if unchanged).
    Ensembl-kind entries that do not look like Ensembl IDs are left unchanged
    and listed in ``nonconforming``. Collisions (several inputs with one key)
    are reported, never resolved.
    """
    values = _ids(ids, "ids")
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    normalized, rules, nonconforming = [], [], []
    for i, value in enumerate(values):
        if kind == "ensembl":
            match = ENSEMBL.match(value)
            if not match:
                nonconforming.append(i)
                normalized.append(value)
                rules.append([])
                continue
            out = match.group(1)
            normalized.append(out)
            rules.append(["ensembl_version"] if out != value else [])
        else:
            out = value.casefold()
            normalized.append(out)
            rules.append(["casefold"] if out != value else [])
    groups = {}
    for i, out in enumerate(normalized):
        groups.setdefault(out, []).append(i)
    collisions = {k: v for k, v in groups.items() if len(v) > 1}
    return dict(kind=kind, normalized=normalized, rules=rules,
                changed=sum(bool(r) for r in rules), nonconforming=nonconforming,
                collisions=collisions)


def _alias_table(aliases):
    if aliases is None:
        return None, None
    if not isinstance(aliases, dict):
        raise ValueError("aliases: expected {'version': str, 'table': {name: [symbols]}}")
    version, table = aliases.get("version"), aliases.get("table")
    if not isinstance(version, str) or not version.strip() or version != version.strip():
        raise ValueError("aliases: missing version")
    if not isinstance(table, dict):
        raise ValueError("aliases: missing table")
    canon = {}
    for name, targets in table.items():
        _ids([name], "alias name")
        if isinstance(targets, str):
            targets = [targets]
        canon[name] = set(_ids(targets, "alias targets"))
    return version, canon


def _positions(values):
    groups = {}
    for i, value in enumerate(values):
        groups.setdefault(value, []).append(i)
    return groups


def intersect_features(panel, reference, aliases=None):
    """Align ``reference`` features to ``panel`` order.

    Tiers, applied in order to each still-unmatched panel entry: exact,
    ensembl_version (strip suffix on both sides), casefold, alias (only when a
    versioned alias table is supplied). A panel entry with more than one
    candidate at a tier is ambiguous and is not tried at later tiers. Panel
    entries that occur more than once are reported as duplicates and excluded.
    Reference entries claimed by more than one panel entry are collisions and
    all claimants are excluded. ``reference_indices[k]`` is the reference
    position of ``shared[k]``.
    """
    panel = _ids(panel, "panel")
    reference = _ids(reference, "reference")
    version, canon = _alias_table(aliases)
    panel_dups = {k: v for k, v in _positions(panel).items() if len(v) > 1}
    ref_dups = {k: v for k, v in _positions(reference).items() if len(v) > 1}

    indexes = {}
    for rule in ("exact", "ensembl_version", "casefold"):
        index = {}
        for j, value in enumerate(reference):
            key = _key(value, rule)
            if key is not None:
                index.setdefault(key, []).append(j)
        indexes[rule] = index
    if canon is not None:
        index = {}
        for j, value in enumerate(reference):
            for key in canon.get(value, set()) | {value}:
                index.setdefault(key, set()).add(j)
        indexes["alias"] = {k: sorted(v) for k, v in index.items()}

    candidate, ambiguous, missing = {}, [], []
    for i, value in enumerate(panel):
        if value in panel_dups:
            continue
        found = None
        for rule in RULES:
            if rule == "alias":
                if canon is None:
                    break
                targets = canon.get(value, set())
                if len(targets) > 1:
                    ambiguous.append(dict(panel=value, panel_index=i, rule=rule,
                                          candidates=[], targets=sorted(targets)))
                    found = "ambiguous"
                    break
                hits = sorted({j for t in targets | {value} for j in indexes[rule].get(t, [])})
            else:
                key = _key(value, rule)
                hits = indexes[rule].get(key, []) if key is not None else []
            if len(hits) > 1:
                ambiguous.append(dict(panel=value, panel_index=i, rule=rule, candidates=hits))
                found = "ambiguous"
                break
            if len(hits) == 1:
                found = (rule, hits[0])
                break
        if found is None:
            missing.append(value)
        elif found != "ambiguous":
            candidate[i] = found

    claims = _positions([j for _, j in candidate.values()])
    collided = {j: [i for i in candidate if candidate[i][1] == j]
                for j, owners in claims.items() if len(owners) > 1}
    collisions = [dict(reference=reference[j], reference_index=j,
                       panel=[panel[i] for i in owners], panel_indices=owners)
                  for j, owners in sorted(collided.items())]
    excluded = {i for owners in collided.values() for i in owners}

    matches = []
    for i in sorted(candidate):
        if i in excluded:
            continue
        rule, j = candidate[i]
        record = dict(panel=panel[i], panel_index=i, reference=reference[j],
                      reference_index=j, rule=rule)
        if rule == "alias":
            record["alias_version"] = version
        matches.append(record)
    counts = {rule: sum(m["rule"] == rule for m in matches) for rule in RULES}
    counts.update(panel=len(panel), reference=len(reference), shared=len(matches),
                  missing=len(missing), ambiguous=len(ambiguous),
                  panel_duplicates=sum(len(v) for v in panel_dups.values()),
                  reference_duplicates=sum(len(v) for v in ref_dups.values()),
                  collisions=len(excluded))
    if not matches:
        status = "unresolved"
    elif counts["exact"] == len(matches):
        status = "verified"
    else:
        status = "inferred"
    return dict(shared=[m["panel"] for m in matches],
                panel_indices=[m["panel_index"] for m in matches],
                reference_indices=[m["reference_index"] for m in matches],
                matches=matches, missing=missing,
                duplicates=dict(panel=panel_dups, reference=ref_dups),
                ambiguous=ambiguous, collisions=collisions, counts=counts,
                alias_version=version, mapping_status=status,
                complete=len(matches) == len(panel))


def _donors(values, name):
    values = _ids(values, name)
    try:
        return donor_ids(list(values))
    except ValueError:
        raise ValueError(f"{name}: expected unique, known donor identifiers") from None


def participant_overlap(spatial_donors, reference_donors, crosswalk):
    """Classify donor independence using the contract vocabulary.

    ``crosswalk`` is None (status ``unknown``) or a dict with keys
    ``evidence`` (str), ``spatial`` and ``reference`` (donor -> person key)
    and optional ``documented_disjoint`` (bool: a primary source states the
    cohorts are disjoint). Matching labels across studies without a crosswalk
    are never evidence. ``no_observed_overlap`` never implies independence.
    """
    spatial = _donors(spatial_donors, "spatial_donors")
    reference = _donors(reference_donors, "reference_donors")
    labels = len(set(spatial) & set(reference))
    result = dict(status="unknown", spatial_donors=len(spatial), reference_donors=len(reference),
                  overlapping=None, overlap_pairs=[], covered=None, evidence=None,
                  identical_labels=labels, implies_independence=False)
    if crosswalk is None:
        return result
    if not isinstance(crosswalk, dict):
        raise ValueError("crosswalk: expected a dict or None")
    evidence = crosswalk.get("evidence")
    if not isinstance(evidence, str) or not evidence.strip():
        raise ValueError("crosswalk: missing evidence")
    documented = crosswalk.get("documented_disjoint", False)
    if not isinstance(documented, bool):
        raise ValueError("crosswalk: documented_disjoint must be a bool")
    maps = {}
    for side, donors in (("spatial", spatial), ("reference", reference)):
        mapping = crosswalk.get(side)
        if not isinstance(mapping, dict):
            raise ValueError(f"crosswalk: missing {side} map")
        _ids(list(mapping), f"crosswalk {side} keys", allow_empty=True)
        _ids(list(mapping.values()), f"crosswalk {side} values", allow_empty=True)
        if set(mapping) - set(donors):
            raise ValueError(f"crosswalk: {side} map names donors outside the list")
        maps[side] = mapping
    persons = {}
    for donor, person in maps["reference"].items():
        persons.setdefault(person, []).append(donor)
    pairs = sorted([s, r] for s, p in maps["spatial"].items() for r in persons.get(p, []))
    full = len(maps["spatial"]) == len(spatial) and len(maps["reference"]) == len(reference)
    if pairs:
        status = "overlap_observed"
    elif not full:
        status = "unknown"
    elif documented:
        status = "independence_documented"
    else:
        status = "no_observed_overlap"
    result.update(status=status, overlapping=len({s for s, _ in pairs}) if (pairs or full) else None,
                  overlap_pairs=pairs, evidence=evidence,
                  covered=dict(spatial=len(maps["spatial"]), reference=len(maps["reference"])),
                  implies_independence=status == "independence_documented")
    return result


def _missing_kind(record, field):
    if field not in record:
        return "absent"
    value = record[field]
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "null"
    if isinstance(value, str):
        if not value.strip():
            return "blank"
        if value.strip().casefold() in MISSING_TOKENS:
            return "token"
    return None


def missing_metadata(records, required):
    """Count missing values per required field.

    Missing means absent key, None/NaN, blank string, or a missing token such
    as "NA" or "unknown" (case-insensitive). Each kind is counted separately.
    """
    if not isinstance(records, (list, tuple)):
        raise ValueError("records: expected a list of dicts")
    fields = _ids(required, "required")
    if len(set(fields)) != len(fields):
        raise ValueError("required: duplicate field")
    counts = {f: dict(missing=0, absent=0, null=0, blank=0, token=0) for f in fields}
    complete = 0
    for record in records:
        if not isinstance(record, dict):
            raise ValueError("records: expected a list of dicts")
        ok = True
        for field in fields:
            kind = _missing_kind(record, field)
            if kind:
                counts[field][kind] += 1
                counts[field]["missing"] += 1
                ok = False
        complete += ok
    return dict(records=len(records), complete_records=complete, fields=counts)


def donor_groups(donors, groups):
    """Count donors per group from parallel per-record lists.

    Returns donors per group and the number of donors seen with more than one
    group label (conflicts are counted, never resolved).
    """
    donors = _ids(donors, "donors")
    groups = _ids(groups, "groups")
    if len(donors) != len(groups):
        raise ValueError("donors and groups differ in length")
    seen = {}
    for donor, group in zip(donors, groups):
        seen.setdefault(donor, set()).add(group)
    per_group = {}
    for donor, labels in seen.items():
        for label in labels:
            per_group[label] = per_group.get(label, 0) + 1
    records = {}
    for group in groups:
        records[group] = records.get(group, 0) + 1
    return dict(donors=len(seen), records=len(donors),
                donors_per_group=dict(sorted(per_group.items())),
                records_per_group=dict(sorted(records.items())),
                conflicting_donors=sum(len(v) > 1 for v in seen.values()))


from .panel_detection import (allocate_quota, group_detection, low_detection,  # noqa: E402
                              mixture_summary, mtx_header, mtx_orientation, panel_share,
                              parse_sha256sums, sample_mixtures, sha256_file, stream_mtx)
