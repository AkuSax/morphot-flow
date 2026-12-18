"""recovery feasibility utilities. Owned by the recovery worker.

Public functions:

- ``compare_names(release, source, aliases=None)``: name-level comparison of two
  ordered feature lists under the shared identifier convention.
- ``match_columns(release_counts, source_counts, allow_extra_source=False)``:
  exact column correspondence between row-aligned integer count matrices.
- ``checksum(names)``: SHA-256 of an ordered name list (newline-joined UTF-8).
- ``row_signatures(counts)``: column-order-invariant SHA-256 key per row, used to
  align records before ``match_columns`` when the column order is unknown.
- ``read_transcripts(path)``: per-cell counts under definitions D1-D3 from a GEO
  ``transcripts.csv.gz`` (``source.py``). Cell ids in the result are private.
- ``run_record_check(shard, transcripts, sample, definition, out)``: the record-level
  check (``record_check.py``; also a CLI). Returns the aggregate report dict.

Status vocabulary follows phase2/feasibility/CONTRACT.md. These functions never
return ``documented``: that status needs a primary source, which code cannot
establish. ``verified`` means exact equality establishes a unique bijection.
"""
import hashlib
import re

import numpy as np

__all__ = ["compare_names", "match_columns", "checksum", "row_signatures", "RULES",
           "read_transcripts", "run_record_check"]

RULES = ("ensembl_version", "case_fold", "alias")
_ENSEMBL = re.compile(r"^(ENS[A-Z]*[GTP][0-9]{6,})\.[0-9]+$")


def _names(values, field):
    """Validate an ordered identifier list. Return it as a tuple."""
    if isinstance(values, (str, bytes)) or not isinstance(values, (list, tuple)):
        raise ValueError(f"{field} must be a list or tuple of strings")
    if not values:
        raise ValueError(f"{field} is empty")
    for value in values:
        if not isinstance(value, str):
            raise ValueError(f"{field} contains a non-string identifier")
        if not value:
            raise ValueError(f"{field} contains an empty identifier")
        if value != value.strip():
            raise ValueError(f"{field} contains leading or trailing whitespace")
    return tuple(values)


def _alias_table(aliases):
    """Validate {"version": str, "table": {alias: canonical}}. Return the table."""
    if aliases is None:
        return None
    if not isinstance(aliases, dict) or set(aliases) != {"version", "table"}:
        raise ValueError("aliases must be {'version': str, 'table': dict}")
    version, table = aliases["version"], aliases["table"]
    if not isinstance(version, str) or not version.strip():
        raise ValueError("alias table needs a version")
    if not isinstance(table, dict) or not table:
        raise ValueError("alias table is empty")
    _names(list(table), "alias keys")
    _names(list(table.values()), "alias targets")
    return table


def checksum(names):
    """SHA-256 hex digest of the ordered names, joined by '\\n', UTF-8, no trailing newline."""
    return hashlib.sha256("\n".join(_names(names, "names")).encode("utf-8")).hexdigest()


def _strip_version(name):
    match = _ENSEMBL.match(name)
    return match.group(1) if match else name


def _key_functions(table):
    keys = {"ensembl_version": _strip_version, "case_fold": str.casefold}
    if table is not None:
        keys["alias"] = lambda name: table.get(name, name)
    return keys


def _duplicates(names):
    seen, dup = set(), []
    for name in names:
        if name in seen and name not in dup:
            dup.append(name)
        seen.add(name)
    return dup


def compare_names(release, source, aliases=None):
    """Compare ordered feature names of a release against a source list.

    Exact string equality is identity. Without an exact partner, a release name
    is tried against each allowed normalization separately, in ``RULES`` order:
    Ensembl version strip, case fold, then the supplied versioned alias table.
    A rule changes nothing unless it alters at least one side. Any name with more
    than one candidate is ambiguous. Exact pairs outrank normalized ones; a
    source name claimed by two exact names, by two normalized names, or by a
    normalized name after an exact claim leaves the contested names ambiguous.

    Returns ``order`` (``order[i]`` is the source index of ``release[i]``) only
    when every release and source name pairs uniquely. ``status`` is
    ``verified`` for an all-exact bijection, ``inferred`` for a bijection that
    needs normalization, and ``unresolved`` otherwise.
    """
    release = _names(release, "release")
    source = _names(source, "source")
    table = _alias_table(aliases)
    keys = _key_functions(table)

    by_name = {}
    for j, name in enumerate(source):
        by_name.setdefault(name, []).append(j)
    by_rule = {}
    for rule, key in keys.items():
        index = {}
        for j, name in enumerate(source):
            index.setdefault(key(name), []).append(j)
        by_rule[rule] = index

    proposals = []  # (release index, rule or "exact", candidate source indices)
    for i, name in enumerate(release):
        if name in by_name:
            proposals.append((i, "exact", by_name[name]))
            continue
        for rule, key in keys.items():
            # No exact partner exists, so any hit differs from the name itself.
            hits = by_rule[rule].get(key(name), [])
            if hits:
                proposals.append((i, rule, hits))
                break
        else:
            proposals.append((i, None, []))

    # Exact equality is identity, so an exact claim outranks any normalized one.
    exact_claims, norm_claims = {}, {}
    for i, rule, hits in proposals:
        if len(hits) == 1:
            (exact_claims if rule == "exact" else norm_claims).setdefault(hits[0], []).append(i)

    def contested(rule, j):
        if rule == "exact":
            return len(exact_claims[j]) > 1
        return j in exact_claims or len(norm_claims[j]) > 1

    exact, normalized, ambiguous, missing, pairs = [], [], [], [], {}
    for i, rule, hits in proposals:
        if rule is None:
            missing.append(release[i])
        elif len(hits) > 1 or contested(rule, hits[0]):
            ambiguous.append({"release_index": i, "name": release[i], "rule": rule,
                              "candidates": sorted(hits)})
        else:
            j = hits[0]
            pairs[i] = j
            if rule == "exact":
                exact.append([i, j])
            else:
                normalized.append({"release_index": i, "source_index": j, "rule": rule,
                                   "release_name": release[i], "source_name": source[j]})
    used = set(pairs.values())
    extra = [source[j] for j in range(len(source)) if j not in used
             and not any(j in a["candidates"] for a in ambiguous)]
    dup_r, dup_s = _duplicates(release), _duplicates(source)
    bijection = len(pairs) == len(release) == len(source)
    if bijection and not normalized:
        status = "verified"
    elif bijection:
        status = "inferred"
    else:
        status = "unresolved"
    return {
        "status": status,
        "release_count": len(release),
        "source_count": len(source),
        "exact": {"count": len(exact), "pairs": exact},
        "normalized": {"count": len(normalized),
                       "by_rule": {rule: sum(n["rule"] == rule for n in normalized)
                                   for rule in keys},
                       "alias_version": aliases["version"] if table is not None else None,
                       "items": normalized},
        "missing": {"count": len(missing), "names": missing},
        "extra": {"count": len(extra), "names": extra},
        "duplicates": {"count": len(dup_r) + len(dup_s), "release": dup_r, "source": dup_s},
        "ambiguous": {"count": len(ambiguous), "items": ambiguous},
        "order": [pairs[i] for i in range(len(release))] if bijection else None,
        "release_checksum": checksum(release),
    }


def _counts(matrix, field):
    """Validate a finite, non-negative, integer-valued 2-D numeric matrix. Return int64."""
    if not isinstance(matrix, np.ndarray):
        raise ValueError(f"{field} must be a NumPy array")
    if matrix.ndim != 2 or 0 in matrix.shape:
        raise ValueError(f"{field} must be a non-empty 2-D array [N, G]")
    if matrix.dtype == bool or not (np.issubdtype(matrix.dtype, np.integer)
                                    or np.issubdtype(matrix.dtype, np.floating)):
        raise ValueError(f"{field} must have an integer or float dtype")
    if np.issubdtype(matrix.dtype, np.floating):
        if not np.all(np.isfinite(matrix)):
            raise ValueError(f"{field} contains nonfinite values")
        if not np.all(matrix == np.round(matrix)):
            raise ValueError(f"{field} contains non-integer values")
        if np.any(np.abs(matrix) > 2 ** 53):
            raise ValueError(f"{field} exceeds exact float integer range")
    if np.any(matrix < 0):
        raise ValueError(f"{field} contains negative counts")
    return matrix.astype(np.int64)


def match_columns(release_counts, source_counts, allow_extra_source=False):
    """Exact column correspondence between row-aligned count matrices.

    ``release_counts`` [N, G_r] and ``source_counts`` [N, G_s] must describe the
    same N records in the same row order. Each column is compared as a whole
    integer vector. Equal vectors are the only evidence: no correlation, no
    tolerance. Columns whose vector occurs more than once across both sides
    (for example all-zero columns) form an ambiguous group and are never paired.

    ``order[i]`` is the source column of release column ``i``. It is returned and
    ``status`` is ``verified`` only when every release column has exactly one
    exact partner and, unless ``allow_extra_source`` is true, every source
    column is used. ``inferred`` means no release column lacks an exact
    counterpart but some stay tied or unpaired; otherwise ``unresolved``.
    """
    release = _counts(release_counts, "release_counts")
    source = _counts(source_counts, "source_counts")
    if release.shape[0] != source.shape[0]:
        raise ValueError("release_counts and source_counts must have the same row count")
    if not isinstance(allow_extra_source, bool):
        raise ValueError("allow_extra_source must be a bool")

    groups = {}
    for side, matrix in (("release", release), ("source", source)):
        for j in range(matrix.shape[1]):
            key = np.ascontiguousarray(matrix[:, j]).tobytes()
            groups.setdefault(key, {"release": [], "source": []})[side].append(j)

    partial = [None] * release.shape[1]
    ambiguous, unmatched_r, unmatched_s = [], [], []
    for group in groups.values():
        r, s = group["release"], group["source"]
        if len(r) == 1 and len(s) == 1:
            partial[r[0]] = s[0]
        elif r and s:
            ambiguous.append({"release": r, "source": s})
        else:
            unmatched_r.extend(r)
            unmatched_s.extend(s)
    unmatched_r.sort()
    unmatched_s.sort()
    ambiguous.sort(key=lambda g: (g["release"][0], g["source"][0]))

    paired = sum(p is not None for p in partial)
    complete = paired == release.shape[1]
    bijection = complete and (allow_extra_source or paired == source.shape[1])
    if bijection:
        status = "verified"
    elif not unmatched_r:
        status = "inferred"
    else:
        status = "unresolved"
    return {
        "status": status,
        "rows": int(release.shape[0]),
        "release_columns": int(release.shape[1]),
        "source_columns": int(source.shape[1]),
        "order": list(partial) if bijection else None,
        "partial": partial,
        "matched": paired,
        "unmatched": {"release": unmatched_r, "source": unmatched_s},
        "ambiguous": ambiguous,
        "zero_release_columns": [int(j) for j in np.flatnonzero(~release.any(axis=0))],
    }


def row_signatures(counts):
    """Return one SHA-256 hex key per row of the sorted integer values of that row.

    The key does not depend on column order, so release and source records can
    be paired (together with sample and centroid) before the column order is
    known. Equal keys only nominate candidate pairs; ties must stay unpaired.
    """
    matrix = _counts(counts, "counts")
    return [hashlib.sha256(np.sort(row).astype("<i8").tobytes()).hexdigest() for row in matrix]


def read_transcripts(path, chunksize=1_000_000):
    """Lazy wrapper for ``source.read_transcripts`` (keeps pandas out of package import)."""
    from phase2.feasibility.recovery.source import read_transcripts as _read
    return _read(path, chunksize)


def run_record_check(shard, transcripts, sample, definition, out):
    """Lazy wrapper for ``record_check.run``. Writes aggregate JSON to ``out``; returns it."""
    from phase2.feasibility.recovery.record_check import run as _run
    return _run(shard, transcripts, sample, definition, out)[0]
