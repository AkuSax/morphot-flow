"""Conservative batch grouping for the GSE250346 release rows.

A batch is only assigned from fields that agree. Anything that conflicts or is
missing is reported as a flag and kept out of the run/date label rather than
inferred. Acquisition order and failed runs are never derived here.
"""
from collections import Counter

ARRAY_DATE_FALLBACK = "undated"
RUN_CONFLICT = "RunConflict"

# Documented filename dates from TMA.md; used only as a consistency check.
DOCUMENTED_DATES = {"1": "20230308", "2": "20230308", "3": "20230313", "4": "20230313"}


def flags_for(row):
    """Return the list of conservative flags for one release row."""
    flags = []
    if row["title_run"] != row["metadata_run"]:
        flags.append("run_title_vs_characteristics")
    array = row["array"]
    date = row["filename_date"]
    if array == "5":
        if date:
            flags.append("tma5_has_timestamp")
    else:
        if not date:
            flags.append("missing_filename_date")
        elif DOCUMENTED_DATES.get(array) != date:
            flags.append("date_outside_documented_array_date")
    if row.get("legacy_name") and row["legacy_name"] != row["sample"]:
        flags.append("legacy_name_differs")
    return flags


def batch_label(row):
    """Array + date + run label. Conflicting run becomes an explicit unresolved label."""
    array = row["array"]
    date = row["filename_date"] or ARRAY_DATE_FALLBACK
    if row["title_run"] != row["metadata_run"]:
        run = RUN_CONFLICT
    else:
        run = "Run" + row["title_run"]
    return f"TMA{array}|{date}|{run}"


def reruns(rows):
    """A rerun is a second record for the same sample name on the same array.

    Different accessions that share a donor but sit on different arrays are not
    reruns, and replicate sections (MA1/MA2, A/B) are distinct samples.
    """
    seen = Counter((r["sample"], r["array"]) for r in rows)
    return sorted({key for key, count in seen.items() if count > 1})


def group(rows):
    """Return per-accession records with batch label, flags and rerun status."""
    rerun_keys = set(reruns(rows))
    out = []
    for row in rows:
        out.append({
            "accession": row["accession"],
            "sample": row["sample"],
            "donor": row["donor"],
            "array": row["array"],
            "batch": batch_label(row),
            "flags": ";".join(flags_for(row)) or "none",
            "rerun": (row["sample"], row["array"]) in rerun_keys,
        })
    return out


def summarize(grouped):
    """Count batches and flags. Counts only; no per-row data."""
    return {
        "batches": dict(Counter(g["batch"] for g in grouped)),
        "flags": dict(Counter(f for g in grouped for f in g["flags"].split(";") if f != "none")),
        "reruns": sum(g["rerun"] for g in grouped),
    }
