"""Record-level column-order check: one release Arrow shard against one GEO sample.

Usage (from the repository root)::

    python -m phase2.feasibility.recovery.record_check SHARD TRANSCRIPTS SAMPLE DEFINITION
        [--out DIR] [--tolerance UM] [--offset DX,DY] [--cells CELLS_CSV] [--write-order]

- ``SHARD``: a release ``.arrow`` file (IPC stream or file format) with the card
  columns ``name``, ``gexp``, ``mask``, ``cell_coords`` and ``spot_gexp``.
- ``TRANSCRIPTS``: the public per-sample ``transcripts.csv.gz``, or a directory that
  holds exactly one ``*transcripts.csv*`` file (keeps real file names off the command line).
- ``SAMPLE``: the release ``name`` value of that sample, or ``auto`` to try every
  name in the shard and keep the one with the most paired cells.
- ``DEFINITION``: ``D1``, ``D2``, ``D3`` (see ``source.py``) or ``all``.

The tool writes one aggregate JSON file to ``--out`` (default
``local/phase2/recovery-s02/record_check``) and prints the same aggregate. It never
prints or writes sample names, cell identifiers or rows. The sample name appears
only as a truncated SHA-256. ``--write-order`` additionally writes the recovered
ordered gene list (public panel names) next to the JSON, only when verified.

Pairing. A release cell (``mask`` true) is deduplicated across niches by
(centroid, row signature). Release and source cells are candidates only when
their ``row_signatures`` are equal and their centroids agree within
``--tolerance`` µm after a frame offset. The offset is the mode of the
centroid differences among signature-unique pairs, unless ``--offset`` is given.
A pair is kept only when both cells have exactly one candidate and (unless
``--loose``) the source signature is unique in the sample. ``match_columns``
then compares whole column vectors over the paired cells. Ties stay ambiguous.

The GEO transcripts file has no cell centroid. Without ``--cells`` (a Xenium
``cells.csv(.gz)`` with ``cell_id``, ``x_centroid``, ``y_centroid``) the source
centroid is the mean transcript location, a proxy. The default tolerance is
3 µm with the proxy and 1 µm with ``--cells``; both are assumptions.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from phase2.feasibility.recovery import checksum, match_columns, row_signatures
from phase2.feasibility.recovery.source import DEFINITIONS, read_transcripts

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = ROOT / "local" / "phase2" / "recovery-s02" / "record_check"
REQUIRED = ("name", "gexp", "mask", "cell_coords", "spot_gexp")
# GEO RDS README: the 35 corrected gene names (a closed permutation).
SWAPPED = ("ACTA2", "APLNR", "CCL18", "CCL21", "CDKN2A", "CEACAM6", "COL1A2", "COL4A3",
           "CSPG4", "ELANE", "ELN", "FGF2", "FGF7", "FN1", "GDF15", "HES1", "HLA-DRA",
           "ITGA3", "ITGAX", "ITGB1", "ITGB6", "JCHAIN", "LAMP3", "LYZ", "MRC1", "MUC5AC",
           "PDGFRA", "PDGFRB", "PLIN2", "PPARG", "SFRP4", "TGFB2", "TGFB3", "TREM2", "WT1")
MIN_SUPPORT = 3


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def resolve_transcripts(path):
    """Accept a file, or a directory holding exactly one ``*transcripts.csv*`` file."""
    path = Path(path)
    if path.is_dir():
        hits = sorted(path.glob("*transcripts.csv*"))
        if len(hits) != 1:
            raise ValueError(f"expected one transcripts file in the directory, found {len(hits)}")
        return hits[0]
    if not path.is_file():
        raise ValueError("transcripts path does not exist")
    return path


def short_hash(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


# ---------------------------------------------------------------- release side

def _batches(path):
    import pyarrow as pa
    source = pa.memory_map(str(path), "r")
    try:
        reader = pa.ipc.open_stream(source)
        for batch in reader:
            yield batch
    except pa.ArrowInvalid:
        source = pa.memory_map(str(path), "r")
        reader = pa.ipc.open_file(source)
        for i in range(reader.num_record_batches):
            yield reader.get_batch(i)


def _storage(arr):
    import pyarrow as pa
    return arr.storage if isinstance(arr, pa.ExtensionArray) else arr


def _flat(arr):
    """Flatten one list level. Return (child array, per-row lengths)."""
    import pyarrow.compute as pc
    arr = _storage(arr)
    if arr.null_count:
        raise ValueError("release list column contains nulls")
    lengths = pc.list_value_length(arr).to_numpy(zero_copy_only=False).astype(np.int64)
    return _storage(arr.flatten()), lengths


def _matrix(arr, field):
    """list<list<number>> -> (values [sum(rows), width], rows per record)."""
    inner, rows = _flat(arr)
    values, widths = _flat(inner)
    if widths.size and np.any(widths != widths[0]):
        raise ValueError(f"{field} rows have unequal widths")
    width = int(widths[0]) if widths.size else 0
    data = values.to_numpy(zero_copy_only=False)
    return data.reshape(-1, width) if width else data.reshape(0, 0), rows


def _vector(arr, field):
    values, lengths = _flat(arr)
    return values.to_numpy(zero_copy_only=False), lengths


class _Cells:
    """Unique release cells of one sample, keyed by (x, y, signature)."""

    def __init__(self):
        self.index, self.coords, self.counts, self.sigs = {}, [], [], []
        self.niches = self.integrity_pass = self.valid_cells = 0
        self.coord_conflicts = 0

    def add(self, counts, mask, coords, spot):
        self.niches += 1
        valid = counts[mask]
        if np.array_equal(valid.sum(0), spot):
            self.integrity_pass += 1
        if not len(valid):
            return
        self.valid_cells += len(valid)
        for xy, sig, row in zip(map(tuple, coords[mask].tolist()), row_signatures(valid), valid):
            key = (xy, sig)
            if key not in self.index:
                self.index[key] = len(self.sigs)
                self.coords.append(xy)
                self.sigs.append(sig)
                self.counts.append(row.astype(np.int32))

    def arrays(self, width):
        coords = np.array(self.coords, dtype=np.int64).reshape(-1, 2)
        counts = np.array(self.counts, dtype=np.int32).reshape(-1, width)
        return coords, counts, list(self.sigs)


def read_release(path, sample=None):
    """Collect deduplicated valid cells per release name (``sample`` only if given).

    Returns ({name: _Cells}, width, number of distinct names in the shard).
    """
    groups, names_seen, width = {}, set(), None
    for batch in _batches(path):
        missing = [c for c in REQUIRED if c not in batch.schema.names]
        if missing:
            raise ValueError("shard lacks columns: " + ", ".join(missing))
        names = [str(v) for v in batch.column("name").to_pylist()]
        names_seen.update(names)
        if sample is not None:
            keep = np.array([n == sample for n in names])
            if not keep.any():
                continue
            batch = batch.filter(keep)
            names = [n for n in names if n == sample]
        gexp, rows = _matrix(batch.column("gexp"), "gexp")
        coords, crow = _matrix(batch.column("cell_coords"), "cell_coords")
        mask, mrow = _vector(batch.column("mask"), "mask")
        spot, srow = _vector(batch.column("spot_gexp"), "spot_gexp")
        g = gexp.shape[1]
        width = g if width is None else width
        if g != width or coords.shape[1] != 2 or not (np.array_equal(rows, crow)
                                                      and np.array_equal(rows, mrow)
                                                      and np.all(srow == g)):
            raise ValueError("release columns have inconsistent shapes")
        if not np.all(np.isfinite(gexp)) or np.any(gexp != np.round(gexp)) or np.any(gexp < 0):
            raise ValueError("gexp is not a non-negative integer count matrix")
        gexp = gexp.astype(np.int64)
        spot = np.round(spot.reshape(-1, g)).astype(np.int64) if g else spot
        mask = mask.astype(bool)
        coords = np.floor(coords).astype(np.int64)
        start = np.concatenate([[0], np.cumsum(rows)])
        for k, name in enumerate(names):
            a, b = start[k], start[k + 1]
            groups.setdefault(name, _Cells()).add(gexp[a:b], mask[a:b], coords[a:b], spot[k])
    return groups, width, len(names_seen)


# ---------------------------------------------------------------- pairing

def estimate_offset(rel_coords, rel_sigs, src_xy, src_sigs, tolerance):
    """Mode of release-minus-source integer centroid differences over signature-unique pairs.

    Returns (offset or None, number of signature-unique pairs, support).
    """
    rel_count, src_count = Counter(rel_sigs), Counter(src_sigs)
    src_at = {s: j for j, s in enumerate(src_sigs) if src_count[s] == 1}
    diffs = [tuple(rel_coords[i] - src_xy[src_at[s]]) for i, s in enumerate(rel_sigs)
             if rel_count[s] == 1 and s in src_at]
    if not diffs:
        return None, 0, 0
    arr = np.array(diffs)
    # The candidate with most diffs inside the tolerance box; ties go to the more
    # frequent exact difference (Counter order), then to the smaller tuple.
    candidates = [np.array(c) for c, _ in Counter(diffs).most_common(50)]
    support_of = [int(np.all(np.abs(arr - c) <= tolerance, axis=1).sum()) for c in candidates]
    mode = candidates[int(np.argmax(support_of))]
    offset = mode.astype(np.int64)
    support = int(np.all(np.abs(arr - offset) <= tolerance, axis=1).sum())
    return offset, len(diffs), support


def pair_records(rel_coords, rel_sigs, src_xy, src_sigs, tolerance, offset, strict=True):
    """Mutually unique pairs: equal signature and |rel - (src + offset)| <= tolerance.

    ``rel_coords`` and ``src_xy`` are integer [N, 2] arrays (source already floored).
    With ``strict`` (default) a source cell is eligible only if its signature is
    unique among all source cells, so a pair cannot steal a neighbour's identical
    low-count signature. Returns two index arrays (release, source).
    """
    tol = int(tolerance)
    bucket = {}
    src_count = Counter(src_sigs) if strict else None
    for j, (sig, xy) in enumerate(zip(src_sigs, src_xy + np.asarray(offset))):
        if strict and src_count[sig] != 1:
            continue
        bucket.setdefault((sig, int(xy[0]), int(xy[1])), []).append(j)
    rel_cand, src_hits = {}, Counter()
    for i, (sig, xy) in enumerate(zip(rel_sigs, rel_coords)):
        x, y = int(xy[0]), int(xy[1])
        found = [j for dx in range(-tol, tol + 1) for dy in range(-tol, tol + 1)
                 for j in bucket.get((sig, x + dx, y + dy), ())]
        if found:
            rel_cand[i] = found
            src_hits.update(found)
    pairs = [(i, f[0]) for i, f in rel_cand.items() if len(f) == 1 and src_hits[f[0]] == 1]
    rel_idx = np.array([p[0] for p in pairs], dtype=np.int64)
    src_idx = np.array([p[1] for p in pairs], dtype=np.int64)
    return rel_idx, src_idx


# ---------------------------------------------------------------- check

def check_one(cells, width, source, definition, tolerance, offset=None, strict=True):
    """Run pairing and column matching for one release sample and one definition."""
    features = source["features"]
    counts = source["counts"][definition]
    keep = np.flatnonzero(counts.any(axis=1))
    counts = counts[keep]
    src_xy = np.floor(source["centroid"][keep]).astype(np.int64)
    src_sigs = row_signatures(counts) if len(counts) else []
    rel_coords, rel_counts, rel_sigs = cells.arrays(width)
    result = {
        "definition": definition,
        "release": {"niches": cells.niches, "integrity_pass": cells.integrity_pass,
                    "valid_cells": cells.valid_cells, "unique_cells": len(rel_sigs),
                    "columns": int(width)},
        "source": {"cells_nonzero": int(len(keep)), "features": len(features),
                   "features_checksum": checksum(features)},
    }
    if width != len(features):
        result.update(status="unresolved", reason="column count differs from source panel")
        return result
    if offset is None:
        offset, unique_pairs, support = estimate_offset(rel_coords, rel_sigs, src_xy,
                                                        src_sigs, tolerance)
    else:
        offset, unique_pairs, support = np.asarray(offset, dtype=np.int64), None, None
    pairing = {"tolerance_um": tolerance, "strict": bool(strict), "signature_unique_pairs": unique_pairs,
               "offset_support": support,
               "offset": None if offset is None else [int(v) for v in offset]}
    result["pairing"] = pairing
    if offset is None or (support is not None and support < MIN_SUPPORT):
        pairing["paired"] = 0
        result.update(status="unresolved", reason="no consistent frame offset")
        return result
    rel_idx, src_idx = pair_records(rel_coords, rel_sigs, src_xy, src_sigs, tolerance, offset,
                                    strict)
    pairing["paired"] = int(len(rel_idx))
    pairing["paired_fraction_of_release"] = round(len(rel_idx) / max(len(rel_sigs), 1), 4)
    if not len(rel_idx):
        result.update(status="unresolved", reason="no paired cells")
        return result
    match = match_columns(rel_counts[rel_idx], counts[src_idx])
    ambiguous_cols = sum(len(g["release"]) for g in match["ambiguous"])
    swapped = [features.index(n) for n in SWAPPED if n in features]
    result["columns"] = {
        "matched": match["matched"],
        "ambiguous_groups": len(match["ambiguous"]),
        "ambiguous_columns": ambiguous_cols,
        "unmatched_release": len(match["unmatched"]["release"]),
        "unmatched_source": len(match["unmatched"]["source"]),
        "zero_release_columns": len(match["zero_release_columns"]),
        "swapped_genes_matched": sum(j in match["partial"] for j in swapped),
        "swapped_genes_in_panel": len(swapped),
    }
    result["status"] = match["status"]
    order = match["order"]
    result["order_checksum"] = checksum([features[j] for j in order]) if order else None
    result["_order"] = [features[j] for j in order] if order else None
    return result


def run(shard, transcripts, sample, definition, out=DEFAULT_OUT, tolerance=None,
        offset=None, cells_path=None, write_order=False, strict=True):
    definitions = list(DEFINITIONS) if definition == "all" else [definition]
    if any(d not in DEFINITIONS for d in definitions):
        raise ValueError("definition must be D1, D2, D3 or all")
    if tolerance is None:
        tolerance = 1 if cells_path else 3
    transcripts = resolve_transcripts(transcripts)
    source = read_transcripts(transcripts)
    if cells_path:
        source["centroid"] = _cell_centroids(cells_path, source["cells"])
    auto = sample == "auto"
    groups, width, n_names = read_release(shard, None if auto else sample)
    report = {"version": 1, "tool": "record_check", "shard_names": n_names,
              "sample": "auto" if auto else short_hash(sample),
              "centroids": "cells_csv" if cells_path else "transcript_mean_proxy",
              "transcripts_rows": source["stats"]["rows"],
              "transcripts_sha256": file_sha256(transcripts), "shard_sha256": file_sha256(shard),
              "results": []}
    if not groups:
        report.update(status="unresolved", reason="sample not present in shard")
    for d in definitions:
        best = None
        tried = []
        for _, cells in sorted(groups.items()):
            r = check_one(cells, width, source, d, tolerance, offset, strict)
            tried.append(r.get("pairing", {}).get("paired", 0))
            if best is None or r.get("pairing", {}).get("paired", 0) > best.get(
                    "pairing", {}).get("paired", 0):
                best = r
        if best is not None:
            if auto:
                best["auto_paired_by_name"] = sorted(tried, reverse=True)
            report["results"].append(best)
    rank = {"verified": 3, "inferred": 2, "unresolved": 1}
    if report["results"]:
        top = max(report["results"], key=lambda r: (rank.get(r["status"], 0),
                                                     r.get("pairing", {}).get("paired", 0)))
        report["status"] = top["status"]
        report["best_definition"] = top["definition"]
        report["order_checksum"] = top.get("order_checksum")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    stem = f"record_check_{report['sample']}_{definition}"
    orders = {r["definition"]: r.pop("_order", None) for r in report["results"]}
    target = out / f"{stem}.json"
    target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if write_order:
        for d, names in orders.items():
            if names:
                (out / f"{stem}_{d}_order.txt").write_text("\n".join(names), encoding="utf-8")
    return report, target


def _cell_centroids(path, cells):
    import pandas as pd
    table = pd.read_csv(path, usecols=["cell_id", "x_centroid", "y_centroid"],
                        dtype={"cell_id": str})
    table = table.drop_duplicates("cell_id").set_index("cell_id")
    xy = table.reindex(cells)[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
    if np.isnan(xy).any():
        raise ValueError("cells file lacks centroids for some source cells")
    return xy


def brief(report, target):
    """Aggregate console summary: statuses and counts only."""
    rows = []
    for r in report["results"]:
        row = {"definition": r["definition"], "status": r["status"],
               "paired": r.get("pairing", {}).get("paired", 0)}
        for key in ("matched", "ambiguous_columns", "unmatched_release"):
            row[key] = r.get("columns", {}).get(key)
        rows.append(row)
    return {"status": report.get("status"), "best_definition": report.get("best_definition"),
            "order_checksum": report.get("order_checksum"), "results": rows,
            "written": Path(target).name}


def main(argv=None):
    parser = argparse.ArgumentParser(description="Record-level column-order check (aggregates only).")
    parser.add_argument("shard")
    parser.add_argument("transcripts")
    parser.add_argument("sample")
    parser.add_argument("definition", choices=list(DEFINITIONS) + ["all"])
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    parser.add_argument("--tolerance", type=int, default=None)
    parser.add_argument("--offset", default=None, help="DX,DY in integer µm")
    parser.add_argument("--cells", default=None)
    parser.add_argument("--write-order", action="store_true")
    parser.add_argument("--loose", action="store_true",
                        help="allow source cells whose signature is not unique in the sample")
    args = parser.parse_args(argv)
    offset = None
    if args.offset:
        offset = [int(v) for v in args.offset.split(",")]
        if len(offset) != 2:
            raise SystemExit("--offset needs DX,DY")
    try:
        report, target = run(args.shard, args.transcripts, args.sample, args.definition,
                             args.out, args.tolerance, offset, args.cells, args.write_order,
                             not args.loose)
    except (OSError, ValueError) as error:
        raise SystemExit(f"record_check: {type(error).__name__}: {error}") from None
    print(json.dumps(brief(report, target), sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
