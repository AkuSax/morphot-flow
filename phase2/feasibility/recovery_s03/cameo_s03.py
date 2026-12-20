"""recovery-s03: record-level column-order check against the real CAMEO-Lung shards.

Usage (from the repository root)::

    python -m phase2.feasibility.recovery_s03.cameo_s03 TRANSCRIPTS SHARD [SHARD ...]
        [--definition all] [--out DIR] [--tolerance UM] [--order-out FILE]

Differences from ``record_check`` (recovery-s02), which stays unchanged:

- The real release stores ``spot_gexp`` as Array2D ``[1, 343]``, not a flat vector.
  ``read_release`` accepts both layouts. ``record_check.read_release`` rejects the
  real layout with "inconsistent shapes".
- Several shards may be passed. Cells of one release ``name`` are pooled across them.
- ``label_version`` reports which GEO label version the recovered order is
  consistent with, using the published 35-gene original -> corrected map.
- With ``--order-out`` a verified order is written as JSON with its SHA-256.

Pairing and column matching are ``record_check.check_one`` unchanged (strict mode).
Only aggregates are printed or written; release names appear as truncated hashes.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from phase2.feasibility.recovery import checksum
from phase2.feasibility.recovery.record_check import (REQUIRED, _Cells, _batches, _flat,
                                                      check_one, file_sha256,
                                                      resolve_transcripts, short_hash)
from phase2.feasibility.recovery.source import DEFINITIONS, read_transcripts

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = ROOT / "local" / "phase2" / "recovery-s03" / "check"
# GEO GSE250346 RDS README, "Original --> Corrected" (35 genes, closed permutation).
ORIGINAL_TO_CORRECTED = {
    "ACTA2": "MRC1", "APLNR": "TGFB3", "CCL18": "GDF15", "CCL21": "HLA-DRA",
    "CDKN2A": "FGF2", "CEACAM6": "ELN", "COL1A2": "ACTA2", "COL4A3": "LAMP3",
    "CSPG4": "APLNR", "ELANE": "WT1", "ELN": "PDGFRB", "FGF2": "PLIN2", "FGF7": "HES1",
    "FN1": "COL1A2", "GDF15": "SFRP4", "HES1": "TGFB2", "HLA-DRA": "CCL21",
    "ITGA3": "FGF7", "ITGAX": "ITGB1", "ITGB1": "ITGA3", "ITGB6": "FN1",
    "JCHAIN": "MUC5AC", "LAMP3": "CDKN2A", "LYZ": "ITGB6", "MRC1": "COL4A3",
    "MUC5AC": "PPARG", "PDGFRA": "ITGAX", "PDGFRB": "LYZ", "PLIN2": "CCL18",
    "PPARG": "JCHAIN", "SFRP4": "CEACAM6", "TGFB2": "PDGFRA", "TGFB3": "CSPG4",
    "TREM2": "ELANE", "WT1": "TREM2",
}
CORRECTED_TO_ORIGINAL = {v: k for k, v in ORIGINAL_TO_CORRECTED.items()}


def _numbers(arr, depth):
    """Flatten ``depth`` list levels. Return (numpy values, lengths of the outermost level)."""
    child, lengths = _flat(arr)
    for _ in range(depth - 1):
        child, _ = _flat(child)
    return child.to_numpy(zero_copy_only=False), lengths


def _is_nested(arr):
    import pyarrow as pa
    storage = arr.storage if isinstance(arr, pa.ExtensionArray) else arr
    return pa.types.is_list(storage.type.value_type) or pa.types.is_large_list(
        storage.type.value_type) or pa.types.is_fixed_size_list(storage.type.value_type)


def read_release(paths, sample=None):
    """Pool deduplicated valid cells per release name over one or more shards.

    ``spot_gexp`` may be ``list<float>`` (length G) or ``list<list<float>>`` ([1, G]).
    Returns ({name: _Cells}, width, sorted list of distinct names).
    """
    if isinstance(paths, (str, Path)):
        paths = [paths]
    groups, names_seen, width = {}, set(), None
    for path in paths:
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
            n = len(names)
            gexp, rows = _numbers(batch.column("gexp"), 2)
            coords, crow = _numbers(batch.column("cell_coords"), 2)
            mask, mrow = _numbers(batch.column("mask"), 1)
            spot_col = batch.column("spot_gexp")
            spot, _ = _numbers(spot_col, 2 if _is_nested(spot_col) else 1)
            if not (np.array_equal(rows, crow) and np.array_equal(rows, mrow)):
                raise ValueError("release columns have inconsistent row counts")
            total = int(rows.sum())
            if total == 0 or gexp.size % total or coords.size != 2 * total:
                raise ValueError("release columns have inconsistent shapes")
            g = gexp.size // total
            if spot.size != n * g:
                raise ValueError("spot_gexp width differs from gexp width")
            if width is not None and g != width:
                raise ValueError("gexp width differs between batches")
            width = g
            gexp = gexp.reshape(total, g)
            if not np.all(np.isfinite(gexp)) or np.any(gexp != np.round(gexp)) or np.any(gexp < 0):
                raise ValueError("gexp is not a non-negative integer count matrix")
            gexp = gexp.astype(np.int64)
            spot = np.round(spot.reshape(n, g)).astype(np.int64)
            coords = np.floor(coords.reshape(total, 2)).astype(np.int64)
            mask = mask.astype(bool)
            start = np.concatenate([[0], np.cumsum(rows)])
            for k, name in enumerate(names):
                a, b = start[k], start[k + 1]
                groups.setdefault(name, _Cells()).add(gexp[a:b], mask[a:b], coords[a:b], spot[k])
    return groups, width, sorted(names_seen)


def label_version(order):
    """Which label convention would make the release order a plain sort.

    ``order`` lists corrected (current GEO) names per release column. Returns flags:
    sorted under corrected names, sorted under original (pre-correction) names,
    and the number of columns whose corrected and original labels differ.
    """
    original = [CORRECTED_TO_ORIGINAL.get(g, g) for g in order]
    return {
        "alphabetical_under_corrected_names": list(order) == sorted(order),
        "alphabetical_under_original_names": original == sorted(original),
        "columns_where_labels_differ": sum(a != b for a, b in zip(order, original)),
        "positions_out_of_alphabetical_corrected": sum(
            a != b for a, b in zip(order, sorted(order))),
        "positions_out_of_alphabetical_original": sum(
            a != b for a, b in zip(original, sorted(original))),
    }


def write_order(order, path, provenance):
    """Write a verified order as JSON; the checksum covers the newline-joined names."""
    payload = {"names": list(order), "count": len(order),
               "checksum_sha256": checksum(list(order)),
               "checksum_rule": "sha256 of '\\n'.join(names), UTF-8, no trailing newline",
               "label_version": "GEO GSE250346 corrected (post-correction) names",
               "pre_correction_label_per_column": [CORRECTED_TO_ORIGINAL.get(g, g)
                                                   for g in order],
               "label_check": label_version(order),
               "provenance": provenance}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload["checksum_sha256"], file_sha256(path)


def run(transcripts, shards, definition="all", out=DEFAULT_OUT, tolerance=3, order_out=None):
    definitions = list(DEFINITIONS) if definition == "all" else [definition]
    if any(d not in DEFINITIONS for d in definitions):
        raise ValueError("definition must be D1, D2, D3 or all")
    transcripts = resolve_transcripts(transcripts)
    source = read_transcripts(transcripts)
    groups, width, names = read_release(shards)
    report = {"version": 1, "tool": "cameo_s03", "shard_names": len(names),
              "shards_sha256": [file_sha256(s) for s in shards],
              "transcripts_sha256": file_sha256(transcripts),
              "transcripts_rows": source["stats"]["rows"], "results": []}
    orders = {}
    for d in definitions:
        best = None
        for name, cells in sorted(groups.items()):
            r = check_one(cells, width, source, d, tolerance)
            r["sample"] = short_hash(name)
            if best is None or r.get("pairing", {}).get("paired", 0) > best.get(
                    "pairing", {}).get("paired", 0):
                best = r
        if best is None:
            continue
        orders[d] = best.pop("_order", None)
        if orders[d]:
            best["label_version"] = label_version(orders[d])
        report["results"].append(best)
    rank = {"verified": 3, "inferred": 2, "unresolved": 1}
    if report["results"]:
        top = max(report["results"], key=lambda r: (rank.get(r["status"], 0),
                                                     r.get("pairing", {}).get("paired", 0)))
        report.update(status=top["status"], best_definition=top["definition"],
                      order_checksum=top.get("order_checksum"))
        if order_out and top["status"] == "verified":
            digest, file_digest = write_order(
                orders[top["definition"]], order_out,
                {"definition": top["definition"], "paired": top["pairing"]["paired"],
                 "shards_sha256": report["shards_sha256"],
                 "transcripts_sha256": report["transcripts_sha256"]})
            report["order_file_sha256"] = file_digest
    else:
        report.update(status="unresolved", reason="no release cells")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    stem = "cameo_s03_" + hashlib.sha256(report["transcripts_sha256"].encode()).hexdigest()[:8]
    target = out / f"{stem}_{definition}.json"
    target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report, target


def main(argv=None):
    parser = argparse.ArgumentParser(description="CAMEO-Lung record-level order check (s03).")
    parser.add_argument("transcripts")
    parser.add_argument("shards", nargs="+")
    parser.add_argument("--definition", default="all", choices=list(DEFINITIONS) + ["all"])
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    parser.add_argument("--tolerance", type=int, default=3)
    parser.add_argument("--order-out", default=None)
    args = parser.parse_args(argv)
    try:
        report, target = run(args.transcripts, args.shards, args.definition, args.out,
                             args.tolerance, args.order_out)
    except (OSError, ValueError) as error:
        raise SystemExit(f"cameo_s03: {type(error).__name__}: {error}") from None
    rows = [{"definition": r["definition"], "status": r["status"],
             "paired": r.get("pairing", {}).get("paired", 0),
             "matched": r.get("columns", {}).get("matched"),
             "offset": r.get("pairing", {}).get("offset")} for r in report["results"]]
    print(json.dumps({"status": report["status"], "best_definition": report.get("best_definition"),
                      "order_checksum": report.get("order_checksum"),
                      "order_file_sha256": report.get("order_file_sha256"),
                      "results": rows, "written": target.name}, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
