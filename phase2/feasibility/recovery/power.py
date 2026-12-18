"""Source-side power of the record-level check on one public GEO sample.

Usage::

    python -m phase2.feasibility.recovery.power TRANSCRIPTS_FILE_OR_DIR [--out FILE] [--seed 0]

Writes aggregate JSON only (default ``local/phase2/recovery-s02/power.json``).
No identifiers or rows are written. Gene names are public panel names.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from phase2.feasibility.recovery import checksum, match_columns, row_signatures
from phase2.feasibility.recovery.record_check import (SWAPPED, _Cells, check_one,
                                                      resolve_transcripts)
from phase2.feasibility.recovery.source import read_transcripts

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = ROOT / "local" / "phase2" / "recovery-s02" / "power.json"
# Supplementary Table 8 digests committed by sibling workers (sorted unique names):
TABLE8_SORTED_SHA = {
    "no_trailing_newline (reconstruction-s01 REPORT.md)":
        "ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158",
    "newline_terminated (reference-s01 REPORT.md)":
        "cedde95c7bf2f615b62b086f35c3bd7ed251a80cc98dcc45f369893e51f8c4a9",
}
SIZES = (25, 50, 100, 200, 500, 1000, 2000, 5000)
REPS = 20
MARKERS = {"smooth_muscle": ("MYH11", "DES", "CNN1", "TAGLN"),
           "myeloid": ("CD68", "MARCO", "C1QB", "C1QA", "FABP4", "CD163", "APOE")}


def table8_equal(features):
    """Compare the sorted unique names with both committed Table 8 digests."""
    names = sorted(set(features))
    plain = hashlib.sha256("\n".join(names).encode("utf-8")).hexdigest()
    terminated = hashlib.sha256(("\n".join(names) + "\n").encode("utf-8")).hexdigest()
    return {key: digest in (plain, terminated) for key, digest in TABLE8_SORTED_SHA.items()}


def _unique_fraction(keys):
    counts = Counter(keys)
    return round(sum(counts[k] == 1 for k in keys) / max(len(keys), 1), 4)


def self_match(counts, features, rng):
    """Permute columns with ``rng`` and run match_columns against the unpermuted matrix."""
    perm = rng.permutation(counts.shape[1])
    out = match_columns(counts[:, perm], counts)
    zero = set(np.flatnonzero(~counts.any(axis=0)).tolist())
    tied_nonzero = sorted({features[j] for g in out["ambiguous"] for j in g["source"]
                           if j not in zero})
    recovered = out["order"] is not None and all(
        out["order"][i] == perm[i] for i in range(len(perm)))
    return {"status": out["status"], "matched": out["matched"],
            "ambiguous_groups": len(out["ambiguous"]),
            "ambiguous_columns": sum(len(g["release"]) for g in out["ambiguous"]),
            "zero_columns": len(zero), "zero_names": sorted(features[j] for j in zero),
            "tied_nonzero_columns": len(tied_nonzero), "tied_nonzero_names": tied_nonzero,
            "order_correct_when_verified": bool(recovered) if out["order"] else None}


def curve(counts, features, seed):
    rows = []
    n = counts.shape[0]
    for size in [s for s in SIZES if s < n] + [n]:
        rng = np.random.default_rng([seed, size])
        stats = []
        for _ in range(REPS if size < n else 1):
            sub = counts[rng.choice(n, size, replace=False)]
            m = self_match(sub, features, rng)
            stats.append((m["tied_nonzero_columns"], m["zero_columns"], m["matched"]))
        arr = np.array(stats)
        rows.append({"cells": int(size), "reps": len(stats),
                     "tied_nonzero_median": float(np.median(arr[:, 0])),
                     "tied_nonzero_max": int(arr[:, 0].max()),
                     "zero_columns_median": float(np.median(arr[:, 1])),
                     "matched_median": float(np.median(arr[:, 2])),
                     "matched_min": int(arr[:, 2].min())})
    first = lambda ok: next((r["cells"] for r in rows if ok(r)), None)
    return {"rows": rows,
            "cells_for_no_nonzero_ties_all_reps": first(lambda r: r["tied_nonzero_max"] == 0),
            "cells_for_all_columns_matched_all_reps": first(
                lambda r: r["matched_min"] == counts.shape[1])}


def simulated_release(counts, centroid, seed, jitter, tolerance, offset=(1000, -700)):
    """Build a release from the source itself and run the pairing and matching path.

    Release cells: every nonzero cell, columns permuted, centroid = floor(proxy +
    Gaussian jitter) + offset, grouped into niches of up to 200 cells. Jitter
    stands in for the unknown gap between the segmentation centroid and the
    transcript-mean proxy (assumption).
    """
    rng = np.random.default_rng(seed)
    keep = np.flatnonzero(counts.any(axis=1))
    perm = rng.permutation(counts.shape[1])
    rel = counts[keep][:, perm].astype(np.int64)
    xy = np.floor(centroid[keep] + rng.normal(0, jitter, (len(keep), 2)) * (jitter > 0))
    xy = xy.astype(np.int64) + np.array(offset)
    cells = _Cells()
    for a in range(0, len(keep), 200):
        part = rel[a:a + 200]
        cells.add(part, np.ones(len(part), bool), xy[a:a + 200], part.sum(0))
    return cells, perm


def measure(transcripts, seed=0):
    import psutil
    t0 = time.time()
    source = read_transcripts(resolve_transcripts(transcripts))
    features = source["features"]
    report = {"version": 1, "seed": seed, "stats": source["stats"],
              "features": len(features), "features_checksum": checksum(features),
              "table8_set_equal": table8_equal(features),
              "swapped_in_panel": sum(n in features for n in SWAPPED),
              "definitions": {}}
    for name, counts in source["counts"].items():
        keep = np.flatnonzero(counts.any(axis=1))
        sub = counts[keep]
        cxy = [tuple(v) for v in np.floor(source["centroid"][keep]).astype(np.int64).tolist()]
        sigs = row_signatures(sub)
        totals = sub.sum(1)
        swapped_idx = [features.index(n) for n in SWAPPED if n in features]
        col_tot = sub.sum(0)
        rng = np.random.default_rng([seed, 7])
        full = self_match(sub, features, rng)
        d = {
            "cells_nonzero": int(len(keep)),
            "transcripts": int(totals.sum()),
            "counts_per_cell_median": float(np.median(totals)),
            "unique_by_centroid": _unique_fraction(cxy),
            "unique_by_signature": _unique_fraction(sigs),
            "unique_by_both": _unique_fraction(list(zip(cxy, sigs))),
            "self_match": full,
            "curve": curve(sub, features, seed),
            "swapped_nonzero": int(sum(col_tot[j] > 0 for j in swapped_idx)),
            "swapped_matched_full_sample": int(sum(
                features[j] not in full["tied_nonzero_names"] and col_tot[j] > 0
                for j in swapped_idx)),
            "markers": marker_check(sub, features),
            "simulation": {},
        }
        for label, jitter, tol, strict in (
                ("exact_centroid", 0.0, 0, True), ("jitter1.5_tol3", 1.5, 3, True),
                ("jitter3_tol3", 3.0, 3, True), ("jitter3_tol3_loose", 3.0, 3, False)):
            cells, perm = simulated_release(counts, source["centroid"], seed, jitter, tol)
            r = check_one(cells, counts.shape[1], source, name, tol, strict=strict)
            order = r.pop("_order", None)
            truth = [features[j] for j in perm]
            d["simulation"][label] = {
                "status": r["status"], "paired": r.get("pairing", {}).get("paired", 0),
                "paired_fraction": r.get("pairing", {}).get("paired_fraction_of_release"),
                "offset_recovered": r.get("pairing", {}).get("offset") == [1000, -700],
                "matched": r.get("columns", {}).get("matched"),
                "ambiguous_columns": r.get("columns", {}).get("ambiguous_columns"),
                "order_correct": order == truth if order else None}
        report["definitions"][name] = d
    report["seconds"] = round(time.time() - t0, 1)
    report["peak_working_set_mb"] = round(psutil.Process().memory_info().peak_wset / 2**20, 1) \
        if hasattr(psutil.Process().memory_info(), "peak_wset") else None
    return report


def marker_check(counts, features):
    """Pearson r of log1p ACTA2 and MRC1 with summed smooth-muscle and myeloid markers.

    Under corrected labels ACTA2 should track smooth-muscle markers and MRC1 myeloid
    markers (GEO README example). Markers are taken only if absent from the swap set.
    """
    out = {}
    logc = np.log1p(counts.astype(np.float64))
    for group, names in MARKERS.items():
        use = [n for n in names if n in features and n not in SWAPPED]
        out[f"{group}_markers"] = use
        if not use:
            continue
        score = logc[:, [features.index(n) for n in use]].sum(1)
        for gene in ("ACTA2", "MRC1", "COL1A2"):
            if gene in features:
                v = logc[:, features.index(gene)]
                r = np.corrcoef(v, score)[0, 1] if v.std() and score.std() else None
                out[f"r_{gene}_{group}"] = None if r is None else round(float(r), 3)
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("transcripts")
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args(argv)
    report = measure(args.transcripts, args.seed)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"written": out.name, "seconds": report["seconds"],
                      "peak_working_set_mb": report["peak_working_set_mb"]}))


if __name__ == "__main__":
    main()
