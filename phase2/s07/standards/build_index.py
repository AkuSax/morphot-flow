"""Merge worker records into the Workstream E machine-readable index.

    python -I -m phase2.s07.standards.build_index

Writes citations.jsonl (all W1-W3 records plus a coordinator_check field), search_log.jsonl
(all searches, including coordinator spot checks) and locations.json (code and run locations
behind PREDICTION_GEOMETRY.md). Worker files are read, never modified.
"""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Coordinator re-reads of the primary text on 2026-12-21 (web fetch of the full text).
COORDINATOR_CHECK = {
    "W1-06": "confirmed", "W1-07": "confirmed", "W1-08": "confirmed", "W1-09": "confirmed",
    "W1-10": "not_confirmed_fulltext_unreachable", "W1-11": "not_confirmed_fulltext_unreachable",
    "W1-18": "confirmed_in_repo (phase2/s06/LITERATURE_REVIEW.md Q1; feasibility/reconstruction/REPORT.md E4)",
    "W2-15": "confirmed", "W2-18": "confirmed",
    "W2-17": "partly: text says 'around each spot'; 'centered' only in Table A11, not re-read",
    "W2-08": "not_confirmed_publisher_redirect (worker read PMC10730913)",
}
COORDINATOR_SEARCHES = [
    {"worker": "E-coord", "date": "2026-12-21", "service": "web fetch PMC", "query": "PMC10704256 full text (Lotz 2023 JMI)",
     "hits": 1, "screened": 1, "included": ["W1-06", "W1-07", "W1-08", "W1-09"], "note": "all six sub-claims found verbatim"},
    {"worker": "E-coord", "date": "2026-12-21", "service": "arXiv / ar5iv", "query": "2305.18033 full text (ACROBAT)",
     "hits": 0, "screened": 1, "included": [], "note": "HTML 404, PDF > 10 MB, ar5iv redirects to abstract"},
    {"worker": "E-coord", "date": "2026-12-21", "service": "arXiv HTML", "query": "2406.16192v2 (HEST-1k) §3.2, §5.1",
     "hits": 1, "screened": 1, "included": ["W2-15", "W2-18"], "note": "112 um = 224 px at 20x; pseudo-Visium 55 um"},
    {"worker": "E-coord", "date": "2026-12-21", "service": "nature.com", "query": "s41467-023-43458-x (Janesick 2023)",
     "hits": 0, "screened": 0, "included": [], "note": "login redirect; not followed"},
    {"worker": "E-coord", "date": "2026-12-21", "service": "git log -S", "query": "'5 µm', 'within 5', '12 landmarks', '10 or more landmarks'",
     "hits": None, "screened": 9, "included": [], "note": "provenance of the 5 um / 10-of-12 rule; see locations.json provenance"},
]

LOCATIONS = {
    "geometry": {
        "pixel_um": "phase2/feasibility/reconstruction/__init__.py:31",
        "boundary_rule": "phase2/feasibility/reconstruction/__init__.py:32-33,166-180",
        "aggregate_transcripts": "phase2/feasibility/reconstruction/__init__.py:203-223",
        "protocol_tile_px_min_tissue_landmark": "phase2/feasibility/reconstruction/single_sample.py:28-33",
        "tissue_rule": "phase2/feasibility/reconstruction/single_sample.py:37-41,170-174",
        "full_tiles_stride": "phase2/feasibility/reconstruction/single_sample.py:182-188",
        "tile_keep_and_count": "phase2/feasibility/reconstruction/single_sample.py:508-523",
        "landmark_candidates": "phase2/feasibility/reconstruction/single_sample.py:442",
        "encoder_tile_constants": "phase2/production/features/extractor.py:31-37",
        "resize_224": "phase2/production/features/extractor.py:165-166",
        "midnight_patch_and_strategy": "phase2/production/features/midnight_pilot.py:68,124-131",
        "context_window_benchmark_only": "phase2/production/features/benchmark_spec.py:62-65",
        "targets": "phase2/EXPERIMENT.md:30-45",
        "b1_tile_counts": "phase2/b1/REPORT.md:85",
    },
    "provenance": [
        {"commit": "ec5bcec", "date": "2026-12-18", "where": "phase2/feasibility/reconstruction/REPORT.md:103,142", "what": ">=10 manual nucleus landmarks pass check_alignment at 5 um; no rationale"},
        {"commit": "e0b91f1", "date": "2026-12-18", "where": "phase2/feasibility/reconstruction/single_sample.py:33", "what": "landmark_tol_um=5.0, landmark_min=10; wording ambiguity noted in s02 report"},
        {"commit": "8a93d0c", "date": "2026-12-18", "where": "phase2/b1/overlays.py:3,139", "what": "--per-sample 12 default; first appearance of 12"},
        {"commit": "3bfc975", "date": "2026-12-18", "where": "validity contract", "what": "requirement preserved"},
        {"commit": "6bef603", "date": "2026-12-20", "where": "phase2/production/s05/tma5_extension.py:37", "what": "LANDMARKS_PER_SAMPLE = 12 for TMA5"},
        {"commit": "047831a", "date": "2026-12-20", "where": "phase2/s06/LITERATURE_REVIEW.md section 1 item 6", "what": "criteria are design choices; no source"},
    ],
    "run_outputs_private": [
        "local/phase2/s06/geometry/samples/*.json (density, P1, P2)",
        "local/phase2/s06/geometry/summary.md (null <=5 column)",
        "local/phase2/b1-s01/run1/*/tile_tissue_fraction.npy, result.json",
    ],
}


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def main() -> dict:
    cites, logs = [], []
    for w in ("W1", "W2", "W3"):
        for r in read_jsonl(HERE / f"{w}_citations.jsonl"):
            r["coordinator_check"] = COORDINATOR_CHECK.get(r["id"], "worker_only")
            cites.append(r)
        logs.extend(read_jsonl(HERE / f"{w}_search_log.jsonl"))
    logs.extend(COORDINATOR_SEARCHES)
    ids = [c["id"] for c in cites]
    assert len(ids) == len(set(ids)), "duplicate citation ids"
    (HERE / "citations.jsonl").write_text("".join(json.dumps(c, ensure_ascii=False) + "\n" for c in cites), encoding="utf-8")
    (HERE / "search_log.jsonl").write_text("".join(json.dumps(s, ensure_ascii=False) + "\n" for s in logs), encoding="utf-8")
    (HERE / "locations.json").write_text(json.dumps(LOCATIONS, indent=1, ensure_ascii=False), encoding="utf-8")
    counts = {}
    for c in cites:
        counts[c["verification"]] = counts.get(c["verification"], 0) + 1
    return {"citations": len(cites), "searches": len(logs), "by_verification": counts}


if __name__ == "__main__":
    print(json.dumps(main()))
