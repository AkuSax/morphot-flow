"""TMA5 candidate gating and expansion preview (release metadata and blinded review only).

No expression data is read. Donor IDs and sample names stay out of reported status; candidates
are shown only by pseudonymous labels (``TMA5-01`` ... ``TMA5-06``).

Candidates: release-map rows with diagnosis IPF or Control and a registered H&E image. This
selects the six candidates named in phase2/s05/REPORT.md (4 IPF, 2 control). The overlay key
labels the same rows ``extra0`` ... ``extra5`` in the same order (phase2/s05/prepare_tma5.py).

Pass rule: the scorer in phase2/production/registration/blinded_review.py that check_review.py
uses. A candidate passes when its review is complete (all 12 landmark rows marked, none
malformed) and at least 10 usable landmarks lie within 5 um (``status == "pass"``). Rows marked
usable=n are excluded from that count. Mapping to review states:
  pass     -> scorer status "pass" with review complete
  fail     -> scorer status "fail", or any malformed row ("invalid")
  pending  -> everything else (blank or incomplete review, or "pass" without complete review)

Only ``pass`` candidates are added, and only when the caller sets ``include_tma5=True``.
"""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Mapping, Sequence

from phase2.production.registration.blinded_review import read_review_csv, score_review_marks
from phase2.production.s05.expansion import plan

ROOT = Path(__file__).resolve().parents[3]
LOCAL_S05 = ROOT / "local/phase2/s05"
RELEASE_MAP = LOCAL_S05 / "tma5_release_map.csv"
REVIEW_SHEET = LOCAL_S05 / "tma5_review/review.csv"
OVERLAY_KEY = LOCAL_S05 / "tma5_review/overlay_key.json"

LANDMARKS_PER_SAMPLE = 12
EXPECTED_CANDIDATES = {"IPF": 4, "Control": 2}
PENDING, PASS, FAIL = "pending", "pass", "fail"
_RELEASE_COLUMNS = ("donor", "diagnosis", "image")


@dataclass(frozen=True)
class Candidate:
    label: str                      # pseudonymous, e.g. "TMA5-01"
    review_key: str                 # sample label in the overlay key, e.g. "extra0"
    diagnosis: str
    donor: str = field(repr=False)  # private: never printed by this module


@dataclass(frozen=True)
class EligibleSet:
    ipf: tuple[str, ...] = field(repr=False)
    controls: tuple[str, ...] = field(repr=False)
    added: tuple[str, ...]          # labels of candidates added, empty by default


def _donor_tuple(ids: Sequence[str], name: str) -> tuple[str, ...]:
    if isinstance(ids, str):
        raise ValueError(f"{name} must be a sequence of donor IDs")
    ids = tuple(ids)
    if any(not isinstance(x, str) or not x.strip() or x != x.strip() for x in ids):
        raise ValueError(f"Invalid donor ID in {name}")
    if len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate donor in {name}")
    return ids


def load_candidates(release_map: Path | str = RELEASE_MAP) -> list[Candidate]:
    """Return the six registered IPF/control candidates in release-map order."""
    with Path(release_map).open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        if not set(_RELEASE_COLUMNS) <= set(reader.fieldnames or ()):
            raise ValueError("Release map lacks donor, diagnosis or image columns")
        rows = list(reader)
    picked = [r for r in rows if (r["image"] or "").strip() and r["diagnosis"] in EXPECTED_CANDIDATES]
    counts = {dx: sum(r["diagnosis"] == dx for r in picked) for dx in EXPECTED_CANDIDATES}
    if counts != EXPECTED_CANDIDATES:
        raise ValueError("Unexpected TMA5 candidate counts")
    donors = [r["donor"] for r in picked]
    if len(set(donors)) != len(donors):
        raise ValueError("Duplicate candidate donor")
    return [
        Candidate(label=f"TMA5-{i + 1:02d}", review_key=f"extra{i}",
                  diagnosis=r["diagnosis"], donor=r["donor"])
        for i, r in enumerate(picked)
    ]


def _state(rec: Mapping[str, object]) -> str:
    if rec["status"] == "pass":
        return PASS if rec["review_complete"] else PENDING
    if rec["status"] in ("fail", "invalid"):
        return FAIL
    return PENDING  # "pending" and "incomplete"


def review_status(
    candidates: Sequence[Candidate],
    review_sheet: Path | str = REVIEW_SHEET,
    overlay_key: Path | str = OVERLAY_KEY,
) -> dict[str, str]:
    """Return ``{label: "pending" | "pass" | "fail"}``. Read-only: never writes marks."""
    key = json.loads(Path(overlay_key).read_text(encoding="utf-8"))
    rows = read_review_csv(review_sheet)
    samples = [c.review_key for c in candidates]
    result = score_review_marks(
        rows, key, samples,
        expected_total_overlays=LANDMARKS_PER_SAMPLE * len(samples),
        strict=False,
    )
    statuses = {}
    for c in candidates:
        rec = result["per_sample"][c.review_key]
        if rec["n_expected"] != LANDMARKS_PER_SAMPLE:
            raise ValueError("Unexpected landmark allocation")
        statuses[c.label] = _state(rec)
    return statuses


def eligible_donors(
    base_ipf: Sequence[str],
    base_controls: Sequence[str],
    candidates: Sequence[Candidate],
    statuses: Mapping[str, str],
    *,
    include_tma5: bool = False,
) -> EligibleSet:
    """Base donors only by default. Passed candidates are added only with include_tma5=True."""
    ipf = _donor_tuple(base_ipf, "base_ipf")
    controls = _donor_tuple(base_controls, "base_controls")
    if set(ipf) & set(controls):
        raise ValueError("Donor listed as both IPF and control")
    if not include_tma5:
        return EligibleSet(ipf=ipf, controls=controls, added=())
    if set(statuses) != {c.label for c in candidates}:
        raise ValueError("Statuses must cover exactly the candidates")
    add_ipf, add_ctrl, added = [], [], []
    for c in candidates:
        if statuses[c.label] != PASS:
            continue
        (add_ipf if c.diagnosis == "IPF" else add_ctrl).append(c.donor)
        added.append(c.label)
    if set(add_ipf + add_ctrl) & (set(ipf) | set(controls)):
        raise ValueError("Candidate donor already in the base cohort")
    return EligibleSet(
        ipf=ipf + tuple(add_ipf),
        controls=controls + tuple(add_ctrl),
        added=tuple(added),
    )


def expansion_preview(
    base_ipf: Sequence[str],
    base_controls: Sequence[str],
    candidates: Sequence[Candidate],
    statuses: Mapping[str, str],
    *,
    include_tma5: bool = False,
    draws: int = 5,
    seed: int = 0,
) -> dict[str, object]:
    """Count four- and eight-donor draws for the eligible set. Reports counts, not donor IDs.

    Evaluation groups are the first two sorted IPF and control donors (group 1) and the next two
    of each (group 2). Draw counts depend only on group sizes, so this choice does not change them.
    """
    eligible = eligible_donors(base_ipf, base_controls, candidates, statuses,
                               include_tma5=include_tma5)
    ipf, controls = sorted(eligible.ipf), sorted(eligible.controls)
    if len(ipf) < 4 or len(controls) < 4:
        raise ValueError("Need at least four donors per diagnosis for two evaluation groups")
    dev = ipf[:2] + controls[:2]
    final = ipf[2:4] + controls[2:4]
    result = plan(ipf, controls, dev, final, draws=draws, seed=seed)
    return {
        "n_ipf": len(ipf),
        "n_control": len(controls),
        "n_donors": len(ipf) + len(controls),
        "added": eligible.added,
        "four_donor_sets": result["four"],
        "eight_donor_sets": result["eight"],
        "nested_pairs": result["nested"],
        "feasible": result["feasible"],
    }
