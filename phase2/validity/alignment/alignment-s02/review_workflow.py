"""Corrected blinded landmark review workflow and scoring (alignment-s02).

Fixes the two alignment-s01 scoring defects while preserving the >= 10 landmarks
within 5.0 um per-sample acceptance rule, strict input validation, separate completion
tracking, and blinded queue generation without exposing sample/slide/offset metadata.
Never invents or simulates human review judgments.
"""
import csv
import math
from pathlib import Path
import random
import statistics

DEFAULT_WINDOW_UM = 30.0
DEFAULT_PIXEL_UM = 0.2125
DEFAULT_TOL_UM = 5.0
DEFAULT_MIN_LANDMARKS = 10
DEFAULT_EXPECTED_OVERLAYS = 288

REVIEW_COLUMNS = (
    "code",
    "he_x_um",
    "he_y_um",
    "tx_x_um",
    "tx_y_um",
    "usable(y/n)",
    "note",
)


def verify_overlay_framing(
    centres_um,
    pixel_um=DEFAULT_PIXEL_UM,
    window_um=DEFAULT_WINDOW_UM,
):
    """Quantify pixel-grid framing offset between overlays.window_px and overlays.render.

    In phase2/b1/overlays.py, the H&E crop origin is (floor(c/px) - ceil(half/px)) * px
    with extent (0, crop_px * px, crop_px * px, 0), while transcripts are plotted relative
    to (c - half). Both panels use ylim(window_um, 0) (top-left origin).
    """
    if not math.isfinite(pixel_um) or pixel_um <= 0:
        raise ValueError("pixel_um must be finite and positive")
    if not math.isfinite(window_um) or window_um <= 0:
        raise ValueError("window_um must be finite and positive")
    if not centres_um:
        raise ValueError("centres_um must be non-empty")

    half = window_um / 2.0
    h_px = int(math.ceil(half / pixel_um))
    crop_px = 2 * h_px + 1

    dxs, dys, drs = [], [], []
    for pt in centres_um:
        if len(pt) != 2:
            raise ValueError("each centre must have 2 coordinates")
        cx, cy = float(pt[0]), float(pt[1])
        if not (math.isfinite(cx) and math.isfinite(cy)):
            raise ValueError("centres_um must be finite")
        c0 = math.floor(cx / pixel_um) - h_px
        r0 = math.floor(cy / pixel_um) - h_px
        dx = (cx - half) - c0 * pixel_um
        dy = (cy - half) - r0 * pixel_um
        dxs.append(dx)
        dys.append(dy)
        drs.append(math.hypot(dx, dy))

    analytical_min = h_px * pixel_um - half
    analytical_max = analytical_min + pixel_um
    return dict(
        n=len(drs),
        crop_px=crop_px,
        crop_um=round(crop_px * pixel_um, 4),
        dx_min_um=round(min(dxs), 4),
        dx_max_um=round(max(dxs), 4),
        dy_min_um=round(min(dys), 4),
        dy_max_um=round(max(dys), 4),
        radial_min_um=round(min(drs), 4),
        radial_max_um=round(max(drs), 4),
        radial_mean_um=round(sum(drs) / len(drs), 4),
        analytical_axis_min_um=round(analytical_min, 4),
        analytical_axis_max_um=round(analytical_max, 4),
        analytical_radial_max_um=round(math.hypot(analytical_max, analytical_max), 4),
    )


def build_blinded_queue(
    all_codes,
    priority_codes=None,
    seed=0,
    include_priority_batch=False,
):
    """Build a reviewer-safe blinded ordering of overlay codes.

    When ``priority_codes`` is provided, those codes are shuffled first and the remaining
    codes are shuffled second. By default (``include_priority_batch=False``), output rows
    contain only ``{"code": c}`` so neither slide identity nor priority-batch membership
    is leaked to the reviewer.
    """
    all_list = [str(c).strip() for c in all_codes]
    if any(not c for c in all_list):
        raise ValueError("all_codes must not contain empty values")
    if len(set(all_list)) != len(all_list):
        raise ValueError("all_codes must be unique")

    if priority_codes is None:
        prio_set = set()
    else:
        prio_set = {str(c).strip() for c in priority_codes}
        if not prio_set.issubset(all_list):
            raise ValueError("priority_codes must be a subset of all_codes")

    rng = random.Random(seed)
    first = sorted(prio_set)
    rest = sorted(set(all_list) - prio_set)
    rng.shuffle(first)
    rng.shuffle(rest)

    if include_priority_batch:
        queue = [dict(code=c, batch="priority") for c in first]
        queue.extend(dict(code=c, batch="standard") for c in rest)
    else:
        queue = [dict(code=c) for c in first]
        queue.extend(dict(code=c) for c in rest)
    return queue


def write_blinded_review_csv(path, queue_entries):
    """Write a blank blinded review CSV matching the original overlays/review.csv schema."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(REVIEW_COLUMNS)
        for entry in queue_entries:
            code = entry["code"] if isinstance(entry, dict) else str(entry)
            writer.writerow([code, "", "", "", "", "", ""])
    return target


def load_overlay_key_entries(key_by_code):
    """Extract authoritative code -> metadata mappings from an overlay key dict.

    Ignores per-sample summary entries (e.g. ``{"status": "prepared", "n": 12}``) present
    in ``overlay_key.json`` written by ``phase2/b1/overlays.py``.
    """
    if not isinstance(key_by_code, dict):
        raise ValueError("key_by_code must be a dict")
    entries = {}
    for code, meta in key_by_code.items():
        if not isinstance(meta, dict):
            continue
        if "sample" not in meta:
            continue
        code_str = str(code).strip()
        sample = str(meta["sample"]).strip()
        if not code_str or not sample:
            raise ValueError(f"invalid overlay key entry for {code!r}")
        entries[code_str] = dict(meta, sample=sample)
    return entries


def _parse_coord(value, window_um):
    """Parse a coordinate field as (float_or_None, is_valid).

    Blank values return ``(None, True)``. Malformed strings, NaN/Inf, and values outside
    ``[0, window_um]`` return ``(None, False)``.
    """
    if value is None:
        return None, True
    text = str(value).strip()
    if text == "":
        return None, True
    try:
        parsed = float(text)
    except ValueError:
        return None, False
    if not math.isfinite(parsed) or parsed < 0.0 or parsed > window_um:
        return None, False
    return parsed, True


def _row_status(rec, min_landmarks):
    if rec["n_expected"] == 0 or rec["n_invalid"] > 0:
        return "invalid"
    n_unreviewed = rec["n_missing"] + rec["n_blank"]
    if n_unreviewed == rec["n_expected"]:
        return "pending"
    if rec["n_within_tol"] >= min_landmarks:
        return "pass"
    if rec["n_within_tol"] + n_unreviewed >= min_landmarks:
        return "incomplete"
    return "fail"


def score_review_marks(
    rows,
    key_by_code,
    sample_codes=None,
    *,
    tol_um=DEFAULT_TOL_UM,
    min_landmarks=DEFAULT_MIN_LANDMARKS,
    window_um=DEFAULT_WINDOW_UM,
    expected_total_overlays=None,
    strict=False,
):
    """Score blinded review rows against the authoritative overlay key.

    Key guarantees:
      - Expected codes are derived strictly from ``key_by_code``, never from ``rows``.
      - Missing rows (absent from ``rows``) are tracked separately from submitted blank rows.
      - Unknown codes and duplicate codes always raise ``ValueError``.
      - Malformed, nonfinite, out-of-window coordinates and invalid ``usable(y/n)`` values
        are rejected (counted as ``n_invalid`` -> status ``"invalid"``, or raised when
        ``strict=True``).
      - A sample never fails prematurely while ``n_within_tol + n_missing + n_blank >=
        min_landmarks``.
      - Threshold attainment (``status``) is tracked separately from ``review_complete``.
    """
    if not math.isfinite(tol_um) or tol_um <= 0:
        raise ValueError("tol_um must be finite and positive")
    if not isinstance(min_landmarks, int) or min_landmarks < 1:
        raise ValueError("min_landmarks must be an integer >= 1")
    if not math.isfinite(window_um) or window_um <= 0:
        raise ValueError("window_um must be finite and positive")
    if expected_total_overlays is not None and (
        not isinstance(expected_total_overlays, int) or expected_total_overlays < 1
    ):
        raise ValueError("expected_total_overlays must be a positive integer or None")

    entries = load_overlay_key_entries(key_by_code)
    if sample_codes is None:
        samples = sorted({meta["sample"] for meta in entries.values()})
    else:
        samples = list(sample_codes)
        if len(set(samples)) != len(samples):
            raise ValueError("sample_codes must be unique")

    expected_by_sample = {s: set() for s in samples}
    for code, meta in entries.items():
        if meta["sample"] in expected_by_sample:
            expected_by_sample[meta["sample"]].add(code)

    submitted_by_code = {}
    for row in rows:
        code = str(row.get("code", "")).strip()
        if not code:
            raise ValueError("empty review code")
        if code not in entries:
            raise ValueError(f"unknown review code: {code}")
        if code in submitted_by_code:
            raise ValueError(f"duplicate review code: {code}")
        submitted_by_code[code] = row

    per_sample = {}
    for s in samples:
        codes = sorted(expected_by_sample[s])
        rec = dict(
            n_expected=len(codes),
            n_submitted=0,
            n_missing=0,
            n_blank=0,
            n_unreviewed=0,
            n_unusable=0,
            n_invalid=0,
            n_usable=0,
            n_within_tol=0,
            n_pass=0,
            n_fail=0,
        )
        errors_um = []
        invalid_reasons = []

        for code in codes:
            if code not in submitted_by_code:
                rec["n_missing"] += 1
                continue
            rec["n_submitted"] += 1
            row = submitted_by_code[code]
            usable_raw = str(row.get("usable(y/n)", "") or "").strip().lower()
            note_raw = str(row.get("note", "") or "").strip()

            coord_names = ("he_x_um", "he_y_um", "tx_x_um", "tx_y_um")
            parsed = [_parse_coord(row.get(name), window_um) for name in coord_names]
            coords = [p[0] for p in parsed]
            coords_valid = all(p[1] for p in parsed)

            if not coords_valid:
                msg = f"malformed or out-of-window coordinate for {code}"
                if strict:
                    raise ValueError(msg)
                rec["n_invalid"] += 1
                invalid_reasons.append(msg)
                continue

            if usable_raw == "" and all(v is None for v in coords) and note_raw == "":
                rec["n_blank"] += 1
                continue

            if usable_raw in ("n", "no"):
                rec["n_unusable"] += 1
                continue

            if usable_raw not in ("y", "yes") or any(v is None for v in coords):
                msg = f"invalid review value or incomplete coordinates for {code}"
                if strict:
                    raise ValueError(msg)
                rec["n_invalid"] += 1
                invalid_reasons.append(msg)
                continue

            err = math.hypot(coords[0] - coords[2], coords[1] - coords[3])
            rec["n_usable"] += 1
            errors_um.append(err)
            if err <= tol_um:
                rec["n_within_tol"] += 1
                rec["n_pass"] += 1
            else:
                rec["n_fail"] += 1

        rec["n_unreviewed"] = rec["n_missing"] + rec["n_blank"]
        status = _row_status(rec, min_landmarks)
        review_complete = (
            rec["n_expected"] > 0
            and rec["n_unreviewed"] == 0
            and rec["n_invalid"] == 0
        )
        per_sample[s] = dict(
            **rec,
            median_error_um=round(float(statistics.median(errors_um)), 4) if errors_um else None,
            max_error_um=round(float(max(errors_um)), 4) if errors_um else None,
            status=status,
            review_complete=review_complete,
            invalid_reasons=invalid_reasons,
        )

    total_expected = sum(r["n_expected"] for r in per_sample.values())
    total_submitted = sum(r["n_submitted"] for r in per_sample.values())
    total_missing = sum(r["n_missing"] for r in per_sample.values())
    total_blank = sum(r["n_blank"] for r in per_sample.values())
    total_unreviewed = sum(r["n_unreviewed"] for r in per_sample.values())
    total_unusable = sum(r["n_unusable"] for r in per_sample.values())
    total_invalid = sum(r["n_invalid"] for r in per_sample.values())
    total_within_tol = sum(r["n_within_tol"] for r in per_sample.values())
    total_fail = sum(r["n_fail"] for r in per_sample.values())

    expected_count_match = (
        expected_total_overlays is None or total_expected == expected_total_overlays
    )
    cohort_review_complete = (
        total_expected > 0
        and expected_count_match
        and total_unreviewed == 0
        and total_invalid == 0
    )

    sample_statuses = [r["status"] for r in per_sample.values()]
    if not per_sample or not expected_count_match or total_invalid > 0:
        cohort_status = "invalid"
    elif total_unreviewed == total_expected:
        cohort_status = "pending"
    elif any(st == "fail" for st in sample_statuses):
        cohort_status = "fail"
    elif any(st in ("incomplete", "pending") for st in sample_statuses):
        cohort_status = "incomplete"
    else:
        cohort_status = "pass"

    cohort = dict(
        n_samples=len(per_sample),
        expected_total_overlays=expected_total_overlays,
        total_expected=total_expected,
        total_submitted=total_submitted,
        total_missing=total_missing,
        total_blank=total_blank,
        total_unreviewed=total_unreviewed,
        total_unusable=total_unusable,
        total_invalid=total_invalid,
        total_pass=total_within_tol,
        total_fail=total_fail,
        expected_count_match=expected_count_match,
        review_complete=cohort_review_complete,
        status=cohort_status,
    )
    return dict(per_sample=per_sample, cohort=cohort)
