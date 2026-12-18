"""Blinded overlay verification, priority queue, and human review scoring (alignment-s01).

Prepares blinded workflows and scores completed human marks. Never invents human judgments
or waives the >= 10 landmarks within 5 um requirement.
"""
import math
import numpy as np

DEFAULT_WINDOW_UM = 30.0
DEFAULT_PIXEL_UM = 0.2125
DEFAULT_TOL_UM = 5.0
DEFAULT_MIN_LANDMARKS = 10


def verify_overlay_framing(centres_um, pixel_um=DEFAULT_PIXEL_UM, window_um=DEFAULT_WINDOW_UM):
    """Quantify pixel-grid framing offset between overlays.window_px and overlays.render.

    In phase2/b1/overlays.py, the H&E crop origin is (floor(c/px) - ceil(half/px)) * px while
    transcripts are plotted relative to (c - half). Returns per-axis and radial offset summaries.
    """
    if pixel_um <= 0 or window_um <= 0:
        raise ValueError("pixel_um and window_um must be positive")
    pts = np.asarray(centres_um, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 2 or len(pts) == 0:
        raise ValueError("centres_um must be a non-empty (N, 2) array")
    if not np.isfinite(pts).all():
        raise ValueError("centres_um must be finite")

    half = window_um / 2.0
    h_px = int(math.ceil(half / pixel_um))
    c0 = np.floor(pts[:, 0] / pixel_um) - h_px
    r0 = np.floor(pts[:, 1] / pixel_um) - h_px
    dx = (pts[:, 0] - half) - c0 * pixel_um
    dy = (pts[:, 1] - half) - r0 * pixel_um
    dr = np.hypot(dx, dy)
    crop_px = 2 * h_px + 1
    return dict(
        n=int(len(pts)),
        crop_px=crop_px,
        crop_um=round(crop_px * pixel_um, 4),
        dx_min_um=round(float(dx.min()), 4),
        dx_max_um=round(float(dx.max()), 4),
        dy_min_um=round(float(dy.min()), 4),
        dy_max_um=round(float(dy.max()), 4),
        radial_min_um=round(float(dr.min()), 4),
        radial_max_um=round(float(dr.max()), 4),
        radial_mean_um=round(float(dr.mean()), 4),
    )


def build_priority_queue(all_codes, priority_codes, seed=0):
    """Order blinded codes with priority_codes first (both groups shuffled independently).

    Returns list of dicts with only {"code", "batch"} — no sample/donor/offset metadata.
    """
    all_list = list(all_codes)
    if len(set(all_list)) != len(all_list):
        raise ValueError("all_codes must be unique")
    prio_set = set(priority_codes)
    if not prio_set.issubset(all_list):
        raise ValueError("priority_codes must be a subset of all_codes")

    rng = np.random.default_rng(seed)
    first = sorted(prio_set)
    rest = sorted(set(all_list) - prio_set)
    rng.shuffle(first)
    rng.shuffle(rest)
    queue = [dict(code=c, batch="priority") for c in first]
    queue.extend(dict(code=c, batch="standard") for c in rest)
    return queue


def _parse_coord(value, window_um):
    if value is None or str(value).strip() == "":
        return None
    v = float(value)
    if not math.isfinite(v) or v < 0.0 or v > window_um:
        return None
    return v


def score_review_marks(rows, key_by_code, sample_codes, tol_um=DEFAULT_TOL_UM,
                       min_landmarks=DEFAULT_MIN_LANDMARKS, window_um=DEFAULT_WINDOW_UM):
    """Score blinded review.csv rows against key_by_code for each sample in sample_codes.

    Never invents marks or waives incomplete samples. A sample passes only when at least
    ``min_landmarks`` usable landmarks have finite coordinates within ``tol_um`` Euclidean error.
    """
    if tol_um <= 0 or min_landmarks < 1:
        raise ValueError("tol_um must be positive and min_landmarks >= 1")
    per_sample = {
        s: dict(n_expected=0, n_missing=0, n_unusable=0, n_invalid=0,
                n_usable=0, n_within_tol=0, errors_um=[])
        for s in sample_codes
    }
    seen_codes = set()
    for row in rows:
        code = str(row.get("code", "")).strip()
        if code not in key_by_code:
            raise ValueError(f"unknown review code: {code}")
        if code in seen_codes:
            raise ValueError(f"duplicate review code: {code}")
        seen_codes.add(code)
        sample = key_by_code[code]["sample"]
        if sample not in per_sample:
            continue
        rec = per_sample[sample]
        rec["n_expected"] += 1

        usable_raw = str(row.get("usable(y/n)", "")).strip().lower()
        coords = [
            _parse_coord(row.get("he_x_um"), window_um),
            _parse_coord(row.get("he_y_um"), window_um),
            _parse_coord(row.get("tx_x_um"), window_um),
            _parse_coord(row.get("tx_y_um"), window_um),
        ]
        if usable_raw == "" and all(v is None for v in coords):
            rec["n_missing"] += 1
            continue
        if usable_raw in ("n", "no"):
            rec["n_unusable"] += 1
            continue
        if usable_raw not in ("y", "yes") or any(v is None for v in coords):
            rec["n_invalid"] += 1
            continue
        err = math.hypot(coords[0] - coords[2], coords[1] - coords[3])
        rec["n_usable"] += 1
        rec["errors_um"].append(err)
        if err <= tol_um:
            rec["n_within_tol"] += 1

    summary = {}
    for s, rec in per_sample.items():
        errs = rec.pop("errors_um")
        if rec["n_missing"] == rec["n_expected"] and rec["n_expected"] > 0:
            status = "pending"
        elif rec["n_within_tol"] >= min_landmarks:
            status = "pass"
        elif rec["n_usable"] < min_landmarks and rec["n_missing"] > 0:
            status = "incomplete"
        else:
            status = "fail"
        summary[s] = dict(
            **rec,
            median_error_um=round(float(np.median(errs)), 3) if errs else None,
            max_error_um=round(float(np.max(errs)), 3) if errs else None,
            status=status,
        )
    return summary


def synthetic_calibration_example():
    """Deterministic synthetic calibration fixture demonstrating scoring outcomes.

    Contains three synthetic samples (12 landmarks each):
      - S_PASS: 12 usable marks with ~1.5 um error -> pass
      - S_FAIL: 12 usable marks with ~6.5 um error -> fail
      - S_PARTIAL: 8 usable passing marks, 2 unusable, 2 missing -> incomplete
    """
    rows = []
    key = {}
    samples = ("S_PASS", "S_FAIL", "S_PARTIAL")
    for s in samples:
        for i in range(12):
            code = f"{s.lower()}_{i:02d}"
            key[code] = dict(sample=s, landmark_row=i)
            if s == "S_PASS":
                rows.append(dict(code=code, he_x_um="15.0", he_y_um="15.0",
                                 tx_x_um="16.2", tx_y_um="15.9", **{"usable(y/n)": "y"}))
            elif s == "S_FAIL":
                rows.append(dict(code=code, he_x_um="15.0", he_y_um="15.0",
                                 tx_x_um="20.2", tx_y_um="18.9", **{"usable(y/n)": "y"}))
            else:
                if i < 8:
                    rows.append(dict(code=code, he_x_um="15.0", he_y_um="15.0",
                                     tx_x_um="16.0", tx_y_um="15.0", **{"usable(y/n)": "y"}))
                elif i < 10:
                    rows.append(dict(code=code, he_x_um="", he_y_um="",
                                     tx_x_um="", tx_y_um="", **{"usable(y/n)": "n"}))
                else:
                    rows.append(dict(code=code, he_x_um="", he_y_um="",
                                     tx_x_um="", tx_y_um="", **{"usable(y/n)": ""}))
    return rows, key, samples
