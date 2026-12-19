"""Production blinded landmark review queue, verification, persistence, and scoring (s03).

Resolves the ``alignment-s02`` deterministic position-block blinding leak (where positions
``1..72`` disclose ``TMA1`` membership despite stripped labels) by providing:
  - ``build_randomized_blinded_queue``: primary unbiased uniform permutation across all codes.
  - ``build_mixed_early_queue``: optional weighted mixing that bounds ``P(priority | position)``
    near the base rate while modestly enriching early completion.
  - ``evaluate_queue_blinding_leakage``: empirical posterior and mutual-information comparison.
  - Read-only overlay package verification (PNG signature/dimensions, SHA-256 manifest, framing).
  - Resumable, non-overwriting review CSV persistence with atomic ``.bak`` backup and JSONL audit log.
  - Exact ``alignment-s02`` scoring semantics with separate ``threshold_attained`` vs ``review_complete``.

Never fabricates human annotations or leaks private donor/sample/slide/offset metadata.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import tempfile
from typing import Any

import numpy as np

from phase2.production.types import sha256_hex

DEFAULT_WINDOW_UM = 30.0
DEFAULT_PIXEL_UM = 0.2125
DEFAULT_TOL_UM = 5.0
DEFAULT_MIN_LANDMARKS = 10
DEFAULT_EXPECTED_OVERLAYS = 288
DEFAULT_EXPECTED_SAMPLES = 24
DEFAULT_EXPECTED_PER_SAMPLE = 12

REVIEW_COLUMNS: tuple[str, ...] = (
    "code",
    "he_x_um",
    "he_y_um",
    "tx_x_um",
    "tx_y_um",
    "usable(y/n)",
    "note",
)

FORBIDDEN_METADATA_KEYS: frozenset[str] = frozenset(
    {
        "slide",
        "tma",
        "donor",
        "patient",
        "sample",
        "batch",
        "priority",
        "is_priority",
        "offset",
        "offset_x",
        "offset_y",
        "dx",
        "dy",
        "dx_um",
        "dy_um",
        "shift",
        "shift_um",
        "centre_um",
        "landmark_row",
        "disease",
        "disease_group",
        "diagnosis",
        "status",
        "pass",
        "fail",
    }
)

_PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


def _clean_unique_codes(codes: Sequence[str], name: str = "codes") -> list[str]:
    if isinstance(codes, (str, bytes)) or not isinstance(codes, Sequence):
        raise ValueError(f"{name} must be a sequence of unique non-empty strings")
    cleaned = [str(c).strip() for c in codes]
    if any(not c for c in cleaned):
        raise ValueError(f"{name} must not contain empty values")
    if len(set(cleaned)) != len(cleaned):
        raise ValueError(f"{name} must be unique")
    return cleaned


def _validate_priority_subset(all_list: list[str], priority_codes: Sequence[str]) -> set[str]:
    prio_list = _clean_unique_codes(priority_codes, "priority_codes")
    prio_set = set(prio_list)
    if not prio_set.issubset(all_list):
        raise ValueError("priority_codes must be a subset of all_codes")
    return prio_set


def assert_no_metadata_leak(
    entries_or_rows: Sequence[Mapping[str, Any]],
    *,
    allowed_keys: Sequence[str],
    forbidden_tokens: Iterable[str] = (),
) -> None:
    """Assert reviewer-facing queue or CSV rows carry no forbidden keys or private tokens."""
    allowed = set(allowed_keys)
    tokens = [
        t.strip()
        for t in forbidden_tokens
        if isinstance(t, str) and len(t.strip()) >= 4
    ]
    token_re = (
        re.compile(
            r"(?<![A-Za-z0-9])("
            + "|".join(sorted((re.escape(t) for t in tokens), key=len, reverse=True))
            + r")(?![A-Za-z0-9])",
            re.IGNORECASE,
        )
        if tokens
        else None
    )

    for idx, row in enumerate(entries_or_rows):
        if not isinstance(row, Mapping):
            raise ValueError(f"row {idx} must be a mapping")
        keys = set(row.keys())
        bad_forbidden = sorted(k for k in keys if str(k).strip().lower() in FORBIDDEN_METADATA_KEYS)
        if bad_forbidden:
            raise ValueError(f"metadata leak: forbidden key(s) in row {idx}: {bad_forbidden}")
        extra = sorted(keys - allowed)
        if extra:
            raise ValueError(f"metadata leak: unexpected key(s) in row {idx}: {extra}")
        if token_re is not None:
            for k, v in row.items():
                if v is None:
                    continue
                if token_re.search(str(v)):
                    raise ValueError(f"metadata leak: forbidden token detected in row {idx} field {k!r}")


def build_randomized_blinded_queue(
    codes: Sequence[str],
    *,
    seed: int = 0,
) -> list[dict[str, str]]:
    """Build a fully randomized, unbiased blinded queue across all overlay codes.

    Uses ``np.random.default_rng(seed).permutation`` over sorted unique codes so output is
    strictly reproducible and independent of input ordering. Each entry contains only
    ``{"code": code}``.
    """
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    canonical = sorted(_clean_unique_codes(codes, "codes"))
    if not canonical:
        raise ValueError("codes must not be empty")
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(canonical))
    queue = [{"code": canonical[int(i)]} for i in perm]
    assert_no_metadata_leak(queue, allowed_keys=("code",))
    return queue


def build_mixed_early_queue(
    all_codes: Sequence[str],
    priority_codes: Sequence[str],
    *,
    seed: int = 0,
    early_weight: float = 1.6,
    window_size: int = 48,
) -> list[dict[str, str]]:
    """Build an optional mixed-batch blinded queue with bounded positional posterior.

    Uses weighted Plackett-Luce (Efraimidis-Spirakis) sampling without replacement where
    priority codes have modest relative weight ``early_weight > 1.0`` (default ``1.6``).
    Unlike deterministic block prioritization (``P(TMA1 | pos 1..72) = 1.0``), every position
    retains a nonzero mix of priority and non-priority codes so slide identity cannot be
    deterministically inferred. Reviewer-facing output contains only ``{"code": code}``.
    """
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    if not math.isfinite(early_weight) or early_weight <= 0.0:
        raise ValueError("early_weight must be finite and positive")
    if isinstance(window_size, bool) or not isinstance(window_size, int) or window_size < 1:
        raise ValueError("window_size must be a positive integer")

    canonical = sorted(_clean_unique_codes(all_codes, "all_codes"))
    if not canonical:
        raise ValueError("all_codes must not be empty")
    prio_set = _validate_priority_subset(canonical, priority_codes)

    rng = np.random.default_rng(seed)
    keys: list[tuple[float, str]] = []
    for code in canonical:
        w = early_weight if code in prio_set else 1.0
        # Exponential(rate=w) ascending order yields exact Plackett-Luce without replacement.
        draw = float(rng.exponential(scale=1.0 / w))
        keys.append((draw, code))
    keys.sort(key=lambda item: (item[0], item[1]))
    queue = [{"code": code} for _, code in keys]
    assert_no_metadata_leak(queue, allowed_keys=("code",))
    return queue


def build_deterministic_priority_queue(
    all_codes: Sequence[str],
    priority_codes: Sequence[str],
    *,
    seed: int = 0,
) -> list[dict[str, str]]:
    """Reproduce the legacy alignment-s02 priority-first ordering for leakage benchmarking ONLY."""
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    canonical = sorted(_clean_unique_codes(all_codes, "all_codes"))
    prio_set = _validate_priority_subset(canonical, priority_codes)
    first = sorted(prio_set)
    rest = sorted(set(canonical) - prio_set)
    rng = np.random.default_rng(seed)
    first_perm = [first[int(i)] for i in rng.permutation(len(first))] if first else []
    rest_perm = [rest[int(i)] for i in rng.permutation(len(rest))] if rest else []
    queue = [{"code": c} for c in first_perm] + [{"code": c} for c in rest_perm]
    assert_no_metadata_leak(queue, allowed_keys=("code",))
    return queue


def _binary_entropy_bits(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))


def evaluate_queue_blinding_leakage(
    all_codes: Sequence[str],
    priority_codes: Sequence[str],
    *,
    strategy: str = "uniform",
    n_trials: int = 1000,
    seed: int = 0,
    early_weight: float = 1.6,
    window_size: int = 48,
) -> dict[str, Any]:
    """Quantify positional identifiability P(priority | position) and mutual information.

    Evaluates ``strategy`` in ``{"deterministic_block", "uniform", "mixed_early"}`` across
    ``n_trials`` independent seeds to estimate:
      - per-position posterior ``P(priority | position)`` (min, max, first-quarter mean)
      - mutual information ``I(Priority; Position)`` in bits and normalized by ``H(Priority)``
      - completion progress quantiles for priority codes (mean fraction complete at 25%, 50%, 75%)
    """
    if strategy not in ("deterministic_block", "uniform", "mixed_early"):
        raise ValueError(f"unsupported queue strategy: {strategy!r}")
    if isinstance(n_trials, bool) or not isinstance(n_trials, int) or n_trials < 1:
        raise ValueError("n_trials must be a positive integer")

    canonical = sorted(_clean_unique_codes(all_codes, "all_codes"))
    prio_set = _validate_priority_subset(canonical, priority_codes)
    n_total = len(canonical)
    n_prio = len(prio_set)
    base_rate = n_prio / n_total if n_total else 0.0
    h_prio = _binary_entropy_bits(base_rate)

    pos_counts = np.zeros(n_total, dtype=np.float64)
    q25 = max(1, n_total // 4)
    q50 = max(1, n_total // 2)
    q75 = max(1, (3 * n_total) // 4)
    frac_25: list[float] = []
    frac_50: list[float] = []
    frac_75: list[float] = []

    is_prio = np.array([c in prio_set for c in canonical], dtype=bool)
    rng = np.random.default_rng(seed)

    if strategy == "deterministic_block":
        pos_counts[:n_prio] = float(n_trials)
        frac_25 = [min(1.0, q25 / max(1, n_prio))] * n_trials
        frac_50 = [min(1.0, q50 / max(1, n_prio))] * n_trials
        frac_75 = [min(1.0, q75 / max(1, n_prio))] * n_trials
    elif strategy == "uniform":
        for _ in range(n_trials):
            perm = rng.permutation(n_total)
            flags = is_prio[perm]
            pos_counts += flags
            if n_prio:
                frac_25.append(float(flags[:q25].sum()) / n_prio)
                frac_50.append(float(flags[:q50].sum()) / n_prio)
                frac_75.append(float(flags[:q75].sum()) / n_prio)
    else:
        weights = np.where(is_prio, early_weight, 1.0)
        for _ in range(n_trials):
            keys = rng.exponential(scale=1.0 / weights)
            order = np.argsort(keys, kind="mergesort")
            flags = is_prio[order]
            pos_counts += flags
            if n_prio:
                frac_25.append(float(flags[:q25].sum()) / n_prio)
                frac_50.append(float(flags[:q50].sum()) / n_prio)
                frac_75.append(float(flags[:q75].sum()) / n_prio)

    posteriors = pos_counts / float(n_trials)
    h_cond = float(np.mean([_binary_entropy_bits(float(p)) for p in posteriors]))
    mi_bits = max(0.0, h_prio - h_cond)
    mi_norm = (mi_bits / h_prio) if h_prio > 0 else 0.0

    # Window-averaged posterior (reduces Monte Carlo noise while capturing local enrichment).
    n_win = max(1, math.ceil(n_total / window_size))
    window_posteriors = [
        round(float(np.mean(posteriors[w * window_size : (w + 1) * window_size])), 4)
        for w in range(n_win)
    ]

    max_post = float(np.max(posteriors))
    min_post = float(np.min(posteriors))
    return {
        "strategy": strategy,
        "n_total": n_total,
        "n_priority": n_prio,
        "n_trials": n_trials,
        "base_rate": round(base_rate, 6),
        "entropy_priority_bits": round(h_prio, 6),
        "conditional_entropy_bits": round(h_cond, 6),
        "mutual_information_bits": round(mi_bits, 6),
        "normalized_mutual_information": round(mi_norm, 6),
        "max_position_posterior": round(max_post, 4),
        "min_position_posterior": round(min_post, 4),
        "first_quarter_mean_posterior": round(float(np.mean(posteriors[:q25])), 4),
        "last_quarter_mean_posterior": round(float(np.mean(posteriors[-q25:])), 4),
        "window_size": window_size,
        "window_posteriors": window_posteriors,
        "mean_priority_fraction_at_25pct": round(float(np.mean(frac_25)), 4) if frac_25 else 0.0,
        "mean_priority_fraction_at_50pct": round(float(np.mean(frac_50)), 4) if frac_50 else 0.0,
        "mean_priority_fraction_at_75pct": round(float(np.mean(frac_75)), 4) if frac_75 else 0.0,
        "deterministic_leak": max_post >= 0.999,
        "early_weight": early_weight if strategy == "mixed_early" else None,
    }


def verify_overlay_framing(
    centres_um: Sequence[Sequence[float]],
    pixel_um: float = DEFAULT_PIXEL_UM,
    window_um: float = DEFAULT_WINDOW_UM,
) -> dict[str, Any]:
    """Quantify pixel-grid framing offset between overlays.window_px and overlays.render."""
    if not math.isfinite(pixel_um) or pixel_um <= 0:
        raise ValueError("pixel_um must be finite and positive")
    if not math.isfinite(window_um) or window_um <= 0:
        raise ValueError("window_um must be finite and positive")
    if not centres_um:
        raise ValueError("centres_um must be non-empty")

    half = window_um / 2.0
    h_px = int(math.ceil(half / pixel_um))
    crop_px = 2 * h_px + 1

    dxs: list[float] = []
    dys: list[float] = []
    drs: list[float] = []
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
    return {
        "n": len(drs),
        "crop_px": crop_px,
        "crop_um": round(crop_px * pixel_um, 4),
        "dx_min_um": round(min(dxs), 4),
        "dx_max_um": round(max(dxs), 4),
        "dy_min_um": round(min(dys), 4),
        "dy_max_um": round(max(dys), 4),
        "radial_min_um": round(min(drs), 4),
        "radial_max_um": round(max(drs), 4),
        "radial_mean_um": round(sum(drs) / len(drs), 4),
        "analytical_axis_min_um": round(analytical_min, 4),
        "analytical_axis_max_um": round(analytical_max, 4),
        "analytical_radial_max_um": round(math.hypot(analytical_max, analytical_max), 4),
        "within_0_43_um_bound": max(drs) < 0.43,
    }


def load_overlay_key_entries(key_by_code: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """Extract authoritative code -> metadata mappings from an overlay key dict."""
    if not isinstance(key_by_code, Mapping):
        raise ValueError("key_by_code must be a mapping")
    entries: dict[str, dict[str, Any]] = {}
    for code, meta in key_by_code.items():
        if not isinstance(meta, Mapping):
            continue
        if "sample" not in meta:
            continue
        code_str = str(code).strip()
        sample = str(meta["sample"]).strip()
        if not code_str or not sample:
            raise ValueError(f"invalid overlay key entry for {code!r}")
        entries[code_str] = dict(meta, sample=sample)
    return entries


def _read_png_header(path: Path) -> tuple[bool, int | None, int | None, str]:
    raw = path.read_bytes()
    digest = sha256_hex(raw)
    if len(raw) < 24 or raw[:8] != _PNG_SIGNATURE or raw[12:16] != b"IHDR":
        return False, None, None, digest
    w, h = struct.unpack(">II", raw[16:24])
    return (w > 0 and h > 0), int(w), int(h), digest


def verify_overlay_package(
    overlays_dir: Path | str,
    key_path: Path | str,
    *,
    expected_total_overlays: int = DEFAULT_EXPECTED_OVERLAYS,
    expected_samples: int = DEFAULT_EXPECTED_SAMPLES,
    expected_per_sample: int = DEFAULT_EXPECTED_PER_SAMPLE,
    pixel_um: float = DEFAULT_PIXEL_UM,
    window_um: float = DEFAULT_WINDOW_UM,
    include_sha256_by_code: bool = False,
) -> dict[str, Any]:
    """Read-only verification of an overlay directory against its authoritative key.

    Never prints or exports private sample or donor identifiers.
    """
    ov_dir = Path(overlays_dir)
    k_path = Path(key_path)
    if not ov_dir.is_dir():
        raise ValueError(f"overlays directory not found: {ov_dir}")
    if not k_path.is_file():
        raise ValueError(f"overlay key not found: {k_path}")

    key_raw = json.loads(k_path.read_text(encoding="utf-8"))
    entries = load_overlay_key_entries(key_raw)
    sample_counts = Counter(meta["sample"] for meta in entries.values())

    png_paths = sorted(ov_dir.glob("*.png"))
    png_stems = {p.stem for p in png_paths}
    key_codes = set(entries.keys())

    bad_pngs: list[str] = []
    dims_counter: Counter[str] = Counter()
    sha256_by_code: dict[str, str] = {}
    for p in png_paths:
        ok, w, h, digest = _read_png_header(p)
        sha256_by_code[p.stem] = digest
        if not ok:
            bad_pngs.append(p.name)
        else:
            dims_counter[f"{w}x{h}"] += 1

    review_csv = ov_dir / "review.csv"
    csv_exists = review_csv.is_file()
    csv_columns_ok = False
    csv_row_count = 0
    csv_nonblank = 0
    csv_codes_match = False
    if csv_exists:
        with review_csv.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            fieldnames = tuple(reader.fieldnames or ())
            csv_columns_ok = fieldnames == REVIEW_COLUMNS
            rows = list(reader)
        csv_row_count = len(rows)
        csv_codes_match = {str(r.get("code", "")).strip() for r in rows} == key_codes
        csv_nonblank = sum(
            1
            for r in rows
            if any(str(r.get(col, "") or "").strip() for col in REVIEW_COLUMNS if col != "code")
        )

    centres = [meta["centre_um"] for meta in entries.values() if "centre_um" in meta]
    framing = verify_overlay_framing(centres, pixel_um=pixel_um, window_um=window_um) if centres else None

    manifest_digest = sha256_hex(
        json.dumps(dict(sorted(sha256_by_code.items())), sort_keys=True, separators=(",", ":"))
    )

    per_sample_ok = (
        len(sample_counts) == expected_samples
        and all(v == expected_per_sample for v in sample_counts.values())
    )
    ok = (
        len(entries) == expected_total_overlays
        and per_sample_ok
        and len(png_paths) == expected_total_overlays
        and png_stems == key_codes
        and not bad_pngs
        and csv_exists
        and csv_columns_ok
        and csv_row_count == expected_total_overlays
        and csv_codes_match
        and (framing is not None and framing["within_0_43_um_bound"])
    )

    result: dict[str, Any] = {
        "verified": ok,
        "n_codes": len(entries),
        "n_samples": len(sample_counts),
        "min_per_sample": min(sample_counts.values()) if sample_counts else 0,
        "max_per_sample": max(sample_counts.values()) if sample_counts else 0,
        "n_pngs": len(png_paths),
        "png_names_match_key": png_stems == key_codes,
        "n_invalid_pngs": len(bad_pngs),
        "png_dimensions": dict(sorted(dims_counter.items())),
        "png_manifest_sha256": manifest_digest,
        "original_review_csv_exists": csv_exists,
        "original_review_csv_columns_ok": csv_columns_ok,
        "original_review_csv_rows": csv_row_count,
        "original_review_csv_nonblank": csv_nonblank,
        "original_review_csv_codes_match_key": csv_codes_match,
        "framing": framing,
    }
    if include_sha256_by_code:
        result["sha256_by_code"] = dict(sorted(sha256_by_code.items()))
    return result


def write_blinded_review_csv(path: Path | str, queue_entries: Sequence[Mapping[str, Any] | str]) -> Path:
    """Write a blank blinded review CSV matching the 7-column REVIEW_COLUMNS schema."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    normalized = [
        {"code": e["code"] if isinstance(e, Mapping) else str(e)}
        for e in queue_entries
    ]
    assert_no_metadata_leak(normalized, allowed_keys=("code",))
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        dir=target.parent,
        prefix=f".{target.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        writer = csv.writer(tmp)
        writer.writerow(REVIEW_COLUMNS)
        for entry in normalized:
            writer.writerow([entry["code"], "", "", "", "", "", ""])
        tmp_path = Path(tmp.name)
    os.replace(tmp_path, target)
    return target


def read_review_csv(path: Path | str) -> list[dict[str, str]]:
    """Read a review CSV and enforce strict REVIEW_COLUMNS schema with zero extra columns."""
    p = Path(path)
    if not p.is_file():
        raise ValueError(f"review CSV not found: {p}")
    with p.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = tuple(reader.fieldnames or ())
        if fieldnames != REVIEW_COLUMNS:
            raise ValueError(
                f"invalid review CSV columns: expected {list(REVIEW_COLUMNS)}, got {list(fieldnames)}"
            )
        rows = [
            {col: ("" if r.get(col) is None else str(r.get(col))) for col in REVIEW_COLUMNS}
            for r in reader
        ]
    assert_no_metadata_leak(rows, allowed_keys=REVIEW_COLUMNS)
    return rows


def _is_row_blank(row: Mapping[str, Any]) -> bool:
    return all(str(row.get(col, "") or "").strip() == "" for col in REVIEW_COLUMNS if col != "code")


def _parse_coord(value: Any, window_um: float) -> tuple[float | None, bool]:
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


def _row_status(rec: Mapping[str, Any], min_landmarks: int) -> str:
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
    rows: Sequence[Mapping[str, Any]],
    key_by_code: Mapping[str, Any],
    sample_codes: Sequence[str] | None = None,
    *,
    tol_um: float = DEFAULT_TOL_UM,
    min_landmarks: int = DEFAULT_MIN_LANDMARKS,
    window_um: float = DEFAULT_WINDOW_UM,
    expected_total_overlays: int | None = None,
    strict: bool = False,
) -> dict[str, Any]:
    """Score blinded review rows against the authoritative overlay key.

    Preserves exact ``alignment-s02`` semantics and additionally exposes explicit
    ``threshold_attained`` (``status == "pass"``) strictly separated from ``review_complete``.
    """
    if not math.isfinite(tol_um) or tol_um <= 0:
        raise ValueError("tol_um must be finite and positive")
    if isinstance(min_landmarks, bool) or not isinstance(min_landmarks, int) or min_landmarks < 1:
        raise ValueError("min_landmarks must be an integer >= 1")
    if not math.isfinite(window_um) or window_um <= 0:
        raise ValueError("window_um must be finite and positive")
    if expected_total_overlays is not None and (
        isinstance(expected_total_overlays, bool)
        or not isinstance(expected_total_overlays, int)
        or expected_total_overlays < 1
    ):
        raise ValueError("expected_total_overlays must be a positive integer or None")

    entries = load_overlay_key_entries(key_by_code)
    if sample_codes is None:
        samples = sorted({meta["sample"] for meta in entries.values()})
    else:
        samples = list(sample_codes)
        if len(set(samples)) != len(samples):
            raise ValueError("sample_codes must be unique")

    expected_by_sample: dict[str, set[str]] = {s: set() for s in samples}
    for code, meta in entries.items():
        if meta["sample"] in expected_by_sample:
            expected_by_sample[meta["sample"]].add(code)

    submitted_by_code: dict[str, Mapping[str, Any]] = {}
    for row in rows:
        code = str(row.get("code", "")).strip()
        if not code:
            raise ValueError("empty review code")
        if code not in entries:
            raise ValueError(f"unknown review code: {code}")
        if code in submitted_by_code:
            raise ValueError(f"duplicate review code: {code}")
        submitted_by_code[code] = row

    per_sample: dict[str, dict[str, Any]] = {}
    for s in samples:
        codes = sorted(expected_by_sample[s])
        rec: dict[str, Any] = {
            "n_expected": len(codes),
            "n_submitted": 0,
            "n_missing": 0,
            "n_blank": 0,
            "n_unreviewed": 0,
            "n_unusable": 0,
            "n_invalid": 0,
            "n_usable": 0,
            "n_within_tol": 0,
            "n_pass": 0,
            "n_fail": 0,
        }
        errors_um: list[float] = []
        invalid_reasons: list[str] = []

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

            err = math.hypot(float(coords[0]) - float(coords[2]), float(coords[1]) - float(coords[3]))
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
        per_sample[s] = {
            **rec,
            "median_error_um": round(float(np.median(errors_um)), 4) if errors_um else None,
            "max_error_um": round(float(max(errors_um)), 4) if errors_um else None,
            "status": status,
            "threshold_attained": status == "pass",
            "review_complete": review_complete,
            "invalid_reasons": invalid_reasons,
        }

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

    cohort = {
        "n_samples": len(per_sample),
        "expected_total_overlays": expected_total_overlays,
        "total_expected": total_expected,
        "total_submitted": total_submitted,
        "total_missing": total_missing,
        "total_blank": total_blank,
        "total_unreviewed": total_unreviewed,
        "total_unusable": total_unusable,
        "total_invalid": total_invalid,
        "total_pass": total_within_tol,
        "total_fail": total_fail,
        "expected_count_match": expected_count_match,
        "threshold_attained": cohort_status == "pass",
        "review_complete": cohort_review_complete,
        "status": cohort_status,
    }
    return {"per_sample": per_sample, "cohort": cohort}


def _atomic_write_review_csv(target: Path, rows: Sequence[Mapping[str, str]]) -> Path:
    bak_path = target.with_suffix(target.suffix + ".bak")
    if target.is_file():
        shutil.copy2(target, bak_path)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        dir=target.parent,
        prefix=f".{target.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        writer = csv.DictWriter(tmp, fieldnames=list(REVIEW_COLUMNS))
        writer.writeheader()
        for r in rows:
            writer.writerow({col: r.get(col, "") for col in REVIEW_COLUMNS})
        tmp_path = Path(tmp.name)
    os.replace(tmp_path, target)
    return bak_path


def _append_history(history_path: Path, event: Mapping[str, Any]) -> None:
    history_path.parent.mkdir(parents=True, exist_ok=True)
    with history_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(dict(event), sort_keys=True) + "\n")


def _default_history_path(csv_path: Path) -> Path:
    return csv_path.with_name(csv_path.name + ".history.jsonl")


def _validate_single_mark(
    *,
    code: str,
    he_x_um: float | str | None,
    he_y_um: float | str | None,
    tx_x_um: float | str | None,
    tx_y_um: float | str | None,
    usable: str,
    note: str,
    window_um: float,
) -> dict[str, str]:
    usable_norm = str(usable).strip().lower()
    if usable_norm in ("y", "yes"):
        usable_out = "y"
    elif usable_norm in ("n", "no"):
        usable_out = "n"
    else:
        raise ValueError(f"usable must be 'y' or 'n', got {usable!r}")

    note_clean = str(note or "").strip()
    if usable_out == "n":
        return {
            "code": code,
            "he_x_um": "",
            "he_y_um": "",
            "tx_x_um": "",
            "tx_y_um": "",
            "usable(y/n)": "n",
            "note": note_clean,
        }

    raw_coords = {
        "he_x_um": he_x_um,
        "he_y_um": he_y_um,
        "tx_x_um": tx_x_um,
        "tx_y_um": tx_y_um,
    }
    formatted: dict[str, str] = {}
    for k, val in raw_coords.items():
        parsed, valid = _parse_coord(val, window_um)
        if not valid or parsed is None:
            raise ValueError(f"coordinate {k} must be finite in [0, {window_um}], got {val!r}")
        formatted[k] = f"{parsed:.4f}"

    return {
        "code": code,
        **formatted,
        "usable(y/n)": "y",
        "note": note_clean,
    }


def record_review_mark(
    csv_path: Path | str,
    *,
    code: str,
    usable: str,
    he_x_um: float | str | None = None,
    he_y_um: float | str | None = None,
    tx_x_um: float | str | None = None,
    tx_y_um: float | str | None = None,
    note: str = "",
    allow_amend_reason: str | None = None,
    window_um: float = DEFAULT_WINDOW_UM,
    history_path: Path | str | None = None,
) -> dict[str, Any]:
    """Record a single human landmark mark with overwrite protection and append-only audit log."""
    target = Path(csv_path)
    rows = read_review_csv(target)
    code_clean = str(code).strip()
    idx_map = {r["code"].strip(): i for i, r in enumerate(rows)}
    if code_clean not in idx_map:
        raise ValueError(f"unknown review code: {code_clean!r}")

    idx = idx_map[code_clean]
    prev = dict(rows[idx])
    was_completed = not _is_row_blank(prev)
    reason = None if allow_amend_reason is None else str(allow_amend_reason).strip()

    if was_completed and not reason:
        raise PermissionError(
            f"refusing to overwrite already-completed review row {code_clean!r}; "
            "pass non-empty allow_amend_reason to amend"
        )

    updated = _validate_single_mark(
        code=code_clean,
        he_x_um=he_x_um,
        he_y_um=he_y_um,
        tx_x_um=tx_x_um,
        tx_y_um=tx_y_um,
        usable=usable,
        note=note,
        window_um=window_um,
    )
    rows[idx] = updated
    bak = _atomic_write_review_csv(target, rows)

    hist = Path(history_path) if history_path is not None else _default_history_path(target)
    event = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "action": "amend" if was_completed else "record",
        "code": code_clean,
        "reason": reason if was_completed else None,
        "previous_sha256": sha256_hex(json.dumps(prev, sort_keys=True)),
        "new_usable": updated["usable(y/n)"],
    }
    _append_history(hist, event)
    return {
        "action": event["action"],
        "code": code_clean,
        "backup": str(bak),
        "history": str(hist),
        "row": updated,
    }


def import_review_csv(
    target_csv: Path | str,
    incoming_csv: Path | str,
    *,
    allow_amend_reason: str | None = None,
    window_um: float = DEFAULT_WINDOW_UM,
    history_path: Path | str | None = None,
) -> dict[str, Any]:
    """Merge non-blank rows from ``incoming_csv`` into ``target_csv`` without accidental overwrites."""
    target = Path(target_csv)
    rows = read_review_csv(target)
    incoming = read_review_csv(incoming_csv)
    idx_map = {r["code"].strip(): i for i, r in enumerate(rows)}
    reason = None if allow_amend_reason is None else str(allow_amend_reason).strip()

    seen_in: set[str] = set()
    pending_updates: list[tuple[int, str, dict[str, str], dict[str, str]]] = []
    skipped_blank = 0

    for inc in incoming:
        c = inc["code"].strip()
        if not c or c not in idx_map:
            raise ValueError(f"unknown code in incoming CSV: {c!r}")
        if c in seen_in:
            raise ValueError(f"duplicate code in incoming CSV: {c!r}")
        seen_in.add(c)
        if _is_row_blank(inc):
            skipped_blank += 1
            continue
        idx = idx_map[c]
        prev = dict(rows[idx])
        was_completed = not _is_row_blank(prev)
        if was_completed and inc != prev and not reason:
            raise PermissionError(
                f"refusing to overwrite already-completed review row {c!r} during import; "
                "pass non-empty allow_amend_reason to amend"
            )
        if inc == prev:
            continue
        validated = _validate_single_mark(
            code=c,
            he_x_um=inc["he_x_um"],
            he_y_um=inc["he_y_um"],
            tx_x_um=inc["tx_x_um"],
            tx_y_um=inc["tx_y_um"],
            usable=inc["usable(y/n)"],
            note=inc["note"],
            window_um=window_um,
        )
        action = "amend" if was_completed else "record"
        pending_updates.append((idx, action, prev, validated))

    if not pending_updates:
        return {"recorded": 0, "amended": 0, "skipped_blank": skipped_blank}

    for idx, _, _, validated in pending_updates:
        rows[idx] = validated
    bak = _atomic_write_review_csv(target, rows)
    hist = Path(history_path) if history_path is not None else _default_history_path(target)
    n_rec = 0
    n_amd = 0
    for _, action, prev, validated in pending_updates:
        if action == "amend":
            n_amd += 1
        else:
            n_rec += 1
        _append_history(
            hist,
            {
                "utc": datetime.now(timezone.utc).isoformat(),
                "action": f"import_{action}",
                "code": validated["code"],
                "reason": reason if action == "amend" else None,
                "previous_sha256": sha256_hex(json.dumps(prev, sort_keys=True)),
                "new_usable": validated["usable(y/n)"],
            },
        )
    return {
        "recorded": n_rec,
        "amended": n_amd,
        "skipped_blank": skipped_blank,
        "backup": str(bak),
        "history": str(hist),
    }


def review_status(
    csv_path: Path | str,
    *,
    expected_total_overlays: int = DEFAULT_EXPECTED_OVERLAYS,
    window_um: float = DEFAULT_WINDOW_UM,
) -> dict[str, Any]:
    """Summarize completion progress of a blinded review CSV without reading the private key."""
    rows = read_review_csv(csv_path)
    codes = [r["code"].strip() for r in rows]
    unique_ok = len(set(codes)) == len(codes) and all(codes)

    n_blank = 0
    n_usable = 0
    n_unusable = 0
    n_invalid = 0
    for r in rows:
        if _is_row_blank(r):
            n_blank += 1
            continue
        u = r["usable(y/n)"].strip().lower()
        if u in ("n", "no"):
            n_unusable += 1
            continue
        parsed = [_parse_coord(r[c], window_um) for c in ("he_x_um", "he_y_um", "tx_x_um", "tx_y_um")]
        if u in ("y", "yes") and all(ok and val is not None for val, ok in parsed):
            n_usable += 1
        else:
            n_invalid += 1

    return {
        "n_rows": len(rows),
        "expected_total_overlays": expected_total_overlays,
        "count_matches_expected": len(rows) == expected_total_overlays,
        "codes_unique": unique_ok,
        "n_blank": n_blank,
        "n_usable": n_usable,
        "n_unusable": n_unusable,
        "n_invalid": n_invalid,
        "n_completed": n_usable + n_unusable,
        "review_complete": (
            unique_ok
            and len(rows) == expected_total_overlays
            and n_blank == 0
            and n_invalid == 0
        ),
    }


def next_unreviewed(
    csv_path: Path | str,
    *,
    limit: int = 10,
) -> list[dict[str, Any]]:
    """Return the next ``limit`` blank rows in blinded queue order (zero private metadata)."""
    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
        raise ValueError("limit must be a positive integer")
    rows = read_review_csv(csv_path)
    out: list[dict[str, Any]] = []
    for pos, r in enumerate(rows, start=1):
        if _is_row_blank(r):
            out.append({"position": pos, "code": r["code"].strip()})
            if len(out) >= limit:
                break
    return out
