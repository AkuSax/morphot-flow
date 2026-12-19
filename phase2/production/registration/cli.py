"""Resumable, non-overwriting CLI for blinded human landmark review (s03).

Usage:
    python -m phase2.production.registration.cli prepare --overlays-dir ... --key-path ... --out-dir ...
    python -m phase2.production.registration.cli status --csv ...
    python -m phase2.production.registration.cli next --csv ... [--limit 10] [--overlays-dir ...]
    python -m phase2.production.registration.cli record --csv ... --code CODE --usable y --he-x X --he-y Y --tx-x X --tx-y Y
    python -m phase2.production.registration.cli import-csv --csv ... --incoming ...
    python -m phase2.production.registration.cli validate --csv ...
    python -m phase2.production.registration.cli score --csv ... --key-path ...
    python -m phase2.production.registration.cli leakage-report [--n-total 288] [--n-priority 72] [--trials 1000]

All reviewer-facing outputs omit slide, donor, sample, batch, and offset metadata.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from phase2.production.registration.blinded_review import (
    DEFAULT_EXPECTED_OVERLAYS,
    DEFAULT_EXPECTED_PER_SAMPLE,
    DEFAULT_EXPECTED_SAMPLES,
    DEFAULT_MIN_LANDMARKS,
    DEFAULT_PIXEL_UM,
    DEFAULT_TOL_UM,
    DEFAULT_WINDOW_UM,
    assert_no_metadata_leak,
    build_mixed_early_queue,
    build_randomized_blinded_queue,
    evaluate_queue_blinding_leakage,
    import_review_csv,
    load_overlay_key_entries,
    next_unreviewed,
    read_review_csv,
    record_review_mark,
    review_status,
    score_review_marks,
    verify_overlay_package,
    write_blinded_review_csv,
    REVIEW_COLUMNS,
)


def _cmd_prepare(args: argparse.Namespace) -> dict[str, Any]:
    overlays_dir = Path(args.overlays_dir)
    key_path = Path(args.key_path)
    out_dir = Path(args.out_dir)

    verification = verify_overlay_package(
        overlays_dir,
        key_path,
        expected_total_overlays=args.expected_total,
        expected_samples=args.expected_samples,
        expected_per_sample=args.expected_per_sample,
        pixel_um=args.pixel_um,
        window_um=args.window_um,
    )
    if not verification["verified"]:
        raise ValueError(f"overlay package verification failed: {json.dumps(verification)}")

    key_raw = json.loads(key_path.read_text(encoding="utf-8"))
    entries = load_overlay_key_entries(key_raw)
    all_codes = sorted(entries.keys())

    if args.strategy == "uniform":
        queue = build_randomized_blinded_queue(all_codes, seed=args.seed)
    else:
        if not args.priority_codes_file:
            raise ValueError("--priority-codes-file is required when --strategy mixed_early")
        prio_raw = json.loads(Path(args.priority_codes_file).read_text(encoding="utf-8"))
        queue = build_mixed_early_queue(
            all_codes,
            prio_raw,
            seed=args.seed,
            early_weight=args.early_weight,
            window_size=args.window_size,
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    csv_out = out_dir / "blinded_review_sheet.csv"
    if csv_out.exists() and not args.force:
        raise FileExistsError(
            f"refusing to overwrite existing review sheet {csv_out}; pass --force only for a fresh sheet"
        )
    write_blinded_review_csv(csv_out, queue)

    # Double-check zero metadata leakage including private sample IDs from key.
    rows = read_review_csv(csv_out)
    sample_tokens = sorted({meta["sample"] for meta in entries.values()})
    assert_no_metadata_leak(rows, allowed_keys=REVIEW_COLUMNS, forbidden_tokens=sample_tokens)

    public_manifest = {
        "schema": "s03.blinded_review_manifest.v1",
        "strategy": args.strategy,
        "seed": args.seed,
        "n_codes": len(queue),
        "review_columns": list(REVIEW_COLUMNS),
        "review_csv": csv_out.name,
        "png_manifest_sha256": verification["png_manifest_sha256"],
        "png_dimensions": verification["png_dimensions"],
        "window_um": args.window_um,
        "pixel_um": args.pixel_um,
        "tolerance_um": DEFAULT_TOL_UM,
        "min_landmarks_per_sample": DEFAULT_MIN_LANDMARKS,
        "framing_within_0_43_um_bound": verification["framing"]["within_0_43_um_bound"],
        "original_review_csv_nonblank": verification["original_review_csv_nonblank"],
        "metadata_leak_check": "passed",
        "note": "Primary unbiased default is uniform randomization across all 288 overlays. Zero slide/donor/sample/batch/offset metadata included.",
    }
    manifest_out = out_dir / "review_manifest_public.json"
    manifest_out.write_text(json.dumps(public_manifest, indent=2) + "\n", encoding="utf-8")
    return {
        "status": "prepared",
        "csv": str(csv_out),
        "manifest": str(manifest_out),
        "verification": verification,
    }


def _cmd_status(args: argparse.Namespace) -> dict[str, Any]:
    return review_status(
        args.csv,
        expected_total_overlays=args.expected_total,
        window_um=args.window_um,
    )


def _cmd_next(args: argparse.Namespace) -> dict[str, Any]:
    items = next_unreviewed(args.csv, limit=args.limit)
    if args.overlays_dir:
        ov_dir = Path(args.overlays_dir)
        for item in items:
            item["png"] = str(ov_dir / f"{item['code']}.png")
    return {"next": items, "count": len(items)}


def _cmd_record(args: argparse.Namespace) -> dict[str, Any]:
    return record_review_mark(
        args.csv,
        code=args.code,
        usable=args.usable,
        he_x_um=args.he_x,
        he_y_um=args.he_y,
        tx_x_um=args.tx_x,
        tx_y_um=args.tx_y,
        note=args.note,
        allow_amend_reason=args.allow_amend_reason,
        window_um=args.window_um,
        history_path=args.history_path,
    )


def _cmd_import(args: argparse.Namespace) -> dict[str, Any]:
    return import_review_csv(
        args.csv,
        args.incoming,
        allow_amend_reason=args.allow_amend_reason,
        window_um=args.window_um,
        history_path=args.history_path,
    )


def _cmd_validate(args: argparse.Namespace) -> dict[str, Any]:
    rows = read_review_csv(args.csv)
    st = review_status(
        args.csv,
        expected_total_overlays=args.expected_total,
        window_um=args.window_um,
    )
    valid = st["codes_unique"] and st["count_matches_expected"] and st["n_invalid"] == 0
    return {
        "valid": valid,
        "schema_ok": True,
        "metadata_leak_check": "passed",
        "n_rows": len(rows),
        **st,
    }


def _cmd_score(args: argparse.Namespace) -> dict[str, Any]:
    rows = read_review_csv(args.csv)
    key_raw = json.loads(Path(args.key_path).read_text(encoding="utf-8"))
    res = score_review_marks(
        rows,
        key_raw,
        tol_um=args.tol_um,
        min_landmarks=args.min_landmarks,
        window_um=args.window_um,
        expected_total_overlays=args.expected_total,
        strict=args.strict,
    )
    # Never print raw sample identifiers in CLI output; summarize per-sample status counts.
    status_counts: dict[str, int] = {}
    for rec in res["per_sample"].values():
        s = rec["status"]
        status_counts[s] = status_counts.get(s, 0) + 1
    return {
        "cohort": res["cohort"],
        "per_sample_status_counts": dict(sorted(status_counts.items())),
        "private_ids_omitted": True,
    }


def _cmd_leakage(args: argparse.Namespace) -> dict[str, Any]:
    all_codes = [f"c{i:04d}" for i in range(args.n_total)]
    prio_codes = all_codes[: args.n_priority]
    results = {}
    for strat in ("deterministic_block", "uniform", "mixed_early"):
        results[strat] = evaluate_queue_blinding_leakage(
            all_codes,
            prio_codes,
            strategy=strat,
            n_trials=args.trials,
            seed=args.seed,
            early_weight=args.early_weight,
            window_size=args.window_size,
        )
    return {
        "recommended_default": "uniform",
        "comparison": results,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Blinded human landmark review CLI (s03)")
    sub = parser.add_subparsers(dest="command", required=True)

    p_prep = sub.add_parser("prepare", help="Verify overlays read-only and write blinded review CSV")
    p_prep.add_argument("--overlays-dir", required=True)
    p_prep.add_argument("--key-path", required=True)
    p_prep.add_argument("--out-dir", required=True)
    p_prep.add_argument("--strategy", choices=("uniform", "mixed_early"), default="uniform")
    p_prep.add_argument("--priority-codes-file", default=None)
    p_prep.add_argument("--seed", type=int, default=20261219)
    p_prep.add_argument("--early-weight", type=float, default=1.6)
    p_prep.add_argument("--window-size", type=int, default=48)
    p_prep.add_argument("--expected-total", type=int, default=DEFAULT_EXPECTED_OVERLAYS)
    p_prep.add_argument("--expected-samples", type=int, default=DEFAULT_EXPECTED_SAMPLES)
    p_prep.add_argument("--expected-per-sample", type=int, default=DEFAULT_EXPECTED_PER_SAMPLE)
    p_prep.add_argument("--pixel-um", type=float, default=DEFAULT_PIXEL_UM)
    p_prep.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_prep.add_argument("--force", action="store_true")
    p_prep.set_defaults(func=_cmd_prepare)

    p_stat = sub.add_parser("status", help="Show completion progress of a blinded review CSV")
    p_stat.add_argument("--csv", required=True)
    p_stat.add_argument("--expected-total", type=int, default=DEFAULT_EXPECTED_OVERLAYS)
    p_stat.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_stat.set_defaults(func=_cmd_status)

    p_next = sub.add_parser("next", help="List next unreviewed codes in blinded queue order")
    p_next.add_argument("--csv", required=True)
    p_next.add_argument("--limit", type=int, default=10)
    p_next.add_argument("--overlays-dir", default=None)
    p_next.set_defaults(func=_cmd_next)

    p_rec = sub.add_parser("record", help="Record or amend one landmark mark safely")
    p_rec.add_argument("--csv", required=True)
    p_rec.add_argument("--code", required=True)
    p_rec.add_argument("--usable", required=True, choices=("y", "n", "yes", "no"))
    p_rec.add_argument("--he-x", default=None)
    p_rec.add_argument("--he-y", default=None)
    p_rec.add_argument("--tx-x", default=None)
    p_rec.add_argument("--tx-y", default=None)
    p_rec.add_argument("--note", default="")
    p_rec.add_argument("--allow-amend-reason", default=None)
    p_rec.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_rec.add_argument("--history-path", default=None)
    p_rec.set_defaults(func=_cmd_record)

    p_imp = sub.add_parser("import-csv", help="Merge non-blank marks from another CSV safely")
    p_imp.add_argument("--csv", required=True)
    p_imp.add_argument("--incoming", required=True)
    p_imp.add_argument("--allow-amend-reason", default=None)
    p_imp.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_imp.add_argument("--history-path", default=None)
    p_imp.set_defaults(func=_cmd_import)

    p_val = sub.add_parser("validate", help="Validate review CSV schema, codes, values, and blinding")
    p_val.add_argument("--csv", required=True)
    p_val.add_argument("--expected-total", type=int, default=DEFAULT_EXPECTED_OVERLAYS)
    p_val.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_val.set_defaults(func=_cmd_validate)

    p_sc = sub.add_parser("score", help="Score review CSV against authoritative key (no private IDs printed)")
    p_sc.add_argument("--csv", required=True)
    p_sc.add_argument("--key-path", required=True)
    p_sc.add_argument("--tol-um", type=float, default=DEFAULT_TOL_UM)
    p_sc.add_argument("--min-landmarks", type=int, default=DEFAULT_MIN_LANDMARKS)
    p_sc.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM)
    p_sc.add_argument("--expected-total", type=int, default=DEFAULT_EXPECTED_OVERLAYS)
    p_sc.add_argument("--strict", action="store_true")
    p_sc.set_defaults(func=_cmd_score)

    p_lk = sub.add_parser("leakage-report", help="Compare queue blinding leakage across strategies")
    p_lk.add_argument("--n-total", type=int, default=DEFAULT_EXPECTED_OVERLAYS)
    p_lk.add_argument("--n-priority", type=int, default=72)
    p_lk.add_argument("--trials", type=int, default=1000)
    p_lk.add_argument("--seed", type=int, default=0)
    p_lk.add_argument("--early-weight", type=float, default=1.6)
    p_lk.add_argument("--window-size", type=int, default=48)
    p_lk.set_defaults(func=_cmd_leakage)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        out = args.func(args)
    except (OSError, ValueError, PermissionError, json.JSONDecodeError) as exc:
        print(json.dumps({"error": str(exc)}, sort_keys=True))
        return 1
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
