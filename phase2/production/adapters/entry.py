"""Production entry point CLI for B1 + GSE136831 adapters with default closed-outcome mode (s04).

Usage:
    python -m phase2.production.adapters.entry preflight
    python -m phase2.production.adapters.entry dry-run --output-dir local/phase2/adapters-s04/dry_run
    python -m phase2.production.adapters.entry run
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

from phase2.production.adapters.preflight import (
    DEFAULT_PREFLIGHT_OUT,
    run_metadata_only_preflight,
    run_real_metadata_synthetic_outcome_dry_run,
)
from phase2.production.types import ROOT


def evaluate_real_run_gates(
    *,
    human_registration_reviewed: bool = False,
    encoder_embeddings_ready: bool = False,
    user_protocol_approved: bool = False,
    allow_outcomes: bool = False,
) -> dict[str, Any]:
    """Evaluate all hard pre-outcome gates required before real B1 outcome modeling."""
    gates = {
        "human_registration_reviewed": bool(human_registration_reviewed),
        "encoder_embeddings_ready": bool(encoder_embeddings_ready),
        "user_protocol_approved": bool(user_protocol_approved),
        "explicit_allow_outcomes": bool(allow_outcomes),
    }
    missing = [k for k, ok in gates.items() if not ok]
    return {
        "ready": not missing,
        "gates": gates,
        "missing_gates": missing,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_pre = sub.add_parser("preflight", help="Run metadata-only B1 + GSE136831 preflight")
    p_pre.add_argument("--repo-root", default=str(ROOT))
    p_pre.add_argument("--output", default=str(DEFAULT_PREFLIGHT_OUT))
    p_pre.add_argument("--skip-hashes", action="store_true")

    p_dry = sub.add_parser("dry-run", help="Run real-metadata + synthetic-outcome isolated dry run")
    p_dry.add_argument("--repo-root", default=str(ROOT))
    p_dry.add_argument(
        "--output-dir",
        default=str(ROOT / "local" / "phase2" / "adapters-s04" / "dry_run"),
    )
    p_dry.add_argument("--protocol-rule", default="v2_retain_b19", choices=("v2_retain_b19", "v1_exclude_b19"))
    p_dry.add_argument("--tiles-per-sample", type=int, default=16)

    p_run = sub.add_parser("run", help="Attempt real B1 run (hard-blocked until all pre-outcome gates pass)")
    p_run.add_argument("--allow-outcomes", action="store_true", default=False)
    p_run.add_argument("--human-registration-reviewed", action="store_true", default=False)
    p_run.add_argument("--encoder-embeddings-ready", action="store_true", default=False)
    p_run.add_argument("--user-protocol-approved", action="store_true", default=False)

    args = parser.parse_args(argv)

    if args.command == "preflight":
        out_path = Path(args.output) if args.output else None
        report = run_metadata_only_preflight(
            args.repo_root,
            output_path=out_path,
            verify_file_hashes=not args.skip_hashes,
        )
        print(
            json.dumps(
                {
                    "status": report["status"],
                    "outcomes_loaded": report["outcomes_loaded"],
                    "real_rna_fitted": report["real_rna_fitted"],
                    "atlas_independence_status": report["atlas_independence_status"],
                    "data_manifest_sha256": report["data_manifest_sha256"],
                    "primary_samples": report["b1"]["n_primary_samples"],
                    "primary_tiles_v2_retain_b19": report["b1"]["primary_tiles_v2_retain_b19"],
                    "primary_tiles_v1_exclude_b19": report["b1"]["primary_tiles_v1_exclude_b19"],
                    "missing_v2_other_ild_codes": report["b1"]["missing_v2_other_ild_codes"],
                    "real_run_ready": report["real_run_ready"],
                    "report_path": report.get("report_path"),
                },
                sort_keys=True,
            )
        )
        return 0

    if args.command == "dry-run":
        result = run_real_metadata_synthetic_outcome_dry_run(
            repo_root=args.repo_root,
            output_dir=args.output_dir,
            protocol_rule=args.protocol_rule,
            tiles_per_sample=args.tiles_per_sample,
        )
        print(json.dumps(result, sort_keys=True))
        return 0

    if args.command == "run":
        gate_status = evaluate_real_run_gates(
            human_registration_reviewed=args.human_registration_reviewed,
            encoder_embeddings_ready=args.encoder_embeddings_ready,
            user_protocol_approved=args.user_protocol_approved,
            allow_outcomes=args.allow_outcomes,
        )
        payload = {
            "status": "blocked_pre_outcome_gates",
            "outcomes_loaded": False,
            "real_rna_fitted": False,
            **gate_status,
            "reason": (
                "Real B1 outcome modeling is hard-blocked in s04 until human registration review, "
                "verified frozen encoder embeddings, user protocol approval, and explicit unlock are completed."
            ),
        }
        print(json.dumps(payload, sort_keys=True), file=sys.stderr)
        return 2

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
