"""Metadata-only preflight and real-metadata/synthetic-outcome isolation dry run (s04)."""
from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.adapters.atlas_adapter import GSE136831AtlasAdapter
from phase2.production.adapters.b1_adapter import RealB1CohortAdapter, inventory_b1_artifacts
from phase2.production.isolation import SealedOutcomeBoundary
from phase2.production.runner.experiment_runner import run_integrated_synthetic_experiment
from phase2.production.schedule import GuardedCohortLoader, PersistentEvaluationController
from phase2.production.types import (
    AtlasReferenceData,
    ExperimentConfig,
    PairedCohortData,
    ROOT,
    canonical_json,
    load_reference_panels,
    sha256_json,
)

DEFAULT_PREFLIGHT_OUT = ROOT / "local" / "phase2" / "adapters-s04" / "preflight_report.json"


def run_metadata_only_preflight(
    repo_root: str | Path = ROOT,
    *,
    output_path: str | Path | None = DEFAULT_PREFLIGHT_OUT,
    verify_file_hashes: bool = True,
) -> dict[str, Any]:
    """Execute complete B1 + GSE136831 metadata-only preflight with zero real RNA loaded."""
    root = Path(repo_root)
    b1_adapter = RealB1CohortAdapter(
        root,
        protocol_rule="v2_retain_b19",
        allow_mock_features=False,
        allow_outcomes=False,
        feature_source="b1_verified_frozen_encoder",
    )
    b1_meta = b1_adapter.load_metadata_only(verify_file_hashes=verify_file_hashes)

    atlas_adapter = GSE136831AtlasAdapter(root, independence_status="unknown")
    atlas_meta = atlas_adapter.inspect_metadata(verify_file_hashes=verify_file_hashes)

    # Compute deterministic combined data manifest SHA-256 without any private IDs
    manifest_payload = {
        "b1_manifest_sha256": b1_meta["b1_manifest_sha256"],
        "atlas_manifest_sha256": atlas_meta["atlas_manifest_sha256"],
        "spatial_panel_sha256": b1_meta["spatial_panel_sha256"],
        "shared_336_sha256": atlas_meta["shared_336_sha256"],
        "primary_tiles_v2_retain_b19": b1_meta["primary_tiles_v2_retain_b19"],
        "primary_tiles_v1_exclude_b19": b1_meta["primary_tiles_v1_exclude_b19"],
    }
    data_manifest_sha256 = sha256_json(manifest_payload)

    report: dict[str, Any] = {
        "schema_version": "adapters.preflight.s04.v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "status": "pass_metadata_only",
        "execution_context": "metadata_only_preflight",
        "outcomes_loaded": False,
        "real_rna_fitted": False,
        "atlas_independence_status": atlas_meta["independence_status"],
        "biological_independence_proven": False,
        "data_manifest_sha256": data_manifest_sha256,
        "b1": b1_meta,
        "atlas": atlas_meta,
        "pre_outcome_gates": {
            "b1_metadata_verified": True,
            "atlas_metadata_verified": True,
            "human_registration_review_complete": False,
            "full_frozen_encoder_embeddings_ready": False,
            "user_protocol_approval_recorded": False,
            "explicit_outcome_unlock_authorized": False,
        },
        "real_run_ready": False,
    }

    if output_path is not None:
        out_p = Path(output_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(canonical_json(report) + "\n", encoding="utf-8")
        report["report_path"] = str(out_p)
    return report


def run_real_metadata_synthetic_outcome_dry_run(
    *,
    repo_root: str | Path = ROOT,
    output_dir: str | Path,
    protocol_rule: str = "v2_retain_b19",
    tiles_per_sample: int = 24,
    embed_dim: int = 16,
    seed: int = 20261220,
) -> dict[str, Any]:
    """Pair REAL coded B1 metadata structure with SYNTHETIC outcomes/embeddings and run isolated dry run."""
    root = Path(repo_root)
    inv = inventory_b1_artifacts(root, verify_file_hashes=False)
    panels = load_reference_panels(root)
    rng = np.random.default_rng(seed)

    # Use small deterministic subset of genes (32 including VPREB3) for fast dry run
    spatial_genes = list(panels.spatial_343[:31])
    if "VPREB3" not in spatial_genes:
        spatial_genes.append("VPREB3")
    atlas_genes = [g for g in spatial_genes if g in set(panels.shared_336)]
    if len(atlas_genes) < 20:
        raise ValueError("insufficient shared genes in dry-run gene subset")

    primary_samples = [
        s
        for s in inv["samples"]
        if s["is_primary"] and not (protocol_rule == "v1_exclude_b19" and s["code"] == "B19")
    ]

    row_ids: list[str] = []
    samples: list[str] = []
    donors: list[str] = []
    sources: list[str] = []
    slides: list[str] = []
    groups: list[str] = []
    coords: list[tuple[float, float]] = []
    dens_rows: list[np.ndarray] = []
    x_rows: list[np.ndarray] = []
    y_rows: list[np.ndarray] = []
    zero_retained: dict[str, tuple[str, ...]] = {}

    vpreb_idx = spatial_genes.index("VPREB3")
    latent_w = rng.normal(0.0, 0.5, size=(embed_dim, len(spatial_genes)))
    base_rate = rng.uniform(0.5, 1.5, size=(len(spatial_genes),))

    for s in primary_samples:
        code = str(s["code"])
        donor_code = str(s["donor_code"])
        grp = str(s["group"])
        slide = str(s["slide"])
        n_t = max(8, int(tiles_per_sample))
        if code == "B19":
            zero_retained[code] = ("VPREB3",)
        for t in range(n_t):
            x = rng.normal(0.0, 1.0, size=(embed_dim,)).astype(np.float32)
            rate = np.exp(np.clip(base_rate + x.astype(np.float64) @ latent_w * 0.4, -2.0, 3.5))
            counts = rng.poisson(rate * 3.0).astype(np.float32)
            if code == "B19":
                counts[vpreb_idx] = 0.0
            row_ids.append(f"{code}_dry_t{t:03d}")
            samples.append(code)
            donors.append(donor_code)
            sources.append("b1_real_meta_synthetic_outcome")
            slides.append(slide)
            groups.append(grp)
            coords.append((float((t % 6) * 54.4), float((t // 6) * 54.4)))
            dens_rows.append(np.array([float(x[:4].mean()), float(x[:4].std())], dtype=np.float32))
            x_rows.append(x)
            y_rows.append(counts)

    paired = PairedCohortData(
        row_id=np.asarray(row_ids, dtype=str),
        sample=np.asarray(samples, dtype=str),
        donor=np.asarray(donors, dtype=str),
        source=np.asarray(sources, dtype=str),
        slide=np.asarray(slides, dtype=str),
        disease_group=np.asarray(groups, dtype=str),
        genes=np.asarray(spatial_genes, dtype=str),
        X=np.vstack(x_rows),
        Y_counts=np.vstack(y_rows),
        tile_coords_um=np.asarray(coords, dtype=np.float64),
        low_level_density=np.vstack(dens_rows),
        zero_retained_genes=zero_retained,
    )

    # Synthetic atlas with unknown independence
    atl_ids: list[str] = []
    atl_donors: list[str] = []
    atl_groups: list[str] = []
    atl_lineages: list[str] = []
    atl_counts: list[np.ndarray] = []
    for d_idx in range(6):
        grp = "IPF" if d_idx < 3 else "Control"
        adon = f"syn_atl_d{d_idx:02d}"
        for c in range(40):
            atl_ids.append(f"{adon}_c{c:03d}")
            atl_donors.append(adon)
            atl_groups.append(grp)
            atl_lineages.append(("Myeloid", "Epithelial", "Stromal")[c % 3])
            atl_counts.append(rng.poisson(2.0, size=(len(atlas_genes),)).astype(np.float32))
    atlas = AtlasReferenceData(
        cell_id=np.asarray(atl_ids, dtype=str),
        donor=np.asarray(atl_donors, dtype=str),
        source=np.full(len(atl_ids), "syn_atlas_gse136831"),
        disease_group=np.asarray(atl_groups, dtype=str),
        lineage=np.asarray(atl_lineages, dtype=str),
        genes=np.asarray(atlas_genes, dtype=str),
        counts=np.vstack(atl_counts),
        independence_status="unknown",
    )

    strata = paired.donor_strata()
    ipf_donors = sorted(d for d, g in strata.items() if g == "IPF")
    ctrl_donors = sorted(d for d, g in strata.items() if g == "Control")
    sealed_pair = (ipf_donors[0], ctrl_donors[0])

    # Explicitly exercise SealedOutcomeBoundary + GuardedCohortLoader isolation first
    out_root = Path(output_dir)
    out_root.mkdir(parents=True, exist_ok=True)
    boundary = SealedOutcomeBoundary(
        paired,
        sealed_donors=sealed_pair,
        eval_donors=(ipf_donors[1], ctrl_donors[1]),
        source="b1_real_meta_synthetic_outcome",
    )
    sealed_blocked = False
    try:
        boundary.authorize_outcome_access(
            purpose="model_fitting",
            requested_donors=[sealed_pair[0]],
        )
    except PermissionError:
        sealed_blocked = True

    ctrl_probe = PersistentEvaluationController(
        out_root / "guard_probe_state",
        split_scheme="option_a",
        ipf_donors=ipf_donors,
        ctrl_donors=ctrl_donors,
    )
    ctrl_probe.select_and_seal_pair(sealed_pair[0], sealed_pair[1], user_approved=True)
    guard_loader = GuardedCohortLoader(paired, ctrl_probe)
    loader_blocked = False
    try:
        guard_loader.authorize_outcome_access(
            purpose="training",
            requested_donors=[sealed_pair[0]],
        )
    except Exception:
        loader_blocked = True

    cfg = ExperimentConfig(
        split_scheme="option_a",
        pairing_mode="cyclic",
        protocol_rule=protocol_rule,
        panel_mode="shared_336",
        budgets=(4, 8),
        draws_per_fold=1,
        draw_seed=seed,
        model_seed=17,
        atlas_mixture_seed=29,
        control_shuffle_seed=43,
        pca_rank=8,
        atlas_cells_per_mixture=20,
        atlas_mixtures_per_group=10,
        atlas_independence_status="unknown",
        sealed_donors=sealed_pair,
        methods=("training_mean", "frozen_embedding_ridge", "paired_pca", "atlas_pca"),
    )
    runner_summary = run_integrated_synthetic_experiment(
        paired=paired,
        atlas=atlas,
        config=cfg,
        output_dir=out_root / "runner_dry_run",
        run_sealed_final_check=False,
        max_folds=1,
        max_draws=1,
    )

    return {
        "status": "pass_dry_run",
        "execution_context": "real_metadata_synthetic_outcomes",
        "real_outcomes_loaded": False,
        "real_rna_fitted": False,
        "real_scientific_claim_eligible": False,
        "protocol_rule": protocol_rule,
        "n_primary_samples": len(primary_samples),
        "n_ipf_donors": len(ipf_donors),
        "n_ctrl_donors": len(ctrl_donors),
        "atlas_independence_status": atlas.independence_status,
        "sealed_boundary_blocked_training": sealed_blocked,
        "guarded_loader_blocked_training": loader_blocked,
        "runner_completed_runs": len(runner_summary.get("prediction_digests", {})),
        "b1_zero_retained_preserved": "B19" in zero_retained or protocol_rule == "v1_exclude_b19",
    }
