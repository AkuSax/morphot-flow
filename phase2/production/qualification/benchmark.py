"""Local protocol-equivalent timing benchmark and compute cost projection (Phase 2 s04)."""
from __future__ import annotations

import json
import os
from pathlib import Path
import platform
import time
from typing import Any

from phase2.production.controls import (
    COMPOSITION_SOURCE_VERIFIED,
    METHOD_IDS_S04,
    run_comparison_matrix,
)
from phase2.production.qualification.config import PROTOCOL_MLP_HYPERPARAMETERS
from phase2.production.qualification.fixtures import build_protocol_equivalent_synthetic_fixture
from phase2.production.types import ROOT

# Reference on-demand hourly rates (USD/hr, approximate us-central1 published pricing).
GCP_CPU_RATES_USD_PER_HR: dict[str, float] = {
    "c2-standard-16": 0.835,
    "n2-standard-16": 0.777,
    "g2-standard-16_l4_gpu": 1.132,
}


def project_full_protocol_runtimes(
    seconds_per_fold_draw: float,
    *,
    n_cpus: int,
    option_a_fold_draws: int = 30,  # 6 folds * 5 draws
    option_b_fold_draws: int = 35,  # 7 folds * 5 draws
    parallel_efficiency: float = 0.75,
) -> dict[str, Any]:
    """Project full Option A & Option B double-run wall-clock times and GCP costs."""
    if seconds_per_fold_draw <= 0.0:
        raise ValueError("seconds_per_fold_draw must be positive")
    eff_workers = max(1, int(n_cpus))
    eff_speedup = max(1.0, float(eff_workers) * float(parallel_efficiency))

    def _proj(fold_draws_single: int) -> dict[str, Any]:
        double_fd = fold_draws_single * 2
        seq_sec = seconds_per_fold_draw * double_fd
        par_sec = seq_sec / eff_speedup
        par_hr = par_sec / 3600.0
        return {
            "fold_draws_per_run": fold_draws_single,
            "fold_draws_two_runs": double_fd,
            "local_sequential_seconds": round(seq_sec, 2),
            "local_sequential_minutes": round(seq_sec / 60.0, 2),
            "local_parallel_seconds": round(par_sec, 2),
            "local_parallel_minutes": round(par_sec / 60.0, 2),
            "gcp_cost_estimates_usd": {
                machine: round(par_hr * rate, 4)
                for machine, rate in GCP_CPU_RATES_USD_PER_HR.items()
            },
        }

    return {
        "measured_seconds_per_fold_draw_both_budgets": round(seconds_per_fold_draw, 3),
        "n_cpus_assumed": eff_workers,
        "parallel_efficiency_assumed": float(parallel_efficiency),
        "gpu_acceleration_note": (
            "scikit-learn MLPRegressor (solver='lbfgs') is CPU-only; attaching a GPU "
            "(e.g., g2-standard-16 L4) does NOT accelerate sklearn MLP training and only "
            "adds hourly cost compared to CPU-only instances."
        ),
        "option_a_double_run": _proj(option_a_fold_draws),
        "option_b_double_run": _proj(option_b_fold_draws),
    }


def build_job_spec(
    *,
    data_manifest_sha256: str,
    gene_panel_sha256: str,
    projection: dict[str, Any],
) -> dict[str, Any]:
    """Generate a reproducible execution job specification for full qualification."""
    return {
        "schema": "s04.qualification_job_spec.v1",
        "execution_context": "synthetic",
        "real_scientific_claim_eligible": False,
        "methods": list(METHOD_IDS_S04),
        "n_methods": len(METHOD_IDS_S04),
        "pca_rank": 16,
        "atlas_cells_per_mixture": 100,
        "atlas_mixtures_per_group": 40,
        "budgets": [4, 8],
        "draws_per_fold": 5,
        "weighting_scheme": "equal_group_donor_sample_tile",
        "hyperparameters": dict(PROTOCOL_MLP_HYPERPARAMETERS),
        "data_manifest_sha256": data_manifest_sha256,
        "gene_panel_sha256": gene_panel_sha256,
        "recommended_compute": "local_cpu_parallel",
        "projection_summary": projection,
    }


def run_local_timing_benchmark(
    *,
    output_dir: str | Path | None = None,
    seed: int = 20261220,
) -> dict[str, Any]:
    """Benchmark 1 fold x 1 draw x budgets (4, 8) x all 13 methods on full 343/336 fixture."""
    fixture = build_protocol_equivalent_synthetic_fixture(seed=seed)
    paired = fixture.paired
    atlas = fixture.atlas

    train_4 = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
    train_8 = (
        "syn_ipf_d00",
        "syn_ipf_d01",
        "syn_ipf_d02",
        "syn_ipf_d03",
        "syn_ctrl_d00",
        "syn_ctrl_d01",
        "syn_ctrl_d02",
        "syn_ctrl_d03",
    )
    eval_donors = ("syn_ipf_d04", "syn_ctrl_d04")

    per_budget: dict[str, Any] = {}
    t_all_start = time.perf_counter()

    for budget, tr_donors in ((4, train_4), (8, train_8)):
        per_method_sec: dict[str, float] = {}
        t_budget_start = time.perf_counter()
        results = run_comparison_matrix(
            paired=paired,
            train_donors=tr_donors,
            eval_donors=eval_donors,
            atlas=atlas,
            target_genes=fixture.shared_336,
            methods=METHOD_IDS_S04,
            weighting_scheme="equal_group_donor_sample_tile",
            pca_rank=16,
            atlas_cells_per_mixture=100,
            atlas_mixtures_per_group=40,
            atlas_sampling_with_replacement=False,
            fixed_low_detection_genes=fixture.low_detection_54,
            model_seed=17,
            atlas_mixture_seed=29,
            control_shuffle_seed=43,
            hyperparameters=PROTOCOL_MLP_HYPERPARAMETERS,
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            composition_provenance={
                "estimator": "synthetic_image_only_v1",
                "is_synthetic": True,
                "uses_rna": False,
            },
            budget=budget,
            split_fold_draw_id=f"bench_fold00_b{budget}_d0",
        )
        budget_elapsed = time.perf_counter() - t_budget_start
        for mid, res in results.items():
            per_method_sec[mid] = 0.0 if res.status != "completed" else -1.0
        completed_count = sum(1 for r in results.values() if r.status == "completed")
        per_budget[str(budget)] = {
            "wall_seconds": round(budget_elapsed, 3),
            "completed_methods": completed_count,
            "total_methods": len(METHOD_IDS_S04),
            "effective_rank_paired_pca": results["paired_pca"].effective_rank,
            "effective_rank_atlas_pca": results["atlas_pca"].effective_rank,
            "pcc_paired_pca": results["paired_pca"].mean_pcc,
            "pcc_atlas_pca": results["atlas_pca"].mean_pcc,
            "pcc_shuffled_global": results["gene_shuffled_atlas_pca_global"].mean_pcc,
            "pcc_shuffled_abundance": results["gene_shuffled_atlas_pca_abundance_stratified"].mean_pcc,
            "pcc_lineage_stratified": results["lineage_stratified_atlas_pca"].mean_pcc,
            "per_method_status": {m: r.status for m, r in results.items()},
        }

    total_fd_sec = time.perf_counter() - t_all_start
    n_cpus = os.cpu_count() or 1
    projection = project_full_protocol_runtimes(total_fd_sec, n_cpus=n_cpus)
    job_spec = build_job_spec(
        data_manifest_sha256=fixture.data_manifest_sha256,
        gene_panel_sha256=fixture.manifest["shared_336_sha256"],
        projection=projection,
    )

    report = {
        "schema": "s04.timing_benchmark.v1",
        "is_synthetic": True,
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpu_count": n_cpus,
        "fixture_manifest": fixture.manifest,
        "per_budget": per_budget,
        "total_fold_draw_seconds": round(total_fd_sec, 3),
        "projection": projection,
    }

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        (out_path / "timing_benchmark.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        (out_path / "job_spec.json").write_text(
            json.dumps(job_spec, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    return report


def main() -> None:
    out_dir = ROOT / "local" / "phase2" / "qualification-s04"
    report = run_local_timing_benchmark(output_dir=out_dir)
    print(json.dumps(report["projection"], indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
