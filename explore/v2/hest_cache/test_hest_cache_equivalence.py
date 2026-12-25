"""Offline verification tests for Stream 2A cross-builder equivalence record.

Runs cleanly with 0 skips against hest_cache/equivalence_check.json,
hest_cache/run_summary.json, and hest_cache/EQUIVALENCE_CHECK.md.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def test_equivalence_record_covariate_tolerances():
    eq = json.loads((HERE / "equivalence_check.json").read_text(encoding="utf-8"))
    assert eq["section_checked"] == "NCBI521"
    assert eq["byte_equality_claimed"] is False
    assert eq["all_frozen_tolerances_passed"] is True

    cov = eq["covariates"]
    assert cov["tissue_fraction"]["orig_vs_fast"]["max_abs_diff"] <= 1e-4
    assert cov["tissue_fraction"]["passed"] is True

    assert cov["macenko_h_od"]["orig_vs_fast"]["max_abs_diff"] <= 1e-3
    assert cov["macenko_h_od"]["orig_vs_fast"]["pearson_r"] >= 0.9999
    assert cov["macenko_h_od"]["passed"] is True

    assert cov["rgb_mean"]["orig_vs_fast"]["max_abs_diff"] <= 1e-2
    assert cov["rgb_mean"]["orig_vs_fast"]["pearson_r"] >= 0.99999
    assert cov["rgb_mean"]["passed"] is True

    assert cov["laplacian_var"]["orig_vs_fast"]["max_abs_diff"] <= 0.05
    assert cov["laplacian_var"]["orig_vs_fast"]["pearson_r"] >= 0.99999
    assert cov["laplacian_var"]["passed"] is True

    assert cov["bright_bg_frac"]["orig_vs_fast"]["max_abs_diff"] <= 1e-4
    assert cov["bright_bg_frac"]["orig_vs_fast"]["pearson_r"] >= 0.99999
    assert cov["bright_bg_frac"]["passed"] is True


def test_identical_patch_four_encoder_gpu_equivalence():
    eq = json.loads((HERE / "equivalence_check.json").read_text(encoding="utf-8"))
    gpu = eq["identical_patch_encoder_check"]
    assert gpu["section"] == "NCBI521"
    assert gpu["n_patches"] == 464
    assert gpu["frozen_tolerances"] == {"min_cos_ge": 0.999, "max_rel_norm_err_le": 0.01}
    assert gpu["all_4_encoders_pass"] is True
    for group in ("orig_tf32_false_vs_fast_tf32_true", "orig_vs_stored_gcs", "fast_vs_stored_gcs"):
        assert set(gpu[group].keys()) == {"uni2h", "gigapath", "dinov2", "phikon"}
        for ename, stats in gpu[group].items():
            assert stats["min_cos"] >= 0.999, f"{group}/{ename} min_cos={stats['min_cos']}"
            assert stats["max_rel_norm_err"] <= 0.01, f"{group}/{ename} rel_norm={stats['max_rel_norm_err']}"
            assert stats["pass"] is True


def test_equivalence_record_schema_dims_fp16_and_finiteness():
    eq = json.loads((HERE / "equivalence_check.json").read_text(encoding="utf-8"))
    assert eq["schema_parity_all_6"] is True
    assert eq["encoder_dimensions_expected"] == {
        "uni2h": 1536,
        "gigapath": 1536,
        "dinov2": 768,
        "phikon": 768,
    }
    assert eq["encoder_dtype_expected"] == "float16"
    assert len(eq["sample_sections"]["orig"]) == 3
    assert len(eq["sample_sections"]["fast"]) == 3
    for grp in ("orig", "fast"):
        for sid, rec in eq["sample_sections"][grp].items():
            assert rec["all_finite"] is True, f"{grp}/{sid} non-finite features"
            assert all(rec["units_all_finite"].values()), f"{grp}/{sid} non-finite units"
            assert rec["exact_fp16"] is True, f"{grp}/{sid} not FP16"
            assert rec["exact_dims"] is True, f"{grp}/{sid} wrong dims"
            assert rec["is_integer_counts"] is True, f"{grp}/{sid} non-integer counts"


def test_tf32_and_389_count_consistency():
    eq = json.loads((HERE / "equivalence_check.json").read_text(encoding="utf-8"))
    summary = json.loads((HERE / "run_summary.json").read_text(encoding="utf-8"))
    assert eq["done_meta_summary"]["total_sections"] == 389
    assert (
        eq["done_meta_summary"]["orig_worker_sections"]
        + eq["done_meta_summary"]["fast_worker_sections"]
        == 389
    )
    assert summary["n_sections_done"] == 389
    assert summary["n_integer_counts_true"] == 389
    assert eq["tf32_verification"]["all_min_cos_gt_0_999"] is True
    assert (HERE / "EQUIVALENCE_CHECK.md").exists()
