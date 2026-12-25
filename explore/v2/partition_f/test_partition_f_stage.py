"""Verification tests for Phase 2 Stream 2C (Partition F staging & image-only QC gates).

Tests:
- Manifest SHA-256 schema, exact byte totals, and completeness for F1 & F2
- Hard seal rule: ZERO RNA count access (opaque files hashed only, never inspected)
- Exact primary/sensitivity donor & slide-component counts and sign-flip p-values
- Exact exclusions for F2 (GSM8348695 low-res, GSM9701483/GSM9701484 swapped HD, scRNA-seq)
- Zero overlap with HEST v1.1/v1.3, STImage-1K4M, P1, P2, and sealed GSE250346
- Unit verification of the hard-seal guard and 6x6/3x3 HD tile aggregation logic
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
EXPLORE_V2 = HERE.parent
sys.path.insert(0, str(HERE))

import stage_and_gate_f as sgf  # noqa: E402

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
F1_MANIFEST = HERE / "manifests" / "gse335979.json"
F2_MANIFEST = HERE / "manifests" / "gse268014.json"
GATES_RESULTS = HERE / "gates_f_results.json"
GATES_SUMMARY = HERE / "GATES_F_SUMMARY.md"


# ---------------------------------------------------------------------------
# Always-on seal, metadata, cohort-spec, overlap, and geometry unit tests
def test_hard_seal_guard_blocks_all_rna_files():
    blocked = [
        "GSM9824666_1013Y_A6_matrix.mtx.gz",
        "GSM9824666_1013Y_A6_barcodes.tsv.gz",
        "GSM9824666_1013Y_A6_features.tsv.gz",
        "filtered_feature_bc_matrix.h5",
        "raw_feature_bc_matrix.hdf5",
        "matrix.mtx",
    ]
    for fn in blocked:
        assert sgf.is_opaque_matrix_file(fn), f"Expected opaque: {fn}"
        with pytest.raises(RuntimeError, match="HARD SEAL VIOLATION"):
            sgf.assert_inspectable(fn)

    allowed = [
        "GSM9824666_AGHD10_big.tif.gz",
        "GSM8283905_2021.07.22_Visium4C_P5735_20X_HE.ome.tif.gz",
        "GSM9824666_1013Y_A6_tissue_hires_image.png.gz",
        "GSM9824666_1013Y_A6_tissue_lowres_image.png.gz",
        "GSM9824666_1013Y_A6_scalefactors_json.json.gz",
        "GSM9824666_1013Y_A6_tissue_positions.parquet.gz",
        "GSM8283897_P5909_tissue_positions_list.csv.gz",
        "GSE335979_series_matrix.txt.gz",
        "GSE335979_filelist.txt",
    ]
    for fn in allowed:
        assert not sgf.is_opaque_matrix_file(fn), f"Unexpectedly opaque: {fn}"
        sgf.assert_inspectable(fn)


def test_cohort_counts_and_sign_flip_power():
    f1 = sgf.F1_SAMPLES
    assert len(f1) == 16
    assert len({v["donor"] for v in f1.values()}) == 16
    assert len({v["slide"] for v in f1.values()}) == 8
    f1_prim = {k: v for k, v in f1.items() if v["tier"] == "primary"}
    f1_sens = {k: v for k, v in f1.items() if v["tier"] == "sensitivity"}
    assert len(f1_prim) == 10
    assert len({v["slide"] for v in f1_prim.values()}) == 6
    assert {v["slide"] for v in f1_prim.values()} == {"HD2", "HD3", "HD4", "HD6", "HD7", "HD8"}
    assert len(f1_sens) == 6
    assert math.isclose(sgf.sign_flip_min_p(6), 0.03125)
    assert math.isclose(sgf.sign_flip_min_p(8), 0.0078125)

    f2 = sgf.F2_SAMPLES
    assert len(f2) == 25
    assert len({v["donor"] for v in f2.values()}) == 25
    assert {v["slide"] for v in f2.values()} == {f"Visium{i}" for i in range(1, 9)}
    assert "GSM8348695" not in f2
    assert "GSM9701483" not in f2
    assert "GSM9701484" not in f2
    assert sum(1 for v in f2.values() if v["hpv"]) == 8
    assert sum(1 for v in f2.values() if not v["hpv"]) == 17


def test_hd_tile_aggregation_6x6_and_3x3():
    # Synthetic 12x12 lattice of 16 um bins at exact 0.4 um/px (40 px/bin)
    mpp = 0.4
    pitch_px = 16.0 / mpp  # 40.0 px
    rr, cc = np.meshgrid(np.arange(12), np.arange(12), indexing="ij")
    arow = rr.ravel().astype(float)
    acol = cc.ravel().astype(float)
    px = acol * pitch_px + 500.0
    py = arow * pitch_px + 500.0
    in_tissue = np.ones(len(arow), dtype=int)
    pos = {"barcode": np.array([f"b{i}" for i in range(len(arow))]), "in_tissue": in_tissue,
           "arow": arow, "acol": acol, "py": py, "px": px}
    mask = np.ones((400, 400), dtype=bool)
    t6 = sgf.hd_tiles_agg(pos, mask, mpp, tile_bins=6, bin_um=16.0)
    assert t6["tiles_total"] == 4
    assert t6["tiles_complete"] == 4
    assert t6["tiles_ge75pct_in_tissue"] == 4
    assert t6["tiles_ge75pct_and_patch_tissue_ge_0.95"] == 4
    assert t6["tiles_ge75pct_and_interior_eroded_56um"] == 4
    assert t6["patch_center_check"]["all_centers_match_within_2px"] is True
    assert t6["patch_center_check"]["max_center_err_px"] < 1e-6

    t3 = sgf.hd_tiles_agg(pos, mask, mpp, tile_bins=3, bin_um=16.0)
    assert t3["tiles_total"] == 16
    assert t3["tiles_complete"] == 16
    assert t3["tiles_ge75pct_and_patch_tissue_ge_0.95"] == 16


def test_zero_overlap_with_hest_p1_p2_and_sealed_gse250346():
    targets = ["GSE335979", "GSE268014", "PRJNA1480510", "PRJNA1114040", "42601456"]
    # Check P2 provenance
    prov = json.loads((EXPLORE_V2 / "visium_prospective" / "provenance.json").read_text(encoding="utf-8"))
    prov_txt = json.dumps(prov)
    for t in targets:
        assert t not in prov_txt, f"Overlap hit {t} in P2 provenance.json"
    # Check P1 / STPath overlap ledger (incl. sealed GSE250346 metadata)
    stpath = json.loads((EXPLORE_V2 / "phase1_ledger" / "stpath_overlap_ledger.json").read_text(encoding="utf-8"))
    stpath_txt = json.dumps(stpath)
    for t in targets:
        assert t not in stpath_txt, f"Overlap hit {t} in stpath_overlap_ledger.json"
    # Check HEST clean ledger
    hest = json.loads((EXPLORE_V2 / "phase1_ledger" / "hest_clean_ledger.json").read_text(encoding="utf-8"))
    hest_txt = json.dumps(hest)
    for t in targets:
        assert t not in hest_txt, f"Overlap hit {t} in hest_clean_ledger.json"
    # Ensure sealed GSE250346 accession is not in our staged cohorts
    for cfg in sgf.COHORTS.values():
        assert cfg["accession"] != "GSE250346"
        assert "GSE250346" not in json.dumps(cfg["samples"])


def test_geo_metadata_filelists_match_specs():
    f1_fl = sgf.parse_filelist(HERE / "geo_metadata" / "GSE335979_filelist.txt", set(sgf.F1_SAMPLES))
    assert sum(len(v) for v in f1_fl.values()) == 192
    f2_fl = sgf.parse_filelist(HERE / "geo_metadata" / "GSE268014_filelist.txt", set(sgf.F2_SAMPLES))
    assert sum(len(v) for v in f2_fl.values()) == 225


# ---------------------------------------------------------------------------
# Post-staging manifest and gate-result assertions
def test_manifests_exist_and_sha256_valid():
    assert F1_MANIFEST.exists(), f"Missing staged manifest: {F1_MANIFEST} (run VM staging first)"
    assert F2_MANIFEST.exists(), f"Missing staged manifest: {F2_MANIFEST} (run VM staging first)"

    for path, exp_acc, exp_prov, exp_sample_files in (
        (F1_MANIFEST, "GSE335979", "PROVEN_DISJOINT", 192),
        (F2_MANIFEST, "GSE268014", "NO_MATCHING_IDENTIFIER_FOUND", 225),
    ):
        m = json.loads(path.read_text(encoding="utf-8"))
        assert m["accession"] == exp_acc
        assert m["provenance_status"] == exp_prov
        assert m["zero_rna_count_access"] is True
        assert m["rna_count_files_opened"] == []
        assert m["h5_dataset_paths_accessed"] == []
        assert m["n_sample_files"] == exp_sample_files
        assert m["n_files_total"] == exp_sample_files + 2
        assert len(m["files"]) == m["n_files_total"]
        assert sum(f["size_bytes"] for f in m["files"]) == m["total_bytes"]
        for f in m["files"]:
            assert SHA256_RE.match(f["sha256"]), f"Bad SHA-256 for {f['filename']}"
            assert f["size_bytes"] > 0
            assert f["gcs_uri"].startswith("gs://agrosbio-morphot-data/staging_f/")
            if sgf.is_opaque_matrix_file(f["filename"]):
                assert f["opaque_rna_file"] is True


def test_gates_results_and_summary():
    assert GATES_RESULTS.exists(), f"Missing gate results: {GATES_RESULTS} (run VM staging first)"
    assert GATES_SUMMARY.exists(), f"Missing gate summary: {GATES_SUMMARY} (run VM staging first)"

    res = json.loads(GATES_RESULTS.read_text(encoding="utf-8"))
    assert res["zero_rna_count_access"] is True
    assert res["rna_count_files_opened"] == []
    assert res["h5_dataset_paths_accessed"] == []

    f1 = res["cohorts"]["F1"]
    assert f1["accession"] == "GSE335979"
    assert f1["provenance_status"] == "PROVEN_DISJOINT"
    assert f1["component_graph_all"]["n_donors"] == 16
    assert f1["component_graph_all"]["n_slides"] == 8
    assert f1["component_graph_primary"]["n_donors"] == 10
    assert f1["component_graph_primary"]["n_slides"] == 6
    assert f1["audit_log"]["rna_count_files_opened"] == []
    assert not (set(f1["audit_log"]["opaque_files_hashed_only"]) & set(f1["audit_log"]["inspected_files"]))

    f2 = res["cohorts"]["F2"]
    assert f2["accession"] == "GSE268014"
    assert f2["provenance_status"] == "NO_MATCHING_IDENTIFIER_FOUND"
    assert f2["component_graph_primary"]["n_donors"] == 25
    assert f2["component_graph_primary"]["n_slides"] == 8
    assert "GSM8348695" not in f2["sections"]
    assert "GSM9701483" not in f2["sections"]
    assert "GSM9701484" not in f2["sections"]
    assert f2["audit_log"]["rna_count_files_opened"] == []
    assert not (set(f2["audit_log"]["opaque_files_hashed_only"]) & set(f2["audit_log"]["inspected_files"]))
