"""Verification tests for Phase 1 Stream 2 provenance & HEST-1k ledgers (0 skips allowed)."""
from __future__ import annotations

import csv
import json
import pathlib

import pytest

LEDGER_DIR = pathlib.Path(__file__).resolve().parent
STPATH_JSON = LEDGER_DIR / "stpath_overlap_ledger.json"
HEST_JSON = LEDGER_DIR / "hest_clean_ledger.json"
STPATH_MD = LEDGER_DIR / "STPATH_CLEARANCE.md"
HEST_MD = LEDGER_DIR / "HEST_LEDGER.md"
HEST_V110 = LEDGER_DIR.parent / "visium_prospective" / "ref" / "data_Hest_Bench_HEST_v1_1_0.csv"


@pytest.fixture(scope="module")
def stpath() -> dict:
    return json.loads(STPATH_JSON.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def hest() -> dict:
    return json.loads(HEST_JSON.read_text(encoding="utf-8"))


def test_all_deliverables_exist_and_nonempty() -> None:
    for p in [STPATH_JSON, HEST_JSON, STPATH_MD, HEST_MD]:
        assert p.exists(), f"Missing deliverable: {p}"
        assert p.stat().st_size > 1000, f"Deliverable suspiciously small: {p}"


def test_policy_metadata_only_and_no_sealed_access(stpath: dict, hest: dict) -> None:
    assert stpath["policy"]["metadata_only"] is True
    assert stpath["policy"]["weights_downloaded"] is False
    assert stpath["policy"]["sealed_gse250346_data_accessed"] is False
    assert stpath["policy"]["vms_started"] is False
    assert hest["pinned_version"] == "HEST_v1_1_0.csv"


def test_stpath_covers_all_11_p1_p2_studies(stpath: dict) -> None:
    ids = {s["study_id"] for s in stpath["studies"]}
    expected = {
        "GSE351850", "GSE311609", "GSE349917", "GSE312932", "GSE335962",
        "GSE300147", "Zenodo:15789780", "Zenodo:17508360",
        "GSE273378", "GSE359140", "Zenodo:24721402",
    }
    assert ids == expected
    valid_verdicts = {"PROVEN_DISJOINT", "NO_MATCHING_IDENTIFIER_FOUND", "UNRESOLVED_OR_EXCLUDED"}
    for s in stpath["studies"]:
        assert s["verdict"] in valid_verdicts
        assert s["checks"]["hest_v1_1_0"]["id_hits"] == []
        assert s["checks"]["hest_v1_3_0"]["id_hits"] == []
        assert s["checks"]["stimage_1k4m"]["id_hits"] == []
    # All 8 P1 studies must be PROVEN_DISJOINT
    p1 = [s for s in stpath["studies"] if s["cohort"] == "P1"]
    assert len(p1) == 8
    assert all(s["verdict"] == "PROVEN_DISJOINT" for s in p1)
    # GSE273378 and Zenodo:24721402 must NOT be overclaimed as PROVEN_DISJOINT
    by_id = {s["study_id"]: s for s in stpath["studies"]}
    assert by_id["GSE273378"]["verdict"] == "NO_MATCHING_IDENTIFIER_FOUND"
    assert by_id["Zenodo:24721402"]["verdict"] == "NO_MATCHING_IDENTIFIER_FOUND"
    assert by_id["GSE359140"]["verdict"] == "PROVEN_DISJOINT"


def test_stimage_has_zero_xenium_and_sealed_flagged(stpath: dict) -> None:
    si = stpath["stimage_1k4m_summary"]
    assert si["n_rows"] == 1149
    assert si["n_xenium_slides"] == 0
    assert len(si["all_visium_hd_slides"]) == 4
    assert max(int(y) for y in si["bib_years"].keys()) == 2024
    sealed = stpath["sealed_gse250346_metadata_only"]
    assert sealed["hest_v1_1_0_rows"] == 20
    assert sealed["hest_v1_3_0_rows"] == 20
    assert sealed["present_in_stimage_1k4m"] is False


def test_stpath_inference_contract_and_vocab(stpath: dict) -> None:
    c = stpath["stpath_inference_contract"]
    assert c["feature_dim"] == 1536
    assert c["gene_vocab"]["n_unique_ensembl"] == 38982
    assert c["gene_vocab"]["n_tokens_incl_pad_mask"] == 38984
    inter = c["gene_vocab"]["intersections"]
    assert inter["molf_1386"]["n_exact_hit"] == 1386
    assert inter["p1_external_core18"]["n_exact_hit"] == 18
    assert inter["p1_ext_intersect_molf"]["n_exact_hit"] == 1216
    assert inter["p2_gstar"]["L"]["n_exact_hit"] == 1355
    assert inter["p2_gstar"]["L"]["n_case_insensitive_hit"] == 1357
    assert inter["p2_gstar"]["B-V"]["n_exact_hit"] == 1362
    assert inter["p2_gstar"]["B-V"]["n_case_insensitive_hit"] == 1364


def test_hf_gating_statuses_recorded(stpath: dict) -> None:
    hf = stpath["hf_models_status"]
    assert hf["facebook/dinov2-base"]["gated"] is False
    assert hf["owkin/phikon"]["gated"] is False
    assert hf["MahmoodLab/UNI2-h"]["gated"] == "auto"
    assert hf["prov-gigapath/prov-gigapath"]["gated"] == "auto"
    assert hf["tlhuang/STPath"]["gated"] is False
    assert hf["ratschlab/DeepSpotM"]["gated"] == "manual"
    assert hf["kaiko-ai/midnight"]["gated"] is False


def test_hest_exclusions_exact_and_no_sealed_rows(hest: dict) -> None:
    ex = hest["exclusions"]
    assert ex["n_total_v1_1_0"] == 1229
    assert ex["n_non_human_excluded"] == 580
    assert ex["n_human_before_seal_excl"] == 649
    assert ex["n_sealed_gse250346_excluded"] == 20
    assert ex["n_clean_human"] == 629
    assert ex["n_total_v1_1_0"] == ex["n_non_human_excluded"] + ex["n_sealed_gse250346_excluded"] + ex["n_clean_human"]
    assert ex["p1_p2_identifier_overlap_hits"] == []

    # Independently confirm zero sealed GSE250346 IDs or mouse rows in clean ledger
    sealed_ids = set(ex["sealed_gse250346_ids"])
    assert len(sealed_ids) == 20
    clean_ids = {s["id"] for s in hest["sections"]}
    assert len(clean_ids) == 629
    assert clean_ids.isdisjoint(sealed_ids)

    with open(HEST_V110, encoding="utf-8-sig", newline="") as f:
        raw_by_id = {r["id"]: r for r in csv.DictReader(f)}
    for sid in clean_ids:
        r = raw_by_id[sid]
        assert r["species"].strip() == "Homo sapiens"
        assert "GSE250346" not in " ".join(r.values())


def test_hest_technology_and_demo_counts_add_up(hest: dict) -> None:
    bt = hest["by_st_technology"]
    assert sum(v["all"]["n_sections"] for v in bt.values()) == 629
    assert sum(v["non_demo_academic"]["n_sections"] for v in bt.values()) == 555
    assert sum(v["tenx_demo"]["n_sections"] for v in bt.values()) == 74
    assert bt["Visium"]["all"]["n_sections"] == 421
    assert bt["Visium"]["non_demo_academic"]["n_sections"] == 389
    assert bt["Visium"]["tenx_demo"]["n_sections"] == 32
    assert bt["Xenium"]["all"]["n_sections"] == 39
    assert bt["Xenium"]["non_demo_academic"]["n_sections"] == 3
    assert bt["Xenium"]["tenx_demo"]["n_sections"] == 36
    assert bt["Spatial Transcriptomics"]["all"]["n_sections"] == 163
    assert bt["Visium HD"]["all"]["n_sections"] == 6
    # Verify zero standard Visium slides added in v1.3.0
    assert hest["hest_v1_3_0_delta"]["n_clean_human_visium_v1_3_0"] == 421


def test_hest_learning_curves_consistency(hest: dict) -> None:
    lc = hest["visium_learning_curves"]
    for org in ["Breast", "Lung", "Colorectal", "Prostate", "Kidney", "Skin", "Brain", "Pan-Cancer (All Visium)"]:
        d = lc[org]
        w, wo = d["with_10x_demos"], d["without_10x_demos"]
        assert w["n_sections"] == wo["n_sections"] + d["n_10x_demo_sections"]
        assert wo["conservative_donor_lower_bound"] >= wo["n_explicit_labeled_donors"]
        assert w["conservative_donor_lower_bound"] >= wo["conservative_donor_lower_bound"]
    assert lc["Kidney"]["without_10x_demos"]["n_explicit_labeled_donors"] == 46
    assert lc["Breast"]["without_10x_demos"]["n_sections"] == 1
    assert lc["Pan-Cancer (All Visium)"]["without_10x_demos"]["n_sections"] == 389
    assert lc["Pan-Cancer (All Visium)"]["without_10x_demos"]["n_independent_studies"] == 32
