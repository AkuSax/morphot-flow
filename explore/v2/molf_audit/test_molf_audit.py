#!/usr/bin/env python3
"""Unit and sanity tests for the MoLF (ICML 2026) zero-shot external-model audit.

Verifies:
  1. Pure-NumPy independent check of Pearson r, split-half noise-corrected r, MSE/R^2, and sign-flip p-values.
  2. Connected-component donor/glass-slide block grouping matches PROTOCOL_V2.md §3 (26 blocks, 8 studies).
  3. Zero sealed-study contamination (GSE250346 absent from all 39 sections & results).
  4. Exact oncotree mapping validity (every section maps to one of MoLF's 29 valid codes).
  5. Result file integrity (all 8 studies, 39 sections, 78 halves, finite metrics, ridge cross-check < 1e-5).
  6. Independent raw NumPy re-scoring of 2 sections (NB01, NE04) against results/per_section_details.json.
"""
import json
import sys
import zlib
from itertools import product
from pathlib import Path

import numpy as np
import yaml
from scipy import sparse

AUDIT_DIR = Path(__file__).resolve().parent
ROOT = AUDIT_DIR.parents[2]
sys.path.insert(0, str(AUDIT_DIR))
sys.path.insert(0, str(ROOT / "explore/vm"))

import eval_molf as EM  # noqa: E402
import vm_run_molf as VM  # noqa: E402


def test_math_primitives():
    rng = np.random.default_rng(42)
    A = rng.normal(size=(200, 11))
    B = 0.6 * A + rng.normal(scale=0.8, size=(200, 11))
    # Independent np.corrcoef check
    r_ref = np.array([np.corrcoef(A[:, j], B[:, j])[0, 1] for j in range(11)])
    r_got = EM.pearson_cols(A, B)
    assert np.abs(r_got - r_ref).max() < 1e-12, "Pearson mismatch"

    # MSE / R^2 check
    mr = EM.compute_mse_r2(A, B)
    # Z-scored MSE must equal 2*(1 - r)
    assert np.abs(mr["mse_z"] - 2.0 * (1.0 - r_ref)).max() < 1e-12
    assert np.abs(mr["r2_z"] - (2.0 * r_ref - 1.0)).max() < 1e-12
    # Non-negative affine R^2 must equal max(r, 0)^2
    assert np.abs(mr["r2_pos_affine"] - np.maximum(r_ref, 0.0) ** 2).max() < 1e-12
    # Negatively correlated vector must get r2_pos_affine == 0 (not r^2!)
    mr_neg = EM.compute_mse_r2(-B, B)
    assert (mr_neg["r2_pos_affine"] == 0.0).all()
    assert (mr_neg["mse_pos_affine"] == 1.0).all()

    # Sign-flip exact test vs brute-force itertools.product
    d = rng.normal(0.15, 0.2, size=8)
    p_one, p_two = EM.signflip_exact(d)
    p_one_ref = np.mean([np.dot(s, d) >= d.sum() - 1e-12 for s in product((1, -1), repeat=8)])
    p_two_ref = np.mean([abs(np.dot(s, d)) >= abs(d.sum()) - 1e-12 for s in product((1, -1), repeat=8)])
    assert abs(p_one - p_one_ref) < 1e-12
    assert abs(p_two - p_two_ref) < 1e-12
    print("PASS test_math_primitives")


def test_cc_blocks_and_mapping():
    sec_to_cc, study_blocks = EM.build_cc_blocks()
    assert len(sec_to_cc) == 39, f"Expected 39 sections, got {len(sec_to_cc)}"
    assert len(study_blocks) == 8, f"Expected 8 studies, got {len(study_blocks)}"
    total_blocks = sum(len(v) for v in study_blocks.values())
    assert total_blocks == 26, f"Expected 26 CC blocks, got {total_blocks}"
    # Verify PROTOCOL_V2.md §3 specific block counts
    assert len(study_blocks["Zenodo 17508360 diabetic skin"]) == 1
    assert len(study_blocks["Zenodo 15789780 kidney"]) == 1
    assert len(study_blocks["GSE312932 systemic sclerosis skin"]) == 2
    assert len(study_blocks["GSE311609 lung and breast"]) == 2

    # Sealed study check
    for st in study_blocks:
        assert "GSE250346" not in st and "distal-lung" not in st.lower()

    # Exact MoLF oncotree mapping check
    assert len(VM.ONCOTREE_CODES) == 29
    assert len(set(VM.ONCOTREE_CODES)) == 29
    assert set(VM.SECTION_ONCOTREE.keys()) == set(sec_to_cc.keys())
    for sid, code in VM.SECTION_ONCOTREE.items():
        assert code in VM.ONCOTREE_CODES, f"{sid} has invalid oncotree code {code}"
    print("PASS test_cc_blocks_and_mapping")


def test_results_integrity():
    res_path = AUDIT_DIR / "results.json"
    det_path = AUDIT_DIR / "per_section_details.json"
    if not res_path.exists():
        print("SKIP test_results_integrity (results.json not generated yet)")
        return
    res = json.loads(res_path.read_text())
    det = json.loads(det_path.read_text())
    assert len(res["protocol"]["studies"]) == 8
    assert len(det) == 78, f"Expected 78 halves (39 sections x 2), got {len(det)}"
    assert res["protocol"]["max_ridge_verify_diff"] < 1e-5

    # Check zero sealed studies and finite values across all headline arms
    for st in res["protocol"]["studies"]:
        assert "GSE250346" not in st
    for grp in ("cc_block", "hist_patient"):
        cc = res["summary"][grp]["arms"]
        for arm in ("molf_s0_matched", "molf_s1_matched", "molf_ens_matched", "molf_ens_unknown", "frozen_public", "lora_public", "frozen_within", "lora_within"):
            val = cc["r_corr"][arm]["mean"]
            assert np.isfinite(val) and -1.0 <= val <= 1.0, f"Bad r_corr for {grp}/{arm}: {val}"
        # Verify average_hierarchy manually on molf_ens_matched r_corr
        field = "cc_block" if grp == "cc_block" else "hist_patient"
        manual = {}
        for r in det:
            manual.setdefault(r["study"], {}).setdefault(r[field], {}).setdefault(r["id"], []).append(r["arms"]["molf_ens_matched"]["r_corr"])
        st_means = {st: np.mean([np.mean([np.mean(hs) for hs in secs.values()]) for secs in grps.values()]) for st, grps in manual.items()}
        got_mean = res["summary"][grp]["arms"]["r_corr"]["molf_ens_matched"]["mean"]
        assert abs(np.mean(list(st_means.values())) - got_mean) < 1e-12
    print("PASS test_results_integrity")


def test_independent_numpy_rescore():
    """Independently re-score NB01 and NE04 from raw predictions & counts using pure NumPy."""
    preds_dir = AUDIT_DIR / "_preds_cache/molf_preds"
    det_path = AUDIT_DIR / "per_section_details.json"
    genes_path = AUDIT_DIR / "molf_genes.yaml"
    if not (preds_dir.exists() and det_path.exists() and genes_path.exists()):
        print("SKIP test_independent_numpy_rescore (predictions not cached locally)")
        return
    molf_genes = yaml.safe_load(genes_path.read_text())["genes"]
    molf_idx = {g: i for i, g in enumerate(molf_genes)}
    det = {(r["id"], r["half"]): r for r in json.loads(det_path.read_text())}
    new_dir = ROOT / "local/explore/new/x"
    o_new, _, _ = EM.load_archived_baselines(["NB01", "NE04"])

    for sid in ("NB01", "NE04"):
        cells = np.load(new_dir / f"{sid}.cells.npz")
        keep = ~cells["dense"]
        um = cells["um"][keep]
        genes = [str(g) for g in cells["genes"]]
        col = {g: j for j, g in enumerate(genes)}
        Y = sparse.load_npz(new_dir / f"{sid}.counts.npz")[np.flatnonzero(keep)].toarray()
        B = np.random.default_rng([zlib.crc32(sid.encode()), 9]).binomial(Y, 0.5)
        scale = lambda M: np.log1p(100.0 * M / np.maximum(M.sum(1, keepdims=True), 1.0)).astype(np.float32)
        Bs, Cs = scale(B).astype(np.float64), scale(Y - B).astype(np.float64)

        p0 = np.load(preds_dir / "split0_matched" / f"{sid}.npy").astype(np.float64)
        p1 = np.load(preds_dir / "split1_matched" / f"{sid}.npy").astype(np.float64)
        pe = 0.5 * (p0 + p1)

        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        halves = [
            (np.flatnonzero(um[:, ax] < cut - 100.0), np.flatnonzero(um[:, ax] > cut + 100.0)),
            (np.flatnonzero(um[:, ax] > cut + 100.0), np.flatnonzero(um[:, ax] < cut - 100.0)),
        ]
        for h, (_, te) in enumerate(halves):
            base_genes = [str(g) for g in o_new[sid][f"{h}|genes"]]
            h2h_genes = [g for g in base_genes if g in molf_idx]
            rc_list, rr_list = [], []
            for g in h2h_genes:
                j, mj = col[g], molf_idx[g]
                rel = np.corrcoef(Bs[te, j], Cs[te, j])[0, 1]
                r_raw = 0.5 * (np.corrcoef(pe[te, mj], Bs[te, j])[0, 1] + np.corrcoef(pe[te, mj], Cs[te, j])[0, 1])
                rr_list.append(r_raw)
                rc_list.append(r_raw / np.sqrt(rel))
            stored = det[(sid, h)]["arms"]["molf_ens_matched"]
            assert abs(np.mean(rr_list) - stored["r_raw"]) < 1e-7, f"{sid} h{h} r_raw diff"
            assert abs(np.mean(rc_list) - stored["r_corr"]) < 1e-7, f"{sid} h{h} r_corr diff"
    print("PASS test_independent_numpy_rescore")


if __name__ == "__main__":
    test_math_primitives()
    test_cc_blocks_and_mapping()
    test_results_integrity()
    test_independent_numpy_rescore()
    print("ALL TESTS PASSED!")
