"""Mandatory 3-section end-to-end smoke test (Astra P0) before the full P1+P2 sweep.

Tests:
1. NB01 (P1 Xenium, Breast)
2. GSM8427428 (P2 Visium, Lung — verifies exact 1,357 genes with ORF-case fix!)
3. GSM10279704 (P2 Visium HD, Prostate — verifies exact 1,364 genes with ORF-case fix!)

Saves /ssd/work/smoke_test.json (and uploads to GCS).
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

from audit_config import P1_SECTION_ORGAN, P2_COHORT_TECH, P2_SECTION_ORGAN
from encoders import EncoderBundle
from metrics import rates_from_log1p, pearson
from patch_builders import build_p1_patches, build_p2_patches
from stpath_wrapper import STPathRunner


def main():
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"

    stpath_commit = Path("/ssd/stpath_commit.txt").read_text().strip()
    manifest = json.loads(Path("/ssd/model_cache_manifest.json").read_text())

    # 1. Load encoders
    t0 = time.perf_counter()
    enc = EncoderBundle("/ssd/model_cache", device="cuda").load_all()
    load_enc_s = round(time.perf_counter() - t0, 2)

    # 2. Load STPath
    t0 = time.perf_counter()
    stp = STPathRunner("/ssd/STPath", "/ssd/model_cache/stpath/stfm.pth", device="cuda", query_chunk=256)
    load_stp_s = round(time.perf_counter() - t0, 2)
    attn_chk = stp.verify_chunked_attention(n=320, seed=0)
    assert attn_chk["min_cos"] > 0.99999 and attn_chk["max_abs_diff"] < 1e-3, f"Chunked attention mismatch: {attn_chk}"

    # Verify STPath organ case-bug trap check ("Ovary" vs "ovary")
    ovary_upper_id = int(stp.tokenizer.organ_tokenizer.encode("Ovary", align_first=True))
    ovary_lower_id = int(stp.tokenizer.organ_tokenizer.encode("ovary", align_first=True))
    others_id = int(stp.tokenizer.organ_tokenizer.encode("Others", align_first=True))

    # Load P2 specs from repo copy or cached meta.json
    report = {
        "stpath_commit": stpath_commit,
        "torch_version": torch.__version__,
        "cuda_device": torch.cuda.get_device_name(0),
        "load_encoders_s": load_enc_s,
        "load_stpath_s": load_stp_s,
        "preproc_meta": enc.preproc_meta,
        "chunked_attention_check": attn_chk,
        "organ_case_bug_check": {
            "Ovary_upper_id": ovary_upper_id,
            "ovary_lower_id": ovary_lower_id,
            "Others_id": others_id,
            "confirms_upper_maps_to_others": bool(ovary_upper_id == others_id and ovary_lower_id != others_id),
        },
        "model_cache_manifest": manifest,
        "sections": {},
    }

    # --- Smoke 1: NB01 (P1 Xenium)
    print("=== SMOKE 1: NB01 (P1 Xenium) ===", flush=True)
    p_nb, pinfo_nb = build_p1_patches("NB01")
    tf32_chk = enc.verify_tf32(p_nb, n_chk=64)
    feats_nb, estats_nb = enc.extract_all(p_nb)
    spot_nb = np.load("/ssd/p1_cache/spots/NB01.npz")
    ridge_nb = np.load("/ssd/p1_cache/ridge/NB01.npz")
    genes_nb = [str(g) for g in ridge_nb["genes"]]
    X_nb = sparse.load_npz("/ssd/p1_cache/spots/NB01.counts.npz")
    sp_genes = [str(g) for g in spot_nb["genes"]]
    col_nb = [sp_genes.index(g) for g in genes_nb]
    C_nb = X_nb[:, col_nb].toarray().astype(np.float64)
    t_stp = time.perf_counter()
    st_nb = stp.predict_zero_context(
        spot_nb["he"], feats_nb["gigapath"],
        tech_type="Xenium", organ_type=P1_SECTION_ORGAN["NB01"], gene_symbols=genes_nb,
    )
    dt_nb = round(time.perf_counter() - t_stp, 2)
    r_nb = float(np.nanmean(pearson(st_nb["preds"], np.log1p(C_nb[:, st_nb["orig_indices"]]))))
    rates_nb = rates_from_log1p(st_nb["preds"], floor=1e-3)
    assert np.isfinite(rates_nb).all() and (rates_nb >= 1e-3).all()
    report["tf32_check_NB01"] = tf32_chk
    report["sections"]["NB01"] = {
        "patch_info": pinfo_nb,
        "encoder_stats": estats_nb,
        "stpath_seconds": dt_nb,
        "stpath_raw_r": r_nb,
        "gene_count_requested": len(genes_nb),
        "gene_count_mapped": len(st_nb["mapped_genes"]),
        "missing_genes": st_nb["missing_genes"],
        "n_ensembl_collisions": st_nb["n_ensembl_collisions"],
        "tech_type": st_nb["tech_type"], "tech_id": st_nb["tech_id"],
        "organ_type": st_nb["organ_type"], "organ_id": st_nb["organ_id"],
        "coords_min": st_nb["coords_min"], "coords_max": st_nb["coords_max"],
        "pred_stats": {k: st_nb[k] for k in ("pred_min", "pred_max", "pred_mean", "pred_std")},
        "rate_min": float(rates_nb.min()), "rate_max": float(rates_nb.max()),
        "query_chunk_used": st_nb["query_chunk_used"],
    }
    print("NB01 OK:", json.dumps({k: report["sections"]["NB01"][k] for k in ("stpath_raw_r", "gene_count_mapped", "missing_genes", "tech_id", "organ_id", "stpath_seconds")}), flush=True)

    # --- Smoke 2: GSM8427428 (P2 Visium L, must be EXACT 1,357 genes!)
    print("=== SMOKE 2: GSM8427428 (P2 Visium L) ===", flush=True)
    meta_l = json.loads(Path("/ssd/p2_cache/sections/GSM8427428/meta.json").read_text())
    p_l, pinfo_l = build_p2_patches(meta_l)
    feats_l, estats_l = enc.extract_all(p_l)
    u_l = np.load("/ssd/p2_cache/sections/GSM8427428/units.npz")
    genes_l = meta_l["genes"]
    assert len(genes_l) == 1357, f"Expected 1357 L genes, got {len(genes_l)}"
    coords_l = np.column_stack([u_l["px"], u_l["py"]])
    t_stp = time.perf_counter()
    st_l = stp.predict_zero_context(
        coords_l, feats_l["gigapath"],
        tech_type=P2_COHORT_TECH["L"], organ_type=P2_SECTION_ORGAN["GSM8427428"], gene_symbols=genes_l,
    )
    dt_l = round(time.perf_counter() - t_stp, 2)
    assert len(st_l["mapped_genes"]) == 1357, f"Expected 1357 mapped L genes, got {len(st_l['mapped_genes'])}, missing={st_l['missing_genes']}"
    assert st_l["n_ensembl_collisions"] == 0
    r_l = float(np.nanmean(pearson(st_l["preds"], np.log1p(u_l["C"]))))
    report["sections"]["GSM8427428"] = {
        "patch_info": pinfo_l,
        "encoder_stats": estats_l,
        "stpath_seconds": dt_l,
        "stpath_raw_r": r_l,
        "gene_count_requested": len(genes_l),
        "gene_count_mapped": len(st_l["mapped_genes"]),
        "missing_genes": st_l["missing_genes"],
        "n_ensembl_collisions": st_l["n_ensembl_collisions"],
        "orf_genes_present": [g for g in genes_l if "ORF" in g.upper()],
        "tech_type": st_l["tech_type"], "tech_id": st_l["tech_id"],
        "organ_type": st_l["organ_type"], "organ_id": st_l["organ_id"],
        "coords_min": st_l["coords_min"], "coords_max": st_l["coords_max"],
        "pred_stats": {k: st_l[k] for k in ("pred_min", "pred_max", "pred_mean", "pred_std")},
        "query_chunk_used": st_l["query_chunk_used"],
    }
    print("GSM8427428 OK:", json.dumps({k: report["sections"]["GSM8427428"][k] for k in ("stpath_raw_r", "gene_count_mapped", "missing_genes", "tech_id", "organ_id", "stpath_seconds")}), flush=True)

    # --- Smoke 3: GSM10279704 (P2 Visium HD Prostate, must be EXACT 1,364 genes!)
    print("=== SMOKE 3: GSM10279704 (P2 Visium HD B-HD Prostate) ===", flush=True)
    meta_hd = json.loads(Path("/ssd/p2_cache/sections/GSM10279704/meta.json").read_text())
    p_hd, pinfo_hd = build_p2_patches(meta_hd)
    feats_hd, estats_hd = enc.extract_all(p_hd)
    u_hd = np.load("/ssd/p2_cache/sections/GSM10279704/units.npz")
    genes_hd = meta_hd["genes"]
    assert len(genes_hd) == 1364, f"Expected 1364 B-HD genes, got {len(genes_hd)}"
    coords_hd = np.column_stack([u_hd["px"], u_hd["py"]])
    t_stp = time.perf_counter()
    st_hd = stp.predict_zero_context(
        coords_hd, feats_hd["gigapath"],
        tech_type=P2_COHORT_TECH["B-HD"], organ_type=P2_SECTION_ORGAN["GSM10279704"], gene_symbols=genes_hd,
    )
    dt_hd = round(time.perf_counter() - t_stp, 2)
    assert len(st_hd["mapped_genes"]) == 1364, f"Expected 1364 mapped B-HD genes, got {len(st_hd['mapped_genes'])}, missing={st_hd['missing_genes']}"
    assert st_hd["n_ensembl_collisions"] == 0
    r_hd = float(np.nanmean(pearson(st_hd["preds"], np.log1p(u_hd["C"]))))
    report["sections"]["GSM10279704"] = {
        "patch_info": pinfo_hd,
        "encoder_stats": estats_hd,
        "stpath_seconds": dt_hd,
        "stpath_raw_r": r_hd,
        "gene_count_requested": len(genes_hd),
        "gene_count_mapped": len(st_hd["mapped_genes"]),
        "missing_genes": st_hd["missing_genes"],
        "n_ensembl_collisions": st_hd["n_ensembl_collisions"],
        "orf_genes_present": [g for g in genes_hd if "ORF" in g.upper()],
        "tech_type": st_hd["tech_type"], "tech_id": st_hd["tech_id"],
        "organ_type": st_hd["organ_type"], "organ_id": st_hd["organ_id"],
        "coords_min": st_hd["coords_min"], "coords_max": st_hd["coords_max"],
        "pred_stats": {k: st_hd[k] for k in ("pred_min", "pred_max", "pred_mean", "pred_std")},
        "query_chunk_used": st_hd["query_chunk_used"],
    }
    print("GSM10279704 OK:", json.dumps({k: report["sections"]["GSM10279704"][k] for k in ("stpath_raw_r", "gene_count_mapped", "missing_genes", "tech_id", "organ_id", "stpath_seconds")}), flush=True)

    # Also save smoke outputs as checkpoints so the full sweep skips re-extracting them!
    for sid, feats, st, genes_req in (
        ("NB01", feats_nb, st_nb, genes_nb),
        ("GSM8427428", feats_l, st_l, genes_l),
        ("GSM10279704", feats_hd, st_hd, genes_hd),
    ):
        kind = "p1" if sid == "NB01" else "p2"
        od = Path(f"/ssd/work/{kind}/{sid}")
        od.mkdir(parents=True, exist_ok=True)
        for enc_name, arr in feats.items():
            np.save(od / f"{enc_name}.npy", arr.astype(np.float16))
        np.savez_compressed(
            od / "stpath.npz",
            preds=st["preds"].astype(np.float16),
            genes=np.array(st["mapped_genes"]),
            orig_indices=st["orig_indices"],
            tech_type=st["tech_type"], tech_id=st["tech_id"],
            organ_type=st["organ_type"], organ_id=st["organ_id"],
            coords_min=np.array(st["coords_min"]), coords_max=np.array(st["coords_max"]),
            n_requested=len(genes_req), n_collisions=st["n_ensembl_collisions"],
        )
        (od / "DONE").touch()

    out_path = Path("/ssd/work/smoke_test.json")
    out_path.write_text(json.dumps(report, indent=2))
    print("SMOKE_TEST_PASSED ->", out_path, flush=True)


if __name__ == "__main__":
    main()
