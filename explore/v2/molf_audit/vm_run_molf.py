#!/usr/bin/env python3
"""Run MoLF (ICML 2026) zero-shot inference on Partition E external Xenium sections.

Supports:
  --mode inspect   : Inspect checkpoint keys/shapes and verify exact strict=True model loading.
  --mode smoke     : 1-section diagnostic smoke test (NB01 / NE04) testing CFG scales, Euler steps,
                     multi-seed averaging, cell ordering, and oncotree conditioning vs ground truth.
  --mode run       : Run all 39 external sections for Split 0, Split 1, matched oncotree + Unknown ablation,
                     saving predictions (N_spread, 1386) float16 and uploading to GCS.
"""
import argparse
import json
import os
import subprocess
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import torch
import yaml
from scipy import sparse

# Add cloned susuhu/MoLF repo to path
MOLF_REPO = Path("/ssd/MoLF")
if MOLF_REPO.exists():
    sys.path.insert(0, str(MOLF_REPO))

SECTIONS = [
    "NB01", "NB02", "NB03", "NB04", "NB05", "NB06",
    "NC05", "NC06", "NC07", "NC08",
    "ND01", "ND02", "ND03", "ND04", "ND05", "ND06", "ND07", "ND08",
    "NE01", "NE02", "NE03", "NE04", "NE05", "NE06", "NE07", "NE08",
    "NF01", "NF02", "NF03",
    "NG01", "NG03", "NG08",
    "NH01", "NH03", "NH04",
    "NI01", "NI02", "NI03", "NI04",
]

# Exact 29-class order from susuhu/MoLF data/Hest_Bench/hest_pathway_clean_split_{0,1}/oncotree_code_list.txt
ONCOTREE_CODES = [
    "PAAD", "CESC", "ACYC", "GBM", "Diseased_Unspecified", "CSCC",
    "Treated_Unspecified", "IDC", "HGSOC", "READ", "SKCM", "LUNG",
    "EPM", "SOC", "LYMPH_IDC", "BLCA", "CCRCC", "Unknown", "LNET",
    "ILC", "Cancer_Unspecified", "Healthy", "ALL", "PRCC", "PRAD",
    "COADREAD", "COAD", "LUSC", "HCC",
]

# Honest closest valid oncotree_code mapping for each Partition E section, verified against MoLF train_split_0
SECTION_ONCOTREE = {
    # GSE351850 breast atlas (Breast, Cancer) -> IDC (39/43 breast cancer slides in MoLF train)
    "NB01": "IDC", "NB02": "IDC", "NB03": "IDC", "NB04": "IDC", "NB05": "IDC", "NB06": "IDC",
    # GSE311609 lung and breast (Lung NSCLC, Cancer) -> LUNG (matches TENX118 Xenium Lung Cancer in MoLF train)
    "NC05": "LUNG", "NC06": "LUNG", "NC07": "LUNG", "NC08": "LUNG",
    # GSE349917 brain tumours (primary glioma + brain metastases + normal brain; from manifest note)
    "ND01": "IDC",                 # breast met in brain
    "ND02": "GBM",                 # GBM
    "ND03": "GBM",                 # Grade 3 glioma (closest glioma code)
    "ND04": "CCRCC",               # kidney met in brain
    "ND05": "LUNG",                # lung met in brain
    "ND06": "SKCM",                # melanoma met in brain
    "ND07": "Healthy",             # normal brain
    "ND08": "Cancer_Unspecified",  # thyroid met in brain (no THCA in 29 codes)
    # GSE312932 systemic sclerosis skin (Skin, Diseased non-cancer) -> Diseased_Unspecified (47/47 skin diseased in MoLF train)
    "NE01": "Diseased_Unspecified", "NE02": "Diseased_Unspecified", "NE03": "Diseased_Unspecified",
    "NE04": "Diseased_Unspecified", "NE05": "Diseased_Unspecified", "NE06": "Diseased_Unspecified",
    "NE07": "Diseased_Unspecified", "NE08": "Diseased_Unspecified",
    # GSE335962 bone marrow (Lymphoid, Healthy) -> Healthy
    "NF01": "Healthy", "NF02": "Healthy", "NF03": "Healthy",
    # GSE300147 head and neck (Head and neck, Cancer) -> Cancer_Unspecified (no HNSC in 29 codes)
    "NG01": "Cancer_Unspecified", "NG03": "Cancer_Unspecified", "NG08": "Cancer_Unspecified",
    # Zenodo 15789780 kidney (Kidney, Diseased non-cancer) -> Diseased_Unspecified (19/19 kidney diseased in MoLF train)
    "NH01": "Diseased_Unspecified", "NH03": "Diseased_Unspecified", "NH04": "Diseased_Unspecified",
    # Zenodo 17508360 diabetic skin (Skin, Diseased non-cancer) -> Diseased_Unspecified
    "NI01": "Diseased_Unspecified", "NI02": "Diseased_Unspecified",
    "NI03": "Diseased_Unspecified", "NI04": "Diseased_Unspecified",
}


def inspect_checkpoint(flow_ckpt_path, vae_ckpt_path):
    fc = torch.load(flow_ckpt_path, map_location="cpu", weights_only=False)
    vc = torch.load(vae_ckpt_path, map_location="cpu", weights_only=False)
    fstate = fc["model_state"] if isinstance(fc, dict) and "model_state" in fc else fc
    vstate = vc["model_state"] if isinstance(vc, dict) and "model_state" in vc else vc

    info = {
        "flow_top_keys": list(fc.keys()) if isinstance(fc, dict) else ["raw_state_dict"],
        "flow_epoch": fc.get("epoch") if isinstance(fc, dict) else None,
        "vae_epoch": vc.get("epoch") if isinstance(vc, dict) else None,
        "n_flow_tensors": len(fstate),
        "n_vae_tensors": len(vstate),
    }

    # Infer exact architecture dimensions from state_dict shapes
    gene_dim = fstate["gene_autoencoder.gene_input_proj.weight"].shape[1]
    vae_model_dim = fstate["gene_autoencoder.gene_input_proj.weight"].shape[0]
    vae_latent_dim = fstate["gene_autoencoder.latent_norm.weight"].shape[0]
    vae_layers = len({k.split(".")[2] for k in fstate if k.startswith("gene_autoencoder.transformer_encoder.layers.")})
    use_spatial = any(k.startswith("spatial_transformer.") for k in fstate)
    spatial_layers = len({k.split(".")[2] for k in fstate if k.startswith("spatial_transformer.layers.")})
    img_emb_dim = fstate["unconditional_embedding"].shape[-1]
    onco_dim = fstate["onco_embedder.weight"].shape[1] if "onco_embedder.weight" in fstate else 0
    use_moe = any(k.startswith("velocity_predictor.experts.") for k in fstate)
    num_experts = len({k.split(".")[2] for k in fstate if k.startswith("velocity_predictor.experts.")}) if use_moe else 0
    expert_dim = fstate["velocity_predictor.experts.0.input_proj.weight"].shape[0] if use_moe else 0
    expert_layers = len({k.split(".")[5] for k in fstate if k.startswith("velocity_predictor.experts.0.transformer.layers.")}) if use_moe else 0

    # Check if flow ckpt's gene_autoencoder weights match standalone vae ckpt
    vae_diffs = []
    for k, v in vstate.items():
        fk = f"gene_autoencoder.{k}"
        if fk in fstate:
            vae_diffs.append(float((fstate[fk].float() - v.float()).abs().max()))
    info.update({
        "gene_dim": int(gene_dim),
        "vae_model_dim": int(vae_model_dim),
        "vae_latent_dim": int(vae_latent_dim),
        "vae_layers": int(vae_layers),
        "use_spatial": bool(use_spatial),
        "spatial_layers": int(spatial_layers),
        "img_emb_dim": int(img_emb_dim),
        "onco_dim": int(onco_dim),
        "use_moe": bool(use_moe),
        "num_experts": int(num_experts),
        "expert_dim": int(expert_dim),
        "expert_layers": int(expert_layers),
        "vae_vs_flow_max_abs_diff": max(vae_diffs) if vae_diffs else None,
        "has_pos_pe": "spatial_pos_encoder.pe" in fstate,
        "pos_pe_max_len": int(fstate["spatial_pos_encoder.pe"].shape[0]) if "spatial_pos_encoder.pe" in fstate else None,
    })
    return info, fc, fstate


def build_molf_model(flow_ckpt_path, vae_ckpt_path, device):
    from flow_matching.path import AffineProbPath
    from flow_matching.path.scheduler import CondOTScheduler
    from models.flow_matching import LatentFlow_CFG

    info, fc, fstate = inspect_checkpoint(flow_ckpt_path, vae_ckpt_path)

    # Construct exact config from susuhu/MoLF defaults + checkpoint-verified shapes
    # (avoids invalid unquoted [YOUR_PATH_TO] placeholder in repo's template yml)
    cfg = {
        "model": "molf",
        "PFM_name": "univ2",
        "hidden_dim": 256,
        "dropout_rate": 0.1,
        "cross_attn_heads": 4,
        "gene_vae_pretrained_path": "",
        "loss_config": {
            "flow_loss_weight": 1.0,
            "gene_loss_weight": 1.0,
            "kl_loss_weight": 1e-6,
            "load_balancing_loss_weight": 1.0,
        },
        "gene_autoencoder": {
            "n_heads": 4,
            "n_layers": info["vae_layers"],
            "model_dim": info["vae_model_dim"],
            "latent_dim": info["vae_latent_dim"],
        },
        "spatial_encoding": {
            "use_spatial_encoding": info["use_spatial"],
            "spatial_transformer_heads": 12,
            "spatial_transformer_layers": info["spatial_layers"],
        },
        "onco_onehot_dim": info["onco_dim"],
        "mixture_of_expert": {
            "use_moe": info["use_moe"],
            "num_experts": info["num_experts"],
            "expert_dim": info["expert_dim"],
            "expert_heads": 4,
            "expert_layers": info["expert_layers"],
            "gating_hidden_dim": 128,
            "moe_dropout": 0.1,
            "top_k": 2,
        },
        "velocity_head": {"model_dim": 256, "n_head": 4},
        "CFG_params": {"CFG_dropout": 0.1},
    }

    flow_path = AffineProbPath(scheduler=CondOTScheduler())
    model = LatentFlow_CFG(
        config=cfg,
        gene_dim=info["gene_dim"],
        time_dim=1,
        img_emb_dim=info["img_emb_dim"],
        flow_path=flow_path,
    )
    missing, unexpected = model.load_state_dict(fstate, strict=True)
    assert not missing and not unexpected, f"State dict mismatch: missing={missing}, unexpected={unexpected}"
    model.to(device).eval()
    return model, info


def make_onco_onehot(code, device):
    idx = ONCOTREE_CODES.index(code)
    t = torch.zeros(1, 1, len(ONCOTREE_CODES), dtype=torch.float32, device=device)
    t[0, 0, idx] = 1.0
    return t


@torch.inference_mode()
def sample_molf(model, emb_np, onco_code, device, guidance_scale=2.0, num_steps=2, seeds=(2025,), method="euler"):
    """Run MoLF ODE sampling; averages across `seeds` if len(seeds) > 1."""
    emb = torch.from_numpy(emb_np.astype(np.float32)).unsqueeze(0).to(device)  # (1, P, 1536)
    onco = make_onco_onehot(onco_code, device)
    B, P, _ = emb.shape
    solver_config = {"method": method, "num_steps": num_steps}

    acc = None
    for seed in seeds:
        g = torch.Generator(device=device)
        g.manual_seed(int(seed))
        x_init = torch.randn((B, P, model.gene_latent_dim), generator=g, device=device, dtype=torch.float32)
        pred, _ = model.sample(
            emb=emb,
            onco_onehot=onco,
            mask=None,
            solver_config=solver_config,
            guidance_scale=float(guidance_scale),
            x_init_override=x_init,
        )
        arr = pred.squeeze(0).float().cpu().numpy()  # (P, 1386)
        acc = arr if acc is None else acc + arr
    return (acc / len(seeds)).astype(np.float32)


def pearson_cols(A, B):
    A = A - A.mean(0, keepdims=True)
    B = B - B.mean(0, keepdims=True)
    d = np.sqrt((A * A).sum(0) * (B * B).sum(0))
    return np.where(d > 1e-12, (A * B).sum(0) / np.maximum(d, 1e-12), 0.0)


def scale_expr(Y):
    return np.log1p(100.0 * Y / np.maximum(Y.sum(1, keepdims=True), 1.0)).astype(np.float32)


def smoke_test(args, device):
    with open(MOLF_REPO / "data/Hallmark/Hallmark_n_HVG50_genes.yaml") as f:
        molf_genes = yaml.safe_load(f)["genes"]
    molf_idx = {g: i for i, g in enumerate(molf_genes)}

    model, info = build_molf_model(
        "/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_0.pt",
        "/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_0.pth",
        device,
    )
    print("Checkpoint info:", json.dumps(info, indent=2), flush=True)

    results = {}
    for sid in args.sections:
        feats_all = np.load(Path(args.feat_dir) / f"{sid}.npy")
        cells = np.load(Path(args.meta_dir) / f"{sid}.cells.npz")
        keep = ~cells["dense"]
        emb = feats_all[keep]
        um = cells["um"][keep]
        genes = [str(g) for g in cells["genes"]]
        Y = sparse.load_npz(Path(args.meta_dir) / f"{sid}.counts.npz")[np.flatnonzero(keep)].toarray()
        y_norm = scale_expr(Y)
        y_log1p = np.log1p(Y.astype(np.float32))

        # Split-half reliability on far halves (exact ladder.py logic)
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        te = np.flatnonzero(um[:, ax] > cut + 100.0)
        rng = np.random.default_rng([zlib.crc32(sid.encode()), 9])
        B_cnt = rng.binomial(Y, 0.5)
        B_s, C_s = scale_expr(B_cnt), scale_expr(Y - B_cnt)
        rel = pearson_cols(B_s[te], C_s[te])

        shared = [(j, molf_idx[g], g) for j, g in enumerate(genes) if g in molf_idx]
        s_col = [x[0] for x in shared]
        m_col = [x[1] for x in shared]
        rel_s = rel[s_col]
        ok = rel_s >= 0.10
        print(f"\n=== SMOKE TEST {sid} (P={len(emb)}, shared={len(shared)}, rel>=0.10={ok.sum()}, onco={SECTION_ONCOTREE[sid]}) ===", flush=True)

        configs = [
            ("g2.0_n2_s1_matched", SECTION_ONCOTREE[sid], 2.0, 2, (2025,), "orig"),
            ("g1.0_n2_s1_matched", SECTION_ONCOTREE[sid], 1.0, 2, (2025,), "orig"),
            ("g3.0_n2_s1_matched", SECTION_ONCOTREE[sid], 3.0, 2, (2025,), "orig"),
            ("g2.0_n10_s1_matched", SECTION_ONCOTREE[sid], 2.0, 10, (2025,), "orig"),
            ("g2.0_n2_s5_matched", SECTION_ONCOTREE[sid], 2.0, 2, (2025, 2026, 2027, 2028, 2029), "orig"),
            ("g2.0_n2_s1_unknown", "Unknown", 2.0, 2, (2025,), "orig"),
            ("g2.0_n2_s1_spatial_sort", SECTION_ONCOTREE[sid], 2.0, 2, (2025,), "spatial"),
            ("g2.0_n2_s1_te_only", SECTION_ONCOTREE[sid], 2.0, 2, (2025,), "te_only"),
        ]
        sid_res = {}
        for label, onco, gscale, nsteps, seeds, order_mode in configs:
            t0 = time.time()
            if order_mode == "orig":
                pred = sample_molf(model, emb, onco, device, gscale, nsteps, seeds)
                pred_te = pred[te]
            elif order_mode == "spatial":
                ord_idx = np.lexsort((um[:, 1], um[:, 0]))
                inv_ord = np.argsort(ord_idx)
                pred = sample_molf(model, emb[ord_idx], onco, device, gscale, nsteps, seeds)[inv_ord]
                pred_te = pred[te]
            elif order_mode == "te_only":
                pred_te = sample_molf(model, emb[te], onco, device, gscale, nsteps, seeds)
            dt = time.time() - t0
            P_sub = pred_te[:, m_col]
            assert np.isfinite(P_sub).all(), f"{label}: non-finite preds!"
            r_half = 0.5 * (pearson_cols(P_sub, B_s[te][:, s_col]) + pearson_cols(P_sub, C_s[te][:, s_col]))
            r_corr = float((r_half[ok] / np.sqrt(rel_s[ok])).mean())
            r_raw = float(r_half[ok].mean())
            r_full_norm = float(pearson_cols(P_sub, y_norm[te][:, s_col])[ok].mean())
            r_full_log1p = float(pearson_cols(P_sub, y_log1p[te][:, s_col])[ok].mean())
            sid_res[label] = {
                "time_s": round(dt, 2),
                "pred_min": float(P_sub.min()),
                "pred_max": float(P_sub.max()),
                "pred_mean": float(P_sub.mean()),
                "pred_std": float(P_sub.std()),
                "r_raw_half": round(r_raw, 4),
                "r_corr": round(r_corr, 4),
                "r_full_norm": round(r_full_norm, 4),
                "r_full_log1p": round(r_full_log1p, 4),
            }
            print(f"  {label:24s} | {dt:4.1f}s | std={P_sub.std():.3f} | r_raw={r_raw:.4f} | r_corr={r_corr:.4f} | r_norm={r_full_norm:.4f} | r_log1p={r_full_log1p:.4f}", flush=True)
        results[sid] = sid_res

    out_path = Path("/ssd/molf_preds/smoke_test.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"checkpoint": info, "smoke": results}, indent=2))
    print(f"\nSaved smoke test to {out_path}", flush=True)


def run_all(args, device):
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    seeds = tuple(args.seeds)
    ckpt_meta = {}

    # Variants per split:
    #   matched        : g=2.0, 2-step Euler, 5-seed mean, matched oncotree (primary README default)
    #   matched_s1     : g=2.0, 2-step Euler, 1-seed (2025), matched oncotree (exact sampling.py default)
    #   matched_g3     : g=3.0, 2-step Euler, 5-seed mean, matched oncotree (trajectory script CFG scale)
    #   matched_spatial: g=2.0, 2-step Euler, 5-seed mean, spatially sorted cells, matched oncotree
    #   unknown        : g=2.0, 2-step Euler, 5-seed mean, Unknown oncotree (conditioning ablation)
    for split_id in ("0", "1"):
        flow_p = f"/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_{split_id}.pt"
        vae_p = f"/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_{split_id}.pth"
        model, info = build_molf_model(flow_p, vae_p, device)
        ckpt_meta[f"split_{split_id}"] = info
        print(f"=== Loaded MoLF split_{split_id} (epoch={info['flow_epoch']}, latent={info['vae_latent_dim']}) ===", flush=True)

        variant_specs = [
            ("matched", args.guidance_scale, "matched", "orig"),
            ("matched_g3", 3.0, "matched", "orig"),
            ("matched_spatial", args.guidance_scale, "matched", "spatial"),
            ("unknown", args.guidance_scale, "unknown", "orig"),
        ]
        for vname, gscale, cond_mode, order_mode in variant_specs:
            tag = f"split{split_id}_{vname}"
            sub_dir = out_dir / tag
            sub_dir.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            for idx, sid in enumerate(args.sections):
                dst = sub_dir / f"{sid}.npy"
                if dst.exists():
                    continue
                feats_all = np.load(Path(args.feat_dir) / f"{sid}.npy")
                cells = np.load(Path(args.meta_dir) / f"{sid}.cells.npz")
                keep = ~cells["dense"]
                emb = feats_all[keep]
                um = cells["um"][keep]
                onco = SECTION_ONCOTREE[sid] if cond_mode == "matched" else "Unknown"

                if order_mode == "spatial":
                    ord_idx = np.lexsort((um[:, 1], um[:, 0]))
                    inv_ord = np.argsort(ord_idx)
                    pred_avg = sample_molf(model, emb[ord_idx], onco, device, guidance_scale=gscale, num_steps=args.num_steps, seeds=seeds)[inv_ord]
                else:
                    pred_s1 = sample_molf(model, emb, onco, device, guidance_scale=gscale, num_steps=args.num_steps, seeds=(seeds[0],))
                    if len(seeds) > 1:
                        pred_rest = sample_molf(model, emb, onco, device, guidance_scale=gscale, num_steps=args.num_steps, seeds=seeds[1:])
                        pred_avg = (pred_s1 + pred_rest * (len(seeds) - 1)) / len(seeds)
                    else:
                        pred_avg = pred_s1
                    if vname == "matched":
                        s1_dir = out_dir / f"split{split_id}_matched_s1"
                        s1_dir.mkdir(parents=True, exist_ok=True)
                        np.save(s1_dir / f"{sid}.npy", pred_s1.astype(np.float16))

                assert np.isfinite(pred_avg).all() and pred_avg.shape == (len(emb), info["gene_dim"])
                np.save(sub_dir / f"{sid}.tmp.npy", pred_avg.astype(np.float16))
                os.replace(sub_dir / f"{sid}.tmp.npy", dst)
                if (idx + 1) % 10 == 0 or idx == len(args.sections) - 1:
                    print(f"  [{tag}] {idx+1}/{len(args.sections)} ({sid}, onco={onco}, P={len(emb)}) elapsed={time.time()-t0:.1f}s", flush=True)
        del model
        torch.cuda.empty_cache()

    (out_dir / "run_meta.json").write_text(json.dumps({
        "guidance_scale": args.guidance_scale,
        "num_steps": args.num_steps,
        "seeds": list(seeds),
        "sections": args.sections,
        "section_oncotree": SECTION_ONCOTREE,
        "checkpoints": ckpt_meta,
    }, indent=2))
    print("ALL MOLF INFERENCE COMPLETE!", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["inspect", "smoke", "run"], required=True)
    ap.add_argument("--sections", nargs="*", default=SECTIONS)
    ap.add_argument("--feat_dir", default="/ssd/uni2h_1536_ext")
    ap.add_argument("--meta_dir", default="/ssd/x_meta")
    ap.add_argument("--out_dir", default="/ssd/molf_preds")
    ap.add_argument("--guidance_scale", type=float, default=2.0)
    ap.add_argument("--num_steps", type=int, default=2)
    ap.add_argument("--seeds", type=int, nargs="+", default=[2025, 2026, 2027, 2028, 2029])
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}", flush=True)
    if args.mode == "inspect":
        for sp in ("0", "1"):
            info, _, _ = inspect_checkpoint(
                f"/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_{sp}.pt",
                f"/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_{sp}.pth",
            )
            print(f"=== split_{sp} ===", json.dumps(info, indent=2), flush=True)
    elif args.mode == "smoke":
        smoke_test(args, device)
    else:
        run_all(args, device)


if __name__ == "__main__":
    main()
