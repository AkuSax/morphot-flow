#!/usr/bin/env python3
"""Build pre-freeze §7 single-checkpoint MoLF trust gates on HEST-1k holdouts + record weight hashes.

Runs on ephemeral GPU VM `morphot-p2hest-gpu`.
- Uses ONLY HEST-1k MoLF test sections:
    Split 0 (23 sections) -> checkpoint 0 (A3-0)
    Split 1 (28 sections) -> checkpoint 1 (A3-1)
- ZERO prospective cohort files are ever touched.
- Reads HF token from /dev/shm/hf_tok to download `patches/<ID>.h5` and `st/<ID>.h5ad` from
  `MahmoodLab/hest`, and IMMEDIATELY deletes /dev/shm/hf_tok before running inference.
- Extracts UNI2-h 1536-d features (exact `vm_extract_uni2h.load_uni2h_exact()`), runs MoLF
  (Euler 2 steps, CFG 2.0, 8 stochastic samples with deterministic `score_p2.seed_for`),
  computes per-map raw log1p Pearson r + (pred_mean, pred_prev, pred_sd) + study-level
  leave-group-out history, fits frozen `score_p2.Gate` models (G-i..G-iv' regressors + G-vi
  classifier for Z = 1[r >= 0.15]) for each checkpoint, and hashes MoLF, UNI2-h, and StarDist
  `2D_versatile_he` weights.
"""
import csv
import gc
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

os.environ["HF_HOME"] = "/ssd/hf"

import h5py
import joblib
import numpy as np
import pandas as pd
import scipy.sparse as sp
import sklearn
import timm
import torch
import yaml

CODE_DIR = Path("/ssd/code")
REF_DIR = Path("/ssd/ref")
HEST_DIR = Path("/ssd/hest")
OUT_DIR = Path("/ssd/out")
TOK_PATH = Path("/dev/shm/hf_tok")
LIMIT = 20900  # MoLF position table limit
N_DRAWS = 8
MOLF_COMMIT = "a59ed24c67f91d7dd1ac912b634f18a6152f2167"

sys.path.insert(0, str(CODE_DIR))
sys.path.insert(0, "/ssd/MoLF")

import score_p2 as S
import vm_run_molf as M


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_splits():
    meta = pd.read_csv(REF_DIR / "data_Hest_Bench_HEST_v1_1_0.csv").set_index("id")
    splits = {}
    for sp_id in (0, 1):
        df = pd.read_csv(REF_DIR / f"data_Hest_Bench_hest_pathway_clean_split_{sp_id}_test_split.csv")
        rows = []
        for _, r in df.iterrows():
            sid = str(r["sample_id"]).strip()
            m = meta.loc[sid]
            rows.append({
                "sample_id": sid,
                "oncotree": str(r["oncotree_code_filled"]).strip(),
                "dataset_title": str(m["dataset_title"]),
                "patient": str(m["patient"]),
                "st_technology": str(m["st_technology"]),
                "organ": str(m["organ"]),
            })
        splits[sp_id] = rows
    assert set(r["sample_id"] for r in splits[0]).isdisjoint(r["sample_id"] for r in splits[1])
    return splits


def download_hest_sections(sids):
    """Download patches/<sid>.h5 and st/<sid>.h5ad for all 51 test sections, then wipe token."""
    assert TOK_PATH.exists(), "HF token file missing at /dev/shm/hf_tok"
    token = TOK_PATH.read_text().strip()
    assert token.startswith("hf_") and len(token) > 20, "Invalid HF token format"

    import huggingface_hub.constants as hfc
    from huggingface_hub import hf_hub_download

    os.environ["HF_HUB_OFFLINE"] = "0"
    hfc.HF_HUB_OFFLINE = False
    HEST_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(sid, f"patches/{sid}.h5") for sid in sids] + [(sid, f"st/{sid}.h5ad") for sid in sids]
    log(f"Downloading {len(jobs)} files for {len(sids)} HEST sections...")

    def _get(item):
        sid, rel = item
        dst = HEST_DIR / rel
        if dst.exists() and dst.stat().st_size > 0:
            return rel, dst.stat().st_size
        p = hf_hub_download(
            repo_id="MahmoodLab/hest",
            repo_type="dataset",
            filename=rel,
            local_dir=str(HEST_DIR),
            token=token,
            local_files_only=False,
        )
        return rel, Path(p).stat().st_size

    total_bytes = 0
    done = 0
    try:
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(_get, j) for j in jobs]
            for fut in as_completed(futs):
                rel, sz = fut.result()
                total_bytes += sz
                done += 1
                if done % 20 == 0 or done == len(jobs):
                    log(f"  downloaded {done}/{len(jobs)} ({total_bytes / 1e9:.2f} GB)")
    finally:
        # Immediately erase token from memory/disk
        token = ""
        if TOK_PATH.exists():
            TOK_PATH.unlink()
        os.environ["HF_HUB_OFFLINE"] = "1"
        hfc.HF_HUB_OFFLINE = True
        log("Token wiped from /dev/shm/hf_tok; HF_HUB_OFFLINE=1 restored.")


def read_h5_barcodes(h5f):
    bc = h5f["barcode"][()]
    if bc.ndim == 2:
        bc = bc[:, 0]
    return [(b.decode("utf-8") if isinstance(b, (bytes, np.bytes_)) else str(b)).strip() for b in bc]


def extract_features_for_section(net, mean, std, sid):
    feat_path = HEST_DIR / f"feat_{sid}.npy"
    bc_path = HEST_DIR / f"bc_{sid}.json"
    if feat_path.exists() and bc_path.exists():
        return np.load(feat_path), json.loads(bc_path.read_text())

    p_h5 = HEST_DIR / "patches" / f"{sid}.h5"
    t0 = time.time()
    with h5py.File(p_h5, "r") as f:
        imgs = f["img"]
        n = imgs.shape[0]
        assert imgs.shape[1:] == (224, 224, 3), f"{sid} unexpected patch shape {imgs.shape}"
        bcs = read_h5_barcodes(f)
        # TF32 cosine check on up to 64 evenly spaced patches
        idx_chk = np.linspace(0, n - 1, min(64, n), dtype=int)
        u_chk = torch.from_numpy(np.array([imgs[i] for i in idx_chk])).cuda()
        fwd = lambda u: net((u.permute(0, 3, 1, 2).float() / 255.0 - mean) / std).float()
        torch.backends.cuda.matmul.allow_tf32 = False
        a = fwd(u_chk)
        torch.backends.cuda.matmul.allow_tf32 = True
        b = fwd(u_chk)
        min_cos = float(torch.nn.functional.cosine_similarity(a, b).min().item())
        assert min_cos > 0.9999, f"{sid} TF32 cosine too low: {min_cos}"

        Z = np.empty((n, 1536), dtype=np.float32)
        bs = 256
        for i in range(0, n, bs):
            chunk = imgs[i : i + bs]
            u = torch.from_numpy(np.asarray(chunk)).cuda(non_blocking=True)
            Z[i : i + len(chunk)] = fwd(u).cpu().numpy()

    assert np.isfinite(Z).all() and Z.std() > 0.01, f"{sid} bad features"
    np.save(feat_path, Z)
    bc_path.write_text(json.dumps(bcs))
    # Free disk space by removing large raw patch file once features are verified
    p_h5.unlink()
    log(f"  UNI2-h {sid}: N={n}, min_cos={min_cos:.6f}, {time.time() - t0:.1f}s")
    return Z, bcs


def load_h5ad_aligned(sid, patch_bcs, molf_genes):
    import anndata as ad

    adata = ad.read_h5ad(HEST_DIR / "st" / f"{sid}.h5ad")
    obs_idx = {str(b).strip(): i for i, b in enumerate(adata.obs_names)}
    keep_p, keep_a = [], []
    for pi, b in enumerate(patch_bcs):
        ai = obs_idx.get(b)
        if ai is not None:
            keep_p.append(pi)
            keep_a.append(ai)
    keep_p = np.asarray(keep_p, dtype=int)
    keep_a = np.asarray(keep_a, dtype=int)
    assert len(keep_p) >= 50, f"{sid}: too few aligned spots ({len(keep_p)}/{len(patch_bcs)})"

    # Match PROTOCOL §2.3 symbol canonicalization (upper, strip, drop duplicated symbols)
    raw_names = [str(g).strip().upper() for g in adata.var_names]
    counts = {}
    for g in raw_names:
        counts[g] = counts.get(g, 0) + 1
    unique_idx = {g: j for j, g in enumerate(raw_names) if counts[g] == 1}

    molf_upper = [g.strip().upper() for g in molf_genes]
    shared = [(j, unique_idx[g], molf_genes[j]) for j, g in enumerate(molf_upper) if g in unique_idx]
    m_cols = np.array([x[0] for x in shared], dtype=int)
    a_cols = np.array([x[1] for x in shared], dtype=int)
    gene_names = [x[2] for x in shared]

    X_sub = adata.X[keep_a][:, a_cols]
    if sp.issparse(X_sub):
        X_sub = X_sub.toarray()
    X_sub = np.asarray(X_sub, dtype=np.float32)
    # HEST st/*.h5ad stores raw counts; verify nonnegative and take log1p
    assert np.nanmin(X_sub) >= -1e-6, f"{sid}: negative counts {np.nanmin(X_sub)}"
    Y_raw = np.log1p(np.maximum(X_sub, 0.0))
    return keep_p, m_cols, gene_names, Y_raw


def run_molf_single_checkpoint(split_id, section_rows, molf_genes):
    device = torch.device("cuda")
    flow_p = f"/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_{split_id}.pt"
    vae_p = f"/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_{split_id}.pth"
    model, info = M.build_molf_model(flow_p, vae_p, device)
    log(f"Loaded MoLF split_{split_id} (epoch={info['flow_epoch']}, {len(section_rows)} test sections)")

    records = []
    sec_summaries = {}
    for row in section_rows:
        sid = row["sample_id"]
        onco = row["oncotree"]
        if onco not in M.ONCOTREE_CODES:
            log(f"  WARNING {sid}: oncotree {onco!r} not in MoLF codes -> Unknown")
            onco = "Unknown"
        t0 = time.time()
        Z = np.load(HEST_DIR / f"feat_{sid}.npy")
        bcs = json.loads((HEST_DIR / f"bc_{sid}.json").read_text())
        keep_p, m_cols, gene_names, Y_raw = load_h5ad_aligned(sid, bcs, molf_genes)
        Z_use = Z[keep_p]

        seeds = tuple(S.seed_for(sid, f"molf_s{split_id}_draw{k}") for k in range(N_DRAWS))
        parts = np.array_split(np.arange(len(Z_use)), -(-len(Z_use) // LIMIT))
        pred_parts = [M.sample_molf(model, Z_use[p], onco, device, 2.0, 2, seeds) for p in parts]
        P_all = np.concatenate(pred_parts, axis=0)
        assert np.isfinite(P_all).all() and P_all.shape == (len(Z_use), len(molf_genes))

        P_sub = P_all[:, m_cols].astype(np.float64)
        r_vec = S.pearson(P_sub, Y_raw)
        pred_mean = P_sub.mean(axis=0)
        pred_sd = P_sub.std(axis=0)
        pred_prev = (np.expm1(np.maximum(P_sub, 0.0)) >= 0.5).mean(axis=0)

        # G-ii validity check (PROTOCOL §7)
        gii_ok = bool(np.std(pred_mean) > 0.0 and np.mean(pred_mean) > 0.01)

        n_valid = int(np.isfinite(r_vec).sum())
        mean_r = float(np.nanmean(r_vec))
        sec_summaries[sid] = {
            "n_spots": int(len(Z_use)),
            "n_shared_genes": int(len(gene_names)),
            "n_valid_maps": n_valid,
            "mean_raw_r": mean_r,
            "frac_r_ge_015": float(np.nanmean(r_vec >= 0.15)),
            "oncotree_used": onco,
            "dataset_title": row["dataset_title"],
            "patient": row["patient"],
            "st_technology": row["st_technology"],
            "gii_valid": gii_ok,
            "mean_of_pred_means": float(np.mean(pred_mean)),
            "sd_of_pred_means": float(np.std(pred_mean)),
            "seeds": list(seeds),
        }
        log(f"  split_{split_id} {sid:8s} ({row['st_technology']:6s}, {onco:10s}): N={len(Z_use):5d}, G={len(gene_names):4d}, valid={n_valid:4d}, mean_r={mean_r:.4f}, {time.time() - t0:.1f}s")

        for j, g in enumerate(gene_names):
            records.append({
                "section": sid,
                "group": row["dataset_title"],
                "patient": row["patient"],
                "st_technology": row["st_technology"],
                "gene": g,
                "r": None if not np.isfinite(r_vec[j]) else float(r_vec[j]),
                "pred_mean": float(pred_mean[j]),
                "pred_prev": float(pred_prev[j]),
                "pred_sd": float(pred_sd[j]),
            })

    del model
    torch.cuda.empty_cache()
    gc.collect()
    return records, sec_summaries


def fit_checkpoint_gates(split_id, records):
    """Fit frozen single-checkpoint gates (PROTOCOL §7) using fold-clean study-level history."""
    recs_for_hist = [
        {"gene": r["gene"], "group": r["group"], "r": np.nan if r["r"] is None else float(r["r"])}
        for r in records
    ]
    hist_mean, hist_n = S.leave_group_out_history(recs_for_hist)

    F = {
        "hist_mean": hist_mean,
        "pred_mean": np.array([r["pred_mean"] for r in records], float),
        "pred_prev": np.array([r["pred_prev"] for r in records], float),
        "pred_sd": np.array([r["pred_sd"] for r in records], float),
    }
    y = np.array([np.nan if r["r"] is None else float(r["r"]) for r in records], float)

    # Global per-gene history table from ALL sections of this checkpoint's clean holdout
    # (used prospectively for unseen cohorts via score_p2.history_for_target)
    gene_hist = {}
    for r in records:
        if r["r"] is not None and np.isfinite(r["r"]):
            gene_hist.setdefault(r["gene"], []).append(float(r["r"]))
    gene_hist_summary = {
        g: {"mean_r": float(np.mean(v)), "sd_r": float(np.std(v)), "n_sections": int(len(v))}
        for g, v in sorted(gene_hist.items())
    }

    rungs_to_fit = ("G-i", "G-ii", "G-iii", "G-iv", "G-iv'")
    models = {}
    in_sample_auac = {}
    for rung in rungs_to_fit:
        g_reg = S.Gate(rung, task="reg", seed=0).fit(F, y)
        models[rung] = g_reg
        in_sample_auac[rung] = S.auac(g_reg.score(F), y)

    # G-vi probability classifier on G-iv' for Z = 1[r >= 0.15]
    g_clf = S.Gate("G-iv'", task="clf", seed=0).fit(F, y)
    models["G-vi_clf"] = g_clf

    # Also compute study-grouped leave-one-study-out CV diagnostics on HEST holdout (for transparency)
    groups = np.array([r["group"] for r in records])
    uniq_groups = sorted(set(groups))
    loso_auac = {rung: [] for rung in rungs_to_fit}
    for grp in uniq_groups:
        tr = groups != grp
        te = groups == grp
        if not np.isfinite(y[te]).any():
            continue
        # Inner fold-clean history for training and target history for held-out study
        tr_recs = [recs_for_hist[i] for i in np.flatnonzero(tr)]
        hm_tr, _ = S.leave_group_out_history(tr_recs)
        te_genes = [records[i]["gene"] for i in np.flatnonzero(te)]
        hm_te = S.history_for_target(tr_recs, te_genes)
        F_tr = {
            "hist_mean": hm_tr,
            "pred_mean": F["pred_mean"][tr],
            "pred_prev": F["pred_prev"][tr],
            "pred_sd": F["pred_sd"][tr],
        }
        F_te = {
            "hist_mean": hm_te,
            "pred_mean": F["pred_mean"][te],
            "pred_prev": F["pred_prev"][te],
            "pred_sd": F["pred_sd"][te],
        }
        for rung in rungs_to_fit:
            m = S.Gate(rung, task="reg", seed=0).fit(F_tr, y[tr])
            loso_auac[rung].append(S.auac(m.score(F_te), y[te]))

    diag = {
        "split": split_id,
        "n_records": int(len(records)),
        "n_valid_r": int(np.isfinite(y).sum()),
        "n_hist_defined": int(np.isfinite(hist_mean).sum()),
        "n_studies": int(len(uniq_groups)),
        "n_genes_in_history": int(len(gene_hist_summary)),
        "mean_r": float(np.nanmean(y)),
        "frac_z_ge_015": float(np.nanmean(y[np.isfinite(y)] >= 0.15)),
        "in_sample_auac": in_sample_auac,
        "loso_study_mean_auac": {k: float(np.nanmean(v)) for k, v in loso_auac.items()},
        "sklearn_version": sklearn.__version__,
        "numpy_version": np.__version__,
    }
    log(f"Split {split_id} gates fitted: LOSO AUAC = {json.dumps({k: round(v, 4) for k, v in diag['loso_study_mean_auac'].items()})}")
    return models, gene_hist_summary, diag


def fetch_stardist_weights_and_hash():
    """Download official StarDist 2D_versatile_he pretrained weights zip (from GitHub release) and hash files."""
    # StarDist 2D_versatile_he official URL from stardist/models/model2d.py
    url = "https://github.com/stardist/stardist-models/releases/download/v0.1/python_2D_versatile_he.zip"
    zpath = Path("/ssd/stardist_cache/python_2D_versatile_he.zip")
    zpath.parent.mkdir(parents=True, exist_ok=True)
    log(f"Downloading StarDist 2D_versatile_he from {url}...")
    urllib.request.urlretrieve(url, zpath)
    zip_sha = sha256_file(zpath)
    extract_dir = zpath.parent / "2D_versatile_he"
    extract_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zpath, "r") as zf:
        zf.extractall(extract_dir)
    member_hashes = {}
    thresholds = None
    for p in sorted(extract_dir.rglob("*")):
        if p.is_file():
            rel = str(p.relative_to(extract_dir)).replace("\\", "/")
            member_hashes[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
            if p.name == "thresholds.json":
                thresholds = json.loads(p.read_text())
    return {
        "model_name": "2D_versatile_he",
        "source_url": url,
        "zip_bytes": zpath.stat().st_size,
        "zip_sha256": zip_sha,
        "thresholds": thresholds,
        "files": member_hashes,
        "zip_path": str(zpath),
    }


def collect_weights_manifest(stardist_info):
    molf_files = {}
    for s in "01":
        for rel in (f"ckpt/latent_flow/latent_flow_split_{s}.pt", f"ckpt/latent_vae/latent_vae_split_{s}.pth"):
            p = Path("/ssd/molf_ckpt") / rel
            molf_files[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    uni_dir = Path("/ssd/hf/hub/models--MahmoodLab--UNI2-h")
    uni_files = {}
    for p in sorted(uni_dir.rglob("*")):
        if p.is_file() and not p.is_symlink() and p.stat().st_size > 10_000_000:
            rel = str(p.relative_to(uni_dir)).replace("\\", "/")
            uni_files[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    stardist_clean = {k: v for k, v in stardist_info.items() if k != "zip_path"}
    return {
        "molf_upstream_commit": MOLF_COMMIT,
        "molf_checkpoints": molf_files,
        "uni2h_weights": uni_files,
        "stardist_2D_versatile_he": stardist_clean,
        "versions": {
            "python": sys.version.split()[0],
            "torch": torch.__version__,
            "timm": timm.__version__,
            "numpy": np.__version__,
            "sklearn": sklearn.__version__,
            "joblib": joblib.__version__,
        },
        "seed_rule": 'int(sha256("P2-v1|" + section + "|" + purpose)[:8], 16)',
    }


def main():
    t_start = time.time()
    assert S.sanity_checks(), "score_p2 sanity_checks failed!"
    import ruamel.yaml  # noqa: F401  (required by pickled MoLF checkpoints)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Pre-flight check: verify MoLF checkpoint loads cleanly BEFORE spending GPU time on 51 sections
    _m_chk, _info_chk = M.build_molf_model(
        "/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_0.pt",
        "/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_0.pth",
        torch.device("cpu"),
    )
    del _m_chk
    gc.collect()
    log(f"Pre-flight MoLF load OK (epoch={_info_chk['flow_epoch']})")

    with open("/ssd/MoLF/data/Hallmark/Hallmark_n_HVG50_genes.yaml") as f:
        molf_genes = yaml.safe_load(f)["genes"]
    assert len(molf_genes) == 1386

    splits = load_splits()
    all_sids = [r["sample_id"] for r in splits[0]] + [r["sample_id"] for r in splits[1]]
    log(f"Loaded {len(splits[0])} Split-0 + {len(splits[1])} Split-1 = {len(all_sids)} HEST holdout sections")

    # 1. Download HEST files & wipe HF token immediately
    download_hest_sections(all_sids)

    # 2. Extract UNI2-h 1536-d features on GPU
    log("Loading UNI2-h (exact MoLF loader)...")
    import vm_extract_uni2h as X
    net = X.load_uni2h_exact()
    mean, std = (torch.tensor(v, device="cuda").view(1, 3, 1, 1) for v in (X.IMAGENET_MEAN, X.IMAGENET_STD))
    with torch.inference_mode():
        for sid in all_sids:
            extract_features_for_section(net, mean, std, sid)
    del net
    torch.cuda.empty_cache()
    gc.collect()

    # Cache extracted 112um HEST UNI2-h features (~1 GB) to GCS so they are reusable
    feat_files = [str(HEST_DIR / f"feat_{s}.npy") for s in all_sids] + [str(HEST_DIR / f"bc_{s}.json") for s in all_sids]
    subprocess.run(["gcloud", "storage", "cp"] + feat_files + ["gs://agrosbio-morphot-data/features/uni2h_1536_hest_test51/"], check=True)
    log("Cached 51 HEST UNI2-h features to gs://agrosbio-morphot-data/features/uni2h_1536_hest_test51/")

    # 3. Run single-checkpoint MoLF on each split's clean holdout & fit frozen gates
    all_tables = {"schema_version": 1, "molf_commit": MOLF_COMMIT, "n_draws": N_DRAWS, "splits": {}}
    diagnostics = {}
    for sp_id in (0, 1):
        records, sec_summaries = run_molf_single_checkpoint(sp_id, splits[sp_id], molf_genes)
        models, gene_hist, diag = fit_checkpoint_gates(sp_id, records)
        model_path = OUT_DIR / f"gate_models_split{sp_id}.joblib"
        joblib.dump(
            {
                "checkpoint": sp_id,
                "models": models,
                "rungs": S.RUNGS,
                "confirmatory_rungs": S.CONFIRMATORY_RUNGS,
                "sklearn_version": sklearn.__version__,
                "numpy_version": np.__version__,
            },
            model_path,
            compress=3,
        )
        diag["model_file_sha256"] = sha256_file(model_path)
        diagnostics[f"split_{sp_id}"] = diag
        all_tables["splits"][f"split_{sp_id}"] = {
            "sections": sec_summaries,
            "gene_history": gene_hist,
            "records": records,
        }

    # 4. Write compact gzipped HEST gate tables + summary + weight manifest
    tables_path = OUT_DIR / "hest_gate_tables.json.gz"
    with gzip.open(tables_path, "wt", encoding="utf-8") as f:
        json.dump(all_tables, f)

    summary_path = OUT_DIR / "hest_gates_summary.json"
    summary_path.write_text(json.dumps({
        "diagnostics": diagnostics,
        "split_0_sections": all_tables["splits"]["split_0"]["sections"],
        "split_1_sections": all_tables["splits"]["split_1"]["sections"],
        "elapsed_sec": round(time.time() - t_start, 1),
    }, indent=2))

    stardist_info = fetch_stardist_weights_and_hash()
    manifest = collect_weights_manifest(stardist_info)
    manifest["gate_artifacts"] = {
        fn: {"bytes": (OUT_DIR / fn).stat().st_size, "sha256": sha256_file(OUT_DIR / fn)}
        for fn in ("hest_gate_tables.json.gz", "hest_gates_summary.json", "gate_models_split0.joblib", "gate_models_split1.joblib")
    }
    (OUT_DIR / "model_weights_manifest.json").write_text(json.dumps(manifest, indent=2))
    # Copy StarDist zip into OUT_DIR so Priority 2 can pull the exact hashed zip from GCS
    subprocess.run(["cp", stardist_info["zip_path"], str(OUT_DIR / "python_2D_versatile_he.zip")], check=True)

    # 5. Upload compact outputs to GCS
    gcs_dst = "gs://agrosbio-morphot-data/experiments/visium_prospective/pre_freeze/hest_gates/"
    files_to_upload = [str(p) for p in sorted(OUT_DIR.iterdir()) if p.is_file()]
    subprocess.run(["gcloud", "storage", "cp"] + files_to_upload + [gcs_dst], check=True)
    log(f"ALL DONE in {time.time() - t_start:.1f}s -> {gcs_dst}")


if __name__ == "__main__":
    main()
