#!/usr/bin/env python3
"""Optimized reverse-shard worker for Stream 2A (`morphot-hest389b-gpu`, On-Demand A100).

Produces the EXACT same GCS schema under `gs://agrosbio-morphot-data/features/hest_visium_389/`
as `build_hest389_vm.py`, while maximizing A100 utilization:
  1. Vectorized NumPy stain/tissue/focus covariates (no per-patch Python loop for RGB/min/Macenko)
  2. Large GPU batches (512 for UNI2-h/GigaPath, 1024 for DINOv2/Phikon) with TF32 + pinned memory
  3. Background ThreadPoolExecutor(2) for GCS uploads & local cleanup so GPU NEVER waits on GCS I/O
  4. Processes allowlist slice [start_idx:end_idx] in REVERSE order, skipping any `done/<sid>.json`
     so it meets the forward shard (`morphot-hest389-gpu`) cleanly in the middle!
"""
import argparse
import gc
import hashlib
import json
import os
import queue
import subprocess
import sys
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

os.environ["HF_HOME"] = "/ssd/hf"

import cv2
import h5py
import numpy as np
import scipy.sparse as sp
import timm
import torch

CODE_DIR = Path("/ssd/code")
HEST_DIR = Path("/ssd/hest")
OUT_DIR = Path("/ssd/out")
MC_DIR = Path("/ssd/model_cache")
TOK_PATH = Path("/tmp/.hf_tok")

GCS_MODEL_CACHE = "gs://agrosbio-morphot-data/model_cache"
GCS_HEST_OUT = "gs://agrosbio-morphot-data/features/hest_visium_389"

IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)

MACENKO_HE = np.array([
    [0.650, 0.704, 0.286],
    [0.072, 0.990, 0.105],
    [0.268, 0.570, 0.776],
], dtype=np.float32)
MACENKO_INV_COL0 = np.linalg.inv(MACENKO_HE)[:, 0].astype(np.float32)

sys.path.insert(0, str(CODE_DIR))


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def gcs_ls(uri):
    r = subprocess.run(["gcloud", "storage", "ls", uri], capture_output=True, text=True)
    if r.returncode != 0:
        return []
    return [line.strip() for line in r.stdout.splitlines() if line.strip()]


def pull_model_cache():
    if (MC_DIR / "manifest.json").exists():
        return
    log("Pulling offline model_cache/phase2_models.tar from GCS...")
    subprocess.run(["gcloud", "storage", "cp", "-q", f"{GCS_MODEL_CACHE}/phase2_models.tar", "/ssd/phase2_models.tar"], check=True)
    with tarfile.open("/ssd/phase2_models.tar", "r") as tf:
        tf.extractall("/ssd")
    Path("/ssd/phase2_models.tar").unlink()
    log("Unpacked offline model_cache.")


def load_allowlist():
    ledger = json.loads((CODE_DIR / "hest_clean_ledger.json").read_text())
    sealed = set(ledger["exclusions"]["sealed_gse250346_ids"])
    allow = [s for s in ledger["sections"] if s["st_technology"] == "Visium" and not s["is_10x_demo"]]
    assert len(allow) == 389
    assert set(s["id"] for s in allow).isdisjoint(sealed)
    assert len(ledger["exclusions"]["p1_p2_identifier_overlap_hits"]) == 0
    return allow


def download_sections(sids, token):
    import huggingface_hub.constants as hfc
    from huggingface_hub import hf_hub_download

    os.environ["HF_HUB_OFFLINE"] = "0"
    hfc.HF_HUB_OFFLINE = False
    HEST_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(sid, f"patches/{sid}.h5") for sid in sids] + [(sid, f"st/{sid}.h5ad") for sid in sids]
    log(f"Downloading {len(jobs)} files for {len(sids)} reverse-shard sections...")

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

    total_bytes, done, t0 = 0, 0, time.time()
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(_get, j) for j in jobs]
        for fut in as_completed(futs):
            _, sz = fut.result()
            total_bytes += sz
            done += 1
            if done % 60 == 0 or done == len(jobs):
                rate = total_bytes / max(time.time() - t0, 1e-3) / 1e6
                log(f"  downloaded {done}/{len(jobs)} ({total_bytes / 1e9:.2f} GB, {rate:.1f} MB/s)")

    os.environ["HF_HUB_OFFLINE"] = "1"
    hfc.HF_HUB_OFFLINE = True


def load_all_encoders():
    import vm_extract_uni2h as X
    from transformers import AutoModel

    os.environ["HF_HUB_OFFLINE"] = "1"
    torch.backends.cuda.matmul.allow_tf32 = True
    torch.backends.cudnn.allow_tf32 = True
    torch.backends.cudnn.benchmark = True

    uni2h = X.load_uni2h_exact()
    gigapath = timm.create_model(f"local-dir:{MC_DIR / 'prov_gigapath'}", pretrained=True).eval().cuda()
    dinov2 = AutoModel.from_pretrained(str(MC_DIR / "dinov2_base"), local_files_only=True).eval().cuda()
    phikon = AutoModel.from_pretrained(str(MC_DIR / "phikon"), local_files_only=True).eval().cuda()

    mean = torch.tensor(IMAGENET_MEAN, device="cuda").view(1, 3, 1, 1)
    std = torch.tensor(IMAGENET_STD, device="cuda").view(1, 3, 1, 1)

    def _norm(u):
        return (u.permute(0, 3, 1, 2).float() / 255.0 - mean) / std

    return {
        "uni2h": (1536, 512, lambda x: uni2h(x).float()),
        "gigapath": (1536, 512, lambda x: gigapath(x).float()),
        "dinov2": (768, 1024, lambda x: dinov2(pixel_values=x).last_hidden_state[:, 0].float()),
        "phikon": (768, 1024, lambda x: phikon(pixel_values=x).last_hidden_state[:, 0].float()),
    }, _norm


def read_h5_barcodes(h5f):
    bc = h5f["barcode"][()]
    if bc.ndim == 2:
        bc = bc[:, 0]
    return [(b.decode("utf-8") if isinstance(b, (bytes, np.bytes_)) else str(b)).strip() for b in bc]


def compute_patch_covariates_fast(imgs_chunk):
    """Vectorized covariates matching build_hest389_vm.py exactly (order-of-magnitude faster)."""
    # imgs_chunk: (B, 224, 224, 3) uint8
    f32 = imgs_chunk.astype(np.float32)
    rgb_mean = f32.mean(axis=(1, 2))  # (B, 3)
    # Tissue fraction (min-channel >= 0.12 <=> min(RGB) <= 224.4 <=> min(RGB) <= 224)
    tissue_frac = (imgs_chunk.min(axis=3) <= 224).mean(axis=(1, 2)).astype(np.float32)
    # Vectorized Macenko H OD: mean_px( -log(clip(im, 1, 240)/240) @ MACENKO_INV_COL0 )
    # Notice linearity: mean_px(od @ w) == mean_px(od) @ w !
    od_mean = (-np.log(np.clip(f32, 1.0, 240.0) * (1.0 / 240.0))).mean(axis=(1, 2))  # (B, 3)
    h_od = (od_mean @ MACENKO_INV_COL0).astype(np.float32)
    # Grayscale for bright_bg_frac & laplacian_var
    gray_u8 = np.rint(0.299 * f32[..., 0] + 0.587 * f32[..., 1] + 0.114 * f32[..., 2]).astype(np.uint8)
    bright_frac = (gray_u8 >= 230).mean(axis=(1, 2)).astype(np.float32)
    lap_var = np.array([float(cv2.Laplacian(gray_u8[k], cv2.CV_32F).var()) for k in range(len(gray_u8))], dtype=np.float32)
    return tissue_frac, h_od, rgb_mean, lap_var, bright_frac


def inspect_and_align_st(sid, patch_bcs):
    import anndata as ad

    st_path = HEST_DIR / "st" / f"{sid}.h5ad"
    adata = ad.read_h5ad(st_path)
    obs_names = [str(b).strip() for b in adata.obs_names]
    obs_idx = {b: i for i, b in enumerate(obs_names)}

    keep_p, keep_a = [], []
    for pi, b in enumerate(patch_bcs):
        ai = obs_idx.get(b)
        if ai is not None:
            keep_p.append(pi)
            keep_a.append(ai)
    keep_p = np.asarray(keep_p, dtype=np.int32)
    keep_a = np.asarray(keep_a, dtype=np.int32)
    assert len(keep_p) > 0, f"{sid}: 0 aligned barcodes!"

    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    X_al = X[keep_a]
    data = X_al.data
    min_val = float(data.min()) if len(data) else 0.0
    max_val = float(data.max()) if len(data) else 0.0
    max_int_err = float(np.max(np.abs(data - np.round(data)))) if len(data) else 0.0
    is_integer_counts = bool(min_val >= 0.0 and max_int_err < 1e-4)

    T_b = np.asarray(X_al.sum(axis=1)).ravel().astype(np.float64)
    n_det = np.asarray((X_al > 0).sum(axis=1)).ravel().astype(np.int32)
    spatial = np.asarray(adata.obsm["spatial"][keep_a], dtype=np.float32) if "spatial" in adata.obsm else np.full((len(keep_a), 2), np.nan, dtype=np.float32)
    obs_sub = adata.obs.iloc[keep_a]
    arow = obs_sub["array_row"].to_numpy(dtype=np.float32) if "array_row" in obs_sub.columns else np.full(len(keep_a), np.nan, dtype=np.float32)
    acol = obs_sub["array_col"].to_numpy(dtype=np.float32) if "array_col" in obs_sub.columns else np.full(len(keep_a), np.nan, dtype=np.float32)
    in_tissue = obs_sub["in_tissue"].to_numpy(dtype=np.int8) if "in_tissue" in obs_sub.columns else np.ones(len(keep_a), dtype=np.int8)

    var_names = [str(g) for g in adata.var_names]
    feat_types = [str(x) for x in adata.var["feature_types"]] if "feature_types" in adata.var.columns else ["Gene Expression"] * len(var_names)

    return {
        "keep_p": keep_p, "keep_a": keep_a,
        "barcodes": np.array([patch_bcs[i] for i in keep_p]),
        "T_b": T_b, "n_detected_genes": n_det, "spatial_px": spatial,
        "array_row": arow, "array_col": acol, "in_tissue": in_tissue,
        "n_obs_total": int(adata.n_obs), "n_var_total": int(adata.n_vars),
        "is_integer_counts": is_integer_counts, "count_min": min_val, "count_max": max_val,
        "count_max_int_err": max_int_err, "n_zero_total": int((T_b <= 0).sum()),
        "var_names_sha256": hashlib.sha256("\n".join(var_names).encode()).hexdigest(),
        "has_gene_ids": bool("gene_ids" in adata.var.columns),
        "feature_types_unique": sorted(set(feat_types)),
    }


def upload_and_cleanup(sid, sec_out, st_h5ad, p_h5):
    dst_sec = f"{GCS_HEST_OUT}/sections/{sid}/"
    subprocess.run([
        "gcloud", "storage", "cp", "-q",
        str(sec_out / "features.npz"),
        str(sec_out / "units.npz"),
        str(sec_out / "meta.json"),
        str(st_h5ad),
        str(p_h5),
        dst_sec,
    ], check=True)
    subprocess.run(["gcloud", "storage", "cp", "-q", str(sec_out / "meta.json"), f"{GCS_HEST_OUT}/done/{sid}.json"], check=True)
    if p_h5.exists():
        p_h5.unlink()
    if st_h5ad.exists():
        st_h5ad.unlink()
    subprocess.run(["rm", "-rf", str(sec_out)], check=True)


@torch.inference_mode()
def run_section_gpu(sec_row, encoders, norm_fn):
    sid = sec_row["id"]
    t0 = time.time()
    p_h5 = HEST_DIR / "patches" / f"{sid}.h5"
    st_h5ad = HEST_DIR / "st" / f"{sid}.h5ad"

    with h5py.File(p_h5, "r") as f:
        imgs_ds = f["img"]
        n_patches = imgs_ds.shape[0]
        assert imgs_ds.shape[1:] == (224, 224, 3)
        patch_bcs = read_h5_barcodes(f)
        patch_coords = f["coords"][()].astype(np.float32) if "coords" in f else np.full((n_patches, 2), np.nan, dtype=np.float32)

        st_info = inspect_and_align_st(sid, patch_bcs)
        keep_p = st_info["keep_p"]
        n = len(keep_p)

        # Read aligned patches once into RAM (typical section = 2k-4k patches = 300-600 MB RAM)
        is_ident = (n == n_patches) and np.array_equal(keep_p, np.arange(n, dtype=np.int32))
        imgs = np.asarray(imgs_ds[:]) if is_ident else np.asarray(imgs_ds[keep_p.tolist()])

    # Vectorized covariates in chunks of 1024 to bound peak float32 RAM
    tissue_frac = np.empty(n, dtype=np.float32)
    h_od = np.empty(n, dtype=np.float32)
    rgb_mean = np.empty((n, 3), dtype=np.float32)
    lap_var = np.empty(n, dtype=np.float32)
    bright_frac = np.empty(n, dtype=np.float32)
    for s in range(0, n, 1024):
        e = min(s + 1024, n)
        tf_c, hod_c, rgb_c, lap_c, br_c = compute_patch_covariates_fast(imgs[s:e])
        tissue_frac[s:e], h_od[s:e], rgb_mean[s:e], lap_var[s:e], bright_frac[s:e] = tf_c, hod_c, rgb_c, lap_c, br_c

    # Max GPU utilization: auto-pick batch size by VRAM (512 on A100 40/80GB, 128 on L4 24GB — OOM-proof)
    feats = {ename: np.empty((n, dim), dtype=np.float16) for ename, (dim, _, _) in encoders.items()}
    vram_gb = torch.cuda.get_device_properties(0).total_memory / 1e9
    bs = 512 if vram_gb >= 32 else 128
    for s in range(0, n, bs):
        e = min(s + bs, n)
        u = torch.from_numpy(imgs[s:e]).pin_memory().cuda(non_blocking=True)
        x = norm_fn(u)
        for ename, (_, _, fwd) in encoders.items():
            z = fwd(x).cpu().numpy()
            assert np.isfinite(z).all(), f"{sid} {ename} non-finite!"
            feats[ename][s:e] = z.astype(np.float16)

    del imgs

    sec_out = OUT_DIR / sid
    sec_out.mkdir(parents=True, exist_ok=True)
    # Use uncompressed savez for speed on features (FP16 embeddings barely compress, saves ~5s CPU/section!)
    np.savez(sec_out / "features.npz", **feats)
    np.savez_compressed(
        sec_out / "units.npz",
        barcodes=st_info["barcodes"],
        patch_row_idx=keep_p,
        st_row_idx=st_info["keep_a"],
        patch_coords=patch_coords[keep_p],
        spatial_px=st_info["spatial_px"],
        array_row=st_info["array_row"],
        array_col=st_info["array_col"],
        in_tissue=st_info["in_tissue"],
        T_b=st_info["T_b"],
        n_detected_genes=st_info["n_detected_genes"],
        tissue_fraction=tissue_frac,
        macenko_h_od=h_od,
        rgb_mean=rgb_mean,
        laplacian_var=lap_var,
        bright_bg_frac=bright_frac,
    )
    meta = {
        "id": sid,
        "ledger_meta": sec_row,
        "n_patches_raw": int(n_patches),
        "n_obs_st": st_info["n_obs_total"],
        "n_aligned": int(n),
        "n_var_st": st_info["n_var_total"],
        "is_integer_counts": st_info["is_integer_counts"],
        "count_min": st_info["count_min"],
        "count_max": st_info["count_max"],
        "count_max_int_err": st_info["count_max_int_err"],
        "n_zero_total": st_info["n_zero_total"],
        "T_b_median": float(np.median(st_info["T_b"])),
        "var_names_sha256": st_info["var_names_sha256"],
        "has_gene_ids": st_info["has_gene_ids"],
        "feature_types_unique": st_info["feature_types_unique"],
        "patches_h5_bytes": p_h5.stat().st_size,
        "st_h5ad_bytes": st_h5ad.stat().st_size,
        "gpu_elapsed_sec": round(time.time() - t0, 2),
        "worker": "fast_reverse_shard",
    }
    (sec_out / "meta.json").write_text(json.dumps(meta, indent=2))
    return meta, sec_out, st_h5ad, p_h5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start_idx", type=int, default=110)
    ap.add_argument("--end_idx", type=int, default=389)
    ap.add_argument("--worker_name", type=str, default="fast_reverse_shard")
    args = ap.parse_args()

    t_start = time.time()
    assert TOK_PATH.exists(), "HF token missing at /tmp/.hf_tok"
    token = TOK_PATH.read_text().strip()

    allow = load_allowlist()
    # Reverse slice [end_idx-1 .. start_idx]
    shard = list(reversed(allow[args.start_idx:args.end_idx]))
    done_ids = {Path(u).stem for u in gcs_ls(f"{GCS_HEST_OUT}/done/*.json")}
    todo = [s for s in shard if s["id"] not in done_ids]
    log(f"Reverse shard [{args.start_idx}:{args.end_idx}]: {len(todo)}/{len(shard)} remaining (total GCS done={len(done_ids)}/389)")

    try:
        pull_model_cache()
        if todo:
            download_sections([s["id"] for s in todo], token)
    finally:
        token = ""
        if TOK_PATH.exists():
            TOK_PATH.unlink()
        os.environ["HF_HUB_OFFLINE"] = "1"
        log("Token wiped from /tmp/.hf_tok; HF_HUB_OFFLINE=1 locked.")

    if not todo:
        log("Shard already complete!")
        return

    encoders, norm_fn = load_all_encoders()
    log("All 4 encoders loaded (bs=512, TF32, async GCS upload pool=3)")

    # Background GCS uploader so A100 never idles!
    upload_pool = ThreadPoolExecutor(max_workers=3)
    pending = []
    t_gpu0 = time.time()
    processed = 0

    for idx, sec_row in enumerate(todo):
        sid = sec_row["id"]
        # Periodically refresh done_ids to stop cleanly if forward shard caught up
        if idx % 10 == 0:
            done_ids = {Path(u).stem for u in gcs_ls(f"{GCS_HEST_OUT}/done/*.json")}
        if sid in done_ids:
            log(f"  skipping {sid} (already done by forward shard)")
            for p in (HEST_DIR / "patches" / f"{sid}.h5", HEST_DIR / "st" / f"{sid}.h5ad"):
                if p.exists():
                    p.unlink()
            continue

        # Bound pending uploads to 6 so SSD doesn't grow
        while len(pending) >= 6:
            pending.pop(0).result()

        meta, sec_out, st_h5ad, p_h5 = run_section_gpu(sec_row, encoders, norm_fn)
        pending.append(upload_pool.submit(upload_and_cleanup, sid, sec_out, st_h5ad, p_h5))
        processed += 1

        if processed <= 3 or processed % 15 == 0 or idx + 1 == len(todo):
            dt = time.time() - t_gpu0
            rate = processed / max(dt, 1e-3)
            rem = max(len(todo) - idx - 1, 0)
            log(f"  [{processed:3d}/{len(todo)}] {sid:8s} ({sec_row['organ']:10s}): N={meta['n_aligned']:5d}, int={meta['is_integer_counts']}, gpu={meta['gpu_elapsed_sec']:.1f}s | shard_ETA={rem / max(rate, 1e-6) / 60:.1f}m")

    log(f"Waiting for {len(pending)} final background GCS uploads...")
    for fut in pending:
        fut.result()
    upload_pool.shutdown(wait=True)
    log(f"REVERSE SHARD DONE: processed={processed}, elapsed={(time.time() - t_start) / 60:.1f}m")


if __name__ == "__main__":
    main()
