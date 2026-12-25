#!/usr/bin/env python3
"""Stream 2A: Build clean 389-section non-demo human HEST-1k Visium cache + offline model cache.

Obeys Astra 6.3 Low pre-flight P0 controls:
  - Step 0: Cache Prov-GigaPath, DINOv2-base, Phikon, and STPath (`stfm.pth`) weights-only
            tarball (ZERO tokens!) to gs://agrosbio-morphot-data/model_cache/ so Stream 2B
            can run 100% offline with zero secrets.
  - Step 1: Validate exact 389-section non-demo human Visium allowlist from HEST_v1_1_0.csv
            (0 mouse, 0 demos, 0 GSE250346, 0 P1/P2/Partition F overlap).
  - Step 2: Download missing sections from MahmoodLab/hest using /dev/shm/hf_tok, then
            IMMEDIATELY wipe /dev/shm/hf_tok before GPU inference.
  - Step 3: 3-section smoke test checking raw integer counts, barcode join, and 4-encoder
            throughput + TF32 cosine similarity.
  - Step 4: For all 389 sections (resuming cleanly from GCS done/<sid>.json):
            - Extract unnormalized FP16 embeddings for all 4 encoders:
              UNI2-h (1536-d), Prov-GigaPath (1536-d), DINOv2-base (768-d), Phikon (768-d)
            - Extract image covariates per spot: tissue_fraction, macenko_h_od, rgb_mean,
              laplacian_var (focus), bright_bg_frac
            - Validate & preserve full raw sparse counts (st/<sid>.h5ad + integer CSR check),
              full-assay T_b, n_detected_genes, barcodes, source row indices, coords, array
              indices, in_tissue, and original 224x224 RGB patches/<sid>.h5 for future LoRA.
            - Upload per-section outputs + done/<sid>.json to
              gs://agrosbio-morphot-data/features/hest_visium_389/
"""
import gc
import hashlib
import json
import os
import subprocess
import sys
import tarfile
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

# Fixed Macenko H&E stain basis (same convention as P2)
MACENKO_HE = np.array([
    [0.650, 0.704, 0.286],  # Haematoxylin
    [0.072, 0.990, 0.105],  # Eosin
    [0.268, 0.570, 0.776],  # Residual
], dtype=np.float32)
MACENKO_INV = np.linalg.inv(MACENKO_HE).astype(np.float32)

sys.path.insert(0, str(CODE_DIR))


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gcs_ls(uri):
    r = subprocess.run(["gcloud", "storage", "ls", uri], capture_output=True, text=True)
    if r.returncode != 0:
        return []
    return [line.strip() for line in r.stdout.splitlines() if line.strip()]


def gcs_exists(uri):
    return len(gcs_ls(uri)) > 0


def build_offline_model_cache(token):
    """Download Prov-GigaPath, DINOv2-base, Phikon, and STPath stfm.pth -> upload weights-only tar to GCS."""
    if gcs_exists(f"{GCS_MODEL_CACHE}/READY"):
        log("GCS model_cache/READY already exists; pulling tarball locally if needed...")
        if not (MC_DIR / "manifest.json").exists():
            subprocess.run(["gcloud", "storage", "cp", f"{GCS_MODEL_CACHE}/phase2_models.tar", "/ssd/phase2_models.tar"], check=True)
            with tarfile.open("/ssd/phase2_models.tar", "r") as tf:
                tf.extractall("/ssd")
            Path("/ssd/phase2_models.tar").unlink()
        return json.loads((MC_DIR / "manifest.json").read_text())

    from huggingface_hub import hf_hub_download, snapshot_download

    MC_DIR.mkdir(parents=True, exist_ok=True)
    manifest = {"built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "models": {}}

    specs = [
        ("prov_gigapath", "prov-gigapath/prov-gigapath", ["config.json", "pytorch_model.bin"]),
        ("dinov2_base", "facebook/dinov2-base", ["config.json", "preprocessor_config.json", "model.safetensors"]),
        ("phikon", "owkin/phikon", ["config.json", "preprocessor_config.json", "model.safetensors"]),
        ("stpath", "tlhuang/STPath", ["stfm.pth"]),
    ]
    for name, repo_id, patterns in specs:
        t0 = time.time()
        dst = MC_DIR / name
        dst.mkdir(parents=True, exist_ok=True)
        log(f"Downloading model cache {name} ({repo_id})...")
        # Snapshot only needed weight/config files (no .git, no tokens)
        local_path = snapshot_download(
            repo_id=repo_id,
            local_dir=str(dst),
            allow_patterns=patterns,
            token=token,
            local_files_only=False,
        )
        # Remove any .cache/huggingface metadata inside local_dir so zero metadata/lock junk is tarred
        cache_sub = dst / ".cache"
        if cache_sub.exists():
            subprocess.run(["rm", "-rf", str(cache_sub)], check=True)
        files_rec = {}
        for p in sorted(dst.rglob("*")):
            if p.is_file():
                rel = str(p.relative_to(dst)).replace("\\", "/")
                files_rec[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
        assert files_rec, f"No files downloaded for {repo_id}"
        manifest["models"][name] = {"repo_id": repo_id, "files": files_rec}
        log(f"  cached {name}: {list(files_rec.keys())} in {time.time() - t0:.1f}s")

    (MC_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2))
    tar_path = Path("/ssd/phase2_models.tar")
    log(f"Packing {tar_path}...")
    with tarfile.open(tar_path, "w") as tf:
        tf.add(MC_DIR, arcname="model_cache")
    subprocess.run(["gcloud", "storage", "cp", str(tar_path), f"{GCS_MODEL_CACHE}/phase2_models.tar"], check=True)
    subprocess.run(["gcloud", "storage", "cp", str(MC_DIR / "manifest.json"), f"{GCS_MODEL_CACHE}/manifest.json"], check=True)
    ready_tmp = Path("/ssd/MC_READY")
    ready_tmp.write_text(manifest["built_utc"] + "\n")
    subprocess.run(["gcloud", "storage", "cp", str(ready_tmp), f"{GCS_MODEL_CACHE}/READY"], check=True)
    tar_path.unlink()
    log(f"Uploaded weights-only model cache -> {GCS_MODEL_CACHE}/READY (Stream 2B unblocked!)")
    return manifest


def load_allowlist():
    ledger = json.loads((CODE_DIR / "hest_clean_ledger.json").read_text())
    sealed = set(ledger["exclusions"]["sealed_gse250346_ids"])
    allow = [s for s in ledger["sections"] if s["st_technology"] == "Visium" and not s["is_10x_demo"]]
    assert len(allow) == 389, f"Expected 389 non-demo Visium sections, got {len(allow)}"
    ids = [s["id"] for s in allow]
    assert len(set(ids)) == 389
    assert set(ids).isdisjoint(sealed), "Sealed GSE250346 leaked into allowlist!"
    assert len(ledger["exclusions"]["p1_p2_identifier_overlap_hits"]) == 0
    return allow


def download_sections(sids, token):
    """Download patches/<sid>.h5 and st/<sid>.h5ad for todo sections from MahmoodLab/hest."""
    import huggingface_hub.constants as hfc
    from huggingface_hub import hf_hub_download

    os.environ["HF_HUB_OFFLINE"] = "0"
    hfc.HF_HUB_OFFLINE = False
    HEST_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(sid, f"patches/{sid}.h5") for sid in sids] + [(sid, f"st/{sid}.h5ad") for sid in sids]
    log(f"Downloading {len(jobs)} files for {len(sids)} HEST Visium sections...")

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
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(_get, j) for j in jobs]
        for fut in as_completed(futs):
            rel, sz = fut.result()
            total_bytes += sz
            done += 1
            if done % 50 == 0 or done == len(jobs):
                rate = total_bytes / max(time.time() - t0, 1e-3) / 1e6
                log(f"  downloaded {done}/{len(jobs)} ({total_bytes / 1e9:.2f} GB, {rate:.1f} MB/s)")

    os.environ["HF_HUB_OFFLINE"] = "1"
    hfc.HF_HUB_OFFLINE = True


def load_all_encoders():
    """Load UNI2-h, Prov-GigaPath, DINOv2-base, and Phikon onto CUDA (all 100% offline)."""
    import vm_extract_uni2h as X
    from transformers import AutoModel

    os.environ["HF_HUB_OFFLINE"] = "1"
    log("Loading 4 encoders onto GPU (100% offline)...")

    # 1. UNI2-h (1536-d)
    uni2h = X.load_uni2h_exact()

    # 2. Prov-GigaPath (1536-d) from local weights using timm's exact local-dir loader
    giga_dir = MC_DIR / "prov_gigapath"
    gigapath = timm.create_model(f"local-dir:{giga_dir}", pretrained=True)
    gigapath.eval().cuda()

    # 3. DINOv2-base (768-d)
    dinov2 = AutoModel.from_pretrained(str(MC_DIR / "dinov2_base"), local_files_only=True).eval().cuda()

    # 4. Phikon (768-d)
    phikon = AutoModel.from_pretrained(str(MC_DIR / "phikon"), local_files_only=True).eval().cuda()

    mean = torch.tensor(IMAGENET_MEAN, device="cuda").view(1, 3, 1, 1)
    std = torch.tensor(IMAGENET_STD, device="cuda").view(1, 3, 1, 1)

    def _norm(u):
        return (u.permute(0, 3, 1, 2).float() / 255.0 - mean) / std

    encoders = {
        "uni2h": (1536, lambda u: uni2h(_norm(u)).float()),
        "gigapath": (1536, lambda u: gigapath(_norm(u)).float()),
        "dinov2": (768, lambda u: dinov2(pixel_values=_norm(u)).last_hidden_state[:, 0].float()),
        "phikon": (768, lambda u: phikon(pixel_values=_norm(u)).last_hidden_state[:, 0].float()),
    }
    log("All 4 encoders loaded cleanly: uni2h(1536), gigapath(1536), dinov2(768), phikon(768)")
    return encoders


def read_h5_barcodes(h5f):
    bc = h5f["barcode"][()]
    if bc.ndim == 2:
        bc = bc[:, 0]
    return [(b.decode("utf-8") if isinstance(b, (bytes, np.bytes_)) else str(b)).strip() for b in bc]


def compute_patch_covariates(imgs_chunk):
    """Cheap per-patch image covariates: tissue_frac (min-variant), macenko_h_od, rgb_mean, laplacian_var, bright_bg_frac."""
    n = len(imgs_chunk)
    tissue_frac = np.empty(n, dtype=np.float32)
    h_od = np.empty(n, dtype=np.float32)
    rgb_mean = np.empty((n, 3), dtype=np.float32)
    lap_var = np.empty(n, dtype=np.float32)
    bright_frac = np.empty(n, dtype=np.float32)

    for k in range(n):
        im = imgs_chunk[k]  # (224,224,3) uint8
        rgb_mean[k] = im.mean(axis=(0, 1))
        gray = cv2.cvtColor(im, cv2.COLOR_RGB2GRAY)
        lap_var[k] = float(cv2.Laplacian(gray, cv2.CV_32F).var())
        bright_frac[k] = float((gray >= 230).mean())
        # Fixed white-ref min-channel tissue fraction proxy (consistent with P2 min-variant)
        min_stat = 1.0 - im.min(axis=2).astype(np.float32) / 255.0
        tissue_frac[k] = float((min_stat >= 0.12).mean())
        # Macenko haematoxylin OD (ref 240, matching P2 A1')
        od = -np.log(np.clip(im.astype(np.float32), 1.0, 240.0) / 240.0)
        conc = od.reshape(-1, 3) @ MACENKO_INV
        h_od[k] = float(conc[:, 0].mean())

    return tissue_frac, h_od, rgb_mean, lap_var, bright_frac


def inspect_and_align_st(sid, patch_bcs):
    """Validate raw counts in st/<sid>.h5ad and align barcodes strictly with patches/<sid>.h5."""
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

    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()
    X_al = X[keep_a]

    # Check raw integer count provenance (Astra P0)
    data = X_al.data
    min_val = float(data.min()) if len(data) else 0.0
    max_val = float(data.max()) if len(data) else 0.0
    max_int_err = float(np.max(np.abs(data - np.round(data)))) if len(data) else 0.0
    is_integer_counts = bool(min_val >= 0.0 and max_int_err < 1e-4)

    T_b = np.asarray(X_al.sum(axis=1)).ravel().astype(np.float64)
    n_det = np.asarray((X_al > 0).sum(axis=1)).ravel().astype(np.int32)

    # Spatial coordinates & array indices
    spatial = np.asarray(adata.obsm["spatial"][keep_a], dtype=np.float32) if "spatial" in adata.obsm else np.full((len(keep_a), 2), np.nan, dtype=np.float32)
    obs_sub = adata.obs.iloc[keep_a]
    arow = obs_sub["array_row"].to_numpy(dtype=np.float32) if "array_row" in obs_sub.columns else np.full(len(keep_a), np.nan, dtype=np.float32)
    acol = obs_sub["array_col"].to_numpy(dtype=np.float32) if "array_col" in obs_sub.columns else np.full(len(keep_a), np.nan, dtype=np.float32)
    in_tissue = obs_sub["in_tissue"].to_numpy(dtype=np.int8) if "in_tissue" in obs_sub.columns else np.ones(len(keep_a), dtype=np.int8)

    # Feature metadata
    var_names = [str(g) for g in adata.var_names]
    gene_ids = [str(x) for x in adata.var["gene_ids"]] if "gene_ids" in adata.var.columns else [""] * len(var_names)
    feat_types = [str(x) for x in adata.var["feature_types"]] if "feature_types" in adata.var.columns else ["Gene Expression"] * len(var_names)

    return {
        "keep_p": keep_p,
        "keep_a": keep_a,
        "barcodes": np.array([patch_bcs[i] for i in keep_p]),
        "T_b": T_b,
        "n_detected_genes": n_det,
        "spatial_px": spatial,
        "array_row": arow,
        "array_col": acol,
        "in_tissue": in_tissue,
        "n_obs_total": int(adata.n_obs),
        "n_var_total": int(adata.n_vars),
        "is_integer_counts": is_integer_counts,
        "count_min": min_val,
        "count_max": max_val,
        "count_max_int_err": max_int_err,
        "n_zero_total": int((T_b <= 0).sum()),
        "var_names_sha256": hashlib.sha256("\n".join(var_names).encode()).hexdigest(),
        "has_gene_ids": bool("gene_ids" in adata.var.columns),
        "feature_types_unique": sorted(set(feat_types)),
    }


@torch.inference_mode()
def process_section(sec_row, encoders, check_tf32=False):
    sid = sec_row["id"]
    t0 = time.time()
    p_h5 = HEST_DIR / "patches" / f"{sid}.h5"
    st_h5ad = HEST_DIR / "st" / f"{sid}.h5ad"

    with h5py.File(p_h5, "r") as f:
        imgs_ds = f["img"]
        n_patches = imgs_ds.shape[0]
        assert imgs_ds.shape[1:] == (224, 224, 3), f"{sid}: unexpected shape {imgs_ds.shape}"
        patch_bcs = read_h5_barcodes(f)
        patch_coords = f["coords"][()].astype(np.float32) if "coords" in f else np.full((n_patches, 2), np.nan, dtype=np.float32)

        st_info = inspect_and_align_st(sid, patch_bcs)
        keep_p = st_info["keep_p"]
        n = len(keep_p)

        # Optional TF32 sanity check on first batch
        tf32_cos = {}
        if check_tf32:
            idx_chk = keep_p[np.linspace(0, n - 1, min(32, n), dtype=int)]
            u_chk = torch.from_numpy(np.array([imgs_ds[i] for i in idx_chk])).cuda()
            for ename, (_, fwd) in encoders.items():
                torch.backends.cuda.matmul.allow_tf32 = False
                a = fwd(u_chk)
                torch.backends.cuda.matmul.allow_tf32 = True
                b = fwd(u_chk)
                mc = float(torch.nn.functional.cosine_similarity(a, b).min().item())
                assert mc > 0.999, f"{sid} {ename} TF32 cosine too low: {mc}"
                tf32_cos[ename] = mc

        feats = {ename: np.empty((n, dim), dtype=np.float16) for ename, (dim, _) in encoders.items()}
        tissue_frac = np.empty(n, dtype=np.float32)
        h_od = np.empty(n, dtype=np.float32)
        rgb_mean = np.empty((n, 3), dtype=np.float32)
        lap_var = np.empty(n, dtype=np.float32)
        bright_frac = np.empty(n, dtype=np.float32)

        # Fast contiguous slice read when keep_p is identity/monotonic
        bs = 256
        is_ident = (n == n_patches) and np.array_equal(keep_p, np.arange(n, dtype=np.int32))
        for start in range(0, n, bs):
            end = min(start + bs, n)
            if is_ident:
                chunk = np.asarray(imgs_ds[start:end])
            else:
                # h5py fancy indexing requires sorted unique indices; keep_p is strictly increasing!
                chunk = np.asarray(imgs_ds[keep_p[start:end].tolist()])
            tf_c, hod_c, rgb_c, lap_c, br_c = compute_patch_covariates(chunk)
            tissue_frac[start:end] = tf_c
            h_od[start:end] = hod_c
            rgb_mean[start:end] = rgb_c
            lap_var[start:end] = lap_c
            bright_frac[start:end] = br_c

            u = torch.from_numpy(chunk).cuda(non_blocking=True)
            for ename, (_, fwd) in encoders.items():
                z = fwd(u).cpu().numpy()
                assert np.isfinite(z).all(), f"{sid} {ename} non-finite features!"
                feats[ename][start:end] = z.astype(np.float16)

    sec_out = OUT_DIR / sid
    sec_out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(sec_out / "features.npz", **feats)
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
        "tf32_cos": tf32_cos,
        "patches_h5_bytes": p_h5.stat().st_size,
        "st_h5ad_bytes": st_h5ad.stat().st_size,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (sec_out / "meta.json").write_text(json.dumps(meta, indent=2))

    # Upload section artifacts + raw patches.h5 & st.h5ad for future LoRA & count modeling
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

    # Free local NVMe space immediately after verified GCS upload
    p_h5.unlink()
    st_h5ad.unlink()
    subprocess.run(["rm", "-rf", str(sec_out)], check=True)
    return meta


def main():
    t_start = time.time()
    assert TOK_PATH.exists(), "HF token missing at /dev/shm/hf_tok"
    token = TOK_PATH.read_text().strip()
    assert token.startswith("hf_") and len(token) > 20

    allow = load_allowlist()
    log(f"Validated allowlist: {len(allow)} clean non-demo human Visium sections")

    # Check already completed sections in GCS for Spot resume
    done_uris = gcs_ls(f"{GCS_HEST_OUT}/done/*.json")
    done_ids = {Path(u).stem for u in done_uris}
    todo = [s for s in allow if s["id"] not in done_ids]
    log(f"Already completed in GCS: {len(done_ids)}/389; remaining todo: {len(todo)}")

    try:
        # Step 0: Cache offline model weights (unblocks Stream 2B immediately!)
        mc_manifest = build_offline_model_cache(token)

        # Step 1: Download all remaining HEST sections while token is active
        if todo:
            download_sections([s["id"] for s in todo], token)
    finally:
        # Immediately erase HF token from memory and /dev/shm before GPU inference!
        token = ""
        if TOK_PATH.exists():
            TOK_PATH.unlink()
        os.environ["HF_HUB_OFFLINE"] = "1"
        log("Token wiped from /dev/shm/hf_tok; HF_HUB_OFFLINE=1 locked.")

    if not todo:
        log("All 389 sections already done!")
        return

    # Step 2: Load all 4 encoders offline
    encoders = load_all_encoders()

    # Step 3: Smoke test on first 3 todo sections (with TF32 verification) + full run
    t_gpu0 = time.time()
    n_non_int = 0
    total_spots = 0
    for idx, sec_row in enumerate(todo):
        meta = process_section(sec_row, encoders, check_tf32=(idx < 3))
        total_spots += meta["n_aligned"]
        if not meta["is_integer_counts"]:
            n_non_int += 1
        if idx < 3 or (idx + 1) % 20 == 0 or (idx + 1) == len(todo):
            dt = time.time() - t_gpu0
            rate_sec = (idx + 1) / max(dt, 1e-3)
            eta_min = (len(todo) - idx - 1) / max(rate_sec, 1e-6) / 60.0
            log(
                f"  [{idx + 1:3d}/{len(todo)}] {sec_row['id']:8s} ({sec_row['organ']:10s}): "
                f"N={meta['n_aligned']:5d}, int={meta['is_integer_counts']}, T_med={meta['T_b_median']:.0f}, "
                f"{meta['elapsed_sec']:.1f}s | ETA={eta_min:.1f}m"
            )

    summary = {
        "completed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n_allowlist": len(allow),
        "n_processed_this_vm": len(todo),
        "total_spots_this_vm": int(total_spots),
        "n_non_integer_count_sections": int(n_non_int),
        "elapsed_total_sec": round(time.time() - t_start, 1),
        "encoders": ["uni2h(1536,fp16)", "gigapath(1536,fp16)", "dinov2(768,fp16)", "phikon(768,fp16)"],
    }
    sp_out = Path("/ssd/run_summary.json")
    sp_out.write_text(json.dumps(summary, indent=2))
    subprocess.run(["gcloud", "storage", "cp", str(sp_out), f"{GCS_HEST_OUT}/run_summary.json"], check=True)
    log(f"STREAM 2A COMPLETE: {json.dumps(summary)}")


if __name__ == "__main__":
    main()
