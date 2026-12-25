#!/usr/bin/env python3
"""GPU identical-patch 4-encoder equivalence check between build_hest389_vm.py and build_hest389_fast_vm.py.

Runs on the exact same 464 aligned patches of NCBI521 across all 4 encoders (uni2h, gigapath,
dinov2, phikon), comparing:
  - orig path (TF32=False, bs=256 for 1536d / bs=512 for 768d, cast FP16)
  - fast path (TF32=True, bs=512, cast FP16)
  - stored GCS NCBI521/features.npz (FP16)

Frozen tolerances: min_cos >= 0.999, max_rel_norm_err <= 1e-2 for all 4 encoders.
"""
import json
import os
import subprocess
import sys
import tarfile
from pathlib import Path

WORK_DIR = Path("/tmp/hest_2a_equiv")
os.environ["HF_HOME"] = str(WORK_DIR / "hf")
os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"

import h5py
import numpy as np
import timm
import torch

IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)
B = "gs://agrosbio-morphot-data"
MIN_COS_TOL = 0.999
MAX_REL_NORM_TOL = 1e-2


def metrics(a_fp16, b_fp16):
    a = a_fp16.astype(np.float64)
    b = b_fp16.astype(np.float64)
    na = np.linalg.norm(a, axis=1)
    nb = np.linalg.norm(b, axis=1)
    cos = (a * b).sum(axis=1) / np.maximum(na * nb, 1e-12)
    rel_norm = np.abs(na - nb) / np.maximum(na, 1e-12)
    max_abs = float(np.max(np.abs(a - b)))
    return {
        "min_cos": float(cos.min()),
        "mean_cos": float(cos.mean()),
        "p01_cos": float(np.quantile(cos, 0.01)),
        "max_rel_norm_err": float(rel_norm.max()),
        "mean_rel_norm_err": float(rel_norm.mean()),
        "max_abs_diff": max_abs,
        "pass_cos": bool(cos.min() >= MIN_COS_TOL),
        "pass_rel_norm": bool(rel_norm.max() <= MAX_REL_NORM_TOL),
        "pass": bool(cos.min() >= MIN_COS_TOL and rel_norm.max() <= MAX_REL_NORM_TOL),
    }


@torch.inference_mode()
def main():
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out/hest_2a_gpu_equiv.json")
    work = WORK_DIR
    work.mkdir(parents=True, exist_ok=True)
    hf_dir = work / "hf"
    hf_dir.mkdir(parents=True, exist_ok=True)

    subprocess.run(["gcloud", "storage", "cp", "-q", f"{B}/model_cache/phase2_models.tar", str(work / "phase2_models.tar")], check=True)
    with tarfile.open(work / "phase2_models.tar", "r") as tf:
        tf.extractall(work)
    (work / "phase2_models.tar").unlink()

    subprocess.run(["gcloud", "storage", "cp", "-q", f"{B}/morphot_data_snap/hf.tar", str(work / "hf.tar")], check=True)
    with tarfile.open(work / "hf.tar", "r") as tf:
        names = tf.getnames()
        has_hf_prefix = any(n == "hf" or n.startswith("hf/") or n.startswith("./hf/") for n in names)
        tf.extractall(work if has_hf_prefix else hf_dir)
    (work / "hf.tar").unlink()

    code_dir = work / "code"
    code_dir.mkdir(exist_ok=True)
    subprocess.run(["gcloud", "storage", "cp", "-q", f"{B}/experiments/hest_cache/code/vm_extract_uni2h.py", str(code_dir / "vm_extract_uni2h.py")], check=True)

    sec_dir = work / "NCBI521"
    sec_dir.mkdir(exist_ok=True)
    subprocess.run([
        "gcloud", "storage", "cp", "-q",
        f"{B}/features/hest_visium_389/sections/NCBI521/NCBI521.h5",
        f"{B}/features/hest_visium_389/sections/NCBI521/features.npz",
        f"{B}/features/hest_visium_389/sections/NCBI521/units.npz",
        str(sec_dir) + "/",
    ], check=True)

    units = np.load(sec_dir / "units.npz")
    keep_p = units["patch_row_idx"].astype(np.int32)
    stored = np.load(sec_dir / "features.npz")
    with h5py.File(sec_dir / "NCBI521.h5", "r") as f:
        imgs = np.asarray(f["img"][keep_p.tolist()])
    n = len(imgs)

    sys.path.insert(0, str(code_dir))
    import vm_extract_uni2h as X
    # Remove broken preinstalled torchaudio .so on DLVM pytorch-2-9-cu129 before transformers imports audio_utils
    subprocess.run([sys.executable, "-m", "pip", "uninstall", "-y", "-q", "torchaudio"], check=False)
    from transformers import AutoModel

    mc = work / "model_cache"
    uni2h = X.load_uni2h_exact()
    gigapath = timm.create_model(f"local-dir:{mc / 'prov_gigapath'}", pretrained=True).eval().cuda()
    dinov2 = AutoModel.from_pretrained(str(mc / "dinov2_base"), local_files_only=True).eval().cuda()
    phikon = AutoModel.from_pretrained(str(mc / "phikon"), local_files_only=True).eval().cuda()

    mean = torch.tensor(IMAGENET_MEAN, device="cuda").view(1, 3, 1, 1)
    std = torch.tensor(IMAGENET_STD, device="cuda").view(1, 3, 1, 1)

    def _norm(u):
        return (u.permute(0, 3, 1, 2).float() / 255.0 - mean) / std

    encoders = {
        "uni2h": (1536, 256, lambda x: uni2h(x).float()),
        "gigapath": (1536, 256, lambda x: gigapath(x).float()),
        "dinov2": (768, 512, lambda x: dinov2(pixel_values=x).last_hidden_state[:, 0].float()),
        "phikon": (768, 512, lambda x: phikon(pixel_values=x).last_hidden_state[:, 0].float()),
    }

    def run_pass(tf32_on, force_bs=None):
        torch.backends.cuda.matmul.allow_tf32 = tf32_on
        torch.backends.cudnn.allow_tf32 = tf32_on
        out = {}
        for ename, (dim, orig_bs, fwd) in encoders.items():
            bs = force_bs or orig_bs
            arr = np.empty((n, dim), dtype=np.float16)
            for s in range(0, n, bs):
                e = min(s + bs, n)
                u = torch.from_numpy(imgs[s:e]).cuda(non_blocking=True)
                z = fwd(_norm(u)).cpu().numpy()
                assert np.isfinite(z).all()
                arr[s:e] = z.astype(np.float16)
            out[ename] = arr
        return out

    orig_feats = run_pass(tf32_on=False, force_bs=None)
    fast_feats = run_pass(tf32_on=True, force_bs=512)

    orig_vs_fast = {}
    orig_vs_stored = {}
    fast_vs_stored = {}
    for ename in encoders:
        orig_vs_fast[ename] = metrics(orig_feats[ename], fast_feats[ename])
        orig_vs_stored[ename] = metrics(orig_feats[ename], stored[ename])
        fast_vs_stored[ename] = metrics(fast_feats[ename], stored[ename])

    report = {
        "section": "NCBI521",
        "n_patches": int(n),
        "gpu": torch.cuda.get_device_name(0),
        "torch_version": torch.__version__,
        "frozen_tolerances": {
            "min_cos_ge": MIN_COS_TOL,
            "max_rel_norm_err_le": MAX_REL_NORM_TOL,
        },
        "orig_tf32_false_vs_fast_tf32_true": orig_vs_fast,
        "orig_vs_stored_gcs": orig_vs_stored,
        "fast_vs_stored_gcs": fast_vs_stored,
        "all_4_encoders_pass": bool(
            all(v["pass"] for v in orig_vs_fast.values())
            and all(v["pass"] for v in orig_vs_stored.values())
            and all(v["pass"] for v in fast_vs_stored.values())
        ),
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2), encoding="utf8")
    print(json.dumps(report, indent=2), flush=True)
    assert report["all_4_encoders_pass"], "4-encoder equivalence check failed!"


if __name__ == "__main__":
    main()
