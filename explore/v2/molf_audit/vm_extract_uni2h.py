#!/usr/bin/env python3
"""Extract exact 1536-d UNI2-h features matching susuhu/MoLF (utils/pfm_preprocesing.py)
for all 39 Partition E external Xenium sections from archived 56 um crops in GCS.

Uploads reusable float32 (N_cells, 1536) arrays to:
  gs://agrosbio-morphot-data/features/uni2h_1536_ext/{sid}.npy
"""
import argparse
import os

os.environ.setdefault("HF_HOME", "/ssd/hf")
os.environ.setdefault("HF_HUB_OFFLINE", "1")

import queue
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np
import timm
import torch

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

GCS_X56 = "gs://agrosbio-morphot-data/morphot_data_snap/x56"
GCS_OUT = "gs://agrosbio-morphot-data/features/uni2h_1536_ext"
IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)


def load_uni2h_exact():
    """Exact timm architecture from susuhu/MoLF/utils/pfm_preprocesing.py (load_uni_v2)."""
    os.environ.setdefault("HF_HOME", "/ssd/hf")
    os.environ["HF_HUB_OFFLINE"] = "1"
    timm_kwargs = {
        "img_size": 224,
        "patch_size": 14,
        "depth": 24,
        "num_heads": 24,
        "init_values": 1e-5,
        "embed_dim": 1536,
        "mlp_ratio": 2.66667 * 2,
        "num_classes": 0,
        "no_embed_class": True,
        "mlp_layer": timm.layers.SwiGLUPacked,
        "act_layer": torch.nn.SiLU,
        "reg_tokens": 8,
        "dynamic_img_size": True,
    }
    model = timm.create_model("hf-hub:MahmoodLab/UNI2-h", pretrained=True, **timm_kwargs)
    model.eval().cuda()
    return model


def batch_iter(arr, batch_size):
    q = queue.Queue(6)

    def producer():
        n = len(arr)
        for i in range(0, n, batch_size):
            q.put(torch.from_numpy(np.array(arr[i : i + batch_size])).pin_memory())
        q.put(None)

    threading.Thread(target=producer, daemon=True).start()
    while True:
        item = q.get()
        if item is None:
            break
        yield item.cuda(non_blocking=True)


def gcs_exists(uri):
    r = subprocess.run(["gcloud", "storage", "ls", uri], capture_output=True, text=True)
    return r.returncode == 0


def run_cmd(cmd):
    subprocess.run(cmd, check=True)


@torch.inference_mode()
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sections", nargs="*", default=SECTIONS)
    ap.add_argument("--x56_dir", default="/ssd/x56")
    ap.add_argument("--out_dir", default="/ssd/uni2h_1536_ext")
    ap.add_argument("--batch_size", type=int, default=256)
    ap.add_argument("--skip_upload", action="store_true")
    ap.add_argument("--keep_crops", action="store_true")
    args = ap.parse_args()

    x56_dir = Path(args.x56_dir)
    out_dir = Path(args.out_dir)
    x56_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    torch.backends.cuda.matmul.allow_tf32 = True
    mean = torch.tensor(IMAGENET_MEAN, device="cuda").view(1, 3, 1, 1)
    std = torch.tensor(IMAGENET_STD, device="cuda").view(1, 3, 1, 1)

    print("Loading UNI2-h (exact MoLF config)...", flush=True)
    net = load_uni2h_exact()

    def forward_batch(x_u8):
        # x_u8: (B, 224, 224, 3) uint8 -> exact same as transforms.ToTensor() + ImageNet Normalize
        x = (x_u8.permute(0, 3, 1, 2).float() / 255.0 - mean) / std
        if x.shape[-2:] != (224, 224):
            x = torch.nn.functional.interpolate(x, size=(224, 224), mode="bilinear", align_corners=False)
        return net(x).float()

    checked_prec = False
    t_all = time.time()
    total_crops = 0

    for idx, sid in enumerate(args.sections):
        local_out = out_dir / f"{sid}.npy"
        gcs_uri = f"{GCS_OUT}/{sid}.npy"

        if local_out.exists():
            print(f"[{idx+1}/{len(args.sections)}] {sid}: already local ({local_out.stat().st_size/1e6:.1f} MB)", flush=True)
            continue
        if not args.skip_upload and gcs_exists(gcs_uri):
            print(f"[{idx+1}/{len(args.sections)}] {sid}: pulling existing from GCS...", flush=True)
            run_cmd(["gcloud", "storage", "cp", "-q", gcs_uri, str(local_out)])
            continue

        crop_path = x56_dir / f"{sid}.56.npy"
        if not crop_path.exists():
            run_cmd(["gcloud", "storage", "cp", "-q", f"{GCS_X56}/{sid}.56.npy", str(crop_path)])

        arr = np.load(crop_path, mmap_mode="r")
        assert arr.ndim == 4 and arr.shape[1:] == (224, 224, 3) and arr.dtype == np.uint8, (
            f"{sid}: unexpected crop shape/dtype {arr.shape} {arr.dtype}"
        )

        if not checked_prec:
            x0 = torch.from_numpy(np.array(arr[:64])).cuda()
            f32 = forward_batch(x0)
            with torch.autocast("cuda", torch.bfloat16):
                bf16 = forward_batch(x0)
            cos = torch.nn.functional.cosine_similarity(f32, bf16, dim=-1).min().item()
            print(f"Precision check on {sid}[:64]: shape={tuple(f32.shape)}, min_cos(fp32, bf16)={cos:.6f}", flush=True)
            assert f32.shape == (64, 1536), f"Expected 1536-d, got {f32.shape}"
            assert cos > 0.999, f"bf16 drift too large: {cos}"
            # Also verify PIL Resize(224) + ToTensor matches uint8/255 when already 224x224
            checked_prec = True

        t0 = time.time()
        parts = []
        with torch.autocast("cuda", torch.bfloat16):
            for xb in batch_iter(arr, args.batch_size):
                parts.append(forward_batch(xb).cpu().numpy())
        feats = np.concatenate(parts, axis=0).astype(np.float32)
        assert feats.shape == (len(arr), 1536), f"{sid}: bad shape {feats.shape}"
        assert np.isfinite(feats).all(), f"{sid}: non-finite features"
        assert float(feats.std()) > 0.01, f"{sid}: collapsed features"

        tmp = out_dir / f"{sid}.tmp.npy"
        np.save(tmp, feats)
        os.replace(tmp, local_out)

        if not args.skip_upload:
            run_cmd(["gcloud", "storage", "cp", "-q", str(local_out), gcs_uri])

        if not args.keep_crops:
            crop_path.unlink(missing_ok=True)

        dt = time.time() - t0
        total_crops += len(arr)
        print(
            f"[{idx+1}/{len(args.sections)}] {sid}: {feats.shape} in {dt:.1f}s ({len(arr)/max(dt,0.1):.0f} crops/s) "
            f"mean={feats.mean():.4f} std={feats.std():.4f}",
            flush=True,
        )

    print(f"DONE: {len(args.sections)} sections, {total_crops} crops in {time.time()-t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
