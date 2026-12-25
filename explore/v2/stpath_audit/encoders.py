"""High-throughput offline GPU feature extraction for Prov-GigaPath, DINOv2-base, and Phikon.

All weights loaded 100% offline from /ssd/model_cache/ (zero HF network calls).
Uses async pinned-memory prefetching, large batch sizes (512 GigaPath, 1024 DINOv2/Phikon),
and TF32 matrix math verified against strict float32 on every smoke / first-batch check.
"""
import json
import os
import queue
import threading
import time
from pathlib import Path

import numpy as np
import timm
import torch
from transformers import AutoModel

IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)

ENCODER_SPECS = {
    "gigapath": {"dir": "prov_gigapath", "dim": 1536, "batch_size": 512, "loader": "timm"},
    "dinov2": {"dir": "dinov2_base", "dim": 768, "batch_size": 1024, "loader": "hf_cls"},
    "phikon": {"dir": "phikon", "dim": 768, "batch_size": 1024, "loader": "hf_cls"},
}


class EncoderBundle:
    def __init__(self, cache_root="/ssd/model_cache", device="cuda"):
        os.environ["HF_HUB_OFFLINE"] = "1"
        os.environ["TRANSFORMERS_OFFLINE"] = "1"
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
        self.cache_root = Path(cache_root)
        self.device = torch.device(device)
        self.models = {}
        self.preproc_meta = {}
        self.mean = torch.tensor(IMAGENET_MEAN, device=self.device, dtype=torch.float32).view(1, 3, 1, 1)
        self.std = torch.tensor(IMAGENET_STD, device=self.device, dtype=torch.float32).view(1, 3, 1, 1)

    def load_all(self):
        for name, spec in ENCODER_SPECS.items():
            mdir = self.cache_root / spec["dir"]
            assert mdir.exists(), f"Missing cached model dir: {mdir}"
            pp = mdir / "preprocessor_config.json"
            if pp.exists():
                self.preproc_meta[name] = json.loads(pp.read_text())
            else:
                self.preproc_meta[name] = {"image_mean": list(IMAGENET_MEAN), "image_std": list(IMAGENET_STD)}
            if spec["loader"] == "timm":
                model = timm.create_model(f"local-dir:{mdir}", pretrained=True)
            else:
                # Disable HF pooler warning / extra head: take last_hidden_state[:, 0] directly
                model = AutoModel.from_pretrained(str(mdir), local_files_only=True)
            model.eval().to(self.device)
            self.models[name] = model
        return self

    def _forward_one(self, name, x_norm):
        model = self.models[name]
        if ENCODER_SPECS[name]["loader"] == "timm":
            out = model(x_norm)
            if isinstance(out, (tuple, list)):
                out = out[0]
            return out.float()
        out = model(pixel_values=x_norm)
        return out.last_hidden_state[:, 0, :].float()

    def _normalize_uint8(self, u8_gpu):
        return (u8_gpu.permute(0, 3, 1, 2).float() / 255.0 - self.mean) / self.std

    @torch.inference_mode()
    def verify_tf32(self, patches_u8, n_chk=64):
        """Verify TF32 matches strict float32 (min_cos > 0.999) for all 3 encoders."""
        idx = np.linspace(0, len(patches_u8) - 1, min(n_chk, len(patches_u8)), dtype=int)
        chk = torch.from_numpy(np.ascontiguousarray(patches_u8[idx])).to(self.device)
        x = self._normalize_uint8(chk)
        res = {}
        for name, spec in ENCODER_SPECS.items():
            torch.backends.cuda.matmul.allow_tf32 = False
            torch.backends.cudnn.allow_tf32 = False
            a = self._forward_one(name, x)
            torch.backends.cuda.matmul.allow_tf32 = True
            torch.backends.cudnn.allow_tf32 = True
            b = self._forward_one(name, x)
            cos = float(torch.nn.functional.cosine_similarity(a, b, dim=-1).min().item())
            assert a.shape == (len(idx), spec["dim"]), f"{name} bad shape {a.shape}"
            assert torch.isfinite(b).all(), f"{name} non-finite"
            assert cos > 0.999, f"{name} TF32 min_cos {cos} <= 0.999"
            res[name] = {
                "dim": spec["dim"],
                "tf32_min_cos": cos,
                "max_abs_diff": float((a - b).abs().max().item()),
                "std": float(b.std().item()),
            }
        # Leave TF32 enabled for fast extraction
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
        return res

    @torch.inference_mode()
    def extract_one(self, name, patches_u8, batch_size=None):
        """Extract features for one encoder with async pinned-memory prefetching."""
        spec = ENCODER_SPECS[name]
        bs = batch_size or spec["batch_size"]
        n = len(patches_u8)
        out = np.empty((n, spec["dim"]), dtype=np.float32)

        q = queue.Queue(maxsize=3)
        stop_err = []

        def producer():
            try:
                for s in range(0, n, bs):
                    e = min(s + bs, n)
                    arr = np.ascontiguousarray(patches_u8[s:e])
                    t = torch.from_numpy(arr)
                    if self.device.type == "cuda":
                        t = t.pin_memory()
                    q.put((s, e, t))
            except Exception as ex:
                stop_err.append(ex)
            finally:
                q.put(None)

        th = threading.Thread(target=producer, daemon=True)
        th.start()
        t0 = time.perf_counter()
        while True:
            item = q.get()
            if item is None:
                break
            s, e, t = item
            x_u8 = t.to(self.device, non_blocking=True)
            x = self._normalize_uint8(x_u8)
            z = self._forward_one(name, x)
            out[s:e] = z.cpu().numpy()
        th.join()
        if stop_err:
            raise stop_err[0]
        if self.device.type == "cuda":
            torch.cuda.synchronize()
        dt = max(time.perf_counter() - t0, 1e-6)
        assert np.isfinite(out).all(), f"{name} produced non-finite values"
        assert float(out.std()) > 1e-3, f"{name} collapsed std={out.std()}"
        return out, {"patches": n, "seconds": round(dt, 3), "patches_per_sec": round(n / dt, 1), "batch_size": bs}

    @torch.inference_mode()
    def extract_all(self, patches_u8):
        """Extract all 3 new encoders (gigapath, dinov2, phikon) on native 112 um uint8 patches."""
        feats = {}
        stats = {}
        for name in ("gigapath", "dinov2", "phikon"):
            z, st = self.extract_one(name, patches_u8)
            feats[name] = z
            stats[name] = st
        return feats, stats
