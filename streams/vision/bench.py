"""TIMING ONLY. Randomly initialised ViT backbones on real cached patches.

No weights are loaded and no embeddings are saved or evaluated. The output is a compute
estimate for the frozen-encoder step, not evidence about any pathology model.

Each architecture runs in its own subprocess so peak working set is per model.
    python -m streams.vision.bench --run ViT-B/16      (single model, writes local/vision/bench/*.json)
    python -m streams.vision.bench --all               (drives subprocesses, writes results/vision/benchmark.csv)
"""
import argparse
import csv
import ctypes
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = ROOT / "local" / "vision" / "bench"
OUT_CSV = ROOT / "results" / "vision" / "benchmark.csv"
ARCHS = {  # name: hidden, layers, heads, mlp, patch  (ViT-S/16, ViT-B/16, ViT-L/16, plus ViT-B/14)
    "ViT-S/16": (384, 12, 6, 1536, 16),
    "ViT-B/16": (768, 12, 12, 3072, 16),
    "ViT-B/14": (768, 12, 12, 3072, 14),
    "ViT-L/16": (1024, 24, 16, 4096, 16),
}
COUNTS = {"bowel_patch_covered_12": 27923, "bowel_st_spots_nominal_12": 29480,
          "kidney_nominal": 121206, "brain_nominal": 141175}
BATCH = 8
TIMED_BATCHES = 4
REPEATS = 3


def peak_working_set_mb():
    class PMC(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    psapi = ctypes.WinDLL("psapi", use_last_error=True)
    k32.GetCurrentProcess.restype = ctypes.c_void_p
    k32.GetCurrentProcess.argtypes = []
    psapi.GetProcessMemoryInfo.restype = ctypes.c_int
    psapi.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PMC), ctypes.c_ulong]
    pmc = PMC()
    pmc.cb = ctypes.sizeof(PMC)
    ok = psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb)
    if not ok:
        raise OSError("GetProcessMemoryInfo failed: %d" % ctypes.get_last_error())
    return pmc.PeakWorkingSetSize / 2**20


def run_one(arch):
    import numpy as np
    import h5py
    import torch
    from transformers import ViTConfig, ViTModel
    from tools.project import path_for

    hidden, layers, heads, mlp, patch = ARCHS[arch]
    patch_file = path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches" / "ZEN45.h5"
    t0 = time.perf_counter()
    torch.manual_seed(0)
    cfg = ViTConfig(hidden_size=hidden, num_hidden_layers=layers, num_attention_heads=heads,
                    intermediate_size=mlp, image_size=224, patch_size=patch)
    model = ViTModel(cfg, add_pooling_layer=False).eval()
    t_load = time.perf_counter() - t0
    n_params = sum(p.numel() for p in model.parameters())
    with h5py.File(patch_file, "r") as f:
        raw = f["img"][0:BATCH * TIMED_BATCHES + BATCH]  # real cached patches, 224x224 RGB
    mean = np.array([0.485, 0.456, 0.406], dtype=np.float32)
    std = np.array([0.229, 0.224, 0.225], dtype=np.float32)
    x_all = (raw.astype(np.float32) / 255.0 - mean) / std
    x_all = torch.from_numpy(np.ascontiguousarray(x_all.transpose(0, 3, 1, 2)))
    times = []
    with torch.inference_mode():
        model(pixel_values=x_all[:BATCH])  # warm-up, not timed
        for r in range(REPEATS):
            t0 = time.perf_counter()
            for b in range(TIMED_BATCHES):
                s = b * BATCH
                out = model(pixel_values=x_all[s:s + BATCH]).last_hidden_state
                _ = out[:, 0].numpy()  # forces materialisation of CLS output
            times.append(time.perf_counter() - t0)
    imgs = BATCH * TIMED_BATCHES
    per_img = [t / imgs for t in times]
    dim = hidden
    arr = np.zeros((1000, dim), dtype=np.float32)
    t0 = time.perf_counter()
    p = BENCH_DIR / f"_storage_probe_{arch.replace('/', '_')}.npy"
    np.save(p, arr, allow_pickle=False)
    t_store = time.perf_counter() - t0
    size_bytes = p.stat().st_size
    p.unlink()
    rec = {
        "arch": arch, "params_M": round(n_params / 1e6, 1), "dim": dim, "patch": patch,
        "tokens": (224 // patch) ** 2 + 1, "batch": BATCH, "timed_images_per_repeat": imgs,
        "torch": torch.__version__, "threads": torch.get_num_threads(),
        "cpu": platform.processor(), "python": platform.python_version(),
        "load_construct_s": round(t_load, 3),
        "inference_img_per_s_median": round(1 / statistics.median(per_img), 3),
        "inference_img_per_s_min": round(1 / max(per_img), 3),
        "inference_img_per_s_max": round(1 / min(per_img), 3),
        "store_1000_rows_s": round(t_store, 4), "store_bytes_per_row": dim * 4,
        "peak_working_set_mb": round(peak_working_set_mb(), 1),
        "weights": "RANDOM_INIT_TIMING_ONLY", "input": "real cached ZEN45 patches",
        "patch_file_size_bytes": patch_file.stat().st_size,
    }
    return rec


def drive():
    BENCH_DIR.mkdir(parents=True, exist_ok=True)
    recs = []
    for arch in ARCHS:
        cmd = [sys.executable, "-B", "-m", "streams.vision.bench", "--run", arch]
        res = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=3000)
        if res.returncode != 0:
            print(arch, "FAILED", res.stderr[-800:])
            recs.append({"arch": arch, "error": res.stderr[-300:]})
            continue
        rec = json.loads(res.stdout.strip().splitlines()[-1])
        recs.append(rec)
        print(arch, rec["inference_img_per_s_median"], "img/s", rec["peak_working_set_mb"], "MB")
    rows = []
    for rec in recs:
        if "error" in rec:
            rows.append(rec)
            continue
        ips = rec["inference_img_per_s_median"]
        for k, n in COUNTS.items():
            rec[f"hours_{k}_median"] = round(n / ips / 3600, 2)
            rec[f"hours_{k}_range"] = f"{round(n / rec['inference_img_per_s_max'] / 3600, 2)}-{round(n / rec['inference_img_per_s_min'] / 3600, 2)}"
        rows.append(rec)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    (BENCH_DIR / "last_run.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    print("wrote", OUT_CSV)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run")
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args()
    if a.run:
        BENCH_DIR.mkdir(parents=True, exist_ok=True)
        print(json.dumps(run_one(a.run)))
    elif a.all:
        drive()
    else:
        ap.error("choose --run or --all")


if __name__ == "__main__":
    main()
