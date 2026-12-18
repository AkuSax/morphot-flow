"""Throughput benchmark of one frozen encoder on a small B1 tile subset. No evaluation.

    python -m phase2.b1.encoder_bench OUT WEIGHTS_DIR --sha256 HEX [--n 64] [--batch 16]

Tiles are the B1 kept tiles (256 px at 0.2125 µm, 54.4 µm). They are resized to 224 px
(0.243 µm/px) and normalised with the model card's mean and std (0.5, 0.5, 0.5). The
embedding is [CLS, mean patch token] as the card shows. Writes timings and shapes only;
embeddings stay in ignored scratch and are not used for any decision.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import time

import numpy as np

from phase2.b1 import overlays

MEAN = STD = (0.5, 0.5, 0.5)


def tile_boxes(row_ids, n):
    out = {}
    for i, rid in enumerate(row_ids[:n]):
        _, x, y, s = rid.rsplit(":", 3)
        x0, y0, size = int(x[1:]), int(y[1:]), int(s[1:])
        out[i] = (x0, x0 + size, y0, y0 + size)
    return out


def preprocess(tiles, size=224):
    import torch
    import torch.nn.functional as F
    t = torch.from_numpy(np.stack(tiles)).permute(0, 3, 1, 2).float() / 255.0
    t = F.interpolate(t, size=(size, size), mode="bilinear", antialias=True, align_corners=False)
    m = torch.tensor(MEAN).view(1, 3, 1, 1)
    s = torch.tensor(STD).view(1, 3, 1, 1)
    return (t - m) / s


def bench(out, weights, sha256, n, batch, threads):
    import torch
    from transformers import AutoModel
    out, weights = Path(out), Path(weights)
    h = hashlib.sha256()
    with open(weights / "model.safetensors", "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    if h.hexdigest() != sha256:
        raise SystemExit("checkpoint hash mismatch")
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    e = next(e for e in manifest["samples"] if (out / "run1" / e["sample"] / "row_ids.txt").exists()
             and (out / "inputs" / e["sample"] / e["files"]["he"]["name"]).exists())
    rows = (out / "run1" / e["sample"] / "row_ids.txt").read_text(encoding="utf-8").split("\n")
    t0 = time.perf_counter()
    crops = overlays.crops_from_tiff(out / "inputs" / e["sample"] / e["files"]["he"]["name"],
                                     tile_boxes(rows, n))
    t_read = time.perf_counter() - t0
    torch.set_num_threads(threads)
    t0 = time.perf_counter()
    model = AutoModel.from_pretrained(str(weights)).eval()
    t_load = time.perf_counter() - t0
    x = preprocess([crops[i] for i in sorted(crops)])
    feats, times = [], []
    with torch.inference_mode():
        model(pixel_values=x[:2])  # warm-up, not timed
        for i in range(0, len(x), batch):
            t = time.perf_counter()
            o = model(pixel_values=x[i:i + batch]).last_hidden_state
            feats.append(torch.cat([o[:, 0], o[:, 1:].mean(1)], -1).numpy())
            times.append((time.perf_counter() - t, len(o)))
    emb = np.concatenate(feats).astype(np.float32)
    np.save(out / "encoders" / "bench_embeddings.npy", emb)
    total = sum(t for t, _ in times)
    params = sum(p.numel() for p in model.parameters())
    res = dict(checkpoint_sha256=sha256, params=params, n_tiles=len(emb), batch=batch, threads=threads,
               tile_px_in=256, tile_px_model=224, um_per_px_model=256 * 0.2125 / 224,
               embed_dim=int(emb.shape[1]), finite=bool(np.isfinite(emb).all()),
               read_s=round(t_read, 2), load_s=round(t_load, 2), infer_s=round(total, 2),
               tiles_per_s=round(len(emb) / total, 3), device="cpu", torch=torch.__version__,
               cpu=platform.processor(), bytes_per_tile_fp16=int(emb.shape[1]) * 2)
    (out / "encoders" / "bench.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out")
    p.add_argument("weights")
    p.add_argument("--sha256", required=True)
    p.add_argument("--n", type=int, default=64)
    p.add_argument("--batch", type=int, default=16)
    p.add_argument("--threads", type=int, default=os.cpu_count())
    a = p.parse_args(argv)
    print(json.dumps(bench(a.out, a.weights, a.sha256, a.n, a.batch, a.threads)))


if __name__ == "__main__":
    main()
