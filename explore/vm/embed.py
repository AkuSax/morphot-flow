"""Embed every prepared crop. Resumes by sample.

python embed.py DATA OUT ENCODER:FOV ...    FOV 56 (centre, 0.25 um/px) or 112 (0.5 um/px)
Saves OUT/ENC_FOV/ID.npy, float16: class token then mean of the central patch tokens (about 14 um at FOV 56).
"""
import os
import queue
import sys
import threading
import time
from pathlib import Path

import numpy as np
import torch

IMAGENET = ((0.485, 0.456, 0.406), (0.229, 0.224, 0.225))
HOPT = ((0.707223, 0.578729, 0.703617), (0.211883, 0.230117, 0.177517))
HALF = ((0.5,) * 3, (0.5,) * 3)
FP16 = {"virchow2", "dinov2l"}                            # their features move in bf16 (cosine under 0.999), not in fp16


def model(name):
    """Returns module, (mean, std), number of prefix tokens, patch grid side."""
    import timm
    from transformers import AutoModel
    if name == "phikon":
        from transformers import ViTModel
        return ViTModel.from_pretrained("owkin/phikon", add_pooling_layer=False), IMAGENET, 1, 14
    if name == "midnight":
        return AutoModel.from_pretrained("kaiko-ai/midnight"), HALF, 1, 16
    if name == "dinov2l":
        return AutoModel.from_pretrained("facebook/dinov2-large"), IMAGENET, 1, 16
    if name == "uni2h":
        return timm.create_model("hf-hub:MahmoodLab/UNI2-h", pretrained=True, img_size=224, patch_size=14, depth=24, num_heads=24,
                                 init_values=1e-5, embed_dim=1536, mlp_ratio=2.66667 * 2, num_classes=0, no_embed_class=True,
                                 mlp_layer=timm.layers.SwiGLUPacked, act_layer=torch.nn.SiLU, reg_tokens=8, dynamic_img_size=True), IMAGENET, 9, 16
    if name == "virchow2":
        return timm.create_model("hf-hub:paige-ai/Virchow2", pretrained=True, mlp_layer=timm.layers.SwiGLUPacked,
                                 act_layer=torch.nn.SiLU), IMAGENET, 5, 16
    if name == "hopt1":
        return timm.create_model("hf-hub:bioptimus/H-optimus-1", pretrained=True, init_values=1e-5, dynamic_img_size=False), HOPT, 5, 16
    raise ValueError(name)


def setup(name):
    net, (m, s), pre, g = model(name)
    m, s = (torch.tensor(v, device="cuda").view(1, 3, 1, 1) for v in (m, s))
    grid = torch.arange(g * g).view(g, g)[g // 2 - 2:g // 2 + 2, g // 2 - 2:g // 2 + 2].reshape(-1) + pre   # central 4 x 4 tokens
    net = net.eval().cuda()

    def run(x):
        x = (x.permute(0, 3, 1, 2).float() / 255 - m) / s
        h = net.forward_features(x) if hasattr(net, "forward_features") else net(pixel_values=x).last_hidden_state
        return torch.cat([h[:, 0], h[:, grid].mean(1)], 1).float()
    return net, run


def batches(a, size):
    """Read ahead on a thread so the GPU never waits for the disk."""
    q = queue.Queue(8)

    def work():
        for k in range(0, len(a), size):
            q.put(torch.from_numpy(np.array(a[k:k + size])).pin_memory())
        q.put(None)
    threading.Thread(target=work, daemon=True).start()
    while (x := q.get()) is not None:
        yield x.cuda(non_blocking=True)


@torch.inference_mode()
def main(data, out, jobs):
    data, out = Path(data), Path(out)
    ids = sorted((p.stem for p in data.glob("*.done")), reverse="REVERSE" in os.environ)
    torch.backends.cuda.matmul.allow_tf32 = True
    for job in jobs:
        name, fov = job.split(":")
        net, run = setup(name)
        kind = torch.float16 if name in FP16 else torch.bfloat16
        d = out / f"{name}_{fov}"
        d.mkdir(parents=True, exist_ok=True)
        x = torch.from_numpy(np.array(np.load(data / f"{ids[0]}.{fov}.npy", mmap_mode="r")[:64])).cuda()
        full = run(x)
        with torch.autocast("cuda", kind):
            half = run(x)
        cos = torch.nn.functional.cosine_similarity(full, half).min().item()
        print(job, str(kind)[6:], "against fp32, lowest cosine", round(cos, 6), flush=True)
        if cos < 0.999:
            raise ValueError("half precision changes the features")
        t0, seen = time.time(), 0
        for i in ids:
            if (d / f"{i}.npy").exists():
                continue
            a = np.load(data / f"{i}.{fov}.npy", mmap_mode="r")
            with torch.autocast("cuda", kind):
                f = torch.cat([run(x).half() for x in batches(a, 256)]).cpu().numpy()
            if len(f) != len(a) or not np.isfinite(f).all():
                raise ValueError(f"{job} {i}: bad features")
            np.save(d / "tmp.npy", f)
            os.replace(d / "tmp.npy", d / f"{i}.npy")
            seen += len(f)
        print(job, len(ids), "samples", round(seen / max(time.time() - t0, 1)), "crops/s", round(time.time() - t0), "s", flush=True)
        del net, run
        torch.cuda.empty_cache()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
