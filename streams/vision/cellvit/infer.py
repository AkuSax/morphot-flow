"""Stage 2a inference: run one CellViT checkpoint over image tiles and save raw maps. Standalone, GPU or CPU.

Follows cell_segmentation/inference/cell_detection.py of TIO-IKIM/CellViT: same transform, autocast
setting and argmax maps. Post-processing runs later on a CPU, so the GPU only does the forward pass.

    python infer.py --code CellViT --ckpt X.pth --tiles tiles.npz --res 0.5|0.25 --out DIR [--limit N]
tiles.npz holds images (N, 960, 960, 3) uint8 at 0.5 um/px. At 0.25 um/px each tile is doubled
(bicubic) and covered by four overlapping 1024 px windows.
"""
import argparse, hashlib, json, sys, time, types
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

PAD = 32       # 0.5 um/px: reflect 960 -> 1024
OFF = (0, 896)  # 0.25 um/px: window offsets inside the doubled 1920 px tile


def windows(tile, res):
    """Returns [(name, uint8 1024x1024x3)]."""
    if res == 0.5:
        return [("w0", np.pad(tile, ((PAD, PAD), (PAD, PAD), (0, 0)), mode="reflect"))]
    from PIL import Image
    big = np.asarray(Image.fromarray(tile).resize((1920, 1920), Image.BICUBIC))
    return [(f"w{i}{j}", big[y:y + 1024, x:x + 1024]) for i, y in enumerate(OFF) for j, x in enumerate(OFF)]


def load_model(code, ckpt):
    import torch
    sys.path.insert(0, str(Path(code).resolve()))
    stub = types.ModuleType("cell_segmentation.utils.post_proc_cellvit")   # not needed for the forward pass
    stub.DetectionCellPostProcessor = None
    for name in ("cell_segmentation", "cell_segmentation.utils"):
        m = types.ModuleType(name); m.__path__ = []; sys.modules[name] = m
    sys.modules[stub.__name__] = stub
    from models.segmentation.cell_segmentation.cellvit import CellViTSAM
    c = torch.load(ckpt, map_location="cpu", weights_only=True, mmap=True)
    conf = c["config"]; get = lambda k, d=None: conf.get(k, d)
    if c["arch"] != "CellViTSAM":
        raise SystemExit(f"unexpected architecture {c['arch']}")
    model = CellViTSAM(model_path=None, num_nuclei_classes=get("data.num_nuclei_classes"),
                       num_tissue_classes=get("data.num_tissue_classes"), vit_structure=get("model.backbone"),
                       regression_loss=get("model.regression_loss", False))
    model.load_state_dict(c["model_state_dict"], strict=True)
    info = {"arch": c["arch"], "backbone": get("model.backbone"), "amp": bool(get("training.mixed_precision", False)),
            "mean": get("transformations.normalize.mean", [0.5] * 3), "std": get("transformations.normalize.std", [0.5] * 3),
            "nuclei_types": {k.split(".")[-1]: v for k, v in conf.items() if k.startswith("dataset_config.nuclei_types.")}}
    return model.eval(), info


def main():
    import torch
    p = argparse.ArgumentParser()
    for a in ("code", "ckpt", "tiles", "out"):
        p.add_argument("--" + a, required=True)
    p.add_argument("--res", type=float, choices=[0.5, 0.25], required=True)
    p.add_argument("--batch", type=int, default=4); p.add_argument("--limit", type=int)
    a = p.parse_args()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    t0 = time.time(); model, info = load_model(a.code, a.ckpt); model.to(dev)
    z = np.load(a.tiles); tiles, names = z["images"][:a.limit], [str(s) for s in z["names"][:a.limit]]
    jobs = [(f"{n}_{w}", im) for n, t in zip(names, tiles) for w, im in windows(t, a.res)]
    mean, std = (torch.tensor(info[k], device=dev).view(1, 3, 1, 1) for k in ("mean", "std"))
    load_s = time.time() - t0; amp = info["amp"] and dev == "cuda"

    def forward(ims):
        x = torch.from_numpy(np.stack(ims)).to(dev).permute(0, 3, 1, 2).float().div_(255).sub_(mean).div_(std)
        with torch.inference_mode(), torch.autocast(dev, dtype=torch.float16, enabled=amp):
            o = model(x)
        return (o["nuclei_type_map"].argmax(1).to(torch.uint8).cpu().numpy(),
                o["nuclei_binary_map"].argmax(1).to(torch.uint8).cpu().numpy(), o["hv_map"].half().cpu().numpy())

    if dev == "cuda":
        forward([im for _, im in jobs[:a.batch]]); torch.cuda.synchronize()     # warm-up, not timed
    sec = 0.0; futs = []
    with ThreadPoolExecutor(8) as ex:
        for i in range(0, len(jobs), a.batch):
            part = jobs[i:i + a.batch]; t = time.time()
            ty, nb, hv = forward([im for _, im in part]); sec += time.time() - t
            futs += [ex.submit(np.savez_compressed, out / f"{n}.npz", type=ty[k], binary=nb[k], hv=hv[k])
                     for k, (n, _) in enumerate(part)]
        [f.result() for f in futs]
    h = hashlib.sha256()
    with open(a.ckpt, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    info.update(checkpoint=Path(a.ckpt).name, checkpoint_sha256=h.hexdigest(), res=a.res, windows=len(jobs),
                tiles=len(tiles), forward_s=sec, windows_per_s=len(jobs) / sec, load_s=load_s, batch=a.batch, device=dev,
                device_name=torch.cuda.get_device_name() if dev == "cuda" else "cpu", torch=torch.__version__,
                peak_gb=torch.cuda.max_memory_allocated() / 1e9 if dev == "cuda" else None, amp_used=amp)
    (out / "run.json").write_text(json.dumps(info, indent=1, default=str))
    print(json.dumps({k: info[k] for k in ("checkpoint", "res", "windows", "forward_s", "windows_per_s", "load_s", "amp_used")}))


if __name__ == "__main__":
    main()
