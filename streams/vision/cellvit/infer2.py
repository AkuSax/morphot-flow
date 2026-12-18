"""Stage 2a retest inference on ready-made 1024 px tiles. Same forward pass as infer.py, plus CellViT-256.

    python infer2.py --code CellViT --ckpt X.pth --tiles tiles2.npz --out DIR [--part i --parts n]
"""
import argparse, hashlib, json, sys, time, types
from pathlib import Path

import numpy as np


def load_model(code, ckpt):
    import torch
    sys.path.insert(0, str(Path(code).resolve()))
    stub = types.ModuleType("cell_segmentation.utils.post_proc_cellvit"); stub.DetectionCellPostProcessor = None
    for name in ("cell_segmentation", "cell_segmentation.utils"):
        m = types.ModuleType(name); m.__path__ = []; sys.modules[name] = m
    sys.modules[stub.__name__] = stub
    from models.segmentation.cell_segmentation.cellvit import CellViT256, CellViTSAM
    c = torch.load(ckpt, map_location="cpu", weights_only=True, mmap=True); conf = c["config"]
    kw = dict(num_nuclei_classes=conf["data.num_nuclei_classes"], num_tissue_classes=conf["data.num_tissue_classes"],
              regression_loss=conf.get("model.regression_loss", False))
    if c["arch"] == "CellViT256":
        model = CellViT256(model256_path=None, **kw)
    elif c["arch"] == "CellViTSAM":
        model = CellViTSAM(model_path=None, vit_structure=conf["model.backbone"], **kw)
    else:
        raise SystemExit(f"unexpected architecture {c['arch']}")
    model.load_state_dict(c["model_state_dict"], strict=True)
    info = {"arch": c["arch"], "amp": bool(conf.get("training.mixed_precision", False)),
            "mean": conf.get("transformations.normalize.mean", [0.5] * 3), "std": conf.get("transformations.normalize.std", [0.5] * 3)}
    return model.eval(), info


def main():
    import torch
    p = argparse.ArgumentParser()
    for a in ("code", "ckpt", "tiles", "out"):
        p.add_argument("--" + a, required=True)
    p.add_argument("--part", type=int, default=0); p.add_argument("--parts", type=int, default=1)
    a = p.parse_args(); dev = "cuda" if torch.cuda.is_available() else "cpu"
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    model, info = load_model(a.code, a.ckpt); model.to(dev)
    z = np.load(a.tiles, mmap_mode=None); ix = np.arange(len(z["names"]))[a.part::a.parts]; ims = z["images"][ix]; names = z["names"][ix]
    mean, std = (torch.tensor(info[k], device=dev).view(1, 3, 1, 1) for k in ("mean", "std")); sec = 0.0
    for n, im in zip(names, ims):
        f = out / f"{n}.npz"
        if f.is_file():
            continue
        t = time.time(); x = torch.from_numpy(im[None]).to(dev).permute(0, 3, 1, 2).float().div_(255).sub_(mean).div_(std)
        with torch.inference_mode(), torch.autocast(dev, dtype=torch.float16, enabled=info["amp"] and dev == "cuda"):
            o = model(x)
        r = {"type": o["nuclei_type_map"].argmax(1)[0].to(torch.uint8).cpu().numpy(),
             "binary": o["nuclei_binary_map"].argmax(1)[0].to(torch.uint8).cpu().numpy(), "hv": o["hv_map"][0].half().cpu().numpy()}
        sec += time.time() - t; tmp = out / f"{n}.tmp.npz"; np.savez_compressed(tmp, **r); tmp.replace(f)
    h = hashlib.sha256()
    with open(a.ckpt, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    info.update(checkpoint=Path(a.ckpt).name, checkpoint_sha256=h.hexdigest(), tiles=len(names), forward_s=sec, device=dev, torch=torch.__version__)
    (out / f"run_{a.part}.json").write_text(json.dumps(info, indent=1)); print(info["checkpoint"], a.part, len(names), round(sec), "s")


if __name__ == "__main__":
    main()
