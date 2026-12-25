"""GPU worker: crop cells or tiles from a local copy of the image and embed each crop twice, frozen and with the adapters.

Crop: vm/prep.py and vm/grid.py (the same rule). Frozen: vm/embed.py then the basis as in vm/export.py and grid.embed. LoRA: deep.Tuner.features.
"""

import numpy as np
import torch

import common as C
import queue_

SIDE, UM, BATCH = C.SIDE, C.UM, 256


class Crops(torch.utils.data.Dataset):
    def __init__(self, image, he, px):
        self.image, self.he, self.w, self.s = image, he, SIDE * UM / px, None

    def __len__(self):
        return len(self.he)

    def __getitem__(self, k):
        import openslide
        from PIL import Image
        if self.s is None:
            self.s = openslide.OpenSlide(self.image)
        (x, y), w = self.he[k], self.w
        r = self.s.read_region((int(round(x - w / 2)), int(round(y - w / 2))), 0, (int(round(w)),) * 2).convert("RGB")
        return torch.from_numpy(np.array(r.resize((SIDE, SIDE), Image.BICUBIC))[112:336, 112:336])


class Nets:
    def __init__(self):
        from deep import LoRA
        from embed import setup
        torch.backends.cuda.matmul.allow_tf32 = True
        b = np.load(C.STORED / "basis.npz")
        self.m64, self.sd64, self.V64 = (torch.tensor(b[k], device="cuda").double() for k in ("mean", "sd", "V"))
        self.m, self.sd, self.V = (torch.tensor(b[k], device="cuda", dtype=torch.float32) for k in ("mean", "sd", "V"))
        _, self.frozen = setup("uni2h")
        net, self.tuned = setup("uni2h")
        for p in net.parameters():
            p.requires_grad_(False)
        for blk in net.blocks:                                 # as in deep.Tuner
            blk.attn.qkv, blk.attn.proj = LoRA(blk.attn.qkv), LoRA(blk.attn.proj)
            blk.mlp.fc1, blk.mlp.fc2 = LoRA(blk.mlp.fc1), LoRA(blk.mlp.fc2)
        state = torch.load(C.STORED / "adapters.pt", map_location="cpu")
        want = {n for n, p in net.named_parameters() if p.requires_grad}
        missing, extra = net.load_state_dict(state, strict=False)
        if extra or set(state) != want:
            raise SystemExit(f"adapters do not fit: {len(state)} stored, {len(want)} wanted, {len(extra)} unknown")
        net.cuda().eval()

    @torch.inference_mode()
    def __call__(self, a):
        x = a.cuda(non_blocking=True)
        with torch.autocast("cuda", torch.bfloat16):
            f = self.frozen(x).half()
            h = self.tuned(x)
        return f, (h.float() - self.m) / self.sd @ self.V


def handle(nets, job):
    i, kind, lo, hi = job["id"], job["kind"], job["lo"], job["hi"]
    if kind == "cells":
        z = np.load(C.PB / f"cells/{i}.npz")
        he, old = z["he"], z["old_row"]
        order = np.lexsort((he[:, 0], he[:, 0] // 1024, he[:, 1] // 1024))       # neighbours read the same image tiles
        rows = order[lo:hi]
    else:
        he = np.load(C.WORK / f"tiles/{i}.npz")["he"]
        rows = np.arange(lo, hi)
    load = torch.utils.data.DataLoader(Crops(C.local(job["image"]), he[rows], job["px"]), batch_size=BATCH, num_workers=11, pin_memory=True, prefetch_factor=3)
    F, L = [], []
    for a in load:
        f, l = nets(a)
        F.append(f)
        L.append(l.half() if kind == "cells" else l)
    with torch.inference_mode():
        f = torch.cat(F).double()
        f = (f - nets.m64) / nets.sd64 @ nets.V64
        f = (f.half() if kind == "cells" else f.float()).cpu().numpy()
        l = torch.cat(L).cpu().numpy()
    if len(f) != len(rows) or len(l) != len(rows) or not (np.isfinite(f).all() and np.isfinite(l).all()):
        raise ValueError("bad features")
    note = {}
    if kind == "cells":
        have = np.flatnonzero(old[rows] >= 0)
        if len(have):
            at = old[rows][have]
            for name, new, path in (("frozen", f, C.STORED / f"features/uni2h_56/{i}.npy"), ("lora", l, C.STORED / f"lora/{i}.npy")):
                a, b = new[have].astype(np.float64), np.load(path)[at].astype(np.float64)
                cos = (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))
                note[f"{name}_cos_min"], note["stored"] = round(float(cos.min()), 6), int(len(have))
    C.savez(C.PB / f"parts/{i}/{kind}_{lo:08d}.npz", rows=rows, frozen=f, lora=l)
    return note


if __name__ == "__main__":
    nets = Nets()
    print("networks ready", flush=True)
    queue_.serve({"cells", "wide"}, lambda job: handle(nets, job))
