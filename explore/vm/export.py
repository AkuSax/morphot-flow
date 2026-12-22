"""Shrink features to the ladder's 512 components, to keep at home. python export.py DATA FEATURES OUT ENCODER_FOV ..."""
import sys
from pathlib import Path

import numpy as np
import torch

data, feats, out = map(Path, sys.argv[1:4])
ids = sorted(p.stem for p in data.glob("*.done"))
for e in sys.argv[4:]:
    (out / e).mkdir(parents=True, exist_ok=True)
    keep = {i: ~np.load(data / f"{i}.cells.npz")["dense"] for i in ids}
    get = lambda i: torch.tensor(np.load(feats / e / f"{i}.npy").astype(np.float32), device="cuda").double()
    n = s = q = 0
    for i in ids:                                         # same basis as ladder.load: random cells only
        x = get(i)[torch.tensor(keep[i], device="cuda")]
        n, s, q = n + len(x), s + x.sum(0), q + x.T @ x
    m = s / n
    sd = (q.diagonal() / n - m ** 2).sqrt() + 1e-6
    w, V = torch.linalg.eigh((q - n * m[:, None] * m) / sd / sd[:, None])
    V = V.flip(1)[:, :512]
    for i in ids:
        np.save(out / e / f"{i}.npy", ((get(i) - m) / sd @ V).half().cpu().numpy())
    np.savez(out / e / "basis.npz", mean=m.cpu().numpy(), sd=sd.cpu().numpy(), V=V.cpu().numpy())
    print(e, "variance kept", round(float(w.flip(0)[:512].sum() / w.sum()), 4), flush=True)
