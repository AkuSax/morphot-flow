"""H24, GPU part: the two networks of H18 trained once on all 60 HEST sections, for the new studies.

python deep_all.py X_HEST X_NEW FEATURES BASIS OUT

Settings come from the folds of H18: ridge penalty 1e6 in every fold; adapters with learning rate 3e-4 and two epochs, small network with 1,024 units,
dropout 0.5, learning rate 3e-4 and three epochs, each the choice of most folds. X: ID.json, ID.cells.npz, ID.counts.npz, ID.56.npy (recrop.py), ID.done.
No RNA of a new section is read here. Writes OUT/head.npz, adapters.pt, mlp.pt and OUT/lora/ID.npy for all cells of all sections (512 HEST components, float16).
"""
import sys
import time
from pathlib import Path

import numpy as np
import torch

import deep

ALPHA, LR, EPOCHS, SMALL = 1e6, 3e-4, 2.0, dict(width=1024, drop=.5, lr=3e-4, wd=.05, epochs=3)


def main(x, new, feats, basis, out):
    I, out, t0 = deep.info(x), Path(out), time.time()
    (out / "lora").mkdir(parents=True, exist_ok=True)
    ids = sorted(I)
    if len(ids) != 60:
        raise SystemExit("not all of HEST")
    q = deep.Tuner(x, feats, basis, ids, [], ALPHA, I)
    if not (out / "mlp.pt").exists():
        S, Z, names, _ = deep.prepare(x, feats, basis, ids, [])
        net = deep.fit_mlp(S, Z, names, ids, SMALL, deep.ridge([S[i] for i in ids], Z, names, ALPHA), ALPHA)
        torch.save(dict(state={k: v.cpu() for k, v in net.state_dict().items()}, genes=names, **SMALL), out / "mlp.pt")
        print("small network", round(time.time() - t0), "s", flush=True)
        del S, Z, net
        torch.cuda.empty_cache()
    q.train(LR, EPOCHS, keep=out / "last")
    np.savez(out / "head.npz", W=q.head.detach().cpu().numpy(), W0=q.W0.cpu().numpy(), genes=np.array(q.names))
    torch.save({n: p.detach().cpu() for n, p in q.net.named_parameters() if p.requires_grad}, out / "adapters.pt")
    print("trained", round(time.time() - t0), "s", flush=True)
    for d in (new, x):
        for p in sorted(Path(d).glob("*.56.npy")):
            i = p.name[:-7]
            if not (out / f"lora/{i}.npy").exists():
                q.crops[i] = np.load(p, mmap_mode="r")
                np.save(out / f"lora/{i}.npy", q.embed(i, np.arange(len(q.crops[i]))).half().cpu().numpy())
    print("DONE", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:6])
