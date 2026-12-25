"""UNI2-h features (MoLF's extractor) and MoLF predictions of the native spots.

python vm_gpu.py ID [ID ...]     writes /ssd/p1/features/ID.npy (float32, 1,536) and /ssd/p1/molf/ID.npz (1,386 genes, float16)

Reuses the audited loaders of explore/v2/molf_audit unchanged. s0, s1: exact upstream sampling (Euler, 2 steps, guidance 2, one draw, seed 2025).
m0, m1: mean of the five draws 2025..2029, the setting of the earlier audit's headline. Spots enter in raster order as one sequence.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

import vm_extract_uni2h as X
import vm_run_molf as M

O, OLD = Path("/ssd/p1"), Path("/ssd/p1_mask1")
LIMIT = 20900                                   # MoLF's position table has 21,000 entries


@torch.inference_mode()
def features(ids):
    todo = [i for i in ids if not (O / f"features/{i}.npy").exists()]
    if not todo:
        return
    net = X.load_uni2h_exact()
    mean, std = (torch.tensor(v, device="cuda").view(1, 3, 1, 1) for v in (X.IMAGENET_MEAN, X.IMAGENET_STD))
    fwd = lambda u: net((u.permute(0, 3, 1, 2).float() / 255 - mean) / std).float()
    for i in todo:
        while not (O / f"spots/{i}.json").exists() and not Path("/ssd/BUILD_DONE").exists():
            time.sleep(3)
        if not (O / f"spots/{i}.json").exists():
            print("NO SPOTS", i, flush=True)
            continue
        t, P = time.time(), np.load(O / f"patches/{i}.npy", mmap_mode="r")
        # float32 with TF32 products; bf16 fell to cosine 0.9989 on a pilot section. Strict float32 is the reference on 64 patches of every section
        u = torch.from_numpy(np.array(P[:: max(1, len(P) // 64)][:64])).cuda()
        torch.backends.cuda.matmul.allow_tf32 = False
        a = fwd(u)
        torch.backends.cuda.matmul.allow_tf32 = True
        c = torch.nn.functional.cosine_similarity(a, fwd(u)).min().item()
        assert c > .9999, c
        # a spot of an earlier mask has the same pixels and keeps its features; the pixels are compared
        Z, need = np.empty((len(P), 1536), np.float32), np.ones(len(P), bool)
        if (OLD / f"features/{i}.npy").exists():
            at = {tuple(k): j for j, k in enumerate(np.load(OLD / f"spots/{i}.npz")["grid"].tolist())}
            m = np.array([at.get(tuple(k), -1) for k in np.load(O / f"spots/{i}.npz")["grid"].tolist()])
            Q, need = np.load(OLD / f"patches/{i}.npy", mmap_mode="r"), m < 0
            assert all(np.array_equal(P[a], Q[m[a]]) for a in np.flatnonzero(m >= 0))
            Z[~need] = np.load(OLD / f"features/{i}.npy")[m[~need]]
        if need.any():
            Z[need] = np.concatenate([fwd(u).cpu().numpy() for u in X.batch_iter(P[need], 256)])
        assert Z.shape == (len(P), 1536) and np.isfinite(Z).all() and Z.std() > .01
        np.save(O / f"features/{i}.npy", Z.astype(np.float32))
        print(i, "features", Z.shape, "new", int(need.sum()), "lowest cosine", round(c, 7), round(time.time() - t), "s", flush=True)


def molf(ids):
    todo = [i for i in ids if (O / f"features/{i}.npy").exists() and not (O / f"molf/{i}.npz").exists()]
    out = {i: {} for i in todo}
    for s in "01" if todo else "":
        net, info = M.build_molf_model(f"/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_{s}.pt", f"/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_{s}.pth", torch.device("cuda"))
        for i in todo:
            t, Z = time.time(), np.load(O / f"features/{i}.npy")
            parts = np.array_split(np.arange(len(Z)), -(-len(Z) // LIMIT))
            go = lambda seeds: np.concatenate([M.sample_molf(net, Z[p], M.SECTION_ONCOTREE[i], "cuda", 2.0, 2, seeds) for p in parts])
            one = go((2025,))
            five = (one + 4 * go((2026, 2027, 2028, 2029))) / 5
            assert np.isfinite(five).all() and one.shape == (len(Z), 1386)
            out[i][f"s{s}"], out[i][f"m{s}"] = one.astype(np.float16), five.astype(np.float16)
            print(i, "molf split", s, one.shape, "sequences", len(parts), "sd over spots", round(float(one.std(0).mean()), 3), round(time.time() - t, 1), "s", flush=True)
        del net
        torch.cuda.empty_cache()
    for i in todo:
        np.savez(O / f"molf/{i}.npz", **out[i])


if __name__ == "__main__":
    for d in ("features", "molf"):
        (O / d).mkdir(parents=True, exist_ok=True)
    features(sys.argv[1:])
    molf(sys.argv[1:])

