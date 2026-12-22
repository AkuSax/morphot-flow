"""H18a: stain normalization on pixels, then the encoder. Statistics come from each section's own images, never from RNA.

python stain.py DATA OUT ENCODER:FOV macenko|reinhard ...   saves OUT/ENC_FOV_METHOD/ID.npy like embed.py
python stain.py test                                        known stains are recovered, and a section at the reference is unchanged
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch

HE_REF = torch.tensor([[0.5626, 0.2159], [0.7201, 0.8012], [0.4062, 0.5581]])      # reference of Macenko et al. 2009, as in common tools
MAX_REF = torch.tensor([1.9705, 1.0308])
IO, BETA = 240.0, 0.15
LMS = torch.tensor([[0.3811, 0.5783, 0.0402], [0.1967, 0.7244, 0.0782], [0.0241, 0.1288, 0.8444]])   # Reinhard et al. 2001
LAB = torch.diag(torch.tensor([3 ** -.5, 6 ** -.5, 2 ** -.5])) @ torch.tensor([[1., 1, 1], [1, 1, -2], [1, -1, 0]])


def od(x):
    return -torch.log((x.float() + 1) / IO)


def macenko_fit(px):
    """px: pixels x 3, 0 to 255. Returns the stain matrix (H, E) and the 99th percentile of each concentration."""
    o = od(px)
    t = o[(o >= BETA).all(1)]
    if len(t) < 1000:
        return None
    w, V = torch.linalg.eigh(torch.cov(t.T))
    if w[1] < 1e-6:                                     # one colour only: no plane to split
        return None
    V = V[:, 1:] * torch.sign(V[:, 1:].sum(0))          # main direction positive, so the angle never wraps at 180 degrees
    p = t @ V
    phi = torch.atan2(p[:, 1], p[:, 0])
    lo, hi = torch.quantile(phi, torch.tensor([.01, .99], device=px.device))
    a, b = (V @ torch.stack([torch.cos(f), torch.sin(f)]) for f in (lo, hi))
    a, b = (v * torch.sign(v.sum()) for v in (a, b))
    HE = torch.stack([a, b] if a[0] > b[0] else [b, a], 1)
    if torch.linalg.cond(HE) > 50:
        return None
    top = torch.quantile(o @ torch.linalg.pinv(HE).T, .99, dim=0)
    return (HE, top) if (top > 1e-3).all() else None


def macenko(x, fit):
    """x: batch x H x W x 3 uint8 -> normalized, same type."""
    if fit is None:
        return x
    HE, top = fit
    C = od(x).reshape(-1, 3) @ torch.linalg.pinv(HE).T
    C = C * (MAX_REF.to(C) / top)
    return (IO * torch.exp(-C @ HE_REF.to(C).T)).clamp(0, 255).round().to(torch.uint8).view(x.shape)


def lab(x):
    return torch.log10((x.float() + 1) @ LMS.to(x.device).T) @ LAB.to(x.device).T


def reinhard_fit(px):
    t = px[(od(px) >= BETA).any(1)]
    v = lab(t if len(t) >= 1000 else px)
    return v.mean(0), v.std(0).clamp_min(1e-3)


def reinhard(x, fit, ref):
    v = (lab(x) - fit[0]) / fit[1] * ref[1] + ref[0]
    v = 10 ** (v @ torch.linalg.inv(LAB).to(v).T) @ torch.linalg.inv(LMS).to(v).T - 1
    return v.clamp(0, 255).round().to(torch.uint8)


def pixels(data, i, fov, n=400):
    """A million pixels from n random cells of the section."""
    a, dense = np.load(data / f"{i}.{fov}.npy", mmap_mode="r"), np.load(data / f"{i}.cells.npz")["dense"]
    rng, spread = np.random.default_rng(0), np.flatnonzero(~dense)
    k = np.sort(rng.choice(spread, min(n, len(spread)), replace=False))
    x = np.stack([a[j] for j in k]).reshape(-1, 3)
    return torch.tensor(x[rng.choice(len(x), min(len(x), 1_000_000), replace=False)])


@torch.inference_mode()
def main(data, out, job, methods):
    from embed import FP16, batches, setup
    data, (name, fov), dev = Path(data), job.split(":"), "cuda"
    ids = sorted(p.stem for p in data.glob("*.done"))
    px = {i: pixels(data, i, fov).to(dev) for i in ids}
    refs = [reinhard_fit(px[i]) for i in ids]
    if len(refs) != 60:
        raise ValueError("the Reinhard reference is the mean of the 60 HEST sections (images only, like the component basis)")
    ref = torch.stack([r[0] for r in refs]).mean(0), torch.stack([r[1] for r in refs]).mean(0)
    net, run = setup(name)
    kind = torch.float16 if name in FP16 else torch.bfloat16
    for m in methods:
        d, t0, fits = Path(out) / f"{name}_{fov}_{m}", time.time(), {}
        d.mkdir(parents=True, exist_ok=True)
        for i in ids:
            fit = macenko_fit(px[i][torch.randperm(len(px[i]), generator=torch.Generator(dev).manual_seed(0), device=dev)[:200_000]]) if m == "macenko" else reinhard_fit(px[i])
            fits[i] = None if fit is None else [v.tolist() for v in fit]
            if (d / f"{i}.npy").exists():
                continue
            a, f = np.load(data / f"{i}.{fov}.npy", mmap_mode="r"), []
            for x in batches(a, 256):
                x = macenko(x, fit) if m == "macenko" else reinhard(x, fit, ref)
                with torch.autocast("cuda", kind):
                    f.append(run(x).half())
            f = torch.cat(f).cpu().numpy()
            if len(f) != len(a) or not np.isfinite(f).all():
                raise ValueError(f"{m} {i}: bad features")
            np.save(d / "tmp.npy", f)
            os.replace(d / "tmp.npy", d / f"{i}.npy")
        (d / "fits.json").write_text(json.dumps(dict(fits=fits, ref=[v.tolist() for v in ref])))
        print(job, m, "not fitted:", [i for i in ids if fits[i] is None], round(time.time() - t0), "s", flush=True)


def test():
    g = torch.Generator().manual_seed(0)
    true = torch.tensor([[.65, .10], [.70, .95], [.29, .30]])
    true = true / true.norm(dim=0)
    n = 200_000
    C = torch.stack([torch.distributions.Gamma(2., 3.).sample((n,)), torch.distributions.Gamma(2., 4.).sample((n,))]) * 1.0
    C[0, :n // 8], C[1, n // 8:n // 4] = 0, 0                                      # some pure pixels, as in tissue
    x = (IO * torch.exp(-(true @ C)).T).clamp(0, 255)
    HE, top = macenko_fit(x)
    print("stain vectors, cosine with the truth", (HE * true).sum(0).tolist())
    y = macenko(x[None, None], (HE, top))[0, 0]
    HE2, top2 = macenko_fit(y.float())
    print("after normalization, cosine with the reference", (HE2 * HE_REF / HE_REF.norm(dim=0)).sum(0).tolist(), "tops", top2.tolist())
    ref = macenko((IO * torch.exp(-(HE_REF @ (C / torch.quantile(C, .99, dim=1)[:, None] * MAX_REF[:, None])).T)).clamp(0, 255)[None, None], (HE_REF, MAX_REF))
    base = (IO * torch.exp(-(HE_REF @ (C / torch.quantile(C, .99, dim=1)[:, None] * MAX_REF[:, None])).T)).clamp(0, 255)
    print("reference section unchanged, largest pixel change", float((ref[0, 0].float() - base).abs().max()))
    f = reinhard_fit(x)
    z = reinhard(x, f, f)
    print("Reinhard to itself, largest pixel change", float((z.float() - x).abs().max()))
    # plain NumPy version of Macenko on the same pixels
    o = -np.log((x.numpy().astype(float) + 1) / IO)
    t = o[(o >= BETA).all(1)]
    V = np.linalg.eigh(np.cov(t.T))[1][:, 1:]
    V = V * np.sign(V.sum(0))
    p = np.arctan2((t @ V)[:, 1], (t @ V)[:, 0])
    v = [V @ np.array([np.cos(q), np.sin(q)]) for q in np.percentile(p, [1, 99])]
    v = [q * np.sign(q.sum()) for q in v]
    H = np.array(v if v[0][0] > v[1][0] else v[::-1]).T
    print("against NumPy", float(np.abs(H - HE.numpy()).max()))


if __name__ == "__main__":
    test() if sys.argv[1] == "test" else main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
