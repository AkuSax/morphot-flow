"""VM stage 3: UNI2-h 1536-d features (audited loader) and MoLF (both splits, frozen oncotree label and Unknown, 8 draws each)."""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
import yaml

import common as C

sys.path.insert(0, str(C.P2))
sys.path.insert(0, str(C.P2.parent / "molf_audit"))
import score_p2 as S  # noqa: E402
import vm_extract_uni2h as X  # noqa: E402
import vm_run_molf as M  # noqa: E402

W = Path("/ssd/work")
LIMIT = 20900


def log(*a):
    print(time.strftime("%H:%M:%S"), "gpu", *a, flush=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 22), b""):
            h.update(c)
    return h.hexdigest()


@torch.inference_mode()
def main():
    man = json.loads((C.P2 / "frozen_gates/model_weights_manifest.json").read_text())
    ver = {}
    for rel, v in man["molf_checkpoints"].items():
        ver[rel] = sha(Path("/ssd/molf_ckpt") / rel)
        assert ver[rel] == v["sha256"], rel
    big = [p for p in Path("/ssd/hf").rglob("*") if p.is_file() and p.stat().st_size == man["uni2h_weights"]["pytorch_model.bin"]["bytes"]]
    ver["uni2h_pytorch_model.bin"] = sha(big[0])
    assert ver["uni2h_pytorch_model.bin"] == man["uni2h_weights"]["pytorch_model.bin"]["sha256"]
    molf_genes = yaml.safe_load(open(C.P2.parent / "molf_audit/molf_genes.yaml"))
    molf_genes = molf_genes if isinstance(molf_genes, list) else molf_genes.get("genes") or list(molf_genes.values())[0]
    up = yaml.safe_load(open("/ssd/MoLF/data/Hallmark/Hallmark_n_HVG50_genes.yaml"))["genes"]
    assert [g.strip().upper() for g in up] == [str(g).strip().upper() for g in molf_genes] and len(up) == 1386
    molf_up = {str(g).strip().upper(): j for j, g in enumerate(molf_genes)}
    json.dump(ver, open("/ssd/work/weights_verified.json", "w"), indent=1)
    log("weights verified")
    net = X.load_uni2h_exact()
    mean, std = (torch.tensor(v, device="cuda").view(1, 3, 1, 1) for v in (X.IMAGENET_MEAN, X.IMAGENET_STD))
    fwd = lambda u: net((u.permute(0, 3, 1, 2).float() / 255 - mean) / std).float()
    models = {s: M.build_molf_model(f"/ssd/molf_ckpt/ckpt/latent_flow/latent_flow_split_{s}.pt",
                                    f"/ssd/molf_ckpt/ckpt/latent_vae/latent_vae_split_{s}.pth", torch.device("cuda"))[0] for s in "01"}
    for sec in C.sections():
        sid = sec["sid"]
        d = W / sid
        while not (d / "PREP_DONE").exists() and not (d / "FAILED").exists() and not (d / "SCORE_DONE").exists():
            time.sleep(10)
        if (d / "GPU_DONE").exists() or not (d / "PREP_DONE").exists():
            continue
        try:
            t0 = time.time()
            meta = json.loads((d / "meta.json").read_text())
            P = np.load(d / "patches.npy", mmap_mode="r")
            chk = torch.from_numpy(np.array(P[:: max(1, len(P) // 64)][:64])).cuda()
            torch.backends.cuda.matmul.allow_tf32 = False
            a = fwd(chk)
            torch.backends.cuda.matmul.allow_tf32 = True
            cos = torch.nn.functional.cosine_similarity(a, fwd(chk)).min().item()
            assert cos > 0.9999, f"TF32 cosine {cos}"
            Z = np.concatenate([fwd(b).cpu().numpy() for b in X.batch_iter(P, 256)]).astype(np.float32)
            assert Z.shape == (len(P), 1536) and np.isfinite(Z).all() and Z.std() > 0.01
            np.save(d / "features.npy", Z)
            cols = [molf_up[g] for g in meta["genes"]]
            out = {}
            parts = np.array_split(np.arange(len(Z)), -(-len(Z) // LIMIT))
            for s in "01":
                seeds = tuple(S.seed_for(sid, f"molf_s{s}_draw{k}") for k in range(8))
                for tag, onco in (("s", sec["onco"]), ("u", "Unknown")):
                    Y = np.concatenate([M.sample_molf(models[s], Z[p], onco, "cuda", 2.0, 2, seeds) for p in parts])
                    assert Y.shape == (len(Z), 1386) and np.isfinite(Y).all(), "MoLF NaN"
                    out[f"{tag}{s}"] = Y[:, cols].astype(np.float32)
            np.savez(d / "molf.npz", tf32_min_cos=cos, **out)
            (d / "GPU_DONE").touch()
            log(sid, len(Z), "cos", round(cos, 6), "onco", sec["onco"], round(time.time() - t0), "s")
        except Exception as e:  # noqa
            import traceback
            traceback.print_exc()
            (d / "FAILED").write_text("gpu: " + repr(e))
    log("ALL")


if __name__ == "__main__":
    main()
