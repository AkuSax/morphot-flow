"""Untrained CONTROL encoder: ViT-B/16 built from Phikon's config.json, random init, seed 48317.

This is a control, not a pathology model. Its outputs are written only to
local/vision/untrained_vitb16/ and are labelled evidence=False. The initialised weights are
hashed (state_dict digest); the digest is recorded on first run and any later mismatch is
refused, so a different torch version cannot silently change the control.
Preprocessing and CLS output match the pinned Phikon pipeline.
"""
import hashlib
import json
from pathlib import Path

import numpy as np

from streams.vision import extract as ex
from streams.vision import phikon as ph

SEED = 48317
NAME = "untrained_vitb16"
DEFAULT_CONFIG = ex.OUT_ROOT / "weights" / "phikon" / "config.json"


class UntrainedDigestChanged(ex.VisionError):
    pass


def load_config(config_path, pins=ph.PINNED):
    p = Path(config_path)
    if not p.is_file():
        raise FileNotFoundError(f"config absent (no download attempted): {p}")
    if ex.file_sha256(p) != pins["config_sha256"]:
        raise ph.PinMismatch("config.json differs from pinned Phikon config")
    from transformers import ViTConfig
    return ViTConfig.from_json_file(str(p))


def init_model(cfg):
    import torch
    from transformers import ViTModel
    torch.manual_seed(SEED)
    return ViTModel(cfg, add_pooling_layer=False).eval()


def state_digest(model):
    h = hashlib.sha256()
    for name, t in sorted(model.state_dict().items()):
        arr = np.ascontiguousarray(t.detach().cpu().numpy())
        h.update(f"{name}|{arr.dtype}|{arr.shape}|".encode("utf-8"))
        h.update(arr.tobytes())
    return h.hexdigest()


class ClsBackend:
    def __init__(self, model):
        self.model = model

    def embed(self, x):
        import torch
        with torch.inference_mode():
            hs = self.model(pixel_values=torch.from_numpy(np.ascontiguousarray(x))).last_hidden_state
            return hs[:, 0].float().cpu().numpy().astype(np.float32)


def run_untrained(patch_path, slide_id, out_root=ex.OUT_ROOT, config_path=DEFAULT_CONFIG,
                  pins=ph.PINNED, frozen_ids=None, batch_size=8, chunk_size=256, max_chunks=None):
    cfg = load_config(config_path, pins)
    model = init_model(cfg)
    digest = state_digest(model)
    root = Path(out_root) / NAME
    root.mkdir(parents=True, exist_ok=True)
    rec = root / "init_digest.json"
    if rec.is_file():
        prev = json.loads(rec.read_text(encoding="utf-8"))["weight_sha256"]
        if prev != digest:
            raise UntrainedDigestChanged(f"init digest {digest[:12]} != recorded {prev[:12]}; "
                                         "torch or config changed; refusing to continue")
    else:
        ex._atomic_text(rec, json.dumps({"weight_sha256": digest, "seed": SEED,
                                         "torch_config": "Phikon config.json pinned"}, indent=1))
    spec = ex.EncoderSpec(
        name=NAME, weight_sha256=digest, dim=cfg.hidden_size,
        transform=ex.Transform(input_size=pins["input_size"], mean=tuple(pins["mean"]),
                               std=tuple(pins["std"]), allow_resize=False),
        pooling="hf_cls", evidence=False,
        weight_note=f"UNTRAINED CONTROL: random init seed {SEED}, Phikon config; not a pathology model")
    return ex.extract_slide(patch_path, slide_id, spec, ClsBackend(model), out_root=Path(out_root),
                            frozen_ids=frozen_ids, batch_size=batch_size, chunk_size=chunk_size,
                            max_chunks=max_chunks)
