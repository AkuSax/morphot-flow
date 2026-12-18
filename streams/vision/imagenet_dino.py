"""Pinned ImageNet comparator for EXP-003 Stage 1 (facebook/dino-vitb16, ViT-B/16, 768-d, Apache-2.0).

Protocol: docs/STAGE1_PROTOCOL.md. Same patches, row order, 224 px input, normalisation and CLS
token as Phikon. Offline only. The pickle is read with weights_only=True after its SHA256 matches.

    python -m streams.vision.imagenet_dino [--slides A B] [--batch-size 8]
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

from streams.vision import extract as ex
from streams.vision import phikon as ph

NAME = "imagenet_dino_vitb16"
WEIGHTS = ex.OUT_ROOT / "weights" / "dino_vitb16"
REVISION = "f205d5d8e640a89a2b8ef0369670dfc37cc07fc2"
PINNED = {
    "pytorch_model.bin": "a064e36c67289caaa5c949c0b3f7f31a0fcbcba5721f5fa12419933ec1f4fe6e",
    "config.json": "b87c0270b97db085fd82cf114a761fd0f62ae7914fbd407c752a2260646b689c",
    "preprocessor_config.json": "44298553bf686c8c3d1b128f24fae01f76235f66bda5516f1c6c0c57bba1b47f",
}


def verify_dir(d=WEIGHTS):
    for name, want in PINNED.items():
        if ex.file_sha256(Path(d) / name) != want:
            raise ph.PinMismatch(f"{name} SHA256 differs from pinned")


# Names in this older checkpoint -> names in the installed transformers ViTModel
RENAME = (("encoder.layer.", "layers."), ("attention.attention.query.", "attention.q_proj."),
          ("attention.attention.key.", "attention.k_proj."), ("attention.attention.value.", "attention.v_proj."),
          ("attention.output.dense.", "attention.o_proj."), ("intermediate.dense.", "mlp.fc1."),
          ("output.dense.", "mlp.fc2."))


def clean_state(state):
    """Rename weights and drop the pooler, which the CLS token does not use. Order of RENAME matters."""
    out = {}
    for k, v in state.items():
        k = k.removeprefix("vit.")
        if k.startswith("pooler."):
            continue
        for old, new in RENAME:
            k = k.replace(old, new)
        if k in out:
            raise ph.PinMismatch(f"two weights map to {k}")
        out[k] = v
    return out


def load_model(d=WEIGHTS):
    os.environ["HF_HUB_OFFLINE"] = "1"
    import torch
    from transformers import ViTConfig, ViTModel
    torch.set_num_threads(max(1, min(8, os.cpu_count() or 1)))
    model = ViTModel(ViTConfig.from_json_file(str(Path(d) / "config.json")), add_pooling_layer=False)
    state = torch.load(Path(d) / "pytorch_model.bin", map_location="cpu", weights_only=True)
    model.load_state_dict(clean_state(state), strict=True)   # every weight must be present
    return model.eval()


class DinoBackend(ph.PhikonBackend):
    """Same forward pass and CLS token as the Phikon backend; only the weights differ."""

    def _load(self):
        self.model = load_model(self.dir)


def make_spec():
    return ex.EncoderSpec(name=NAME, weight_sha256=PINNED["pytorch_model.bin"], dim=768,
                          transform=ph.make_spec().transform, pooling="hf_cls", evidence=True,
                          weight_note=f"facebook/dino-vitb16@{REVISION}; ImageNet-1k, not pathology")


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--slides", nargs="*"); p.add_argument("--batch-size", type=int, default=8)
    a = p.parse_args(argv)
    from tools.project import PLAN, path_for
    verify_dir()
    base = path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches"
    backend, spec = DinoBackend(WEIGHTS), make_spec()
    for s in a.slides or PLAN["pilot"] + [PLAN["extra"]]:
        t = time.time()
        r = ex.extract_slide(base / f"{s}.h5", s, spec, backend, batch_size=a.batch_size)
        mine, ref = (json.loads((ex.OUT_ROOT / e / s / "metadata.json").read_text(encoding="utf-8"))
                     for e in (NAME, "phikon"))
        for k in ("row_digest_sha256", "file_barcode_digest_sha256", "transform_sha256", "patch_file_bytes"):
            if mine[k] != ref[k]:
                raise ex.VisionError(f"{s}: {k} differs from Phikon")
        print(s, r["status"], r["n_rows"], f"{time.time()-t:.0f}s", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
