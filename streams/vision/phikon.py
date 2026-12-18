"""Pinned Phikon adapter (owkin/phikon, ViT-B/16, 768-d) for frozen, image-only embeddings.

Offline only: loads from a local directory with local_files_only, never downloads.
Refuses any directory whose REVISION, weight SHA256, config or preprocessor SHA256 differs
from PINNED. Preprocessing is the pinned config: 224 px, rescale 1/255, ImageNet mean/std,
no crop. Embedding is the CLS token of last_hidden_state, float32.

Usage (after weights are approved and downloaded, see results/vision/phikon_runbook.md):
    python -m streams.vision.phikon verify --weights-dir DIR
    python -m streams.vision.phikon extract --slide SLIDE --weights-dir DIR [--ids FILE]
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np

from streams.vision import extract as ex

ROOT = Path(__file__).resolve().parents[2]
OUT_ROOT = ex.OUT_ROOT  # local/vision
PINNED = {
    "repo": "owkin/phikon",
    "revision": "057cc0295895c2df3dd7681a89680da6015cbefe",
    "weights_file": "model.safetensors",
    "weights_sha256": "d01642bfeb683c6b039622eca273e0a8e4208065a4595b63edba178c1c4cfa68",
    "weights_bytes": 345579424,
    "config_sha256": "5348a14c94389d2eaed3c3a06727500e038a7723bc6d368acd03abd4bd2ce9eb",
    "preprocessor_sha256": "c7dd64586cb847a7f9e1155273afcdd67044052df86cd244b9df69df0d43289b",
    "input_size": 224,
    "mean": [0.485, 0.456, 0.406],
    "std": [0.229, 0.224, 0.225],
    "dim": 768,
    "token": "cls",
}
FILES_NEEDED = ("config.json", "preprocessor_config.json", "REVISION", "model.safetensors")


class PinMismatch(ex.VisionError):
    pass


def _sha(path):
    return ex.file_sha256(path)


def verify_dir(weights_dir, pins=PINNED):
    """Raise PinMismatch unless every pinned artefact is present and matches."""
    d = Path(weights_dir)
    missing = [f for f in FILES_NEEDED if not (d / f).is_file()]
    if missing:
        raise FileNotFoundError(f"missing in {d}: {missing} (no download attempted)")
    rev = (d / "REVISION").read_text(encoding="utf-8").strip()
    if rev != pins["revision"]:
        raise PinMismatch(f"REVISION {rev[:12]} != pinned {pins['revision'][:12]}")
    if (d / pins["weights_file"]).stat().st_size != pins["weights_bytes"]:
        raise PinMismatch("weight file size differs from pinned")
    if _sha(d / pins["weights_file"]) != pins["weights_sha256"]:
        raise PinMismatch("weight SHA256 differs from pinned")
    if _sha(d / "config.json") != pins["config_sha256"]:
        raise PinMismatch("config.json SHA256 differs from pinned")
    if _sha(d / "preprocessor_config.json") != pins["preprocessor_sha256"]:
        raise PinMismatch("preprocessor_config.json SHA256 differs from pinned")
    pre = json.loads((d / "preprocessor_config.json").read_text(encoding="utf-8"))
    if (pre.get("size") != pins["input_size"] or pre.get("image_mean") != pins["mean"]
            or pre.get("image_std") != pins["std"] or pre.get("do_center_crop")):
        raise PinMismatch("preprocessing differs from pinned transform")
    return True


class PhikonBackend:
    def __init__(self, weights_dir):
        self.dir = Path(weights_dir)
        self.model = None

    def _load(self):
        os.environ["HF_HUB_OFFLINE"] = "1"
        import torch
        from transformers import ViTModel
        torch.set_num_threads(max(1, min(8, os.cpu_count() or 1)))
        self.model = ViTModel.from_pretrained(str(self.dir), local_files_only=True,
                                              add_pooling_layer=False).eval()

    def embed(self, x):
        import torch
        if self.model is None:
            self._load()
        with torch.inference_mode():
            hs = self.model(pixel_values=torch.from_numpy(np.ascontiguousarray(x))).last_hidden_state
            return hs[:, 0].float().cpu().numpy().astype(np.float32)


def make_spec(pins=PINNED, canonical=True):
    t = ex.Transform(input_size=pins["input_size"], mean=tuple(pins["mean"]), std=tuple(pins["std"]),
                     allow_resize=False)
    return ex.EncoderSpec(name="phikon" if canonical else "FIXTURE_phikon",
                          weight_sha256=pins["weights_sha256"], dim=pins["dim"], transform=t,
                          pooling="hf_cls", evidence=canonical)


def run_phikon(patch_path, slide_id, weights_dir, out_root=OUT_ROOT, pins=PINNED, frozen_ids=None,
               batch_size=16, chunk_size=256, max_chunks=None):
    canonical = pins is PINNED
    target = (Path(out_root) / "phikon").resolve()
    canonical_dir = (OUT_ROOT / "phikon").resolve()
    if not canonical and (target == canonical_dir or canonical_dir in target.parents):
        raise ex.VisionError("fixture pins may not write under local/vision/phikon")
    verify_dir(weights_dir, pins)
    return ex.extract_slide(patch_path, slide_id, make_spec(pins, canonical), PhikonBackend(weights_dir),
                            out_root=Path(out_root), frozen_ids=frozen_ids, batch_size=batch_size,
                            chunk_size=chunk_size, max_chunks=max_chunks)


def main(argv=None):
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--weights-dir", required=True)
    c = sub.add_parser("check")
    c.add_argument("--slide", required=True)
    c.add_argument("--patch")
    e = sub.add_parser("extract")
    e.add_argument("--slide", required=True)
    e.add_argument("--weights-dir", required=True)
    e.add_argument("--patch")
    e.add_argument("--ids")
    e.add_argument("--batch-size", type=int, default=16)
    e.add_argument("--chunk-size", type=int, default=256)
    a = p.parse_args(argv)
    if a.cmd == "verify":
        verify_dir(a.weights_dir)
        print("PINNED OK", PINNED["revision"][:12], PINNED["weights_sha256"][:12])
        return 0
    patch = getattr(a, "patch", None)
    if patch is None:
        from tools.project import path_for
        patch = path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches" / f"{a.slide}.h5"
    if a.cmd == "check":
        ids, emb, meta = ex.load_embeddings(OUT_ROOT / "phikon" / a.slide)
        if meta.get("encoder") != "phikon" or meta["weight_sha256"] != PINNED["weights_sha256"] or meta["transform_sha256"] != make_spec().transform.digest():
            raise PinMismatch("cache was not produced by pinned Phikon")
        file_ids, _ = ex.read_patch_barcodes(patch)
        missing = set(ids) - set(file_ids)
        if missing or emb.shape != (len(ids), PINNED["dim"]):
            raise ex.VisionError("cache does not match patch file")
        print(json.dumps({"slide": a.slide, "rows": len(ids), "dim": emb.shape[1], "status": "OK"}))
        return 0
    frozen = None
    if a.ids:
        ip = Path(a.ids)
        frozen = (np.load(ip, allow_pickle=False).tolist() if ip.suffix == ".npy"
                  else [s.strip() for s in ip.read_text(encoding="utf-8").splitlines() if s.strip()])
    res = run_phikon(patch, a.slide, a.weights_dir, frozen_ids=frozen, batch_size=a.batch_size,
                     chunk_size=a.chunk_size)
    print(json.dumps(res, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
