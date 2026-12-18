"""Frozen, image-only, batched and resumable patch encoder for the vision stream.

Contract (docs/CONTRACT.md): writes local/vision/<encoder>/<slide_id>/ containing
spot_ids.npy (unicode barcodes), embeddings.npy (N x D finite float32) and metadata.json
with weight and transform hashes, slide ID and an ordered row digest. Joins are exact
barcode matches. Duplicates and row mismatches are refused, missing frozen keys are
reported and never silently truncated.

Encoder-agnostic: any object with embed(float32 NCHW array) -> (B, D) can be a backend.
The fixture backend is labelled FIXTURE and may only write under a FIXTURE_ encoder name,
so that synthetic embeddings cannot be mistaken for evidence.

No network access is performed here. Real backends load only from a local directory and
refuse to run if the weights are absent.
"""
import argparse
import datetime as _dt
import hashlib
import json
import os
import shutil
import time
from dataclasses import dataclass, asdict
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT_ROOT = ROOT / "local" / "vision"
CODE_VERSION = "vision-extract-1"
WEIGHT_SUFFIXES = (".safetensors", ".bin", ".pth", ".pt", ".ckpt")
FIXTURE_PREFIX = "FIXTURE"


class VisionError(Exception):
    """Base error for refused extraction."""


class RowMismatchError(VisionError):
    pass


class DuplicateBarcodeError(VisionError):
    pass


class MissingKeysError(VisionError):
    def __init__(self, missing):
        self.missing = list(missing)
        super().__init__(f"{len(self.missing)} frozen barcodes absent from patch file, "
                         f"first {min(10, len(self.missing))}: {self.missing[:10]}")


def _sha_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def ordered_digest(ids):
    """SHA256 of ordered strings: UTF-8, one newline after every ID (CONTRACT)."""
    h = hashlib.sha256()
    for s in ids:
        h.update((s + "\n").encode("utf-8"))
    return h.hexdigest()


def file_sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def weights_digest(weights_dir):
    """Digest over every weight file and config.json in a local directory (no network)."""
    d = Path(weights_dir)
    if not d.is_dir():
        raise FileNotFoundError(f"weights directory absent: {d}")
    files = sorted(p for p in d.iterdir() if p.is_file() and
                   (p.suffix in WEIGHT_SUFFIXES or p.name == "config.json"))
    if not any(p.suffix in WEIGHT_SUFFIXES for p in files):
        raise FileNotFoundError(f"no weight file in {d}")
    lines = [f"{p.name}:{file_sha256(p)}" for p in files]
    return _sha_text("\n".join(lines) + "\n")


@dataclass(frozen=True)
class Transform:
    input_size: int
    mean: tuple = (0.485, 0.456, 0.406)
    std: tuple = (0.229, 0.224, 0.225)
    allow_resize: bool = False  # True only if a documented resize is part of the model card
    interpolation: str = "bicubic"

    def digest(self):
        return _sha_text(json.dumps(asdict(self), sort_keys=True))


@dataclass(frozen=True)
class EncoderSpec:
    name: str
    weight_sha256: str
    dim: int
    transform: Transform
    pooling: str
    evidence: bool
    weight_note: str = ""

    def key(self):
        return {
            "encoder": self.name,
            "weight_sha256": self.weight_sha256,
            "transform_sha256": self.transform.digest(),
            "transform": asdict(self.transform),
            "pooling": self.pooling,
            "dim": self.dim,
            "evidence": self.evidence,
            "weight_note": self.weight_note,
            "code_version": CODE_VERSION,
        }


def preprocess(images_uint8, t: Transform):
    """uint8 (B,H,W,3) -> float32 normalized (B,3,S,S). Refuses unannounced resizing."""
    x = np.asarray(images_uint8)
    if x.ndim != 4 or x.shape[3] != 3:
        raise VisionError(f"expected (B,H,W,3) uint8, got {x.shape}")
    if x.shape[1] != t.input_size or x.shape[2] != t.input_size:
        if not t.allow_resize:
            raise VisionError(f"patch {x.shape[1]}x{x.shape[2]} != input_size {t.input_size}; "
                              "refusing silent resize")
        from PIL import Image
        out = np.empty((x.shape[0], t.input_size, t.input_size, 3), dtype=np.uint8)
        for i in range(x.shape[0]):
            out[i] = np.asarray(Image.fromarray(x[i]).resize(
                (t.input_size, t.input_size), Image.BICUBIC))
        x = out
    x = x.astype(np.float32) / 255.0
    mean = np.asarray(t.mean, dtype=np.float32)
    std = np.asarray(t.std, dtype=np.float32)
    x = (x - mean) / std
    return np.ascontiguousarray(x.transpose(0, 3, 1, 2))


class FixtureBackend:
    """Deterministic FIXTURE encoder: seeded random projection of pooled colour statistics.
    Carries no biological or pathological meaning. Exists to test plumbing only."""

    def __init__(self, dim=32, seed=20240001):
        self.dim = dim
        self.seed = seed
        rng = np.random.default_rng(seed)
        self.W = rng.standard_normal((18, dim)).astype(np.float32) / np.sqrt(18)

    def weight_digest(self):
        return _sha_text(f"FIXTURE-WEIGHTS seed={self.seed} dim={self.dim}")

    def embed(self, x):
        b, c, h, w = x.shape
        g = x.reshape(b, c, 2, h // 2, 2, w // 2).mean(axis=(3, 5)).reshape(b, c * 4)
        glob = np.concatenate([x.mean(axis=(2, 3)), x.std(axis=(2, 3)), g], axis=1)
        return np.tanh(glob.astype(np.float32) @ self.W)


class LocalWeightsBackend:
    """Real encoder loaded only from a local directory with local_files_only semantics.
    kind='timm' uses timm local-dir loading; kind='transformers' uses AutoModel.
    Not exercised in this stream because no weights are present (see results/vision/summary.md)."""

    def __init__(self, weights_dir, kind, pooling):
        d = Path(weights_dir)
        if not d.is_dir():
            raise FileNotFoundError(f"weights directory absent (no download attempted): {d}")
        self.dir = d
        self.kind = kind
        self.pooling = pooling
        self.model = None

    def _load(self):
        os.environ.setdefault("HF_HUB_OFFLINE", "1")
        if self.kind == "timm":
            import timm
            self.model = timm.create_model(f"local-dir:{self.dir}", pretrained=True, num_classes=0)
        elif self.kind == "transformers":
            from transformers import AutoModel
            self.model = AutoModel.from_pretrained(str(self.dir), local_files_only=True)
        else:
            raise VisionError("unknown kind " + self.kind)
        self.model.eval()

    def embed(self, x):
        import torch
        if self.model is None:
            self._load()
        with torch.inference_mode():
            t = torch.from_numpy(x)
            if self.kind == "timm":
                out = self.model(t)
            else:
                hs = self.model(pixel_values=t).last_hidden_state
                cls = hs[:, 0]
                out = cls if self.pooling == "hf_cls" else torch.cat([cls, hs[:, 1:].mean(1)], 1)
        out = out.detach().float().cpu().numpy().astype(np.float32)
        return out


def read_patch_barcodes(patch_path):
    """Return (barcodes as str list in file order, n_images). Does not load image arrays."""
    with h5py.File(patch_path, "r") as f:
        raw = f["barcode"][...].reshape(-1)
        n_img = f["img"].shape[0]
    ids = [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in raw]
    return ids, n_img


def _resolve_targets(file_ids, n_img, frozen_ids):
    if len(file_ids) != n_img:
        raise RowMismatchError(f"{len(file_ids)} barcodes vs {n_img} image rows")
    if any(not s.strip() for s in file_ids):
        raise VisionError("empty barcode in patch file")
    if len(set(file_ids)) != len(file_ids):
        raise DuplicateBarcodeError("duplicate barcodes in patch file")
    if frozen_ids is None:
        return list(file_ids)
    frozen = [str(s) for s in frozen_ids]
    if len(set(frozen)) != len(frozen):
        raise DuplicateBarcodeError("duplicate barcodes in frozen ID list")
    index = {s: i for i, s in enumerate(file_ids)}
    missing = [s for s in frozen if s not in index]
    if missing:
        raise MissingKeysError(missing)
    return frozen


def _atomic_save(path, arr):
    tmp = Path(str(path) + ".tmp.npy")
    np.save(tmp, arr, allow_pickle=False)
    os.replace(tmp, path)


def _atomic_text(path, text):
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _stale_rename(folder, tag):
    stamp = _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%dT%H%M%S")
    dest = folder.with_name(f"{folder.name}.stale-{tag}-{stamp}")
    os.replace(folder, dest)
    return dest


def extract_slide(patch_path, slide_id, spec: EncoderSpec, backend, out_root=OUT_ROOT,
                  frozen_ids=None, batch_size=16, chunk_size=256, max_chunks=None):
    """Encode one slide. Resumable at chunk granularity. Returns a status dict.

    max_chunks limits newly computed chunks in this call (used for resume tests and
    throttled runs); the slide is only finalised when every chunk exists.
    """
    if not spec.evidence and not spec.name.startswith((FIXTURE_PREFIX, "untrained_")):
        raise VisionError("non-evidence encoder must be named FIXTURE* or untrained_*; refusing to write")
    if spec.evidence and spec.weight_sha256.startswith("FIXTURE"):
        raise VisionError("fixture weights cannot be marked as evidence")
    if spec.dim <= 0:
        raise VisionError("dim must be positive")
    patch_path = Path(patch_path)
    file_ids, n_img = read_patch_barcodes(patch_path)
    targets = _resolve_targets(file_ids, n_img, frozen_ids)
    pos = {s: i for i, s in enumerate(file_ids)}
    row_digest = ordered_digest(targets)
    key = spec.key()
    key.update({"slide_id": slide_id, "row_digest_sha256": row_digest, "n_rows": len(targets),
                "patch_file_bytes": patch_path.stat().st_size,
                "file_barcode_digest_sha256": ordered_digest(file_ids)})
    key_digest = _sha_text(json.dumps(key, sort_keys=True))

    base = Path(out_root) / spec.name
    folder = base / slide_id
    if (folder / "metadata.json").is_file():
        meta = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        if meta.get("encoder") != spec.name:
            raise VisionError(f"encoder mix refused: folder holds {meta.get('encoder')!r}, "
                              f"requested {spec.name!r}")
        if meta.get("key_sha256") == key_digest and meta.get("status") == "complete":
            return {"slide_id": slide_id, "status": "cached", "n_rows": len(targets),
                    "computed_chunks": 0, "resumed_chunks": 0}
        _stale_rename(folder, meta.get("key_sha256", "unknown")[:8])
    partial = folder / "_partial"
    if partial.is_dir():
        pk = partial / "key.json"
        prev = json.loads(pk.read_text(encoding="utf-8")) if pk.is_file() else {}
        if prev.get("key_sha256") != key_digest:
            _stale_rename(partial, str(prev.get("key_sha256", "unknown"))[:8])
    partial.mkdir(parents=True, exist_ok=True)
    if not (partial / "key.json").is_file():
        _atomic_text(partial / "key.json", json.dumps({"key_sha256": key_digest, "key": key},
                                                     sort_keys=True, indent=1))

    n = len(targets)
    n_chunks = (n + chunk_size - 1) // chunk_size
    computed = resumed = 0
    t_infer = 0.0
    t_read = 0.0
    with h5py.File(patch_path, "r") as f:
        img = f["img"]
        for c in range(n_chunks):
            cfile = partial / f"chunk_{c:06d}.npy"
            if cfile.is_file():
                resumed += 1
                continue
            if max_chunks is not None and computed >= max_chunks:
                break
            lo, hi = c * chunk_size, min(n, (c + 1) * chunk_size)
            src = np.array([pos[s] for s in targets[lo:hi]], dtype=np.int64)
            order = np.argsort(src)
            t0 = time.perf_counter()
            raw = img[src[order].tolist()]
            t_read += time.perf_counter() - t0
            restore = np.empty_like(order)
            restore[order] = np.arange(len(order))
            raw = raw[restore]
            outs = []
            for b0 in range(0, raw.shape[0], batch_size):
                x = preprocess(raw[b0:b0 + batch_size], spec.transform)
                t0 = time.perf_counter()
                e = backend.embed(x)
                t_infer += time.perf_counter() - t0
                e = np.asarray(e, dtype=np.float32)
                if e.shape != (x.shape[0], spec.dim):
                    raise VisionError(f"backend returned {e.shape}, expected {(x.shape[0], spec.dim)}")
                if not np.isfinite(e).all():
                    raise VisionError("non-finite embedding; refusing to cache")
                outs.append(e)
            _atomic_save(cfile, np.concatenate(outs, axis=0))
            computed += 1
    if sum(1 for _ in partial.glob("chunk_*.npy")) < n_chunks:
        return {"slide_id": slide_id, "status": "partial", "n_rows": n,
                "computed_chunks": computed, "resumed_chunks": resumed, "n_chunks": n_chunks}

    t0 = time.perf_counter()
    emb = np.concatenate([np.load(partial / f"chunk_{c:06d}.npy", allow_pickle=False)
                          for c in range(n_chunks)], axis=0).astype(np.float32)
    if emb.shape != (n, spec.dim) or not np.isfinite(emb).all():
        raise VisionError(f"assembled embeddings invalid {emb.shape}")
    folder.mkdir(parents=True, exist_ok=True)
    _atomic_save(folder / "spot_ids.npy", np.array(targets, dtype=str))
    _atomic_save(folder / "embeddings.npy", emb)
    t_store = time.perf_counter() - t0
    meta = dict(key)
    meta.update({"key_sha256": key_digest, "status": "complete", "slide_id": slide_id,
                 "spot_ids_sha256": file_sha256(folder / "spot_ids.npy"),
                 "embeddings_sha256": file_sha256(folder / "embeddings.npy"),
                 "n_rows_stored": n, "computed_chunks": computed, "resumed_chunks": resumed,
                 "t_read_s": round(t_read, 3), "t_infer_s": round(t_infer, 3),
                 "t_store_s": round(t_store, 3), "code_version": CODE_VERSION,
                 "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
                 "backend": type(backend).__name__, "image_only": True})
    _atomic_text(folder / "metadata.json", json.dumps(meta, sort_keys=True, indent=1))
    shutil.rmtree(partial, ignore_errors=True)
    return {"slide_id": slide_id, "status": "complete", "n_rows": n,
            "computed_chunks": computed, "resumed_chunks": resumed, "n_chunks": n_chunks}


def verify_finished(folder, encoder, weight_sha256=None):
    """Re-verify a finished cache: integrity, encoder label, weight digest and file hashes."""
    folder = Path(folder)
    ids, emb, meta = load_embeddings(folder)
    if meta.get("encoder") != encoder:
        raise VisionError(f"encoder mismatch in {folder}: {meta.get('encoder')!r} != {encoder!r}")
    if weight_sha256 is not None and meta.get("weight_sha256") != weight_sha256:
        raise VisionError(f"weight digest mismatch in {folder}")
    if (file_sha256(folder / "spot_ids.npy") != meta.get("spot_ids_sha256") or
            file_sha256(folder / "embeddings.npy") != meta.get("embeddings_sha256")):
        raise VisionError(f"file SHA256 mismatch in {folder}")
    return meta


def load_embeddings(folder):
    """Load a finished slide cache and return (ids, embeddings) after integrity checks."""
    folder = Path(folder)
    meta = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
    if meta.get("status") != "complete":
        raise VisionError("cache incomplete")
    ids = np.load(folder / "spot_ids.npy", allow_pickle=False)
    emb = np.load(folder / "embeddings.npy", allow_pickle=False)
    if emb.dtype != np.float32 or emb.shape != (len(ids), meta["dim"]) or not np.isfinite(emb).all():
        raise VisionError("embedding cache failed integrity check")
    if ordered_digest([str(s) for s in ids]) != meta["row_digest_sha256"]:
        raise VisionError("row digest mismatch in cache")
    return [str(s) for s in ids], emb, meta


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--slide", required=True)
    p.add_argument("--patch", help="patch h5; default from tools.project path_for")
    p.add_argument("--backend", choices=["fixture", "local-timm", "local-transformers"], required=True)
    p.add_argument("--weights-dir")
    p.add_argument("--name", required=True, help="encoder folder name; FIXTURE* for fixtures")
    p.add_argument("--input-size", type=int, default=224)
    p.add_argument("--pooling", default="timm_forward")
    p.add_argument("--dim", type=int, default=32, help="fixture only; real encoders set dim from weights")
    p.add_argument("--ids", help="optional .npy or .txt of frozen barcodes")
    p.add_argument("--batch-size", type=int, default=16)
    p.add_argument("--chunk-size", type=int, default=256)
    p.add_argument("--max-chunks", type=int)
    p.add_argument("--out", default=str(OUT_ROOT))
    a = p.parse_args(argv)
    if a.backend == "fixture":
        be = FixtureBackend(dim=a.dim)
        wsha = be.weight_digest()
        evidence = False
    else:
        if not a.weights_dir:
            raise SystemExit("--weights-dir required for real backends (no download is attempted)")
        wsha = weights_digest(a.weights_dir)
        be = LocalWeightsBackend(a.weights_dir, a.backend.split("-")[1], a.pooling)
        evidence = True
    tr = Transform(input_size=a.input_size)
    pooling = "fixture" if a.backend == "fixture" else a.pooling
    spec = EncoderSpec(name=a.name, weight_sha256=wsha, dim=a.dim,
                       transform=tr, pooling=pooling, evidence=evidence)
    patch = a.patch
    if patch is None:
        from tools.project import path_for
        patch = path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches" / f"{a.slide}.h5"
    frozen = None
    if a.ids:
        ids_path = Path(a.ids)
        frozen = (np.load(ids_path, allow_pickle=False).tolist() if ids_path.suffix == ".npy"
                  else [s.strip() for s in ids_path.read_text(encoding="utf-8").splitlines() if s.strip()])
    res = extract_slide(patch, a.slide, spec, be, out_root=Path(a.out), frozen_ids=frozen,
                        batch_size=a.batch_size, chunk_size=a.chunk_size, max_chunks=a.max_chunks)
    print(json.dumps(res, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
