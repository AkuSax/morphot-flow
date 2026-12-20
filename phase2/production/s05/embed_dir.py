"""Write the ``<out_dir>/<code>/X.npy`` + ``row_ids.txt`` layout consumed by ``SuppliedEmbeddings.from_directory``.

Each sample is streamed through :func:`cached_batches` (so the embedding cache is reused), then
written in tile order as float32 ``X.npy`` (``allow_pickle=False``) and ``row_ids.txt``. Both files
and ``manifest.json`` are written atomically. ``manifest.json`` is the commit marker for each sample:
it is updated only after that sample's files are in place.

Resume: a sample whose manifest entry exists is skipped only if its tile IDs and the SHA-256 of both
files match the manifest. A mismatch (edited or truncated file, or changed tile list) raises
:class:`EmbeddingDirectoryError` instead of being silently recomputed or trusted. A manifest whose
header (encoder, checkpoint, configs, batch size) differs from the request also raises.
"""
from __future__ import annotations

from collections.abc import Mapping
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile
from typing import Any

import numpy as np

from .cache import EmbeddingCache, config_digest
from phase2.production.features.extractor import describe_tile_geometry
from .stream import cached_batches

EMBEDDING_DIRECTORY_FORMAT = "phase2-embedding-directory"
EMBEDDING_DIRECTORY_FORMAT_VERSION = 1
MANIFEST_FILENAME = "manifest.json"
X_FILENAME = "X.npy"
ROW_IDS_FILENAME = "row_ids.txt"
X_DTYPE = "float32"

_CODE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}")


class EmbeddingDirectoryError(RuntimeError):
    """Existing output conflicts with the requested run: tampered, corrupted, or from a different config."""


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _atomic_write_bytes(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.tmp.")
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _validate_code(code: Any, seen_folded: set[str]) -> str:
    if not isinstance(code, str) or _CODE_RE.fullmatch(code) is None or code == MANIFEST_FILENAME:
        raise ValueError(f"invalid sample code {code!r}: use letters, digits, '.', '_' or '-' only")
    folded = code.casefold()
    if folded in seen_folded:
        raise ValueError(f"sample code {code!r} collides with another code on a case-insensitive filesystem")
    seen_folded.add(folded)
    return code


def _validate_tile_id(tile_id: Any) -> str:
    if (
        not isinstance(tile_id, str)
        or not tile_id
        or tile_id != tile_id.strip()
        or any(ch in tile_id for ch in "\x00\r\n")
    ):
        raise ValueError(f"invalid tile id {tile_id!r}: must be a non-empty single-line string without surrounding whitespace")
    return tile_id


def _validate_samples(samples: Any) -> dict[str, tuple[str, ...]]:
    if not isinstance(samples, Mapping) or not samples:
        raise ValueError("samples must be a non-empty mapping of sample code -> ordered tile IDs")
    plan: dict[str, tuple[str, ...]] = {}
    owner: dict[str, str] = {}
    seen_folded: set[str] = set()
    for raw_code, raw_ids in samples.items():
        code = _validate_code(raw_code, seen_folded)
        if isinstance(raw_ids, (str, bytes)):
            raise TypeError(f"sample {code!r}: tile IDs must be a sequence, not a string")
        tile_ids = tuple(_validate_tile_id(t) for t in raw_ids)
        if not tile_ids:
            raise ValueError(f"sample {code!r} has no tiles")
        for tile_id in tile_ids:
            if tile_id in owner:
                if owner[tile_id] == code:
                    raise ValueError(f"duplicate tile id {tile_id!r} within sample {code!r}")
                raise ValueError(
                    f"duplicate tile id {tile_id!r} in samples {owner[tile_id]!r} and {code!r}"
                )
            owner[tile_id] = code
        plan[code] = tile_ids
    return plan


def _load_manifest(path: Path, header: Mapping[str, Any]) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        obj = json.loads(path.read_bytes().decode("utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise EmbeddingDirectoryError(f"unreadable manifest {path}: {exc}") from exc
    if not isinstance(obj, dict) or not isinstance(obj.get("samples"), dict):
        raise EmbeddingDirectoryError(f"manifest is not a valid embedding-directory manifest: {path}")
    for name, value in header.items():
        if obj.get(name) != value:
            raise EmbeddingDirectoryError(
                f"existing manifest field {name!r} is {obj.get(name)!r}, requested {value!r}; "
                "use a new out_dir for a different encoder, configuration or batch size"
            )
    return obj


def _manifest_bytes(manifest: Mapping[str, Any]) -> bytes:
    return (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode("utf-8")


def _tile_ids_digest(tile_ids: tuple[str, ...]) -> str:
    # Tile IDs are single-line (validated), so newline joining is unambiguous.
    return _sha256("\n".join(tile_ids).encode("utf-8"))


def _verify_existing(code_dir: Path, code: str, entry: Mapping[str, Any], tile_ids: tuple[str, ...]) -> None:
    if entry.get("tile_ids_sha256") != _tile_ids_digest(tile_ids):
        raise EmbeddingDirectoryError(f"sample {code!r}: tile IDs differ from the manifest entry")
    for fname, key in ((X_FILENAME, "x_sha256"), (ROW_IDS_FILENAME, "row_ids_sha256")):
        path = code_dir / fname
        try:
            data = path.read_bytes()
        except OSError as exc:
            raise EmbeddingDirectoryError(f"sample {code!r}: {fname} is missing or unreadable: {exc}") from exc
        if _sha256(data) != entry.get(key):
            raise EmbeddingDirectoryError(
                f"sample {code!r}: {fname} SHA-256 does not match the manifest (tampered or corrupted)"
            )


def _encode_sample(
    tile_ids: tuple[str, ...],
    read_tiles: Any,
    encoder: Any,
    cache: EmbeddingCache,
    *,
    batch_size: int,
    strategy: str,
    inference_config: Any,
) -> np.ndarray:
    blocks: list[np.ndarray] = []
    returned: list[str] = []
    for batch_ids, feats in cached_batches(
        tile_ids,
        read_tiles,
        encoder,
        cache,
        batch_size=batch_size,
        strategy=strategy,
        inference_config=inference_config,
    ):
        returned.extend(batch_ids)
        blocks.append(np.asarray(feats, dtype=np.float32))
    if tuple(returned) != tile_ids:
        raise RuntimeError("streamed tile order does not match the requested order")
    x = np.concatenate(blocks, axis=0)
    if x.shape != (len(tile_ids), encoder.embed_dim) or not np.isfinite(x).all():
        raise RuntimeError("streamed embeddings have an unexpected shape or non-finite values")
    return x


def write_embedding_directory(
    out_dir: str | os.PathLike[str],
    samples: Mapping[str, Any],
    read_tiles: Any,
    encoder: Any,
    cache: EmbeddingCache,
    *,
    batch_size: int,
    strategy: str,
    inference_config: Any,
) -> dict[str, Any]:
    """Stream each sample's tiles and write ``<out_dir>/<code>/X.npy`` and ``row_ids.txt``.

    ``samples`` maps a sample code to its ordered tile IDs. Tile IDs must be unique across all
    samples; this is checked before anything is written. ``read_tiles(ids)`` must return
    ``(returned_ids, RGB_array)`` in the requested order, as for :func:`cached_batches`.

    Returns the manifest dict that was written.
    """
    plan = _validate_samples(samples)
    if type(batch_size) is not int or batch_size < 1:
        raise ValueError("batch_size must be a positive int")
    describe_tile_geometry(strategy)  # rejects unsupported strategies before any work

    encoder_config_digest = config_digest(
        dict(
            encoder=encoder.encoder_id,
            checkpoint=encoder.checkpoint_sha256,
            width=encoder.embed_dim,
            inference=inference_config,
        )
    )
    header: dict[str, Any] = {
        "format": EMBEDDING_DIRECTORY_FORMAT,
        "format_version": EMBEDDING_DIRECTORY_FORMAT_VERSION,
        "encoder_id": encoder.encoder_id,
        "checkpoint_sha256": encoder.checkpoint_sha256,
        "embed_dim": int(encoder.embed_dim),
        "encoder_config_digest": encoder_config_digest,
        "preprocessing_strategy": strategy,
        "preprocessing_config_digest": config_digest(strategy),
        "batch_size": batch_size,
        "dtype": X_DTYPE,
    }

    root = Path(out_dir)
    manifest_path = root / MANIFEST_FILENAME
    manifest = _load_manifest(manifest_path, header)
    if manifest is None:
        manifest = {**header, "samples": {}}

    for code, tile_ids in plan.items():
        code_dir = root / code
        entry = manifest["samples"].get(code)
        if entry is not None:
            _verify_existing(code_dir, code, entry, tile_ids)
            continue

        x = _encode_sample(
            tile_ids,
            read_tiles,
            encoder,
            cache,
            batch_size=batch_size,
            strategy=strategy,
            inference_config=inference_config,
        )
        buf = io.BytesIO()
        np.save(buf, x.astype(np.float32, copy=False), allow_pickle=False)
        x_bytes = buf.getvalue()
        rid_bytes = ("\n".join(tile_ids) + "\n").encode("utf-8")

        _atomic_write_bytes(code_dir / X_FILENAME, x_bytes)
        _atomic_write_bytes(code_dir / ROW_IDS_FILENAME, rid_bytes)
        manifest["samples"][code] = {
            "n_rows": len(tile_ids),
            "dim": int(x.shape[1]),
            "dtype": X_DTYPE,
            "tile_ids_sha256": _tile_ids_digest(tile_ids),
            "x_file": X_FILENAME,
            "x_sha256": _sha256(x_bytes),
            "row_ids_file": ROW_IDS_FILENAME,
            "row_ids_sha256": _sha256(rid_bytes),
        }
        # Manifest last: it is the commit marker for this sample.
        _atomic_write_bytes(manifest_path, _manifest_bytes(manifest))

    return manifest


__all__ = [
    "EMBEDDING_DIRECTORY_FORMAT",
    "EMBEDDING_DIRECTORY_FORMAT_VERSION",
    "EmbeddingDirectoryError",
    "MANIFEST_FILENAME",
    "ROW_IDS_FILENAME",
    "X_FILENAME",
    "write_embedding_directory",
]
