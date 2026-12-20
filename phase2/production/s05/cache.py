"""Reusable atomic, digest-verified NumPy embedding cache for phase2 features.

An entry is addressed by a :class:`CacheKey` built from:

- the **ordered** sequence of unique tile IDs (order matters: row ``i`` of the embedding
  matrix belongs to ``tile_ids[i]``),
- the encoder digest (identity of encoder weights/config), and
- the preprocessing digest (identity of the preprocessing pipeline).

On disk each entry is a directory named by the key digest holding two files:

- ``embeddings.<sha256>.npy`` - the embedding matrix serialised with ``allow_pickle=False``,
  named by the SHA-256 of its exact bytes (content-addressed, so an interrupted overwrite can
  never leave a half-written payload referenced by a manifest).
- ``manifest.json`` - provenance (key digest, encoder/preprocessing digests, ordered tile IDs,
  shape, dtype, payload file name and SHA-256). The manifest is the commit marker: it is written
  last, atomically, and a reader only trusts an entry whose manifest validates.

Writes go to a temporary file in the entry directory, are fsynced, and are published with
``os.replace``. Reads verify the manifest against the requested key and the payload against its
recorded SHA-256, shape, dtype and finiteness; any mismatch raises :class:`CacheIntegrityError`
instead of silently returning wrong embeddings. A missing manifest is a plain cache miss.
"""
from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile
from typing import Any

import numpy as np

CACHE_FORMAT = "phase2-embedding-cache"
CACHE_FORMAT_VERSION = 1
MANIFEST_FILENAME = "manifest.json"
ALLOWED_DTYPES = ("float16", "float32", "float64")

_HEX64 = re.compile(r"[0-9a-f]{64}")


class CacheIntegrityError(RuntimeError):
    """A cache entry exists but fails manifest, digest, shape, dtype or finiteness checks."""


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def config_digest(obj: Any) -> str:
    """Return the SHA-256 of the canonical JSON form of ``obj``.

    Use this to derive ``encoder_digest`` / ``preprocessing_digest`` from a plain mapping that
    describes the encoder or preprocessing configuration.
    """
    canonical = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return _sha256(canonical.encode("utf-8"))


def _check_digest(value: Any, field_name: str) -> str:
    if not isinstance(value, str) or _HEX64.fullmatch(value) is None:
        raise ValueError(f"{field_name} must be a lowercase 64-character SHA-256 hex digest")
    return value


def _validate_tile_ids(tile_ids: Any) -> tuple[str, ...]:
    if isinstance(tile_ids, (str, bytes)):
        raise TypeError("tile_ids must be a sequence of strings, not a single string")
    ids = tuple(tile_ids)
    if not ids:
        raise ValueError("tile_ids must contain at least one tile")
    seen: set[str] = set()
    for tile_id in ids:
        if (
            not isinstance(tile_id, str)
            or not tile_id
            or tile_id != tile_id.strip()
            or "\x00" in tile_id
        ):
            raise ValueError(f"invalid tile id {tile_id!r}: must be a non-empty string "
                             "without surrounding whitespace or NUL")
        if tile_id in seen:
            raise ValueError(f"duplicate tile id {tile_id!r}: tile_ids must be unique")
        seen.add(tile_id)
    return ids


def _key_digest(tile_ids: tuple[str, ...], encoder_digest: str, preprocessing_digest: str) -> str:
    payload = {
        "format": CACHE_FORMAT,
        "format_version": CACHE_FORMAT_VERSION,
        "encoder_digest": encoder_digest,
        "preprocessing_digest": preprocessing_digest,
        "tile_ids": list(tile_ids),
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return _sha256(canonical.encode("utf-8"))


@dataclass(frozen=True)
class CacheKey:
    """Ordered unique tile IDs plus encoder and preprocessing digests.

    ``digest`` is the SHA-256 of the canonical JSON of all four fields and names the entry
    directory. Any change to tile order, tile membership, or either digest yields a new key.
    """

    tile_ids: tuple[str, ...]
    encoder_digest: str
    preprocessing_digest: str
    digest: str = field(init=False, compare=False, repr=False)

    def __post_init__(self) -> None:
        ids = _validate_tile_ids(self.tile_ids)
        encoder = _check_digest(self.encoder_digest, "encoder_digest")
        preprocessing = _check_digest(self.preprocessing_digest, "preprocessing_digest")
        object.__setattr__(self, "tile_ids", ids)
        object.__setattr__(self, "digest", _key_digest(ids, encoder, preprocessing))


def make_cache_key(
    tile_ids: Iterable[str],
    *,
    encoder_digest: str,
    preprocessing_digest: str,
) -> CacheKey:
    """Build a validated :class:`CacheKey` from ordered unique tile IDs and two digests."""
    return CacheKey(
        tile_ids=_validate_tile_ids(tile_ids),
        encoder_digest=encoder_digest,
        preprocessing_digest=preprocessing_digest,
    )


def validate_embeddings(embeddings: Any, n_tiles: int) -> np.ndarray:
    """Return a C-contiguous ``(n_tiles, dim)`` float array of finite values.

    Only float16/float32/float64 are accepted; object, integer and boolean arrays are rejected.
    """
    arr = np.asarray(embeddings)
    if arr.ndim != 2:
        raise ValueError(f"embeddings must be 2-D (n_tiles, dim); got shape {arr.shape}")
    if arr.shape[0] != n_tiles:
        raise ValueError(f"embeddings have {arr.shape[0]} rows but key has {n_tiles} tile IDs")
    if arr.shape[1] < 1:
        raise ValueError("embeddings must have at least one feature dimension")
    if arr.dtype.name not in ALLOWED_DTYPES:
        raise ValueError(f"embeddings dtype {arr.dtype.name!r} not in {ALLOWED_DTYPES}")
    if not np.isfinite(arr).all():
        raise ValueError("embeddings contain non-finite values")
    return np.ascontiguousarray(arr)


def _payload_filename(payload_sha256: str) -> str:
    return f"embeddings.{payload_sha256}.npy"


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


def _is_plain_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


class EmbeddingCache:
    """Filesystem-backed embedding cache rooted at ``root``.

    Typical use::

        cache = EmbeddingCache(root)
        key = make_cache_key(tile_ids, encoder_digest=enc, preprocessing_digest=pre)
        emb = cache.get_or_compute(key, encode_fn)  # encode_fn(tile_ids) -> (n, dim) array
    """

    def __init__(self, root: str | os.PathLike[str]) -> None:
        self.root = Path(root)

    def entry_dir(self, key: CacheKey) -> Path:
        """Directory holding the entry for ``key`` (may not exist yet)."""
        return self.root / key.digest

    def contains(self, key: CacheKey) -> bool:
        """True if a manifest exists for ``key``. Does not verify the payload; use :meth:`load`."""
        return (self.entry_dir(key) / MANIFEST_FILENAME).is_file()

    def load(self, key: CacheKey) -> np.ndarray | None:
        """Return the verified embeddings for ``key``, or ``None`` on a cache miss.

        Raises :class:`CacheIntegrityError` if the entry exists but does not verify.
        """
        entry = self.entry_dir(key)
        manifest_path = entry / MANIFEST_FILENAME
        if not manifest_path.is_file():
            return None
        manifest = self._read_manifest(manifest_path)

        expected = {
            "format": CACHE_FORMAT,
            "format_version": CACHE_FORMAT_VERSION,
            "key_digest": key.digest,
            "encoder_digest": key.encoder_digest,
            "preprocessing_digest": key.preprocessing_digest,
            "tile_ids": list(key.tile_ids),
            "n_tiles": len(key.tile_ids),
        }
        for name, value in expected.items():
            if manifest.get(name) != value or type(manifest.get(name)) is not type(value):
                raise CacheIntegrityError(f"manifest field {name!r} does not match key: {manifest_path}")

        dim = manifest.get("dim")
        dtype = manifest.get("dtype")
        payload_sha = manifest.get("payload_sha256")
        payload_file = manifest.get("payload_file")
        if not _is_plain_int(dim) or dim < 1:
            raise CacheIntegrityError(f"invalid dim in manifest: {manifest_path}")
        if dtype not in ALLOWED_DTYPES:
            raise CacheIntegrityError(f"invalid dtype in manifest: {manifest_path}")
        if not isinstance(payload_sha, str) or _HEX64.fullmatch(payload_sha) is None:
            raise CacheIntegrityError(f"invalid payload_sha256 in manifest: {manifest_path}")
        if payload_file != _payload_filename(payload_sha):
            raise CacheIntegrityError(f"unexpected payload_file in manifest: {manifest_path}")

        try:
            payload = (entry / payload_file).read_bytes()
        except OSError as exc:
            raise CacheIntegrityError(f"payload missing for entry {key.digest}: {exc}") from exc
        if _sha256(payload) != payload_sha:
            raise CacheIntegrityError(f"payload SHA-256 mismatch for entry {key.digest}")

        try:
            arr = np.load(io.BytesIO(payload), allow_pickle=False)
        except (ValueError, OSError) as exc:
            raise CacheIntegrityError(f"payload is not a valid NumPy array: {exc}") from exc
        if arr.shape != (len(key.tile_ids), dim):
            raise CacheIntegrityError(
                f"payload shape {arr.shape} != {(len(key.tile_ids), dim)} for entry {key.digest}"
            )
        if arr.dtype.name != dtype:
            raise CacheIntegrityError(f"payload dtype {arr.dtype.name} != {dtype} for entry {key.digest}")
        if not np.isfinite(arr).all():
            raise CacheIntegrityError(f"payload contains non-finite values for entry {key.digest}")
        return arr

    def store(self, key: CacheKey, embeddings: Any) -> Path:
        """Validate and atomically write ``embeddings`` for ``key``; return the entry directory."""
        self._store_validated(key, embeddings)
        return self.entry_dir(key)

    def get_or_compute(
        self,
        key: CacheKey,
        compute: Callable[[tuple[str, ...]], Any],
    ) -> np.ndarray:
        """Return cached embeddings for ``key``, computing and storing them on a miss.

        ``compute`` receives the ordered tile IDs and must return an ``(n_tiles, dim)`` array.
        Its output is validated before anything is written, so a bad result is never cached.
        """
        cached = self.load(key)
        if cached is not None:
            return cached
        return self._store_validated(key, compute(key.tile_ids))

    def evict(self, key: CacheKey) -> bool:
        """Remove the entry for ``key``. Returns True if a manifest was present.

        The manifest is removed first so concurrent readers see a miss rather than a partial entry.
        """
        entry = self.entry_dir(key)
        manifest_path = entry / MANIFEST_FILENAME
        existed = manifest_path.is_file()
        manifest_path.unlink(missing_ok=True)
        if entry.is_dir():
            for child in entry.iterdir():
                if child.is_file() and child.name.startswith("embeddings.") and child.name.endswith(".npy"):
                    child.unlink(missing_ok=True)
            try:
                entry.rmdir()
            except OSError:
                pass  # non-cache files present or a concurrent writer; leave the directory
        return existed

    # ----------------------------------------------------------------- internals

    def _store_validated(self, key: CacheKey, embeddings: Any) -> np.ndarray:
        arr = validate_embeddings(embeddings, len(key.tile_ids))
        buf = io.BytesIO()
        np.save(buf, arr, allow_pickle=False)
        payload = buf.getvalue()
        payload_sha = _sha256(payload)
        entry = self.entry_dir(key)
        entry.mkdir(parents=True, exist_ok=True)

        # Payload first (content-addressed), manifest last: the manifest replace is the commit.
        _atomic_write_bytes(entry / _payload_filename(payload_sha), payload)
        manifest = {
            "format": CACHE_FORMAT,
            "format_version": CACHE_FORMAT_VERSION,
            "key_digest": key.digest,
            "encoder_digest": key.encoder_digest,
            "preprocessing_digest": key.preprocessing_digest,
            "tile_ids": list(key.tile_ids),
            "n_tiles": len(key.tile_ids),
            "dim": int(arr.shape[1]),
            "dtype": arr.dtype.name,
            "payload_file": _payload_filename(payload_sha),
            "payload_sha256": payload_sha,
        }
        manifest_bytes = (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode("utf-8")
        _atomic_write_bytes(entry / MANIFEST_FILENAME, manifest_bytes)
        return arr

    @staticmethod
    def _read_manifest(path: Path) -> dict[str, Any]:
        try:
            obj = json.loads(path.read_bytes().decode("utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise CacheIntegrityError(f"unreadable manifest {path}: {exc}") from exc
        if not isinstance(obj, dict):
            raise CacheIntegrityError(f"manifest is not a JSON object: {path}")
        return obj


__all__ = [
    "ALLOWED_DTYPES",
    "CACHE_FORMAT",
    "CACHE_FORMAT_VERSION",
    "CacheIntegrityError",
    "CacheKey",
    "EmbeddingCache",
    "config_digest",
    "make_cache_key",
    "validate_embeddings",
]
