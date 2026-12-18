"""Alignment guard for blocks entering the methods evaluation (review F9).

Every block (C, E, Y) carries its own barcodes and a content hash recorded when the block was
loaded from its source. A run refuses when barcodes are missing, out of order, or when the block
array no longer matches the hash recorded at load. A row roll that also rolls the barcodes is
caught by the evaluator's barcode comparison; a roll that leaves the barcodes untouched is caught
by the content hash.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


class AlignmentError(ValueError):
    """Block barcodes or content do not match their source."""


class LockError(ValueError):
    """Evaluation code on disk differs from the lock."""


class BlockedError(RuntimeError):
    """A required input is missing. The run is blocked, not failed."""


def sha_array(a):
    """SHA256 of an array's dtype, shape and bytes (C order)."""
    a = np.ascontiguousarray(a)
    h = hashlib.sha256()
    h.update(str(a.dtype).encode("utf-8"))
    h.update(repr(a.shape).encode("utf-8"))
    h.update(a.tobytes())
    return h.hexdigest()


def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def canonical_rows(source_ids, source_X, canonical_ids):
    """Reorder source rows to canonical barcode order by exact match. Refuses duplicates and misses."""
    src = np.asarray(source_ids).astype(str)
    canon = np.asarray(canonical_ids).astype(str)
    if np.unique(src).size != src.size:
        raise AlignmentError("duplicate source barcodes")
    pos = {b: i for i, b in enumerate(src.tolist())}
    missing = [b for b in canon.tolist() if b not in pos]
    if missing:
        raise AlignmentError(f"{len(missing)} canonical barcodes absent from source")
    return np.asarray(source_X)[[pos[b] for b in canon.tolist()]]


@dataclass(frozen=True)
class Block:
    name: str
    array: object
    barcodes: object
    loaded_sha: str
    source: str
    source_sha: str = ""


def verify_block(slide_id, block, canonical_barcodes):
    """Refuse on missing barcodes, out-of-order barcodes, or content differing from the load-time hash."""
    if block.barcodes is None or block.array is None:
        raise AlignmentError(f"{slide_id} {block.name}: barcodes or array missing")
    bc = np.asarray(block.barcodes).astype(str)
    if not np.array_equal(bc, np.asarray(canonical_barcodes).astype(str)):
        raise AlignmentError(f"{slide_id} {block.name}: barcodes missing or out of order")
    if sha_array(block.array) != block.loaded_sha:
        raise AlignmentError(f"{slide_id} {block.name}: content differs from its source load (row roll?)")
    return True
