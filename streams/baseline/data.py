"""Read the released cohort and per-slide arrays one slide at a time. No pickle."""
import csv
import hashlib
from dataclasses import dataclass

import numpy as np
from scipy.sparse import load_npz

from .config import COHORT, LOCAL_DATA, N_GENES


@dataclass(frozen=True)
class SlideRef:
    slide_id: str
    study_id: str
    n_spots: int


def development_slides():
    """Eligible Bowel development slides with local contract files, in cohort order."""
    with COHORT.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        if r["organ"] != "Bowel" or r["role"] != "development" or r["eligible"] != "1":
            continue
        if not (LOCAL_DATA / r["slide_id"] / "counts.npz").is_file():
            continue
        out.append(SlideRef(r["slide_id"], r["study_id"], int(r["n_spots"])))
    if len(out) != 12 or len({s.study_id for s in out}) != 8:
        raise ValueError(f"expected 12 slides in 8 study groups, found {len(out)}")
    return out


def sha256_lines(values):
    """SHA256 of ordered strings, UTF-8, one newline after every ID."""
    h = hashlib.sha256()
    for v in values:
        h.update((str(v) + "\n").encode("utf-8"))
    return h.hexdigest()


def file_sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_genes():
    genes = np.load(LOCAL_DATA / "MEND33" / "genes.npy", allow_pickle=False)
    if len(genes) != N_GENES or len(set(genes.tolist())) != N_GENES:
        raise ValueError("gene universe must have 17000 unique symbols")
    if not (genes[:-1] < genes[1:]).all():
        raise ValueError("gene universe must be sorted so index order equals ID order")
    return genes


def load_slide(sid, expected_n):
    """Return spot IDs, xy (um), cells (float32, N by 28) and CSR counts (float32)."""
    base = LOCAL_DATA / sid
    spots = np.load(base / "spot_ids.npy", allow_pickle=False)
    xy = np.load(base / "xy_um.npy", allow_pickle=False).astype(np.float64)
    cells = np.load(base / "cells.npy", allow_pickle=False).astype(np.float32)
    counts = load_npz(base / "counts.npz").tocsr().astype(np.float32)
    n = len(spots)
    if n != expected_n or xy.shape != (n, 2) or cells.shape != (n, 28) or counts.shape != (n, N_GENES):
        raise ValueError(f"shape mismatch on {sid}")
    if len(set(spots.tolist())) != n:
        raise ValueError(f"duplicate barcodes on {sid}")
    if not (np.isfinite(xy).all() and np.isfinite(cells).all() and np.isfinite(counts.data).all()):
        raise ValueError(f"non-finite values on {sid}")
    if (counts.data < 0).any():
        raise ValueError(f"negative counts on {sid}")
    return spots, xy, cells, counts
