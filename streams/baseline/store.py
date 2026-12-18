"""Per-slide sufficient statistics, built in one chunked pass over sparse counts.

For each slide and comparator feature key k (features Z, per-slide standardised):
  G_k = Z'Z (p by p), C_k = Z'Y over all 17000 genes (p by 17000, float32),
where Y = log1p(counts / max(1,total) * 1e4) for the spot rows. Also s1, s2 (sum and
sum of squares of Y per gene), so that the ddof-0 within-slide variance and the centred
sum of squares are available. Ridge fits and Pearson scores use only these statistics,
so no dense RNA matrix is ever held for more than one chunk.
"""
import numpy as np

from core.eval import zscore

from .config import CHUNK_ROWS, COMPARATORS, LOCAL_DATA, N_GENES, STORE_DIR
from .data import load_slide, sha256_lines
from .features import base_blocks, rff_features
from .config import RFF_LENGTHSCALES


def feature_keys():
    """(key, block, nonlinear_lengthscale or None) for every comparator setting."""
    out = []
    for name, (block, nonlinear) in COMPARATORS.items():
        if nonlinear:
            for ell in RFF_LENGTHSCALES:
                out.append((f"{name}|l{ell:g}", block, ell))
        else:
            out.append((name, block, None))
    return out


def slide_features(cells, xy):
    blocks = base_blocks(cells, xy)
    feats = {}
    for key, block, ell in feature_keys():
        if ell is None:
            feats[key] = zscore(blocks[block])
        else:
            feats[key] = rff_features(blocks[block], ell)
    return feats


def compute_slide(ref, expected_n):
    spots, xy, cells, counts = load_slide(ref.slide_id, expected_n)
    n = counts.shape[0]
    feats = slide_features(cells, xy)
    total = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
    scale = 1e4 / np.maximum(1.0, total)
    s1 = np.zeros(N_GENES)
    s2 = np.zeros(N_GENES)
    gram = {k: np.zeros((z.shape[1], z.shape[1])) for k, z in feats.items()}
    cross = {k: np.zeros((N_GENES, z.shape[1])) for k, z in feats.items()}
    for r0 in range(0, n, CHUNK_ROWS):
        r1 = min(n, r0 + CHUNK_ROWS)
        blk = counts[r0:r1].copy()
        blk.data = np.log1p(blk.data.astype(np.float64) * np.repeat(scale[r0:r1], np.diff(blk.indptr)))
        s1 += np.asarray(blk.sum(axis=0)).ravel()
        s2 += np.asarray(blk.multiply(blk).sum(axis=0)).ravel()
        blkT = blk.T.tocsr()
        for k, z in feats.items():
            zb = z[r0:r1]
            gram[k] += zb.T @ zb
            cross[k] += blkT @ zb
    v = s2 / n - (s1 / n) ** 2
    ss = np.maximum(s2 - s1 ** 2 / n, 0.0)
    ss[ss < 1e-12 * np.maximum(s2, 1e-300)] = 0.0
    out = {"n": np.array(n), "v": np.maximum(v, 0.0), "s1": s1, "s2": s2, "ss": ss,
           "row_sha": np.array(sha256_lines(spots.tolist()))}
    for k in feats:
        safe = k.replace("|", "_")
        out[f"Z__{safe}"] = feats[k].astype(np.float32)
        out[f"G__{safe}"] = gram[k]
        out[f"C__{safe}"] = cross[k].T.astype(np.float32)
    return out


def build_store(refs, rebuild=False):
    """Load cached statistics or compute them. Cache is local/baseline/store (not Git)."""
    STORE_DIR.mkdir(parents=True, exist_ok=True)
    store = {}
    for ref in refs:
        path = STORE_DIR / f"{ref.slide_id}.npz"
        if rebuild or not path.is_file():
            arrays = compute_slide(ref, ref.n_spots)
            np.savez(path, **arrays)
        with np.load(path, allow_pickle=False) as z:
            store[ref.slide_id] = {k: z[k] for k in z.files}
        store[ref.slide_id]["study"] = ref.study_id
    return store


def slide_keys(entry):
    """Comparator keys present in a store entry, mapped to safe array suffixes."""
    return [k[3:] for k in entry if k.startswith("Z__")]
