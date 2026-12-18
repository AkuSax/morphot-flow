"""Real Bowel development inputs for methods stage 2. Exploratory: Bowel is the development organ.

- Handcrafted patch features (42 per spot), formulas copied from pilot/audit_bowel.py
  (extract_patch_features). Joined to spots by exact barcode; duplicates and misses are refused.
- Per-slide within-slide variance of log1p(10,000-normalised counts) over the full 17,000-gene
  assay, computed in gene blocks (dense per block, never the full matrix). Same ddof=1 as the evaluator.
- Panel universe: union of every panel any outer or inner training set can select. Checked
  against full-universe panels.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import h5py
import numpy as np

from core.eval import zscore
from streams.baseline.data import development_slides, load_genes, load_slide
from streams.baseline.features import base_blocks
from streams.methods.evaluator import N_PANEL, ordered_sha256

ROOT = Path(__file__).resolve().parents[2]
COHORT = ROOT / "results" / "data" / "cohort.csv"
LOCAL = ROOT / "local" / "methods" / "real"
PATHS = json.loads((ROOT / "local" / "paths.json").read_text(encoding="utf-8-sig"))
PATCH_DIR = Path(PATHS["MORPH_HEST"]) / "gatekeeper_option_a" / "patches"
PILOT_DIR = Path(PATHS["MORPH_DERIVED"])
GENE_BLOCK = 1000
N_FEAT = 42


def handcrafted_patch_features(imgs):
    """42 features per 224x224 H&E patch (uint8 N x 224 x 224 x 3). Same operations as pilot/audit_bowel.py."""
    n = imgs.shape[0]
    feats = np.zeros((n, N_FEAT), dtype=np.float32)
    for start in range(0, n, 256):
        end = min(n, start + 256)
        chunk = np.ascontiguousarray(imgs[start:end]).astype(np.float32) / 255.0
        od = -np.log(np.clip(chunk, 1e-3, 1.0))
        center = chunk[:, 56:168, 56:168, :]
        od_c = od[:, 56:168, 56:168, :]
        f_list = [
            chunk.mean(axis=(1, 2)), chunk.std(axis=(1, 2)),
            np.quantile(chunk, 0.1, axis=(1, 2)), np.quantile(chunk, 0.9, axis=(1, 2)),
            center.mean(axis=(1, 2)), center.std(axis=(1, 2)),
            od.mean(axis=(1, 2)), od.std(axis=(1, 2)),
            od_c.mean(axis=(1, 2)), od_c.std(axis=(1, 2)),
        ]
        gray = 0.299 * chunk[..., 0] + 0.587 * chunk[..., 1] + 0.114 * chunk[..., 2]
        gx = np.abs(np.diff(gray, axis=2)).mean(axis=(1, 2), keepdims=False)[:, None]
        gy = np.abs(np.diff(gray, axis=1)).mean(axis=(1, 2), keepdims=False)[:, None]
        g_std = np.abs(np.diff(gray, axis=2)).std(axis=(1, 2))[:, None]
        lap = np.abs(gray[:, 2:, 1:-1] + gray[:, :-2, 1:-1] + gray[:, 1:-1, 2:] + gray[:, 1:-1, :-2]
                     - 4 * gray[:, 1:-1, 1:-1])
        lap_m = lap.mean(axis=(1, 2))[:, None]
        lap_s = lap.std(axis=(1, 2))[:, None]
        tissue_frac = (gray < 0.85).mean(axis=(1, 2))[:, None]
        r_m = chunk[..., 0].mean(axis=(1, 2))[:, None]
        g_m = chunk[..., 1].mean(axis=(1, 2))[:, None]
        b_m = chunk[..., 2].mean(axis=(1, 2))[:, None]
        rb_ratio = r_m / (b_m + 1e-3)
        gb_ratio = g_m / (b_m + 1e-3)
        rg_ratio = r_m / (g_m + 1e-3)
        dark_frac = (gray < 0.45).mean(axis=(1, 2))[:, None]
        dark_c_frac = (gray[:, 56:168, 56:168] < 0.45).mean(axis=(1, 2))[:, None]
        contrast = (np.quantile(gray, 0.9, axis=(1, 2)) - np.quantile(gray, 0.1, axis=(1, 2)))[:, None]
        f_list.extend([gx, gy, g_std, lap_m, lap_s, tissue_frac, rb_ratio, gb_ratio, rg_ratio,
                       dark_frac, dark_c_frac, contrast])
        feats[start:end] = np.concatenate(f_list, axis=1)
    return feats


def patch_features(slide_id, spot_ids):
    """Cached per slide: local/methods/real/features/<slide>.npz holds spot IDs and E (no pickle)."""
    cache = LOCAL / "features" / f"{slide_id}.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        if np.array_equal(z["spot_ids"].astype(str), spot_ids.astype(str)):
            return z["E"], int(z["n_patch"])
    E, n = _patch_features_uncached(slide_id, spot_ids)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, E=E, spot_ids=spot_ids.astype(str), n_patch=np.array(n))
    return E, n


def _patch_features_uncached(slide_id, spot_ids):
    path = PATCH_DIR / f"{slide_id}.h5"
    with h5py.File(path, "r") as h:
        pb = h["barcode"][:].ravel().astype(str)
        if len(set(pb.tolist())) != len(pb):
            raise ValueError(f"{slide_id}: duplicate patch barcodes")
        allf = np.zeros((len(pb), N_FEAT), dtype=np.float32)
        for lo in range(0, len(pb), 256):
            hi = min(len(pb), lo + 256)
            allf[lo:hi] = handcrafted_patch_features(h["img"][lo:hi])
    pos = {b: i for i, b in enumerate(pb.tolist())}
    missing = [s for s in spot_ids.tolist() if s not in pos]
    if missing:
        raise ValueError(f"{slide_id}: {len(missing)} spots lack patches")
    return allf[[pos[s] for s in spot_ids.tolist()]], len(pb)


def cohort_rows():
    with COHORT.open(encoding="utf-8-sig", newline="") as f:
        return {r["slide_id"]: r for r in csv.DictReader(f)}


def load_all():
    """Load 12 development slides: spots, xy, cells, counts, handcrafted E, and composition blocks."""
    genes = load_genes()
    rows = cohort_rows()
    out = {}
    for ref in development_slides():
        spots, xy, cells, counts = load_slide(ref.slide_id, ref.n_spots)
        E, n_patch = patch_features(ref.slide_id, spots)
        blocks = base_blocks(cells, xy)
        donor = rows[ref.slide_id]["donor_id"] or None
        out[ref.slide_id] = {
            "study": ref.study_id, "donor": donor, "spots": spots, "xy": xy,
            "counts": counts, "E": E.astype(np.float64), "n_patch": n_patch,
            "C": {"fractions": blocks["fractions"], "all28": blocks["all28"], "combined": blocks["combined"]},
        }
    return out, genes


def log_counts(counts):
    """log1p(10,000 * counts / total over the full assay), sparse CSR with unchanged sparsity."""
    total = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
    scale = 1e4 / np.maximum(1.0, total)
    x = counts.tocsr().astype(np.float64)
    x.data = np.log1p(x.data * np.repeat(scale, np.diff(x.indptr)))
    return x


def slide_variances(log_csr):
    """Per-gene ddof=1 variance over spots, in gene blocks (exact np.var per column)."""
    n_genes = log_csr.shape[1]
    v = np.zeros(n_genes)
    for a in range(0, n_genes, GENE_BLOCK):
        b = min(n_genes, a + GENE_BLOCK)
        v[a:b] = np.var(log_csr[:, a:b].toarray(), axis=0, ddof=1)
    return v


def panel_from_variances(train, V, genes, n=N_PANEL):
    """Same rule as evaluator.select_panel: mean within-slide variance over training slides, ties by gene ID."""
    mean_v = np.mean([V[s] for s in train], axis=0)
    order = sorted(range(genes.size), key=lambda j: (-mean_v[j], str(genes[j])))
    return np.asarray(order[:n], dtype=int)


def fold_training_sets(studies):
    """Every training set any outer or inner fold can request: all studies minus one, and minus two."""
    sets = set()
    groups = sorted(set(studies.values()))
    for g in groups:
        outer = tuple(sorted(x for x in groups if x != g))
        sets.add(outer)
        for h in outer:
            sets.add(tuple(sorted(x for x in outer if x != h)))
    return sorted(sets)


def union_universe(slide_study, V, genes):
    """Union of panels over all training sets. Returns sorted gene IDs and their indices in the full assay."""
    studies = {s: st for s, st in slide_study.items()}
    chosen = set()
    per_set = {}
    for studies_in in fold_training_sets(studies):
        train = [s for s in studies if studies[s] in studies_in]
        P = panel_from_variances(train, V, genes)
        per_set[studies_in] = P
        chosen.update(P.tolist())
    idx = np.array(sorted(chosen), dtype=int)
    return genes[idx], idx, per_set


def gene_universe_hash(gene_ids):
    return ordered_sha256(gene_ids)


def zfeat(x):
    return zscore(np.asarray(x, dtype=np.float64))
