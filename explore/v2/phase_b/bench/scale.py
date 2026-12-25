"""Time and memory of the largest section (NB06) from parts that finish in about a minute. Synthetic data, one thread by default.

python -m explore.v2.phase_b.bench.scale [THREADS]

Linear in cells: Score and side moments, measured on 6,000 cells. Constant per fit: one all-arms fit at the full-area yield and one at a small equal-count yield.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from . import fit as F
from .run import peak_mb
from .run_all import estimate


def synthetic(rng, cells, genes, per_cell):
    rate = rng.lognormal(0, 1.5, genes)
    p = np.cumsum(rate / rate.sum())
    row = np.repeat(np.arange(cells), rng.poisson(per_cell, cells))
    m = sparse.csr_matrix((np.ones(len(row), np.int32), (row, np.searchsorted(p, rng.random(len(row))).clip(max=genes - 1))), (cells, genes))
    m.sum_duplicates()
    m.sort_indices()
    return m


def clock(f):
    t = time.perf_counter()
    out = f()
    return time.perf_counter() - t, out


def main(threads):
    info = {r["id"]: r for r in json.loads((Path(__file__).parents[2] / "a1_data_audit/manifest.json").read_text())["retained_sections"]}["NB06"]
    cells, genes, rng, n = info["n_cells_eligible"], 5100, np.random.default_rng(0), 6000
    per_tile = cells / info["tiles_tissue"]
    window = int(per_tile * (300 / 56) ** 2)
    counts = synthetic(rng, n, genes, info["median_counts"] * 1.3)
    Z, W, panel = rng.normal(size=(n, 512)).astype(np.float16) * np.float16(.3), rng.normal(size=(512, genes)) * .01, np.arange(genes)
    t_score, score = clock(lambda: F.Score(Z, counts, np.arange(n), panel, 1, W))
    t_side, _ = clock(lambda: F.moments(Z, counts, np.arange(n), panel))
    out = dict(cells=cells, genes=genes, cells_per_window=window, nonzero_per_cell=counts.nnz / n, threads=threads)

    def one(size):
        w = np.split(np.arange(4 * size), 4)
        got, V = F.fit_cells(Z, counts, w, W, panel, 1)
        scorer = score.rotated(V)
        for a, f in got.items():
            scorer(f.D, base=a != "local")
    big, small = min(window, n // 4), max(min(window, n // 4) // 4, 20)
    out["fit_full_s"], _ = clock(lambda: one(big))
    out["fit_equal_s"], _ = clock(lambda: one(small))
    out["fit_sizes"] = [4 * big, 4 * small]
    out["score_s"], out["side_s"] = t_score * cells / n, t_side * cells / n                   # both directions together cover the section once
    designs = 23
    out["one_predictor_s"] = out["score_s"] + out["side_s"] + 2 * (2 * designs * out["fit_full_s"] + 5 * 22 * out["fit_equal_s"])     # assay and image-only windows, equal counts
    out["memory_gb"] = estimate(cells, genes, int(cells * counts.nnz / n))
    out["measured_peak_mb_here"] = peak_mb()
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    with threadpool_limits(k):
        main(k)
