"""Panel-gene detection in a single-cell reference (reference-s02).

Streams a MatrixMarket coordinate file (optionally gzip-compressed) and keeps
only the requested gene rows or columns, so peak memory stays bounded by the
chunk size plus the kept entries. Descriptive statistics only; no fitting.

Run from the repository root:

    python -B -m phase2.feasibility.reference.panel_detection all

Steps: ``verify`` (SHA256SUMS), ``stream`` (writes scratch arrays), ``analyze``
(writes the committed per-gene CSV and aggregate JSON), ``all``.
Real identifiers stay in ``local/phase2/reference-s02/``.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

__all__ = ["mtx_header", "mtx_orientation", "stream_mtx", "parse_sha256sums", "sha256_file",
           "group_detection", "panel_share", "low_detection", "allocate_quota",
           "sample_mixtures", "mixture_summary", "quantiles"]

QUANTILES = (0.0, 0.25, 0.5, 0.75, 1.0)
QNAMES = ("min", "q25", "median", "q75", "max")


# ---------------------------------------------------------------------------
# Hash verification
# ---------------------------------------------------------------------------

def parse_sha256sums(text):
    """Parse ``sha256sum`` output into {filename: lowercase hex digest}.

    Accepts ``<hex>  <name>`` and ``<hex> *<name>``. Raises ValueError for a
    malformed line or a name listed twice.
    """
    if not isinstance(text, str):
        raise ValueError("text: expected str")
    out = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.strip().split(None, 1)
        if len(parts) != 2 or len(parts[0]) != 64:
            raise ValueError("malformed SHA256SUMS line")
        digest, name = parts[0].lower(), parts[1].lstrip("*").strip()
        if any(c not in "0123456789abcdef" for c in digest) or not name:
            raise ValueError("malformed SHA256SUMS line")
        name = name.replace("\\", "/").split("/")[-1]
        if name in out:
            raise ValueError("file listed twice in SHA256SUMS")
        out[name] = digest
    return out


def sha256_file(path, block=1 << 22):
    """Return the SHA-256 hex digest of a file, read in blocks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# MatrixMarket streaming
# ---------------------------------------------------------------------------

def _open(path):
    path = Path(path)
    return gzip.open(path, "rb") if path.suffix == ".gz" else open(path, "rb")


def _read_header(fh):
    banner = fh.readline().decode("ascii", "replace").strip()
    parts = banner.split()
    if len(parts) != 5 or parts[0].lower() != "%%matrixmarket":
        raise ValueError("not a MatrixMarket file")
    obj, fmt, field, symmetry = (p.lower() for p in parts[1:])
    if obj != "matrix" or fmt != "coordinate":
        raise ValueError("only coordinate matrices are supported")
    if field not in ("integer", "real"):
        raise ValueError(f"unsupported field {field}")
    if symmetry != "general":
        raise ValueError(f"unsupported symmetry {symmetry}")
    lines, comments = 1, 0
    while True:
        raw = fh.readline()
        if not raw:
            raise ValueError("missing size line")
        lines += 1
        text = raw.decode("ascii", "replace").strip()
        if text.startswith("%"):
            comments += 1
            continue
        if not text:
            continue
        size = text.split()
        if len(size) != 3:
            raise ValueError("malformed size line")
        try:
            rows, cols, nnz = (int(v) for v in size)
        except ValueError:
            raise ValueError("malformed size line") from None
        if rows <= 0 or cols <= 0 or nnz < 0:
            raise ValueError("nonpositive matrix dimension")
        return dict(banner=banner, object=obj, format=fmt, field=field, symmetry=symmetry,
                    rows=rows, cols=cols, nnz=nnz, header_lines=lines, comment_lines=comments)


def mtx_header(path):
    """Read only the banner and size line of a MatrixMarket file (plain or .gz)."""
    with _open(path) as fh:
        return _read_header(fh)


def mtx_orientation(header, n_genes, n_cells):
    """Return "genes_x_cells" or "cells_x_genes" from header dimensions.

    Raises ValueError when the dimensions match neither orientation or both.
    """
    for name, value in (("n_genes", n_genes), ("n_cells", n_cells)):
        if not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name}: expected a positive int")
    gxc = header["rows"] == n_genes and header["cols"] == n_cells
    cxg = header["rows"] == n_cells and header["cols"] == n_genes
    if gxc and cxg:
        raise ValueError("ambiguous orientation: equal gene and cell counts")
    if gxc:
        return "genes_x_cells"
    if cxg:
        return "cells_x_genes"
    raise ValueError("matrix dimensions do not match the gene and cell lists")


def stream_mtx(path, orientation, keep, chunk_rows=4_000_000, progress=None):
    """Stream a coordinate MatrixMarket file and keep only selected genes.

    ``orientation`` is "genes_x_cells" or "cells_x_genes". ``keep`` is a list of
    0-based gene indices (unique) in the order of the output columns.

    Returns a dict with documented NumPy arrays:
    ``cell_total`` (float64, per cell sum over all genes), ``cell_nnz`` (int64,
    stored entries per cell), ``gene_total`` and ``gene_nnz`` (per gene),
    ``kept_rows`` / ``kept_cols`` / ``kept_vals`` (COO of cells x kept genes,
    0-based, file order) and scalars ``entries``, ``nonzero_entries``,
    ``noninteger_values``, ``header``, ``seconds``.
    Raises ValueError for out-of-range indices, nonfinite or negative values,
    or an entry count that differs from the header.
    """
    import pandas as pd

    if orientation not in ("genes_x_cells", "cells_x_genes"):
        raise ValueError("orientation must be genes_x_cells or cells_x_genes")
    if not isinstance(keep, (list, tuple)) or not keep:
        raise ValueError("keep: expected a non-empty list of gene indices")
    if any(not isinstance(k, (int, np.integer)) or isinstance(k, bool) for k in keep):
        raise ValueError("keep: expected integer gene indices")
    if len(set(int(k) for k in keep)) != len(keep):
        raise ValueError("keep: duplicate gene index")
    if not isinstance(chunk_rows, int) or chunk_rows <= 0:
        raise ValueError("chunk_rows: expected a positive int")
    start = time.time()
    with _open(path) as fh:
        header = _read_header(fh)
        if orientation == "genes_x_cells":
            n_genes, n_cells, gene_col, cell_col = header["rows"], header["cols"], 0, 1
        else:
            n_cells, n_genes, cell_col, gene_col = header["rows"], header["cols"], 0, 1
        if min(keep) < 0 or max(keep) >= n_genes:
            raise ValueError("keep: gene index out of range")
        slot = np.full(n_genes, -1, dtype=np.int64)
        slot[np.asarray(keep, dtype=np.int64)] = np.arange(len(keep))
        cell_total = np.zeros(n_cells, dtype=np.float64)
        cell_nnz = np.zeros(n_cells, dtype=np.int64)
        gene_total = np.zeros(n_genes, dtype=np.float64)
        gene_nnz = np.zeros(n_genes, dtype=np.int64)
        kept_r, kept_c, kept_v = [], [], []
        entries = nonzero = noninteger = 0
        reader = pd.read_csv(fh, sep=r"\s+", header=None, names=("a", "b", "v"),
                             dtype={"a": np.int64, "b": np.int64, "v": np.float64},
                             chunksize=chunk_rows, engine="c", comment="%")
        for chunk in reader:
            arr_a = chunk["a"].to_numpy()
            arr_b = chunk["b"].to_numpy()
            vals = chunk["v"].to_numpy()
            if not np.all(np.isfinite(vals)):
                raise ValueError("nonfinite or missing value in matrix")
            if np.any(vals < 0):
                raise ValueError("negative value in matrix")
            genes = (arr_a if gene_col == 0 else arr_b) - 1
            cells = (arr_b if cell_col == 1 else arr_a) - 1
            if genes.min() < 0 or genes.max() >= n_genes or cells.min() < 0 or cells.max() >= n_cells:
                raise ValueError("matrix index out of range")
            entries += len(vals)
            nz = vals != 0
            nonzero += int(nz.sum())
            noninteger += int(np.count_nonzero(vals != np.round(vals)))
            cell_total += np.bincount(cells, weights=vals, minlength=n_cells)
            cell_nnz += np.bincount(cells[nz], minlength=n_cells)
            gene_total += np.bincount(genes, weights=vals, minlength=n_genes)
            gene_nnz += np.bincount(genes[nz], minlength=n_genes)
            s = slot[genes]
            hit = s >= 0
            if hit.any():
                kept_r.append(cells[hit].astype(np.int32))
                kept_c.append(s[hit].astype(np.int32))
                kept_v.append(vals[hit].astype(np.float32))
            del chunk, arr_a, arr_b, vals, genes, cells, nz, s, hit
            if progress:
                progress(entries, header["nnz"])
    if entries != header["nnz"]:
        raise ValueError(f"entry count {entries} differs from header nnz {header['nnz']}")
    cat = (lambda xs, dt: np.concatenate(xs) if xs else np.zeros(0, dtype=dt))
    return dict(header=header, orientation=orientation, n_genes=n_genes, n_cells=n_cells,
                cell_total=cell_total, cell_nnz=cell_nnz, gene_total=gene_total,
                gene_nnz=gene_nnz, kept_rows=cat(kept_r, np.int32),
                kept_cols=cat(kept_c, np.int32), kept_vals=cat(kept_v, np.float32),
                entries=entries, nonzero_entries=nonzero, noninteger_values=noninteger,
                seconds=round(time.time() - start, 1))


# ---------------------------------------------------------------------------
# Descriptive statistics
# ---------------------------------------------------------------------------

def quantiles(values, probs=QUANTILES, names=QNAMES):
    """Return {name: quantile} (linear interpolation), with n. Empty input -> None values."""
    values = np.asarray(values, dtype=np.float64).ravel()
    if values.size and not np.all(np.isfinite(values)):
        raise ValueError("nonfinite value")
    out = dict(n=int(values.size))
    for p, name in zip(probs, names):
        out[name] = float(np.quantile(values, p)) if values.size else None
    return out


def _labels(values, n, name):
    if not isinstance(values, (list, tuple)) or len(values) != n:
        raise ValueError(f"{name}: expected a list with one label per cell")
    for v in values:
        if not isinstance(v, str) or not v or v != v.strip():
            raise ValueError(f"{name}: empty, non-string or padded label")
    return np.asarray(values, dtype=object)


def _csr(matrix):
    from scipy import sparse
    m = sparse.csr_matrix(matrix, dtype=np.float64)
    if m.nnz and not np.all(np.isfinite(m.data)):
        raise ValueError("nonfinite value in matrix")
    if m.nnz and np.any(m.data < 0):
        raise ValueError("negative value in matrix")
    return m


def group_detection(counts, groups, donors, include):
    """Per-gene detection by group, with between-donor spread.

    ``counts`` is cells x genes (dense or SciPy sparse). ``groups`` and
    ``donors`` are per-cell label lists. ``include`` is a per-cell bool list
    (False for excluded cells such as multiplets). For each group returns a
    dict with ``cells``, ``donors`` and documented NumPy arrays (length genes):
    ``detection`` (fraction of cells with count > 0), ``mean`` (mean count
    per cell), and ``donor_detection`` (donors x genes array, donor order as
    in ``donor_names``).
    """
    m = _csr(counts)
    n = m.shape[0]
    g = _labels(groups, n, "groups")
    d = _labels(donors, n, "donors")
    if not isinstance(include, (list, tuple, np.ndarray)) or len(include) != n:
        raise ValueError("include: expected one bool per cell")
    inc = np.asarray(include)
    if inc.dtype != bool:
        raise ValueError("include: expected bools")
    detected = m.copy()
    detected.data = (detected.data > 0).astype(np.float64)
    out = {}
    for group in sorted(set(g[inc])):
        rows = np.flatnonzero(inc & (g == group))
        sub, det = m[rows], detected[rows]
        names = sorted(set(d[rows]))
        per = np.zeros((len(names), m.shape[1]))
        for k, donor in enumerate(names):
            idx = rows[d[rows] == donor]
            per[k] = np.asarray(detected[idx].sum(axis=0)).ravel() / len(idx)
        out[group] = dict(cells=int(len(rows)), donors=len(names), donor_names=names,
                          detection=np.asarray(det.sum(axis=0)).ravel() / len(rows),
                          mean=np.asarray(sub.sum(axis=0)).ravel() / len(rows),
                          donor_detection=per)
    return out


def panel_share(panel_total, cell_total, labels, include):
    """Panel share of total UMI per cell, summarized per label.

    Returns {label: {cells, zero_total_cells, pooled_share, share quantiles}}.
    Pooled share is sum(panel) / sum(total). Cells with zero total are
    counted and left out of the per-cell quantiles.
    """
    p = np.asarray(panel_total, dtype=np.float64)
    t = np.asarray(cell_total, dtype=np.float64)
    if p.ndim != 1 or p.shape != t.shape:
        raise ValueError("panel_total and cell_total must be 1-D and equal length")
    if not (np.all(np.isfinite(p)) and np.all(np.isfinite(t))):
        raise ValueError("nonfinite total")
    if np.any(p < 0) or np.any(p > t):
        raise ValueError("panel total must lie between 0 and the cell total")
    lab = _labels(labels, len(p), "labels")
    inc = np.asarray(include)
    if inc.shape != p.shape or inc.dtype != bool:
        raise ValueError("include: expected one bool per cell")
    out = {}
    for label in sorted(set(lab[inc])):
        rows = inc & (lab == label)
        pos = rows & (t > 0)
        out[label] = dict(cells=int(rows.sum()), zero_total_cells=int((rows & (t == 0)).sum()),
                          pooled_share=float(p[rows].sum() / t[rows].sum()) if t[rows].sum() else None,
                          share=quantiles(p[pos] / t[pos]))
    return out


def low_detection(genes, detection_a, detection_b, threshold=0.01):
    """Genes whose detection fraction is below ``threshold`` in both groups, in input order."""
    genes = list(genes)
    a = np.asarray(detection_a, dtype=np.float64)
    b = np.asarray(detection_b, dtype=np.float64)
    if a.shape != (len(genes),) or b.shape != (len(genes),):
        raise ValueError("detection arrays must have one value per gene")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ValueError("nonfinite detection")
    if not (isinstance(threshold, float) and 0 < threshold <= 1):
        raise ValueError("threshold must be a float in (0, 1]")
    return [g for g, x, y in zip(genes, a, b) if x < threshold and y < threshold]


def allocate_quota(fractions, size):
    """Integer counts summing to ``size`` by largest remainder.

    ``fractions`` maps stratum -> nonnegative weight (renormalized). Ties in
    the remainder are broken by stratum name, which is documented and
    deterministic. Returns {stratum: count} in sorted stratum order.
    """
    if not isinstance(size, int) or size <= 0:
        raise ValueError("size must be a positive int")
    if not isinstance(fractions, dict) or not fractions:
        raise ValueError("fractions: expected a non-empty dict")
    keys = sorted(fractions)
    _labels(keys, len(keys), "strata")
    w = np.array([fractions[k] for k in keys], dtype=np.float64)
    if not np.all(np.isfinite(w)) or np.any(w < 0) or w.sum() <= 0:
        raise ValueError("fractions must be finite, nonnegative and not all zero")
    exact = w / w.sum() * size
    base = np.floor(exact).astype(int)
    order = sorted(range(len(keys)), key=lambda i: (-(exact[i] - base[i]), keys[i]))
    for i in order[:size - int(base.sum())]:
        base[i] += 1
    return {k: int(c) for k, c in zip(keys, base)}


def sample_mixtures(donor_cells, per_donor, size, seed, strata=None, quota=None):
    """Donor-balanced mixtures of ``size`` cells, all drawn within one donor.

    ``donor_cells`` is a list of (donor_label, int array of cell indices) in a
    fixed order. Every donor gets ``per_donor`` mixtures. Without ``quota``,
    cells are drawn without replacement and a donor with fewer than ``size``
    cells is skipped. With ``quota`` ({stratum: count}, summing to ``size``)
    and ``strata`` (per-cell stratum label array indexed by cell index),
    each stratum is drawn without replacement when the donor has enough
    cells, with replacement when it has fewer, and the donor is skipped if a
    required stratum has no cells.

    Returns ``members`` (mixtures x size int64 array), ``donor`` (int array,
    position in ``donor_cells``), ``replaced`` (bool array: mixture used
    replacement), and JSON fields ``skipped`` (list of donor positions),
    ``short_strata`` ({stratum: donors with fewer cells than the quota}).
    """
    if not isinstance(per_donor, int) or per_donor <= 0:
        raise ValueError("per_donor must be a positive int")
    if not isinstance(size, int) or size <= 0:
        raise ValueError("size must be a positive int")
    if not isinstance(seed, int) or isinstance(seed, bool):
        raise ValueError("seed must be an int")
    if not isinstance(donor_cells, (list, tuple)) or not donor_cells:
        raise ValueError("donor_cells: expected a non-empty list")
    if (quota is None) != (strata is None):
        raise ValueError("quota and strata go together")
    if quota is not None:
        if sum(quota.values()) != size or any(not isinstance(v, int) or v < 0 for v in quota.values()):
            raise ValueError("quota must be nonnegative ints summing to size")
        strata = np.asarray(strata, dtype=object)
    labels = [d for d, _ in donor_cells]
    _labels(labels, len(labels), "donor labels")
    if len(set(labels)) != len(labels):
        raise ValueError("duplicate donor")
    rng = np.random.default_rng(seed)
    members, donor, replaced, skipped = [], [], [], []
    short = {k: 0 for k in sorted(quota)} if quota else {}
    for pos, (_, cells) in enumerate(donor_cells):
        cells = np.asarray(cells, dtype=np.int64)
        if cells.ndim != 1 or len(set(cells.tolist())) != len(cells):
            raise ValueError("donor cells must be a 1-D array of unique indices")
        if quota is None:
            if len(cells) < size:
                skipped.append(pos)
                continue
            for _ in range(per_donor):
                members.append(rng.choice(cells, size=size, replace=False))
                donor.append(pos)
                replaced.append(False)
            continue
        pools = {k: cells[strata[cells] == k] for k in sorted(quota)}
        if any(quota[k] > 0 and len(pools[k]) == 0 for k in pools):
            skipped.append(pos)
            continue
        lacking = [k for k in pools if len(pools[k]) < quota[k]]
        for k in lacking:
            short[k] += 1
        for _ in range(per_donor):
            parts = [rng.choice(pools[k], size=quota[k], replace=len(pools[k]) < quota[k])
                     for k in sorted(quota) if quota[k]]
            members.append(np.concatenate(parts))
            donor.append(pos)
            replaced.append(bool(lacking))
    return dict(members=np.array(members, dtype=np.int64).reshape(-1, size),
                donor=np.array(donor, dtype=np.int64), replaced=np.array(replaced, dtype=bool),
                skipped=skipped, short_strata=short)


def mixture_summary(members, counts, lineage):
    """Summarize mixtures: summed panel counts, zero totals, lineage mix.

    ``members`` is mixtures x size (cell indices, repeats allowed); ``counts``
    is cells x genes; ``lineage`` is a per-cell label array. Returns JSON
    fields plus the documented array ``sums`` (mixtures x genes).
    """
    from scipy import sparse
    m = _csr(counts)
    members = np.asarray(members, dtype=np.int64)
    if members.ndim != 2 or members.size == 0:
        raise ValueError("members: expected a non-empty 2-D array")
    if members.min() < 0 or members.max() >= m.shape[0]:
        raise ValueError("members: cell index out of range")
    lineage = np.asarray(lineage, dtype=object)
    if lineage.shape != (m.shape[0],):
        raise ValueError("lineage: one label per cell")
    k, size = members.shape
    assign = sparse.csr_matrix((np.ones(members.size), (np.repeat(np.arange(k), size),
                                                        members.ravel())), shape=(k, m.shape[0]))
    sums = np.asarray((assign @ m).todense())
    totals = sums.sum(axis=1)
    labs = sorted(set(lineage[members.ravel()]) | set(lineage))
    frac = {lab: (lineage[members] == lab).mean(axis=1) for lab in labs}
    return dict(mixtures=int(k), size=int(size), total=quantiles(totals),
                zero_total=int((totals == 0).sum()),
                zero_genes=quantiles((sums == 0).sum(axis=1)),
                lineage_mean={lab: float(v.mean()) for lab, v in frac.items()},
                lineage_q=dict((lab, quantiles(v)) for lab, v in frac.items()),
                sums=sums)


# ---------------------------------------------------------------------------
# Runner on GSE136831 (paths under the repository root)
# ---------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parents[3]
DL = ROOT / "local/phase2/downloads/gse136831"
MTX = DL / "GSE136831_RawCounts_Sparse.mtx.gz"
S01 = ROOT / "local/phase2/reference-s01"
S02 = ROOT / "local/phase2/reference-s02"
OUT = Path(__file__).resolve().parent
GROUPS = ("IPF", "Control", "COPD")
LINEAGES = ("Endothelial", "Epithelial", "Lymphoid", "Myeloid", "Stromal")
SEEDS = (0, 1, 2, 3, 4)
MIX_SIZE = 100
PER_DONOR = 10  # assumption: mixtures per donor per seed (EXPERIMENT.md sets no number)


def _unquote(x):
    return x[1:-1] if len(x) >= 2 and x[0] == x[-1] == '"' else x


def _tsv(path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return [[_unquote(c) for c in line.rstrip("\n").split("\t")] for line in fh]


def _peak_mb():
    try:
        import psutil
        info = psutil.Process().memory_info()
        return round(getattr(info, "peak_wset", info.rss) / 2**20, 1)
    except Exception:  # pragma: no cover
        return None


def _round(x, nd=6):
    if x is None or isinstance(x, (str, bool, int)):
        return x
    if isinstance(x, float):
        return float(f"{x:.{nd}g}") if math.isfinite(x) else None
    if isinstance(x, dict):
        return {k: _round(v, nd) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_round(v, nd) for v in x]
    if isinstance(x, np.generic):
        return _round(x.item(), nd)
    return x


def load_reference():
    genes = _tsv(S01 / "GSE136831_AllCells.GeneIDs.txt.gz")
    meta = _tsv(S01 / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz")
    with gzip.open(S01 / "GSE136831_AllCells.cellBarcodes.txt.gz", "rt", encoding="utf-8") as fh:
        barcodes = [_unquote(line.rstrip("\n")) for line in fh if line.strip()]
    head = meta[0]
    rows = meta[1:]
    col = {h: i for i, h in enumerate(head)}
    return dict(gene_header=genes[0], ensembl=[g[0] for g in genes[1:]], symbol=[g[1] for g in genes[1:]],
                barcodes=barcodes, meta_header=head,
                meta={h: [r[col[h]] for r in rows] for h in head})


def panel_indices(symbols):
    from phase2.feasibility.reference import intersect_features
    panel = (S01 / "panel_st8_sorted.txt").read_text(encoding="utf-8").split("\n")
    panel = [p for p in panel if p]
    res = intersect_features(panel, symbols, None)
    exact = [(m["panel"], m["reference_index"]) for m in res["matches"] if m["rule"] == "exact"]
    ctgf = [i for i, s in enumerate(symbols) if s == "CTGF"]
    if len(ctgf) != 1:
        raise ValueError("CTGF not found exactly once in the atlas symbol column")
    return dict(panel=len(panel), exact=exact, ctgf=ctgf[0], missing=res["missing"],
                status=res["mapping_status"])


def verify():
    sums = DL / "SHA256SUMS"
    if not sums.is_file():
        return dict(state="waiting", sha256sums=False)
    listed = parse_sha256sums(sums.read_text(encoding="utf-8"))
    if MTX.name not in listed:
        raise ValueError("SHA256SUMS does not list the matrix")
    digest = sha256_file(MTX)
    return dict(state="verified" if digest == listed[MTX.name] else "mismatch", sha256sums=True,
                sha256=digest, expected=listed[MTX.name], bytes=MTX.stat().st_size)


def run_stream(log=print):
    S02.mkdir(parents=True, exist_ok=True)
    ver = verify()
    log(json.dumps({k: v for k, v in ver.items() if k != "expected"}))
    if ver["state"] != "verified":
        raise SystemExit("matrix not verified; stopping")
    ref = load_reference()
    header = mtx_header(MTX)
    orient = mtx_orientation(header, len(ref["ensembl"]), len(ref["barcodes"]))
    pan = panel_indices(ref["symbol"])
    keep = [j for _, j in pan["exact"]] + [pan["ctgf"]]
    last = [0.0]

    def progress(done, total):
        now = time.time()
        if now - last[0] > 60:
            last[0] = now
            log(f"  {done:,}/{total:,} entries ({done / total:.1%}), peak {_peak_mb()} MB")

    res = stream_mtx(MTX, orient, keep, chunk_rows=4_000_000, progress=progress)
    peak = _peak_mb()
    np.savez_compressed(S02 / "panel_counts.npz", rows=res["kept_rows"], cols=res["kept_cols"],
                        vals=res["kept_vals"], cell_total=res["cell_total"], cell_nnz=res["cell_nnz"],
                        gene_total=res["gene_total"], gene_nnz=res["gene_nnz"],
                        keep=np.array(keep, dtype=np.int64))
    info = dict(verify=ver, header=header, orientation=orient, keep_genes=len(keep),
                entries=res["entries"], nonzero_entries=res["nonzero_entries"],
                noninteger_values=res["noninteger_values"], kept_entries=int(len(res["kept_vals"])),
                seconds=res["seconds"], peak_working_set_mb=peak)
    (S02 / "stream_info.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    log(json.dumps(dict(seconds=res["seconds"], peak_mb=peak, entries=res["entries"])))
    return info


def run_analyze(log=print):
    from scipy import sparse
    info = json.loads((S02 / "stream_info.json").read_text(encoding="utf-8"))
    ref = load_reference()
    pan = panel_indices(ref["symbol"])
    z = np.load(S02 / "panel_counts.npz")
    keep = z["keep"].tolist()
    n_cells = len(ref["barcodes"])
    counts = sparse.coo_matrix((z["vals"].astype(np.float64), (z["rows"], z["cols"])),
                               shape=(n_cells, len(keep)))
    before = counts.nnz
    counts = counts.tocsr()
    counts.sum_duplicates()
    duplicate_coords = int(before - counts.nnz)
    meta = ref["meta"]
    group = meta["Disease_Identity"]
    donor = meta["Subject_Identity"]
    lineage = np.asarray(meta["CellType_Category"], dtype=object)
    include = lineage != "Multiplet"
    n_umi = np.array([float(v) for v in meta["nUMI"]])
    n_gene = np.array([int(v) for v in meta["nGene"]])
    cell_total, cell_nnz = z["cell_total"], z["cell_nnz"]
    gene_nnz = z["gene_nnz"]
    exact_genes = [g for g, _ in pan["exact"]]
    n_exact = len(exact_genes)
    names = exact_genes + ["CTGF"]

    # 1. Header, orientation and agreement with the gene, barcode and metadata files.
    agree = dict(
        header=info["header"], orientation=info["orientation"],
        gene_rows=len(ref["ensembl"]), barcodes=n_cells, metadata_rows=len(group),
        barcodes_equal_metadata=ref["barcodes"] == meta["CellBarcode_Identity"],
        entries=info["entries"], nonzero_entries=info["nonzero_entries"],
        noninteger_values=info["noninteger_values"],
        cell_total_equals_nUMI=int((cell_total == n_umi).sum()),
        cell_total_abs_diff=quantiles(np.abs(cell_total - n_umi)),
        cell_nnz_equals_nGene=int((cell_nnz == n_gene).sum()),
        cell_nnz_abs_diff=quantiles(np.abs(cell_nnz - n_gene)),
        cells_with_zero_total=int((cell_total == 0).sum()),
        genes_with_no_entries=int((gene_nnz == 0).sum()),
        panel_duplicate_coordinates=duplicate_coords,
        sha256=info["verify"]["sha256"], sha256_matches_SHA256SUMS=info["verify"]["state"] == "verified",
        stream_seconds=info["seconds"], peak_working_set_mb=info["peak_working_set_mb"])

    # 3. Detection per group (multiplets excluded).
    det = group_detection(counts, list(group), list(donor), include)
    rows_out = []
    for k, gene in enumerate(names):
        rec = dict(gene=gene, atlas_ensembl=ref["ensembl"][keep[k]],
                   match="exact" if k < n_exact else "alias_candidate_CCN2")
        for g in GROUPS:
            d = det[g]
            rec[f"{g}_detection"] = d["detection"][k]
            rec[f"{g}_mean_umi"] = d["mean"][k]
            q = quantiles(d["donor_detection"][:, k])
            for name in QNAMES:
                rec[f"{g}_donor_det_{name}"] = q[name]
        rows_out.append(rec)
    low = low_detection(names, det["IPF"]["detection"], det["Control"]["detection"], 0.01)
    for rec in rows_out:
        rec["below_1pct_IPF_and_Control"] = rec["gene"] in low

    # Scratch: per-donor detection arrays (real donor IDs stay local).
    np.savez_compressed(S02 / "donor_detection.npz",
                        **{f"{g}_detection": det[g]["donor_detection"] for g in GROUPS},
                        genes=np.array(names))
    (S02 / "donor_order.json").write_text(json.dumps({g: det[g]["donor_names"] for g in GROUPS}),
                                          encoding="utf-8")
    ids = sorted(set(donor) | set(meta["Library_Identity"]))
    (S02 / "identifiers.json").write_text(json.dumps(ids), encoding="utf-8")

    # 4. Panel share of total UMI.
    panel_total = np.asarray(counts[:, :n_exact].sum(axis=1)).ravel()
    np.savez_compressed(S02 / "cell_panel_total.npz", panel_total=panel_total, cell_total=cell_total)
    share = {}
    grp = np.asarray(group, dtype=object)
    for g in GROUPS:
        rows = grp == g
        share[g] = dict(all=panel_share(panel_total[rows], cell_total[rows],
                                        ["all"] * int(rows.sum()), include[rows])["all"],
                        by_lineage=panel_share(panel_total[rows], cell_total[rows],
                                               list(lineage[rows]), include[rows]))

    # 6. Mixtures (IPF and Control only).
    spatial = json.loads((S01 / "measured.json").read_text(encoding="utf-8"))["spatial_lineage_fraction"]
    target = {"IPF": spatial["fraction"]["Disease"], "Control": spatial["fraction"]["Control"]}
    mixtures = {}
    exact_counts = counts[:, :n_exact]
    ctgf_counts = counts[:, n_exact:]
    lineage_inc = np.where(include, lineage, "Multiplet")
    for variant in ("random", "lineage_stratified"):
        mixtures[variant] = {}
        for g in ("IPF", "Control"):
            rows = np.flatnonzero(include & (grp == g))
            dnames = sorted(set(np.asarray(donor, dtype=object)[rows]))
            dons = np.asarray(donor, dtype=object)
            donor_cells = [(name, rows[dons[rows] == name]) for name in dnames]
            quota = allocate_quota(target[g], MIX_SIZE) if variant == "lineage_stratified" else None
            per_seed, pooled_tot, pooled_zero = [], [], 0
            for seed in SEEDS:
                mix = sample_mixtures(donor_cells, PER_DONOR, MIX_SIZE, seed,
                                      strata=lineage_inc if quota else None, quota=quota)
                summ = mixture_summary(mix["members"], exact_counts, lineage_inc)
                ctgf = mixture_summary(mix["members"], ctgf_counts, lineage_inc)
                totals = summ["sums"].sum(axis=1)
                pooled_tot.append(totals)
                pooled_zero += summ["zero_total"]
                np.savez_compressed(S02 / f"mixtures_{variant}_{g}_seed{seed}.npz",
                                    members=mix["members"], donor=mix["donor"],
                                    replaced=mix["replaced"], sums=summ["sums"].astype(np.float32))
                per_seed.append(dict(seed=seed, donors_used=len(dnames) - len(mix["skipped"]),
                                     donors_skipped=len(mix["skipped"]),
                                     mixtures=summ["mixtures"], total=summ["total"],
                                     zero_total=summ["zero_total"], zero_genes=summ["zero_genes"],
                                     lineage_mean=summ["lineage_mean"],
                                     replaced_mixtures=int(mix["replaced"].sum()),
                                     short_strata=mix["short_strata"],
                                     ctgf_zero_mixtures=int((ctgf["sums"][:, 0] == 0).sum())))
            mixtures[variant][g] = dict(donors=len(dnames), per_donor=PER_DONOR, size=MIX_SIZE,
                                        quota=quota, pooled_total=quantiles(np.concatenate(pooled_tot)),
                                        pooled_zero_total=pooled_zero, seeds=per_seed)

    # Gene-level summaries for the report.
    gene_summary = {}
    for g in GROUPS:
        dd = det[g]["detection"][:n_exact]
        dq = det[g]["donor_detection"][:, :n_exact]
        dcells = [int(c) for c in np.bincount(
            np.unique(np.asarray(donor, dtype=object)[include & (grp == g)],
                      return_inverse=True)[1])]
        gene_summary[g] = dict(cells=det[g]["cells"], donors=det[g]["donors"],
                               cells_per_donor=quantiles(dcells),
                               donor_iqr_across_genes=quantiles(
                                   np.quantile(dq, 0.75, axis=0) - np.quantile(dq, 0.25, axis=0)),
                               donor_max_over_min_detected=quantiles(
                                   [dq[:, j].max() / dq[:, j].min() for j in range(n_exact)
                                    if dq[:, j].min() > 0]),
                               genes_absent_in_some_donor=int((dq.min(axis=0) == 0).sum()),
                               detection=quantiles(dd), mean_umi=quantiles(det[g]["mean"][:n_exact]),
                               genes_below_1pct=int((dd < 0.01).sum()),
                               genes_below_10pct=int((dd < 0.10).sum()),
                               genes_above_50pct=int((dd > 0.50).sum()))
    agree["analysis_peak_working_set_mb"] = _peak_mb()
    agree["kept_entries"] = info["kept_entries"]
    ctgf_row = rows_out[-1]
    aggregate = dict(
        run="reference-s02", evidence_class="measured",
        script="python -B -m phase2.feasibility.reference.panel_detection all",
        scratch="local/phase2/reference-s02/",
        panel=dict(exact=n_exact, ctgf_tracked=True, source_panel=pan["panel"],
                   missing=pan["missing"], mapping_status_exact=pan["status"]),
        matrix=agree, exclusions=dict(multiplet_cells=int((~include).sum())),
        detection_summary=gene_summary,
        ctgf={k: ctgf_row[k] for k in ctgf_row if k.startswith(("IPF_", "Control_", "COPD_"))},
        low_detection_both_groups=dict(threshold=0.01, n=len(low), genes=low),
        panel_share=share, mixtures=mixtures,
        mixture_notes=dict(per_donor="assumption: 10 mixtures per donor per seed",
                           sampling="without replacement within donor; stratified variant uses "
                                    "replacement only for strata with fewer cells than the quota",
                           quota_rule="largest remainder, ties by lineage name",
                           target_fractions="spatial lineage fractions from reference-s01 "
                                            "(Disease for IPF, Control for Control)",
                           genes="336 exact panel genes; CTGF tracked separately"))
    with open(OUT / "s02_panel_detection.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]))
        w.writeheader()
        for rec in rows_out:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in rec.items()})
    (OUT / "s02_aggregate.json").write_text(json.dumps(_round(aggregate), indent=1) + "\n",
                                            encoding="utf-8")
    log("analysis written")
    return aggregate


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("verify", "stream", "analyze", "all"))
    args = parser.parse_args(argv)
    if args.step == "verify":
        print(json.dumps({k: v for k, v in verify().items() if k != "expected"}))
    if args.step in ("stream", "all"):
        run_stream()
    if args.step in ("analyze", "all"):
        run_analyze()


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
    main()
