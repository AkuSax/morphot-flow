"""Reconstruction feasibility utilities. Owned by the reconstruction worker.

Offline helpers for rebuilding paired H&E patch / niche-count rows from Xenium
outputs such as GSE250346. No network access, no file I/O.

Conventions
- Coordinates are (x, y) in micrometres unless a name ends in ``_px``.
- Patches are axis-aligned squares. A point belongs to the patch whose
  half-open box ``[x0, x0 + size) x [y0, y0 + size)`` contains it. Patch origins
  must lie on one lattice of spacing ``size`` so that boxes never overlap; each
  point is therefore assigned to at most one patch. Points outside every patch
  get index -1 and are counted, never dropped silently.
- Functions raise ``ValueError`` for invalid shapes, nonfinite values, empty or
  non-string identifiers and identifiers with surrounding whitespace.
- ``check_*`` functions return a JSON-serializable report with ``passed`` and a
  list of ``problems``; they never reorder or repair the input.
"""
from collections import Counter
from collections.abc import Mapping, Sequence
import hashlib

import numpy as np

__all__ = [
    "BOUNDARY_RULE", "XENIUM_PIXEL_UM", "apply_affine", "check_alignment", "pixel_to_um",
    "assign_patches", "aggregate_patches", "aggregate_transcripts", "check_features",
    "check_samples", "patch_row_ids", "to_rows",
]

#: Xenium morphology pixel size; GSE250346 registered H&E TIFFs carry the same scale.
XENIUM_PIXEL_UM = 0.2125
BOUNDARY_RULE = ("half-open: a point at (x, y) belongs to the patch with x0 <= x < x0 + size "
                 "and y0 <= y < y0 + size; points on a shared edge go to the right/lower patch")
_CONTROL_PREFIXES = ("negcontrol", "unassignedcodeword", "blank", "deprecatedcodeword",
                     "intergenic", "genomiccontrol")
_UNKNOWN = {"unknown", "na", "n/a", "nan", "none", "null", "missing", "unk", "?"}


# ---------------------------------------------------------------- validation
def _text(value, field):
    if not isinstance(value, str) or not value or value != value.strip() or "\x00" in value:
        raise ValueError(f"{field} must be a nonempty string without surrounding whitespace")
    return value


def _names(values, field):
    if isinstance(values, (str, bytes)) or not isinstance(values, (Sequence, np.ndarray)):
        raise ValueError(f"{field} must be an ordered sequence of strings")
    if isinstance(values, np.ndarray) and values.ndim != 1:
        raise ValueError(f"{field} must be one-dimensional")
    out = [_text(v, field) for v in values]
    if not out:
        raise ValueError(f"{field} is empty")
    return out


def _real(value, field, ndim=None, cols=None):
    array = np.asarray(value)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{field} must be real-valued")
    array = array.astype(np.float64, copy=False)
    if ndim is not None and array.ndim != ndim:
        raise ValueError(f"{field} must have {ndim} dimensions")
    if cols is not None and (array.ndim != 2 or array.shape[1] != cols):
        raise ValueError(f"{field} must have shape [N, {cols}]")
    if not np.isfinite(array).all():
        raise ValueError(f"{field} contains nonfinite values")
    return array


def _counts(value, field, ndim):
    array = np.asarray(value)
    if array.dtype.kind not in "iuf" or array.ndim != ndim:
        raise ValueError(f"{field} must be a {ndim}-D numeric array")
    if array.dtype.kind == "f":
        if not np.isfinite(array).all() or np.any(array != np.floor(array)):
            raise ValueError(f"{field} must hold finite integer values")
        if array.size and np.abs(array).max() > 2 ** 53:
            raise ValueError(f"{field} exceeds exact float range")
    if np.any(array < 0):
        raise ValueError(f"{field} must be nonnegative")
    return array.astype(np.int64)


def _size(value, field):
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{field} must be a positive number")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{field} must be a positive finite number")
    return value


# ------------------------------------------------------------------ geometry
def _matrix(matrix):
    m = _real(matrix, "matrix", ndim=2)
    if m.shape == (2, 3):
        return m
    if m.shape == (3, 3):
        if not np.allclose(m[2], (0.0, 0.0, 1.0), rtol=0, atol=1e-12):
            raise ValueError("3x3 matrix must be affine (last row 0, 0, 1)")
        return m[:2]
    raise ValueError("matrix must be 2x3 or 3x3")


def apply_affine(points, matrix):
    """Map [N,2] points with a 2x3 or affine 3x3 matrix. Returns float64 [N,2]."""
    p = _real(points, "points", cols=2)
    m = _matrix(matrix)
    return p @ m[:, :2].T + m[:, 2]


def pixel_to_um(pixel_size_um, origin_x_um, origin_y_um):
    """3x3 matrix mapping image pixel (col, row) to micrometres: um = px * size + origin."""
    s = _size(pixel_size_um, "pixel_size_um")
    ox, oy = (float(_real(v, "origin")) for v in (origin_x_um, origin_y_um))
    return np.array([[s, 0.0, ox], [0.0, s, oy], [0.0, 0.0, 1.0]])


def check_alignment(points_a, points_b, matrix, tol_um):
    """Residuals |A(points_a) - points_b| in um for paired landmarks.

    Passes when every residual is <= tol_um. Point pairs are matched by row.
    """
    a = _real(points_a, "points_a", cols=2)
    b = _real(points_b, "points_b", cols=2)
    if a.shape != b.shape or not len(a):
        raise ValueError("points_a and points_b must be nonempty and the same shape")
    tol = _size(tol_um, "tol_um")
    r = np.linalg.norm(apply_affine(a, matrix) - b, axis=1)
    return dict(n=int(len(r)), tol_um=tol, mean_um=float(r.mean()), median_um=float(np.median(r)),
                rmse_um=float(np.sqrt(np.mean(r ** 2))), max_um=float(r.max()),
                n_exceeding=int((r > tol).sum()), passed=bool((r <= tol).all()))


# ------------------------------------------------------------------- patches
def _lattice(origins, size):
    """Exact per-axis edges and a dense grid of patch indices; rejects overlap."""
    o = _real(origins, "patch_origin_um", cols=2)
    if not len(o):
        raise ValueError("patch_origin_um is empty")
    edges, keys = [], []
    for axis in (0, 1):
        k = (o[:, axis] - o[:, axis].min()) / size
        ki = np.rint(k)
        if np.any(np.abs(k - ki) > 1e-6):
            raise ValueError("patch origins must lie on one lattice of spacing patch_size_um")
        ki = ki.astype(np.int64)
        e = o[:, axis].min() + np.arange(ki.max() + 1) * size
        for idx in np.unique(ki):  # use the caller's exact values for occupied columns/rows
            vals = np.unique(o[ki == idx, axis])
            if len(vals) != 1:
                raise ValueError("patches in one lattice column or row must share an exact origin")
            e[idx] = vals[0]
        if np.any(np.diff(e) <= 0):
            raise ValueError("patch origins are not strictly increasing on the lattice")
        edges.append(e)
        keys.append(ki)
    grid = np.full((len(edges[1]), len(edges[0])), -1, dtype=np.int64)
    if len(set(zip(keys[0].tolist(), keys[1].tolist()))) != len(o):
        raise ValueError("duplicate patch origins")
    grid[keys[1], keys[0]] = np.arange(len(o))
    return edges, grid


def assign_patches(xy_um, patch_origin_um, patch_size_um):
    """Patch index per point under BOUNDARY_RULE; -1 when outside all patches."""
    size = _size(patch_size_um, "patch_size_um")
    xy = _real(xy_um, "xy_um", cols=2)
    edges, grid = _lattice(patch_origin_um, size)
    idx = []
    for axis in (0, 1):
        e = edges[axis]
        k = np.searchsorted(e, xy[:, axis], side="right") - 1
        inside = (k >= 0) & (xy[:, axis] < e[np.clip(k, 0, None)] + size)
        idx.append(np.where(inside, k, -1))
    out = np.full(len(xy), -1, dtype=np.int64)
    ok = (idx[0] >= 0) & (idx[1] >= 0)
    out[ok] = grid[idx[1][ok], idx[0][ok]]
    return out


def aggregate_patches(cell_xy_um, cell_counts, patch_origin_um, patch_size_um):
    """Sum integer cell counts [N,G] into patches by centroid.

    Returns a dict with arrays ``counts`` int64 [P,G] (patch order = origin order)
    and ``assignment`` int64 [N] (-1 = outside), plus ``n_unassigned`` and
    ``boundary_rule``.
    """
    counts = _counts(cell_counts, "cell_counts", 2)
    xy = _real(cell_xy_um, "cell_xy_um", cols=2)
    if len(xy) != len(counts):
        raise ValueError("cell_xy_um and cell_counts must have the same number of rows")
    assignment = assign_patches(xy, patch_origin_um, patch_size_um)
    n_patches = len(np.asarray(patch_origin_um))
    out = np.zeros((n_patches, counts.shape[1]), dtype=np.int64)
    ok = assignment >= 0
    np.add.at(out, assignment[ok], counts[ok])
    return dict(counts=out, assignment=assignment, n_unassigned=int((~ok).sum()),
                boundary_rule=BOUNDARY_RULE)


def aggregate_transcripts(xy_um, gene_index, n_genes, patch_origin_um, patch_size_um):
    """Count transcripts per patch and gene directly from locations (no cell assignment).

    gene_index holds integer positions into the caller's ordered panel. Returns
    the same keys as aggregate_patches.
    """
    genes = _counts(gene_index, "gene_index", 1)
    if isinstance(n_genes, bool) or not isinstance(n_genes, (int, np.integer)) or n_genes < 1:
        raise ValueError("n_genes must be a positive int")
    if genes.size and genes.max() >= n_genes:
        raise ValueError("gene_index out of range")
    xy = _real(xy_um, "xy_um", cols=2)
    if len(xy) != len(genes):
        raise ValueError("xy_um and gene_index must have the same length")
    assignment = assign_patches(xy, patch_origin_um, patch_size_um)
    n_patches = len(np.asarray(patch_origin_um))
    ok = assignment >= 0
    flat = np.bincount(assignment[ok] * int(n_genes) + genes[ok], minlength=n_patches * int(n_genes))
    return dict(counts=flat.reshape(n_patches, int(n_genes)).astype(np.int64), assignment=assignment,
                n_unassigned=int((~ok).sum()), boundary_rule=BOUNDARY_RULE)


# ------------------------------------------------------------ identifiers
def _sha(names):
    return hashlib.sha256("\n".join(names).encode("utf-8")).hexdigest()


def check_features(names, expected_count, reference=None):
    """Report on an ordered feature panel without reordering it.

    Fails on a count mismatch, exact duplicates, case-fold collisions, control
    probe names, or (with ``reference``) any set difference. ``sha256`` hashes
    the panel in the given order joined by newlines.
    """
    panel = _names(names, "names")
    if isinstance(expected_count, bool) or not isinstance(expected_count, (int, np.integer)) \
            or expected_count < 1:
        raise ValueError("expected_count must be a positive int")
    problems = []
    if len(panel) != expected_count:
        problems.append(f"count {len(panel)} != expected {int(expected_count)}")
    dup = sum(c - 1 for c in Counter(panel).values() if c > 1)
    if dup:
        problems.append(f"{dup} exact duplicate name(s)")
    folded = Counter(n.casefold() for n in set(panel))
    collide = sum(1 for c in folded.values() if c > 1)
    if collide:
        problems.append(f"{collide} case-fold collision(s)")
    controls = sum(n.casefold().startswith(_CONTROL_PREFIXES) for n in panel)
    if controls:
        problems.append(f"{controls} control-probe name(s)")
    report = dict(n=len(panel), n_unique=len(set(panel)), expected_count=int(expected_count),
                  sha256=_sha(panel), sha256_sorted=_sha(sorted(set(panel))),
                  first=panel[0], last=panel[-1])
    if reference is not None:
        ref = _names(reference, "reference")
        missing, extra = set(ref) - set(panel), set(panel) - set(ref)
        report.update(n_missing_from_reference=len(missing), n_not_in_reference=len(extra),
                      same_order_as_reference=panel == ref)
        if missing or extra:
            problems.append(f"set differs from reference ({len(missing)} missing, {len(extra)} extra)")
    report.update(problems=problems, passed=not problems)
    return report


def check_samples(sample_to_donor, expected_samples):
    """Verify an explicit sample->donor map against an expected sample list.

    ``sample_to_donor`` is a mapping or a sequence of (sample, donor) pairs; pairs
    let duplicates surface instead of being collapsed. Donors are never derived
    from sample names. Fails on missing, unexpected, duplicate or conflicting
    samples and on placeholder donor IDs.
    """
    if isinstance(sample_to_donor, Mapping):
        pairs = list(sample_to_donor.items())
    elif isinstance(sample_to_donor, Sequence) and not isinstance(sample_to_donor, (str, bytes)):
        pairs = list(sample_to_donor)
        if not all(isinstance(p, (tuple, list)) and len(p) == 2 for p in pairs):
            raise ValueError("sample_to_donor pairs must be (sample, donor)")
    else:
        raise ValueError("sample_to_donor must be a mapping or a sequence of pairs")
    if not pairs:
        raise ValueError("sample_to_donor is empty")
    pairs = [(_text(s, "sample"), _text(d, "donor")) for s, d in pairs]
    expected = _names(expected_samples, "expected_samples")
    problems = []
    dup_expected = sum(c - 1 for c in Counter(expected).values() if c > 1)
    if dup_expected:
        problems.append(f"{dup_expected} duplicate expected sample(s)")
    seen = Counter(s for s, _ in pairs)
    dup = sum(c - 1 for c in seen.values() if c > 1)
    if dup:
        problems.append(f"{dup} duplicate sample entr(ies)")
    donors_of = {}
    for s, d in pairs:
        donors_of.setdefault(s, set()).add(d)
    conflicting = sorted(s for s, ds in donors_of.items() if len(ds) > 1)
    if conflicting:
        problems.append(f"{len(conflicting)} sample(s) mapped to more than one donor")
    placeholder = sum(d.casefold() in _UNKNOWN for _, d in pairs)
    if placeholder:
        problems.append(f"{placeholder} placeholder donor ID(s)")
    missing = sorted(set(expected) - set(donors_of))
    extra = sorted(set(donors_of) - set(expected))
    if missing:
        problems.append(f"{len(missing)} expected sample(s) without a donor")
    if extra:
        problems.append(f"{len(extra)} unexpected sample(s)")
    per_donor = Counter(next(iter(ds)) for s, ds in donors_of.items() if len(ds) == 1)
    return dict(n_samples=len(donors_of), n_expected=len(expected), n_donors=len(per_donor),
                samples_per_donor={str(k): v for k, v in sorted(Counter(per_donor.values()).items())},
                missing=missing, unexpected=extra, conflicting=conflicting,
                problems=problems, passed=not problems)


# --------------------------------------------------------------------- rows
def patch_row_ids(sample, patch_origin_px, patch_size_px):
    """Row IDs from image provenance only: '<sample>:x<col>:y<row>:s<size>' (integer pixels)."""
    _text(sample, "sample")
    o = np.asarray(patch_origin_px)
    if o.dtype.kind not in "iu" or o.ndim != 2 or o.shape[1] != 2 or not len(o):
        raise ValueError("patch_origin_px must be a nonempty integer array [P, 2]")
    if isinstance(patch_size_px, bool) or not isinstance(patch_size_px, (int, np.integer)) \
            or patch_size_px < 1:
        raise ValueError("patch_size_px must be a positive int")
    ids = [f"{sample}:x{int(x)}:y{int(y)}:s{int(patch_size_px)}" for x, y in o]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate patch origins")
    return ids


def to_rows(sample, row_ids, embeddings, counts):
    """Rows for phase2.data.make_batch: name, row_id, img_embed [D] float32, spot_gexp [G] int64.

    Row order follows row_ids. embeddings must come from the image alone.
    """
    _text(sample, "sample")
    ids = _names(row_ids, "row_ids")
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate row_ids")
    x = _real(embeddings, "embeddings", ndim=2)
    y = _counts(counts, "counts", 2)
    if not (len(ids) == len(x) == len(y)) or not x.shape[1] or not y.shape[1]:
        raise ValueError("row_ids, embeddings and counts must align and be nonempty")
    with np.errstate(over="ignore"):
        x32 = x.astype(np.float32)
    if not np.isfinite(x32).all():
        raise ValueError("embeddings exceed float32 range")
    if y.size and y.max() > 2 ** 24:
        raise ValueError("counts exceed exact float32 range used by make_batch")
    return [dict(name=sample, row_id=i, img_embed=x32[k].copy(), spot_gexp=y[k].copy())
            for k, i in enumerate(ids)]
