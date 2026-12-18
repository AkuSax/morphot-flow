"""Single-sample reconstruction test (reconstruction-s02), per the preregistered s01 protocol.

Usage (inputs are paths; outputs go to a scratch directory):

    python -m phase2.feasibility.reconstruction.single_sample run \
        --transcripts T.csv.gz --he HE.tiff.gz --sha256sums SHA256SUMS \
        --panel panel.json --donor-map donors.json --sample SAMPLE --out DIR
    python -m phase2.feasibility.reconstruction.single_sample compare DIR1 DIR2

Placeholder image features only (per-channel RGB mean and std). No encoder, no model fitting,
no RNA-derived inputs to X. The TIFF is streamed from gzip in row bands; transcripts are read
in chunks. Arrays and the result JSON (which may hold real identifiers) stay in ``--out``.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct
import sys
import time

import numpy as np

from phase2.data import make_batch
from phase2.feasibility import reconstruction as rc

PROTOCOL = dict(
    qv_min=20.0, controls=("NegControl", "Unassigned", "Blank"), n_genes=343,
    pixel_um=rc.XENIUM_PIXEL_UM, origin_um=(0.0, 0.0), bin_um=4.0, shift_max_um=40.0,
    shift_step_um=2.0, peak_tol_um=4.0, tile_px=256, min_tissue=0.5, coverage_min=0.99,
    landmark_tol_um=5.0, landmark_min=10)
# Ruifrok & Johnston (2001) stain vectors (rows: haematoxylin, eosin, DAB), as in skimage.
RGB_FROM_HED = np.array([[0.65, 0.70, 0.29], [0.07, 0.99, 0.11], [0.27, 0.57, 0.78]])
HED_FROM_RGB = np.linalg.inv(RGB_FROM_HED)
#: Image-only tissue rule: optical density summed over RGB > 0.15, excluding near-black
#: padding (all channels < 10). Fixed before inspecting the per-tile results.
TISSUE_OD_MIN = 0.15
PAD_MAX = 10


# --------------------------------------------------------------------------- hashing
def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def read_sha256sums(path):
    """Parse ``<hex> [*]<name>`` lines into {name: hex}."""
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, name = line.split(None, 1)
            out[name.lstrip("*").strip()] = digest.lower()
    return out


def sha_names(names):
    return hashlib.sha256("\n".join(names).encode("utf-8")).hexdigest()


def sha_array(array):
    a = np.ascontiguousarray(array)
    return hashlib.sha256(str((a.dtype.str, a.shape)).encode() + a.tobytes()).hexdigest()


# ------------------------------------------------------------------------------ TIFF
_TYPES = {1: "B", 2: "s", 3: "H", 4: "I", 5: "II", 16: "Q"}
_SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 16: 8}


def parse_tiff_header(buf):
    """Parse the first IFD of a classic TIFF held in ``buf`` (bytes from file offset 0).

    Accepts only what can be streamed as rows: uncompressed, 8-bit, chunky RGB in one
    contiguous strip region. Raises ValueError otherwise.
    """
    if len(buf) < 8 or buf[:2] not in (b"II", b"MM"):
        raise ValueError("not a TIFF")
    e = "<" if buf[:2] == b"II" else ">"
    magic, ifd = struct.unpack(e + "HI", buf[2:8])
    if magic != 42:
        raise ValueError("BigTIFF or bad magic")
    if ifd + 2 > len(buf):
        raise ValueError("first IFD beyond header buffer")
    (n,) = struct.unpack(e + "H", buf[ifd:ifd + 2])
    tags = {}
    for k in range(n):
        off = ifd + 2 + 12 * k
        if off + 12 > len(buf):
            raise ValueError("truncated IFD")
        tag, typ, count = struct.unpack(e + "HHI", buf[off:off + 8])
        if typ not in _TYPES:
            continue
        size = _SIZES[typ] * count
        data = buf[off + 8:off + 12] if size <= 4 else None
        if data is None:
            (ptr,) = struct.unpack(e + "I", buf[off + 8:off + 12])
            if ptr + size > len(buf):
                raise ValueError("tag value beyond header buffer")
            data = buf[ptr:ptr + size]
        if typ == 2:
            tags[tag] = data[:count].rstrip(b"\x00").decode("latin-1")
        elif typ == 5:
            v = struct.unpack(e + "I" * (2 * count), data[:size])
            tags[tag] = [v[i] / v[i + 1] for i in range(0, len(v), 2)]
        else:
            tags[tag] = list(struct.unpack(e + _TYPES[typ] * count, data[:size]))
    get = lambda t, d=None: tags.get(t, d)
    width, height = get(256, [0])[0], get(257, [0])[0]
    samples = get(277, [1])[0]
    bits = get(258, [1])
    offsets, counts = get(273), get(279)
    rows_per_strip = get(278, [height])[0]
    if not (width and height and offsets and counts):
        raise ValueError("missing dimensions or strips")
    if get(259, [1])[0] != 1 or get(284, [1])[0] != 1 or samples != 3 or any(b != 8 for b in bits):
        raise ValueError("only uncompressed chunky 8-bit RGB is supported")
    row_bytes = width * samples
    for i in range(1, len(offsets)):
        if offsets[i] != offsets[i - 1] + counts[i - 1]:
            raise ValueError("strips are not contiguous")
    if sum(counts) != row_bytes * height:
        raise ValueError("strip byte counts do not match dimensions")
    return dict(byteorder=e, width=int(width), height=int(height), samples=int(samples),
                strip_offset=int(offsets[0]), n_strips=len(offsets),
                rows_per_strip=int(rows_per_strip),
                x_resolution=(get(282) or [None])[0], y_resolution=(get(283) or [None])[0],
                resolution_unit=get(296, [None])[0], description=get(270, ""))


def iter_bands(stream, header, band_rows, consumed=0):
    """Yield (row0, uint8 [h, W, 3]) bands from a stream positioned at byte ``consumed``."""
    if band_rows < 1:
        raise ValueError("band_rows must be positive")
    skip = header["strip_offset"] - consumed
    if skip < 0:
        raise ValueError("stream already past image data")
    while skip:
        got = len(stream.read(min(skip, 1 << 22)))
        if not got:
            raise ValueError("truncated before image data")
        skip -= got
    w, h = header["width"], header["height"]
    for r0 in range(0, h, band_rows):
        rows = min(band_rows, h - r0)
        need = rows * w * 3
        data = stream.read(need)
        if len(data) != need:
            raise ValueError("truncated image data")
        yield r0, np.frombuffer(data, dtype=np.uint8).reshape(rows, w, 3)


# ------------------------------------------------------------------------ image math
def optical_density(rgb):
    """Per-channel OD = -log10((I + 1) / 256) as float32 [.., 3]."""
    return (-np.log10((rgb.astype(np.float32) + 1.0) / 256.0)).astype(np.float32)


def haematoxylin(rgb):
    """Haematoxylin concentration by colour deconvolution (Ruifrok & Johnston)."""
    od = optical_density(rgb)
    return od @ HED_FROM_RGB[:, 0].astype(np.float32)


def tissue_mask(rgb):
    """Image-only tissue rule (see TISSUE_OD_MIN, PAD_MAX)."""
    od = optical_density(rgb).sum(axis=-1)
    pad = (rgb < PAD_MAX).all(axis=-1)
    return (od > TISSUE_OD_MIN) & ~pad


def bin_index(n_px, pixel_um, bin_um):
    """Bin of each pixel centre on a grid of ``bin_um`` starting at 0 um."""
    return np.floor((np.arange(n_px) + 0.5) * pixel_um / bin_um).astype(np.int64)


def full_tiles(width, height, tile_px):
    """Pixel origins (col, row) of full tiles on a lattice from (0, 0), row-major."""
    cols, rows = width // tile_px, height // tile_px
    if not cols or not rows:
        raise ValueError("image smaller than one tile")
    r, c = np.meshgrid(np.arange(rows), np.arange(cols), indexing="ij")
    return np.stack([c.ravel(), r.ravel()], axis=1).astype(np.int64) * tile_px


class ImageAccumulator:
    """One streaming pass: haematoxylin map on a bin grid, tile tissue fraction and RGB moments."""

    def __init__(self, width, height, pixel_um, bin_um, tile_px):
        self.w, self.h, self.tile = width, height, tile_px
        self.cbin, self.rbin = bin_index(width, pixel_um, bin_um), bin_index(height, pixel_um, bin_um)
        self.cstart = np.flatnonzero(np.r_[True, np.diff(self.cbin) > 0])
        self.hsum = np.zeros((self.rbin[-1] + 1, self.cbin[-1] + 1))
        self.hcnt = np.zeros_like(self.hsum)
        self.pcnt = np.zeros_like(self.hsum)
        self.ncols, self.nrows = width // tile_px, height // tile_px
        shape = (self.nrows, self.ncols)
        self.tissue = np.zeros(shape, dtype=np.int64)
        self.s1 = np.zeros(shape + (3,))
        self.s2 = np.zeros(shape + (3,))
        self.pad_px = 0
        self.rows_seen = 0

    def add(self, r0, band):
        rows = band.shape[0]
        if r0 != self.rows_seen:
            raise ValueError("bands must arrive in order")
        self.rows_seen += rows
        pad = (band < PAD_MAX).all(axis=-1)
        hem = np.where(pad, 0.0, haematoxylin(band).astype(np.float64))  # padding is not stain
        rb = self.rbin[r0:r0 + rows]
        np.add.at(self.hsum, rb, np.add.reduceat(hem, self.cstart, axis=1))
        np.add.at(self.hcnt, rb, np.add.reduceat((~pad).astype(np.float64), self.cstart, axis=1))
        np.add.at(self.pcnt, rb, np.add.reduceat(pad.astype(np.float64), self.cstart, axis=1))
        self.pad_px += int(pad.sum())
        t = self.tile
        if r0 % t or (rows != t and r0 // t < self.nrows):
            raise ValueError("band_rows must equal tile_px")
        tr = r0 // t
        if tr >= self.nrows:
            return
        sub = band[:, :self.ncols * t].reshape(t, self.ncols, t, 3)
        self.tissue[tr] = tissue_mask(sub).sum(axis=(0, 2))
        f = sub.astype(np.float64)
        self.s1[tr] = f.sum(axis=(0, 2))
        self.s2[tr] = (f * f).sum(axis=(0, 2))

    def h_mean(self):
        """Mean haematoxylin over non-padding pixels per bin, and a validity mask
        (bins with at least half of their pixels outside the padding)."""
        valid = self.hcnt >= self.pcnt
        return np.where(self.hcnt > 0, self.hsum / np.maximum(self.hcnt, 1), 0.0), valid

    def tile_table(self):
        n = float(self.tile * self.tile)
        frac = (self.tissue / n).ravel()
        mean = (self.s1 / n).reshape(-1, 3)
        var = np.maximum((self.s2 / n).reshape(-1, 3) - mean ** 2, 0.0)
        return frac, np.concatenate([mean, np.sqrt(var)], axis=1)


# ----------------------------------------------------------------------- transcripts
def is_control(name, prefixes=PROTOCOL["controls"]):
    return name.startswith(tuple(prefixes))


def read_transcripts(path, qv_min, chunksize=500_000):
    """Stream transcripts; keep qv >= qv_min and non-control features.

    Returns dict with float64 x, y; feature names per kept row as an object array of codes
    into ``features`` (first-seen order); bool nuclear; cell codes for nuclear rows; tallies.
    """
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    xs, ys, fs, nuc, cells = [], [], [], [], []
    tally = dict(n_raw=0, n_low_qv=0, n_control=0, n_control_low_qv=0)
    for ch in pd.read_csv(path, usecols=cols, chunksize=chunksize,
                          dtype={"cell_id": str, "feature_name": str}):
        tally["n_raw"] += len(ch)
        ctrl = ch["feature_name"].map(is_control).to_numpy(bool)
        low = ~(ch["qv"].to_numpy(float) >= qv_min)
        tally["n_low_qv"] += int(low.sum())
        tally["n_control"] += int(ctrl.sum())
        tally["n_control_low_qv"] += int((ctrl & low).sum())
        keep = ~(ctrl | low)
        k = ch[keep]
        xs.append(k["x_location"].to_numpy(np.float64))
        ys.append(k["y_location"].to_numpy(np.float64))
        fs.append(k["feature_name"].to_numpy(object))
        nuc.append(k["overlaps_nucleus"].to_numpy() == 1)
        cells.append(k["cell_id"].to_numpy(object))
    x, y = np.concatenate(xs), np.concatenate(ys)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("nonfinite transcript coordinates")
    tally["n_kept"] = int(len(x))
    return dict(x=x, y=y, feature=np.concatenate(fs), nuclear=np.concatenate(nuc),
                cell=np.concatenate(cells), tally=tally)


# ---------------------------------------------------------------------- registration
def shift_grid(max_um, step_um):
    n = int(round(max_um / step_um))
    return np.arange(-n, n + 1) * step_um


def shift_correlation(h_map, x_um, y_um, bin_um, shifts, valid=None):
    """Pearson r between ``h_map`` [ny, nx] and point counts binned at (x + dx, y + dy).

    Entry [i, j] uses dy = shifts[i], dx = shifts[j]. A peak at (dx, dy) means points at
    (x, y) best match image content at (x + dx, y + dy) um. Points leaving the grid are dropped.
    Only bins where ``valid`` is true (default all) enter the correlation.
    """
    ny, nx = h_map.shape
    v = np.ones(ny * nx, bool) if valid is None else np.asarray(valid, bool).ravel()
    if v.shape != (ny * nx,) or v.sum() < 2:
        raise ValueError("valid must match h_map and keep at least two bins")
    h = h_map.ravel()[v]
    h = h - h.mean()
    hn = np.sqrt((h * h).sum())
    out = np.full((len(shifts), len(shifts)), np.nan)
    for i, dy in enumerate(shifts):
        by = np.floor((y_um + dy) / bin_um).astype(np.int64)
        for j, dx in enumerate(shifts):
            bx = np.floor((x_um + dx) / bin_um).astype(np.int64)
            ok = (bx >= 0) & (bx < nx) & (by >= 0) & (by < ny)
            c = np.bincount(by[ok] * nx + bx[ok], minlength=nx * ny).astype(np.float64)[v]
            c -= c.mean()
            d = np.sqrt((c * c).sum()) * hn
            out[i, j] = (c * h).sum() / d if d > 0 else np.nan
    return out


def peak(corr, shifts):
    i, j = np.unravel_index(np.nanargmax(corr), corr.shape)
    return float(shifts[j]), float(shifts[i]), float(corr[i, j])


def parabolic_offset(r_minus, r_zero, r_plus, step):
    """Sub-step vertex of a parabola through three equally spaced samples (diagnostic only)."""
    den = r_minus - 2.0 * r_zero + r_plus
    if not np.isfinite(den) or den >= 0:
        return None
    return float(0.5 * step * (r_minus - r_plus) / den)


# ------------------------------------------------------------------------- landmarks
def landmark_candidates(x, y, cell, nuclear, min_tx, min_sep_um, extent_um, margin_um, limit):
    """Isolated nuclei from transcripts: centroid of nuclear transcripts per cell.

    Keeps cells with >= min_tx nuclear transcripts whose nearest other centroid is
    >= min_sep_um away and that lie >= margin_um inside the extent. Deterministic order:
    sorted by cell code, then evenly subsampled to ``limit``.
    """
    import pandas as pd
    m = nuclear & pd.notna(cell)
    df = pd.DataFrame(dict(cell=cell[m], x=x[m], y=y[m]))
    g = df.groupby("cell", sort=True).agg(n=("x", "size"), x=("x", "mean"), y=("y", "mean"))
    g = g[g.n >= min_tx]
    pts = g[["x", "y"]].to_numpy()
    if len(pts) < 2:
        return np.empty((0, 2))
    from scipy.spatial import cKDTree
    d, _ = cKDTree(pts).query(pts, k=2)
    keep = (d[:, 1] >= min_sep_um) & (pts[:, 0] >= margin_um) & (pts[:, 1] >= margin_um) \
        & (pts[:, 0] < extent_um[0] - margin_um) & (pts[:, 1] < extent_um[1] - margin_um)
    pts = pts[keep]
    if len(pts) > limit:
        pts = pts[np.linspace(0, len(pts) - 1, limit).round().astype(int)]
    return pts


def nucleus_centroid(rgb_crop, centre_px, radius_px):
    """Haematoxylin-weighted centroid (col, row) of the above-Otsu blob nearest ``centre_px``.

    Returns None when no blob intersects the search disc. Coordinates are crop pixels.
    """
    from scipy import ndimage
    hem = haematoxylin(rgb_crop).astype(np.float64)
    hist, edges = np.histogram(hem, bins=64)
    mids = (edges[:-1] + edges[1:]) / 2
    w0, w1 = np.cumsum(hist), np.cumsum(hist[::-1])[::-1]
    m0 = np.cumsum(hist * mids) / np.maximum(w0, 1)
    m1 = (np.cumsum((hist * mids)[::-1]) / np.maximum(np.cumsum(hist[::-1]), 1))[::-1]
    between = w0[:-1] * w1[1:] * (m0[:-1] - m1[1:]) ** 2
    thr = mids[int(np.argmax(between))]
    lab, n = ndimage.label(hem > thr)
    if not n:
        return None
    rr, cc = np.mgrid[:hem.shape[0], :hem.shape[1]]
    disc = (cc - centre_px[0]) ** 2 + (rr - centre_px[1]) ** 2 <= radius_px ** 2
    ids = np.unique(lab[disc & (lab > 0)])
    if not len(ids):
        return None
    best = None
    for i in ids:
        sel = lab == i
        wsum = hem[sel].sum()
        c = ((cc[sel] * hem[sel]).sum() / wsum, (rr[sel] * hem[sel]).sum() / wsum)
        dist = np.hypot(c[0] - centre_px[0], c[1] - centre_px[1])
        if best is None or dist < best[0]:
            best = (dist, c)
    return best[1]


# ------------------------------------------------------------------------------ run
def _peak_memory_mb():
    try:
        import psutil
        info = psutil.Process().memory_info()
        return float(getattr(info, "peak_wset", getattr(info, "rss", 0))) / 2 ** 20
    except Exception:  # pragma: no cover - diagnostic only
        return None


def run(transcripts, he, sha256sums, panel_path, donor_map_path, sample, out, band_rows=256):
    t0 = time.perf_counter()
    P = PROTOCOL
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    res = dict(protocol=P, steps={}, criteria={})
    # 1. hashes
    expected = read_sha256sums(sha256sums)
    got = {Path(p).name: sha256_file(p) for p in (transcripts, he)}
    hashes_ok = all(expected.get(k) == v for k, v in got.items())
    res["steps"]["hashes"] = dict(match=hashes_ok, sha256=sorted(got.values()))
    if not hashes_ok:
        raise SystemExit("input hashes do not match SHA256SUMS")
    # 2. transcripts and panel
    tx = read_transcripts(transcripts, P["qv_min"])
    reference = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    names = sorted(set(tx["feature"].tolist()))
    feat = rc.check_features(names, P["n_genes"], reference)
    res["criteria"]["panel"] = dict(passed=feat["passed"], n_unique=feat["n_unique"],
                                    sha256_sorted=feat["sha256_sorted"], problems=feat["problems"],
                                    n_missing=feat.get("n_missing_from_reference"),
                                    n_extra=feat.get("n_not_in_reference"))
    res["steps"]["transcripts"] = tx["tally"]
    lookup = {n: i for i, n in enumerate(names)}
    gene = np.fromiter((lookup[f] for f in tx["feature"]), dtype=np.int64, count=len(tx["feature"]))
    xy = np.stack([tx["x"], tx["y"]], axis=1)
    # 3. image header, landmark candidates, one streaming pass
    with gzip.open(he, "rb") as f:
        head = f.read(1 << 16)
    hdr = parse_tiff_header(head)
    px = P["pixel_um"]
    res["steps"]["he_header"] = {k: hdr[k] for k in ("width", "height", "n_strips", "x_resolution",
                                                     "y_resolution", "resolution_unit")}
    res["steps"]["he_header"]["pixel_um_from_tags"] = (1.0 / hdr["x_resolution"]
                                                       if hdr["x_resolution"] else None)
    extent = (hdr["width"] * px, hdr["height"] * px)
    m = rc.pixel_to_um(px, *P["origin_um"])
    ox, oy = m[0, 2], m[1, 2]
    inside = (xy[:, 0] >= ox) & (xy[:, 0] < ox + extent[0]) & (xy[:, 1] >= oy) & (xy[:, 1] < oy + extent[1])
    coverage = float(inside.mean())
    res["criteria"]["coverage"] = dict(value=coverage, n_inside=int(inside.sum()), n=int(len(xy)),
                                       threshold=P["coverage_min"], passed=coverage >= P["coverage_min"])
    cands = landmark_candidates(tx["x"], tx["y"], tx["cell"], tx["nuclear"], 20, 15.0, extent, 20.0, 60)
    half = int(np.ceil(12.0 / px))
    crops = {}
    want = [(k, int(np.floor((cx - ox) / px)), int(np.floor((cy - oy) / px))) for k, (cx, cy) in enumerate(cands)]
    acc = ImageAccumulator(hdr["width"], hdr["height"], px, P["bin_um"], P["tile_px"])
    with gzip.open(he, "rb") as f:
        for r0, band in iter_bands(f, hdr, band_rows):
            acc.add(r0, band)
            for k, c, r in want:
                lo, hi = max(r - half, r0), min(r + half + 1, r0 + band.shape[0])
                if lo < hi:
                    crops.setdefault(k, {})[lo - (r - half)] = band[lo - r0:hi - r0, c - half:c + half + 1]
    if acc.rows_seen != hdr["height"]:
        raise ValueError("image stream incomplete")
    res["steps"]["he_stream"] = dict(rows=acc.rows_seen, padding_pixels=acc.pad_px)
    # registration
    h_map, valid = acc.h_mean()
    shifts = shift_grid(P["shift_max_um"], P["shift_step_um"])
    nm = tx["nuclear"]
    corr = shift_correlation(h_map, tx["x"][nm] - ox, tx["y"][nm] - oy, P["bin_um"], shifts, valid)
    bx = np.clip(np.floor((tx["x"] - ox) / P["bin_um"]).astype(np.int64), 0, valid.shape[1] - 1)
    by = np.clip(np.floor((tx["y"] - oy) / P["bin_um"]).astype(np.int64), 0, valid.shape[0] - 1)
    res["steps"]["he_stream"].update(
        valid_bins=int(valid.sum()), bins=int(valid.size),
        fraction_transcripts_on_padding=float((~valid[by, bx]).mean()))
    dx, dy, r = peak(corr, shifts)
    zero = corr[len(shifts) // 2, len(shifts) // 2]
    edge = bool(abs(dx) == shifts[-1] or abs(dy) == shifts[-1])
    i0, j0 = (int(np.argmin(np.abs(shifts - v))) for v in (dy, dx))
    sub = None
    if 0 < i0 < len(shifts) - 1 and 0 < j0 < len(shifts) - 1:
        st = P["shift_step_um"]
        sub = [parabolic_offset(corr[i0, j0 - 1], corr[i0, j0], corr[i0, j0 + 1], st),
               parabolic_offset(corr[i0 - 1, j0], corr[i0, j0], corr[i0 + 1, j0], st)]
        sub = [None if s_ is None else s_ + base for s_, base in zip(sub, (dx, dy))]
    res["criteria"]["registration_peak"] = dict(subgrid_dx_dy_um=sub,
        dx_um=dx, dy_um=dy, r_peak=r, r_zero=float(zero), r_median=float(np.nanmedian(corr)),
        grid=f"{shifts[0]:g}..{shifts[-1]:g} um step {P['shift_step_um']:g} ({len(shifts)}x{len(shifts)})",
        bin_um=P["bin_um"], peak_on_grid_edge=edge,
        r_dx0_profile=[float(v) for v in corr[:, len(shifts) // 2]],
        r_dy0_profile=[float(v) for v in corr[len(shifts) // 2, :]], n_nuclear=int(nm.sum()),
        passed=abs(dx) <= P["peak_tol_um"] and abs(dy) <= P["peak_tol_um"] and not edge)
    np.save(out / "corr.npy", corr)
    # landmark surrogate (automated, not manual)
    src, dst = [], []
    for k, c, r in want:
        parts = crops.get(k, {})
        rows = [parts[o] for o in sorted(parts)]
        if not rows:
            continue
        crop = np.concatenate(rows, axis=0)
        if crop.shape != (2 * half + 1, 2 * half + 1, 3):
            continue
        cen = nucleus_centroid(crop, (half, half), 8.0 / px)
        if cen is None:
            continue
        src.append(((c - half + cen[0] + 0.5), (r - half + cen[1] + 0.5)))
        dst.append(cands[k])
    if len(src) >= 2:
        al = rc.check_alignment(np.array(src), np.array(dst), m, P["landmark_tol_um"])
        al["n_candidates"] = len(cands)
        al["meets_count"] = al["n"] - al["n_exceeding"] >= P["landmark_min"]
        np.save(out / "landmarks.npy", np.concatenate([np.array(src), np.array(dst)], axis=1))
    else:
        al = dict(n=len(src), n_candidates=len(cands), passed=False, meets_count=False)
    al["method"] = "automated surrogate: transcript nucleus centroid vs nearest haematoxylin blob"
    res["landmark_surrogate"] = al
    # 4. tiles
    frac, feats = acc.tile_table()
    origins_px = full_tiles(hdr["width"], hdr["height"], P["tile_px"])
    keep = frac >= P["min_tissue"]
    np.save(out / "tile_tissue_fraction.npy", frac)
    origins_px, feats = origins_px[keep], feats[keep]
    res["steps"]["tiles"] = dict(n_full=int(len(frac)), n_kept=int(keep.sum()),
                                 n_ge_25pct=int((frac >= 0.25).sum()), n_any=int((frac > 0).sum()),
                                 tile_um=P["tile_px"] * px, lattice_px=[0, 0])
    row_ids = rc.patch_row_ids(sample, origins_px, P["tile_px"])
    origins_um = rc.apply_affine(origins_px.astype(np.float64), m)
    # 5. counts
    agg = rc.aggregate_transcripts(xy, gene, len(names), origins_um, P["tile_px"] * px)
    total = int(agg["counts"].sum()) + agg["n_unassigned"]
    res["criteria"]["counts"] = dict(patch_sum=int(agg["counts"].sum()), unassigned=agg["n_unassigned"],
                                     filtered=int(len(xy)), passed=total == len(xy))
    res["steps"]["counts"] = dict(
        fraction_in_kept_patches=float(agg["counts"].sum() / len(xy)),
        median_per_patch=float(np.median(agg["counts"].sum(axis=1))),
        n_zero_patches=int((agg["counts"].sum(axis=1) == 0).sum()))
    # 6-7. rows and batch
    rows = rc.to_rows(sample, row_ids, feats, agg["counts"])
    donors = json.loads(Path(donor_map_path).read_text(encoding="utf-8"))
    if sample not in donors:
        raise SystemExit("sample not in donor map")
    mapping = {sample: donors[sample]}
    cs = rc.check_samples(mapping, [sample])
    try:
        batch = make_batch(rows, mapping, names) if cs["passed"] else None
        err = None if cs["passed"] else "check_samples failed"
    except ValueError as exc:
        batch, err = None, str(exc)
    res["criteria"]["batch"] = dict(check_samples=cs["passed"], passed=batch is not None, error=err)
    if batch is not None:
        np.save(out / "Y.npy", batch["Y"])
        np.save(out / "X.npy", batch["X"])
        (out / "row_ids.txt").write_text("\n".join(batch["row_id"].tolist()), encoding="utf-8")
        res["hashes"] = dict(Y=sha_array(batch["Y"]), X=sha_array(batch["X"]),
                             row_id=sha_names(batch["row_id"].tolist()), genes=sha_names(names),
                             shape_X=list(batch["X"].shape), shape_Y=list(batch["Y"].shape))
    res["wall_s"] = time.perf_counter() - t0
    res["peak_mem_mb"] = _peak_memory_mb()
    (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res


def compare(a, b):
    ra, rb = (json.loads((Path(d) / "result.json").read_text(encoding="utf-8")) for d in (a, b))
    ha, hb = ra.get("hashes", {}), rb.get("hashes", {})
    same = {k: ha.get(k) is not None and ha.get(k) == hb.get(k) for k in ("Y", "row_id", "X")}
    return dict(identical=same, passed=same["Y"] and same["row_id"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    for name in ("transcripts", "he", "sha256sums", "panel", "donor-map", "sample", "out"):
        r.add_argument("--" + name, required=True)
    c = sub.add_parser("compare")
    c.add_argument("a")
    c.add_argument("b")
    args = ap.parse_args(argv)
    if args.cmd == "run":
        res = run(args.transcripts, args.he, args.sha256sums, args.panel, args.donor_map,
                  args.sample, args.out)
        summary = {k: v.get("passed") for k, v in res["criteria"].items()}
        print(json.dumps(dict(criteria=summary, wall_s=round(res["wall_s"], 1),
                              peak_mem_mb=res["peak_mem_mb"])))
    else:
        print(json.dumps(compare(args.a, args.b)))


if __name__ == "__main__":
    sys.exit(main())
