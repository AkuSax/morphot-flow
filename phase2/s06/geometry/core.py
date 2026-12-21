"""s06 full-field local registration verification: pure, testable functions.

Nothing here fits or changes a transform. The transforms are read from the existing records and
applied as given: image pixel (edge coordinates) = (x_um - origin_um) / PX_UM.

Sign convention everywhere: displacement d = (H&E position) - (Xenium position), in micrometres,
in the Xenium frame. A positive dx means the H&E nucleus lies to the right of its Xenium nucleus.

Three TRE proxies (none is a ground-truth landmark error):
  P1  pair distance: one-to-one mutual nearest neighbours between H&E nucleus detections and
      Xenium nuclear-transcript centroids within MATCH_RADIUS_UM. Includes detection, centroid
      and section noise; truncated at the radius; chance matches are estimated by a null shift.
  P2  tile field: per-tile median of P1 vectors; estimates the systematic local offset.
  P3  window cross-correlation of haematoxylin and nuclear-transcript density (1 um bins);
      independent of nucleus detection, but the same signal type as the B1 global check.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy import signal
from scipy.spatial import cKDTree

PX_UM = 0.2125
# Ruifrok & Johnston stain vectors, identical to phase2.feasibility.reconstruction.single_sample.
RGB_FROM_HED = np.array([[0.65, 0.70, 0.29], [0.07, 0.99, 0.11], [0.27, 0.57, 0.78]])
HED_FROM_RGB = np.linalg.inv(RGB_FROM_HED)
TISSUE_OD_MIN = 0.15
PAD_MAX = 10

# Fixed before any s06 result was computed.
PARAMS = dict(
    ds=2,                  # 2x2 mean pooling: 0.425 um per detection pixel
    sigma_um=2.5,          # LoG scale for nuclei (radius ~3.5 um)
    nms_um=3.0,            # half-width of the non-maximum suppression window
    floor=0.005,           # candidate maxima kept before the per-image Otsu threshold
    chunk_rows=512,        # detection rows per block (downsampled)
    margin_rows=48,        # context rows on each side; exceeds LoG support (4 sigma) + NMS
    min_nuclear_tx=8,      # Xenium nucleus: cells with >= 8 nuclear transcripts (qv >= 20)
    match_radius_um=10.0,
    null_shift_um=30.0,    # chance-match control: Xenium shifted by 30 um in 4 directions
    inject_um=3.0,         # sensitivity control: Xenium shifted by +3 um in x
    tile_um=100.0,
    min_pairs_tile=15,
    border_um=50.0,
    tissue_bin_um=10.0,
    xcorr_bin_um=1.0,
    xcorr_win_um=200,
    xcorr_max_um=12,
    xcorr_min_points=200,
    xcorr_min_r=0.1,
)
# Prespecified sample flags (P2 unless stated). Not tuned on s06 results.
CRITERIA = dict(
    tile_median_max_um=2.0,      # median confident-tile magnitude
    tile_p95_max_um=5.0,         # p95 confident-tile magnitude
    tile_frac_le5_min=0.90,      # fraction of confident tiles with magnitude <= 5 um
    tile_coverage_min=0.50,      # confident tiles / tiles holding >= min_pairs_tile Xenium nuclei
    inject_tol_um=0.5,           # |recovered - injected| on the median tile x shift
)

_LUT = (-np.log10((np.arange(256, dtype=np.float64) + 1.0) / 256.0)).astype(np.float32)


# ------------------------------------------------------------------------------- image
_HLUT = [(_LUT * np.float32(HED_FROM_RGB[c, 0])).astype(np.float32) for c in range(3)]


def stain_band(rgb):
    """Haematoxylin OD (padding -> 0), tissue flag and padding flag for one uint8 RGB band.

    Per-channel weighted lookups; equal to (OD @ HED[:, 0]) up to float32 rounding."""
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    hem = _HLUT[0][r]
    hem += _HLUT[1][g]
    hem += _HLUT[2][b]
    od = _LUT[r]
    od += _LUT[g]
    od += _LUT[b]
    pad = (r < PAD_MAX) & (g < PAD_MAX) & (b < PAD_MAX)
    tissue = (od > TISSUE_OD_MIN) & ~pad
    hem[pad] = 0.0
    return hem, tissue, pad


def pool2(a):
    """2x2 mean pool; drops a trailing odd row or column."""
    h, w = a.shape[0] // 2 * 2, a.shape[1] // 2 * 2
    return a[:h, :w].reshape(h // 2, 2, w // 2, 2).mean(axis=(1, 3), dtype=np.float32)


def detect_block(block, row0, keep_lo, keep_hi, params=PARAMS, px_um=PX_UM):
    """LoG maxima of a haematoxylin block (detection pixels). Rows are global.

    Returns float64 [n, 4]: column, row (sub-pixel, detection-pixel centre coordinates, where the
    centre of pixel j is j), response, smoothed haematoxylin. Only maxima with global row in
    [keep_lo, keep_hi) are returned, so overlapping blocks never duplicate a detection.
    """
    step = px_um * params["ds"]
    s = params["sigma_um"] / step
    blk = np.asarray(block, dtype=np.float32)
    resp = -ndi.gaussian_laplace(blk, s) * np.float32(s * s)
    size = 2 * int(round(params["nms_um"] / step)) + 1
    mx = ndi.maximum_filter(resp, size=size, mode="nearest")
    pk = (resp == mx) & (resp > params["floor"])
    pk[0, :] = pk[-1, :] = False
    pk[:, 0] = pk[:, -1] = False
    r, c = np.nonzero(pk)
    g = r + row0
    ok = (g >= keep_lo) & (g < keep_hi)
    r, c = r[ok], c[ok]
    if not len(r):
        return np.empty((0, 4))
    centre = resp[r, c].astype(np.float64)

    def vertex(m, p):
        den = m - 2.0 * centre + p
        with np.errstate(divide="ignore", invalid="ignore"):
            off = np.where(den < 0, 0.5 * (m - p) / den, 0.0)
        return np.clip(off, -0.5, 0.5)

    dx = vertex(resp[r, c - 1].astype(np.float64), resp[r, c + 1].astype(np.float64))
    dy = vertex(resp[r - 1, c].astype(np.float64), resp[r + 1, c].astype(np.float64))
    smooth = ndi.gaussian_filter(blk, s)[r, c].astype(np.float64)
    return np.stack([c + dx, r + row0 + dy, centre, smooth], axis=1)


class StreamDetector:
    """Feed downsampled haematoxylin rows in order; detections are independent of chunking."""

    def __init__(self, params=PARAMS, px_um=PX_UM):
        self.p, self.px = params, px_um
        self.buf = None
        self.start = 0   # global row of buf[0]
        self.done = 0    # rows [0, done) already emitted
        self.out = []

    def push(self, rows):
        rows = np.asarray(rows, dtype=np.float32)
        self.buf = rows if self.buf is None else np.vstack([self.buf, rows])
        chunk, margin = self.p["chunk_rows"], self.p["margin_rows"]
        while self.start + len(self.buf) - self.done >= chunk + margin:
            self._process(self.done + chunk)

    def _process(self, hi):
        self.out.append(detect_block(self.buf, self.start, self.done, hi, self.p, self.px))
        self.done = hi
        drop = max(0, self.done - self.p["margin_rows"] - self.start)
        self.buf = self.buf[drop:]
        self.start += drop

    def finish(self):
        if self.buf is not None and self.start + len(self.buf) > self.done:
            self._process(self.start + len(self.buf))
        return np.concatenate(self.out) if self.out else np.empty((0, 4))


def detections_to_um(det, origin_um, params=PARAMS, px_um=PX_UM):
    """Detection-pixel centres -> Xenium micrometres. Detection pixel j spans full pixels
    ds*j .. ds*j+ds-1, whose centre in edge coordinates is ds*j + ds/2."""
    ds = params["ds"]
    xy = (det[:, :2] * ds + ds / 2.0) * px_um
    return xy + np.asarray(origin_um, dtype=np.float64)


def otsu(values, bins=256):
    """Otsu threshold of a 1-D sample."""
    v = np.asarray(values, dtype=np.float64)
    v = v[np.isfinite(v)]
    if len(v) < 2 or v.min() == v.max():
        return float(v.min()) if len(v) else float("nan")
    hist, edges = np.histogram(v, bins=bins)
    mids = (edges[:-1] + edges[1:]) / 2
    w0 = np.cumsum(hist)
    w1 = w0[-1] - w0
    m0 = np.cumsum(hist * mids) / np.maximum(w0, 1)
    m1 = (np.sum(hist * mids) - np.cumsum(hist * mids)) / np.maximum(w1, 1)
    between = w0 * w1 * (m0 - m1) ** 2
    return float(edges[int(np.argmax(between[:-1])) + 1])


class BinAccumulator:
    """Sum and count of a per-pixel quantity on a square bin grid (bins start at the image origin)."""

    def __init__(self, width_px, height_px, pixel_um, bin_um):
        self.cbin = np.floor((np.arange(width_px) + 0.5) * pixel_um / bin_um).astype(np.int64)
        self.rbin = np.floor((np.arange(height_px) + 0.5) * pixel_um / bin_um).astype(np.int64)
        self.cstart = np.flatnonzero(np.r_[True, np.diff(self.cbin) > 0])
        self.sum = np.zeros((self.rbin[-1] + 1, self.cbin[-1] + 1), dtype=np.float32)
        self.cnt = np.zeros_like(self.sum)

    def add(self, r0, values, weights):
        rb = self.rbin[r0:r0 + values.shape[0]]
        np.add.at(self.sum, rb, np.add.reduceat(values, self.cstart, axis=1, dtype=np.float32))
        np.add.at(self.cnt, rb, np.add.reduceat(weights, self.cstart, axis=1, dtype=np.float32))

    def mean(self):
        return np.where(self.cnt > 0, self.sum / np.maximum(self.cnt, 1), 0).astype(np.float32)


# --------------------------------------------------------------------------- xenium side
def centroids(xy, groups, min_n):
    """Per-group centroid of points; keeps groups with >= min_n points. groups: int >= 0, or -1."""
    g = np.asarray(groups)
    ok = g >= 0
    g, p = g[ok], np.asarray(xy, dtype=np.float64)[ok]
    n = np.bincount(g)
    sx = np.bincount(g, weights=p[:, 0], minlength=len(n))
    sy = np.bincount(g, weights=p[:, 1], minlength=len(n))
    keep = n >= min_n
    return np.stack([sx[keep] / n[keep], sy[keep] / n[keep]], axis=1), n[keep]


def add_counts(counts, xy, origin_um, bin_um):
    """Add point counts in place on the image bin grid (bin 0 starts at origin_um); drops outside."""
    shape = counts.shape
    b = np.floor((np.asarray(xy, dtype=np.float64) - np.asarray(origin_um)) / bin_um).astype(np.int64)
    ok = (b[:, 0] >= 0) & (b[:, 1] >= 0) & (b[:, 0] < shape[1]) & (b[:, 1] < shape[0])
    np.add.at(counts.reshape(-1), b[ok, 1] * shape[1] + b[ok, 0], 1)
    return counts


def count_map(xy, origin_um, shape, bin_um):
    """Point counts on the image bin grid (bin 0 starts at origin_um). Points outside are dropped."""
    return add_counts(np.zeros(shape, dtype=np.int32), xy, origin_um, bin_um)


# ---------------------------------------------------------------------------- matching
def mutual_nn(a, b, radius):
    """One-to-one mutual nearest neighbours within radius. Returns index arrays (ia, ib)."""
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    if not len(a) or not len(b):
        return np.empty(0, int), np.empty(0, int)
    da, ib = cKDTree(b).query(a, distance_upper_bound=radius)
    db, ia = cKDTree(a).query(b, distance_upper_bound=radius)
    idx = np.flatnonzero(np.isfinite(da))
    back = ia[ib[idx]]
    keep = back == idx
    return idx[keep], ib[idx][keep]


def match(he_xy, xe_xy, radius):
    """Displacement vectors d = H&E - Xenium for mutual-NN pairs; also the index arrays."""
    ix, ih = mutual_nn(xe_xy, he_xy, radius)
    return np.asarray(he_xy)[ih] - np.asarray(xe_xy)[ix], ix, ih


def distance_stats(dist, thresholds=(2.0, 4.0, 5.0, 10.0)):
    d = np.asarray(dist, dtype=np.float64)
    if not len(d):
        return dict(n=0)
    out = dict(n=int(len(d)), mean=float(d.mean()), median=float(np.median(d)),
               p90=float(np.percentile(d, 90)), p95=float(np.percentile(d, 95)), max=float(d.max()))
    for t in thresholds:
        out[f"frac_le_{t:g}"] = float((d <= t).mean())
    return out


# --------------------------------------------------------------------------- tile field
def tile_field(xe_xy, d, tile_um, min_pairs, xe_all=None):
    """Per-tile robust offsets from pair vectors (tile by Xenium position).

    Returns dict of arrays over tiles that reach min_pairs: key (tx, ty), n, median dx/dy,
    magnitude, standard error (1.2533 * 1.4826 * MAD / sqrt(n)), split-half disagreement
    (pairs alternated in sorted order of position). If xe_all is given, also returns the number of
    tiles holding >= min_pairs Xenium nuclei (the coverage denominator).
    """
    xe_xy, d = np.asarray(xe_xy, dtype=np.float64), np.asarray(d, dtype=np.float64)
    t = np.floor(xe_xy / tile_um).astype(np.int64)
    res = dict(tx=[], ty=[], n=[], dx=[], dy=[], mag=[], se=[], half=[])
    if len(t):
        order = np.lexsort((xe_xy[:, 0], xe_xy[:, 1], t[:, 0], t[:, 1]))
        t, d = t[order], d[order]
        key = t[:, 1] * (1 << 32) + t[:, 0]
        starts = np.flatnonzero(np.r_[True, np.diff(key) != 0])
        for s, e in zip(starts, np.r_[starts[1:], len(key)]):
            n = e - s
            if n < min_pairs:
                continue
            v = d[s:e]
            m = np.median(v, axis=0)
            mad = np.median(np.abs(v - m), axis=0)
            a, b = np.median(v[0::2], axis=0), np.median(v[1::2], axis=0)
            res["tx"].append(t[s, 0]); res["ty"].append(t[s, 1]); res["n"].append(n)
            res["dx"].append(m[0]); res["dy"].append(m[1]); res["mag"].append(float(np.hypot(*m)))
            res["se"].append(float(1.2533 * 1.4826 * np.hypot(*mad) / np.sqrt(n)))
            res["half"].append(float(np.hypot(*(a - b))))
    out = {k: np.asarray(v) for k, v in res.items()}
    if xe_all is not None:
        ta = np.floor(np.asarray(xe_all, dtype=np.float64) / tile_um).astype(np.int64)
        _, c = np.unique(ta[:, 1] * (1 << 32) + ta[:, 0], return_counts=True)
        out["eligible_tiles"] = int((c >= min_pairs).sum())
    return out


def neighbour_variation(field):
    """|tile vector - median of its 8-neighbour tile vectors| for tiles with >= 3 neighbours."""
    tx, ty = field["tx"], field["ty"]
    if not len(tx):
        return np.empty(0)
    lookup = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(tx, ty))}
    v = np.stack([field["dx"], field["dy"]], axis=1)
    out = []
    for i, (a, b) in enumerate(zip(tx, ty)):
        nb = [lookup[(a + p, b + q)] for p in (-1, 0, 1) for q in (-1, 0, 1)
              if (p or q) and (a + p, b + q) in lookup]
        if len(nb) >= 3:
            out.append(float(np.hypot(*(v[i] - np.median(v[nb], axis=0)))))
    return np.asarray(out)


# ------------------------------------------------------------------- window correlation
def dog(a, s1=1.0, s2=4.0):
    a = np.asarray(a, dtype=np.float32)
    return ndi.gaussian_filter(a, s1) - ndi.gaussian_filter(a, s2)


def window_xcorr(hem_ext, counts, max_shift):
    """Normalised cross-correlation of counts [h, w] against hem_ext [h + 2m, w + 2m].

    Entry [i, j] is Pearson r for shift (dx, dy) = (j - m, i - m): counts at x matched with image
    at x + shift. Returns the r surface.
    """
    m = int(max_shift)
    c = np.asarray(counts, dtype=np.float64)
    c = c - c.mean()
    cn = np.sqrt((c * c).sum())
    h = np.asarray(hem_ext, dtype=np.float64)
    ones = np.ones_like(c)
    num = signal.correlate(h, c, mode="valid", method="fft")
    s1 = signal.correlate(h, ones, mode="valid", method="fft")
    s2 = signal.correlate(h * h, ones, mode="valid", method="fft")
    var = np.maximum(s2 - s1 * s1 / c.size, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = num / (cn * np.sqrt(var))
    r[~np.isfinite(r)] = np.nan
    if r.shape != (2 * m + 1, 2 * m + 1):
        raise ValueError("hem_ext must exceed counts by max_shift on each side")
    return r


def surface_peak(r, max_shift, exclude=3):
    """Peak shift (dx, dy) with parabolic refinement, peak r, ratio to the best value outside
    `exclude` bins, and whether the peak sits on the search edge."""
    m = int(max_shift)
    if not np.isfinite(r).any():
        return None
    i, j = np.unravel_index(np.nanargmax(r), r.shape)
    pk = float(r[i, j])

    def par(a, b, c):
        den = a - 2 * b + c
        return 0.5 * (a - c) / den if np.isfinite(den) and den < 0 else 0.0

    sx = par(r[i, j - 1], pk, r[i, j + 1]) if 0 < j < r.shape[1] - 1 else 0.0
    sy = par(r[i - 1, j], pk, r[i + 1, j]) if 0 < i < r.shape[0] - 1 else 0.0
    rr = r.copy()
    rr[max(0, i - exclude):i + exclude + 1, max(0, j - exclude):j + exclude + 1] = np.nan
    second = float(np.nanmax(rr)) if np.isfinite(rr).any() else float("nan")
    edge = bool(i in (0, r.shape[0] - 1) or j in (0, r.shape[1] - 1))
    return dict(dx=float(j - m + np.clip(sx, -0.5, 0.5)), dy=float(i - m + np.clip(sy, -0.5, 0.5)),
                r=pk, ratio=float(pk / second) if second > 0 else float("inf"), edge=edge)


def xcorr_field(hem_map, cnt_map, valid, win, max_shift, min_points, min_r, inject_px=0):
    """P3 over non-overlapping windows of `win` bins. hem_map and cnt_map share one 1-um grid.

    inject_px rolls the count map by that many bins in +x before correlating (sensitivity
    control); the expected recovered dx is then -inject_px (image fixed, points moved right).
    """
    H = dog(hem_map)
    C = dog(np.roll(cnt_map, inject_px, axis=1) if inject_px else cnt_map)
    m = int(max_shift)
    rows = []
    ny, nx = H.shape
    for y0 in range(m, ny - win - m + 1, win):
        for x0 in range(m, nx - win - m + 1, win):
            raw = cnt_map[y0:y0 + win, x0:x0 + win]
            if raw.sum() < min_points or valid[y0:y0 + win, x0:x0 + win].mean() < 0.5:
                continue
            r = window_xcorr(H[y0 - m:y0 + win + m, x0 - m:x0 + win + m], C[y0:y0 + win, x0:x0 + win], m)
            pk = surface_peak(r, m)
            if pk is None:
                continue
            pk.update(x0=x0, y0=y0, points=int(raw.sum()),
                      confident=bool(pk["r"] >= min_r and not pk["edge"] and pk["ratio"] > 1.0))
            rows.append(pk)
    return rows


# ------------------------------------------------------------------- vote field (P2 primary)
VOTE = dict(radius_um=12.0, bin_um=0.25, sigma_um=0.75, min_nuclei=15, min_contrast=3.0, max_um=10.0)


def vote_field(xe_xy, he_xy, tile_um, p=VOTE, shift=(0.0, 0.0), parity=None):
    """Per-tile mode of all H&E - Xenium displacement vectors within radius (not just nearest).

    Random neighbours form a background centred on the true offset, so the smoothed mode is not
    pulled toward zero the way re-matched nearest-neighbour medians are. Xenium points may be
    shifted (injection control) and restricted to one parity half (split-half check).
    Tiles are keyed by the unshifted Xenium position. Returns dict of per-tile arrays.
    """
    xe = np.asarray(xe_xy, dtype=np.float64)
    keep = np.ones(len(xe), bool) if parity is None else (np.arange(len(xe)) % 2 == parity)
    xe = xe[keep]
    out = dict(tx=[], ty=[], n=[], dx=[], dy=[], mag=[], contrast=[])
    if not len(xe) or not len(he_xy):
        return {k: np.asarray(v) for k, v in out.items()}
    t = np.floor(xe / tile_um).astype(np.int64)
    key = t[:, 1] * (1 << 32) + t[:, 0]
    uk, tid, cnt = np.unique(key, return_inverse=True, return_counts=True)
    first = np.empty(len(uk), np.int64)
    first[tid] = np.arange(len(tid))
    ok_tile = cnt >= p["min_nuclei"]
    R, b = p["radius_um"], p["bin_um"]
    nb = 2 * int(round(R / b)) + 1
    m = (nb - 1) // 2
    A = cKDTree(xe + np.asarray(shift)).sparse_distance_matrix(
        cKDTree(np.asarray(he_xy, dtype=np.float64)), R, output_type="ndarray")
    i, j = A["i"], A["j"]
    v = np.asarray(he_xy)[j] - (xe[i] + np.asarray(shift))
    sel = ok_tile[tid[i]]
    i, v = i[sel], v[sel]
    remap = -np.ones(len(uk), np.int64)
    remap[ok_tile] = np.arange(ok_tile.sum())
    ti = remap[tid[i]]
    bx = np.clip(np.round(v[:, 0] / b).astype(np.int64) + m, 0, nb - 1)
    by = np.clip(np.round(v[:, 1] / b).astype(np.int64) + m, 0, nb - 1)
    nt = int(ok_tile.sum())
    s = p["sigma_um"] / b
    lim = int(round(p["max_um"] / b))
    for k0 in range(0, nt, 256):  # bounded memory: 256 tiles at a time
        k1 = min(nt, k0 + 256)
        w = (ti >= k0) & (ti < k1)
        H = np.bincount(((ti[w] - k0) * nb + by[w]) * nb + bx[w], minlength=(k1 - k0) * nb * nb)
        H = ndi.gaussian_filter(H.reshape(k1 - k0, nb, nb).astype(np.float32), (0, s, s), mode="constant")
        for k in range(k1 - k0):
            h = H[k]
            yy, xx = np.unravel_index(int(np.argmax(h)), h.shape)
            if abs(yy - m) > lim or abs(xx - m) > lim or not (0 < yy < nb - 1 and 0 < xx < nb - 1):
                continue
            c = float(h[yy, xx])

            def par(a, cc, d):
                den = a - 2 * cc + d
                return float(np.clip(0.5 * (a - d) / den, -0.5, 0.5)) if den < 0 else 0.0

            dx = (xx - m + par(h[yy, xx - 1], c, h[yy, xx + 1])) * b
            dy = (yy - m + par(h[yy - 1, xx], c, h[yy + 1, xx])) * b
            mean = float(h.mean())
            kk = np.flatnonzero(ok_tile)[k0 + k]
            out["tx"].append(int(t[first[kk], 0])); out["ty"].append(int(t[first[kk], 1]))
            out["n"].append(int(cnt[kk])); out["dx"].append(dx); out["dy"].append(dy)
            out["mag"].append(float(np.hypot(dx, dy)))
            out["contrast"].append(c / mean if mean > 0 else float("inf"))
    return {k: np.asarray(v) for k, v in out.items()}


def confident(field, p=VOTE):
    return field["contrast"] >= p["min_contrast"] if len(field.get("contrast", [])) else np.zeros(0, bool)


def core_mask(tissue, bin_um, smooth_um=50.0, level=0.2):
    """Tissue-core outline from a fine tissue mask: Gaussian-smoothed tissue fraction > level, holes
    filled. Lung alveolar space is inside the outline; only the outer boundary counts as border."""
    f = ndi.gaussian_filter(np.asarray(tissue, dtype=np.float32), smooth_um / bin_um)
    return ndi.binary_fill_holes(f > level)
