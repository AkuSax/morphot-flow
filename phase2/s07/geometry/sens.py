"""s07 Workstream F: pure geometry for the frozen geometric sensitivity protocol.

Convention (s06): u(q) = H&E position - Xenium position, um, Xenium frame.
Production pairs a point x with tile(x); under u its true tile is tile(x + u(x)).
Image bins p truly match Xenium tile T when tile(p - u(p)) == T (first-order inverse).
No gene identity, expression or outcome enters any function here.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import ndimage as ndi

PX_UM = 0.2125
TILE_PX = 256
TILE_UM = TILE_PX * PX_UM          # 54.4
MIN_TISSUE = 0.5
BIN_PX = 16                        # image bin: 16 x 16 px = 3.4 um
MAGS = (0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 25, 30, 50)
SEED = 20261221
GRF_GRID_UM = 10.0
S06_BW_UM = 100.0
S06_TILE_UM = 100.0
LATTICE_DENSITY = 0.25             # area-lattice points per um^2 (amendment A3; frozen text: 1.0)
MAX_POOL = 120_000                 # seeded pooled-coordinate subsample cap (A3, lowered by A5)
MAX_NUCPOOL = 120_000
INV_ITERS = 5                      # fixed-point inverse for non-affine fields (A1, raised by A5)
INV_VALID_UM = 0.5                 # image-side metrics valid when p99 inverse residual <= this (A5)
METRICS = ("iou_area", "ret", "new", "jac", "jac_nucpool", "nuc_ret", "nuc_jac",
           "maskcov", "pert_frac", "maskcov_lat", "pert_frac_lat", "pert_frac_latc")


# ------------------------------------------------------------------ lattice
class Lattice:
    """Production tile lattice: full 256-px tiles from image pixel (0, 0), kept at tissue >= 0.5."""

    def __init__(self, origin_um, width_px, height_px, tissue_frac=None):
        self.origin = np.asarray(origin_um, dtype=np.float64)
        self.ncols, self.nrows = width_px // TILE_PX, height_px // TILE_PX
        self.n_full = self.ncols * self.nrows
        self.frac = None if tissue_frac is None else np.asarray(tissue_frac, dtype=np.float64)
        self.keep = (np.ones(self.n_full, bool) if self.frac is None else self.frac >= MIN_TISSUE)
        self.kept = np.flatnonzero(self.keep)

    def tile(self, q):
        """Full-tile index (row-major) of Xenium points q [n, 2], or -1 outside full tiles."""
        q = np.asarray(q, dtype=np.float64)
        c = np.floor((q[:, 0] - self.origin[0]) / PX_UM / TILE_PX)
        r = np.floor((q[:, 1] - self.origin[1]) / PX_UM / TILE_PX)
        ok = (c >= 0) & (c < self.ncols) & (r >= 0) & (r < self.nrows)
        return np.where(ok, r * self.ncols + c, -1).astype(np.int64)

    def centres(self, idx=None):
        idx = self.kept if idx is None else np.asarray(idx)
        r, c = np.divmod(idx, self.ncols)
        return self.origin + (np.stack([c, r], axis=1) + 0.5) * TILE_UM

    def edge_flags(self):
        """Kept tile with any 8-neighbour not kept or off-lattice."""
        k = self.keep.reshape(self.nrows, self.ncols)
        pad = np.pad(k, 1, constant_values=False)
        allnb = np.ones_like(k)
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr or dc:
                    allnb &= pad[1 + dr:1 + dr + self.nrows, 1 + dc:1 + dc + self.ncols]
        return (~allnb).ravel()[self.kept]


def analytic_iou(dx, dy, L=TILE_UM):
    ax, ay = max(L - abs(dx), 0.0), max(L - abs(dy), 0.0)
    i = ax * ay
    return i / (2 * L * L - i)


# ------------------------------------------------------------------ overlap
def overlap(a, b, n_full, w=None):
    """Per-full-tile |A|, |B|, |A n B| (optionally weighted) for production a and perturbed b."""
    ia, ib = a >= 0, b >= 0
    s = ia & (a == b)
    if w is None:
        f = lambda idx, m: np.bincount(idx[m], minlength=n_full).astype(np.float64)
    else:
        w = np.asarray(w, dtype=np.float64)
        f = lambda idx, m: np.bincount(idx[m], weights=w[m], minlength=n_full)
    return f(a, ia), f(b, ib), f(a, s)


def _div(x, y):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(y > 0, x / np.where(y > 0, y, 1), np.nan)


def jaccard(A, B, I):
    return _div(I, A + B - I)


# ------------------------------------------------------------------ fields
def calib_median(U_centres):
    m = float(np.median(np.hypot(U_centres[:, 0], U_centres[:, 1])))
    if not m > 0:
        raise ValueError("degenerate field shape")
    return m


def grf_shape(extent_lo, extent_hi, sigma_um, rng, grid_um=GRF_GRID_UM, margin_um=200.0):
    """Unit-free smooth random field on a grid: returns (lo, grid_um, gx, gy)."""
    lo = np.asarray(extent_lo, float) - margin_um
    hi = np.asarray(extent_hi, float) + margin_um
    nx, ny = (np.ceil((hi - lo) / grid_um).astype(int) + 1)
    s = sigma_um / grid_um
    gx = ndi.gaussian_filter(rng.standard_normal((ny, nx)), s, mode="reflect")
    gy = ndi.gaussian_filter(rng.standard_normal((ny, nx)), s, mode="reflect")
    return lo, grid_um, gx.astype(np.float64), gy.astype(np.float64)


def s06_shape(tx, ty, dx, dy, extent_lo, extent_hi, bw=S06_BW_UM, grid_um=GRF_GRID_UM,
              margin_um=200.0, tile_um=S06_TILE_UM):
    """Nadaraya-Watson Gaussian interpolation of s06 per-tile vectors onto a grid (raw um)."""
    lo = np.asarray(extent_lo, float) - margin_um
    hi = np.asarray(extent_hi, float) + margin_um
    nx, ny = (np.ceil((hi - lo) / grid_um).astype(int) + 1)
    cx = (np.asarray(tx, float) + 0.5) * tile_um
    cy = (np.asarray(ty, float) + 0.5) * tile_um
    gxs = lo[0] + np.arange(nx) * grid_um
    gys = lo[1] + np.arange(ny) * grid_um
    num_x = np.zeros((ny, nx)); num_y = np.zeros((ny, nx)); den = np.zeros((ny, nx))
    for i in range(len(cx)):
        wx = np.exp(-0.5 * ((gxs - cx[i]) / bw) ** 2)
        wy = np.exp(-0.5 * ((gys - cy[i]) / bw) ** 2)
        w = np.outer(wy, wx)
        num_x += w * dx[i]; num_y += w * dy[i]; den += w
    fx, fy = float(np.median(dx)), float(np.median(dy))
    ok = den > 1e-8
    gx = np.where(ok, num_x / np.where(ok, den, 1), fx)
    gy = np.where(ok, num_y / np.where(ok, den, 1), fy)
    return lo, grid_um, gx, gy


def eval_grid(shape, q):
    lo, g, gx, gy = shape
    q = np.asarray(q, dtype=np.float64)
    coords = [(q[:, 1] - lo[1]) / g, (q[:, 0] - lo[0]) / g]
    ux = ndi.map_coordinates(gx, coords, order=1, mode="nearest")
    uy = ndi.map_coordinates(gy, coords, order=1, mode="nearest")
    return np.stack([ux, uy], axis=1)


def affine_u(q, A, c):
    """u(q) = A (q - c) + c - q."""
    d = np.asarray(q, dtype=np.float64) - c
    return d @ np.asarray(A, float).T - d


def rot(theta):
    ct, st = math.cos(theta), math.sin(theta)
    return np.array([[ct, -st], [st, ct]])


# ------------------------------------------------------------------ perturbation list
def perturbations(has_s06=True, has_nn=True):
    """Frozen perturbation list (protocol section 6). Each item: dict(id, family, m, variant, kind, ...)."""
    out = []

    def add(**k):
        k["id"] = len(out)
        out.append(k)

    r2 = 1 / math.sqrt(2)
    for m in MAGS:
        for v, (sx, sy) in enumerate([(1, 0), (-1, 0), (0, 1), (0, -1)]):
            add(family="axis", m=m, variant=v, kind="const", d=(sx * m, sy * m))
        for v, (sx, sy) in enumerate([(1, 1), (1, -1), (-1, 1), (-1, -1)]):
            add(family="diagonal", m=m, variant=v, kind="const", d=(sx * m * r2, sy * m * r2))
        for v, sg in enumerate((1, -1)):
            add(family="rotation", m=m, variant=v, kind="rotation", sign=sg)
        for v, sg in enumerate((1, -1)):
            add(family="scale", m=m, variant=v, kind="scale", sign=sg)
        for seed in (1, 2, 3, 4):
            add(family="smooth", m=m, variant=seed, kind="shape", shape=f"grf100_{seed}")
        for seed in (1, 2, 3, 4):
            add(family="correlated", m=m, variant=seed, kind="shape", shape=f"grf400_{seed}")
        if has_s06:
            add(family="s06shape", m=m, variant=0, kind="shape", shape="s06vote")
    if has_s06:
        for f in (0.5, 1.0, 2.0, -1.0):
            add(family="s06_estimated", m=None, variant=f, kind="raw", shape="s06vote", factor=f)
    if has_nn:
        add(family="s06_estimated_nn", m=None, variant=1.0, kind="raw", shape="s06nn", factor=1.0)
    for name, d in (("t100", (100, 0)), ("t200", (200, 0)), ("halftile", (TILE_UM / 2, 0)),
                    ("fulltile", (TILE_UM, 0)), ("fulltile_diag", (TILE_UM, TILE_UM))):
        add(family="gross", m=None, variant=name, kind="const", d=d)
    add(family="gross", m=None, variant="rot90", kind="affine", A=rot(math.pi / 2).tolist())
    add(family="gross", m=None, variant="rot180", kind="affine", A=rot(math.pi).tolist())
    add(family="gross", m=None, variant="mirror_x", kind="affine", A=[[-1.0, 0.0], [0.0, 1.0]])
    add(family="gross", m=None, variant="permute", kind="perm")
    return out


# ------------------------------------------------------------------ engine
def _subsample(x, cap, rng):
    if x is None or len(x) <= cap:
        return x, 1.0
    keep = rng.random(len(x)) < cap / len(x)
    return x[keep], float(keep.mean())


class Sample:
    """Holds the point sets of one sample; evaluates perturbations into per-kept-tile metrics.

    bins_*: full 16-px image bin grid (row-major, shape bin_shape); img_px = (width, height).
    Amendment A3: pooled and nuclear-pooled coordinates are subsampled (seeded) to MAX_POOL and
    MAX_NUCPOOL; image bins are evaluated only within the dilated kept-tile region.
    Amendment A1: image-side membership uses the exact inverse for constant and affine
    perturbations and an INV_ITERS-step fixed-point inverse for fields.
    Amendment A2: mask coverage / perturbed tissue fraction are also computed on the uniform area
    lattice (tissue looked up from the bin holding each point), free of 16-px bin aliasing.
    """

    def __init__(self, lat, pooled, nuclei, bins_xy, bins_tissue, bins_pix, nucpool=None,
                 bin_shape=None, img_px=None, rng_seed=SEED, density=LATTICE_DENSITY, dilate=2,
                 max_pool=MAX_POOL, max_nucpool=MAX_NUCPOOL):
        self.lat = lat
        rng = np.random.default_rng(rng_seed)
        pooled, self.f_pool = _subsample(np.asarray(pooled, float), max_pool, rng)
        nucpool = None if nucpool is None else np.asarray(nucpool, float)
        nucpool, self.f_nucpool = _subsample(nucpool, max_nucpool, rng)
        self.sets = dict(pool=pooled, nuc=np.asarray(nuclei, float), nucpool=nucpool)
        k = lat.keep.reshape(lat.nrows, lat.ncols)
        self.region = ndi.binary_dilation(k, np.ones((3, 3), bool), iterations=dilate)
        bins_xy = np.asarray(bins_xy, float)
        tis_all = np.asarray(bins_tissue, float); pix_all = np.asarray(bins_pix, float)
        inr = self._in_region(bins_xy)
        self.bins, self.bt, self.bp = bins_xy[inr], tis_all[inr], pix_all[inr]
        self.sets["lat"] = self._area_lattice(rng, density)
        # tissue weight of each lattice point (image side), from the bin holding it
        L = self.sets["lat"]
        if bin_shape is None:
            self.lw = np.ones(len(L)); self.lv = np.ones(len(L))
        else:
            pxy = (L - lat.origin) / PX_UM
            inside = (pxy[:, 0] >= 0) & (pxy[:, 1] >= 0) & (pxy[:, 0] < img_px[0]) & (pxy[:, 1] < img_px[1])
            bc = np.clip((pxy[:, 0] // BIN_PX).astype(np.int64), 0, bin_shape[1] - 1)
            br = np.clip((pxy[:, 1] // BIN_PX).astype(np.int64), 0, bin_shape[0] - 1)
            bi = br * bin_shape[1] + bc
            with np.errstate(divide="ignore", invalid="ignore"):
                fr = np.where(pix_all[bi] > 0, tis_all[bi] / np.maximum(pix_all[bi], 1), 0.0)
            self.lw = np.where(inside, fr, 0.0)
            self.lv = inside.astype(float)
        self.C = lat.centres()
        self.c = self.C.mean(axis=0)
        self.r_med = float(np.median(np.hypot(*(self.C - self.c).T)))
        self.a = {k_: lat.tile(v) for k_, v in self.sets.items() if v is not None}
        self.a["bins"] = lat.tile(self.bins)
        A, _, _ = overlap(self.a["bins"], self.a["bins"], lat.n_full, self.bt)
        P, _, _ = overlap(self.a["bins"], self.a["bins"], lat.n_full, self.bp)
        self.frac0 = _div(A, P)
        # identity lattice estimate, for the common-random-numbers correction (A5)
        Bw0, _, _ = overlap(self.a["lat"], self.a["lat"], lat.n_full, self.lw)
        Bv0, _, _ = overlap(self.a["lat"], self.a["lat"], lat.n_full, self.lv)
        self.pfl0 = _div(Bw0, Bv0)
        self.frac_exact = lat.frac if lat.frac is not None else self.frac0
        self.perm = np.random.default_rng([*np.atleast_1d(rng_seed).tolist(), 1]).permutation(len(lat.kept))

    def _in_region(self, q):
        lat = self.lat
        p = (q - lat.origin) / PX_UM
        c = np.clip((p[:, 0] // TILE_PX).astype(np.int64), 0, lat.ncols - 1)
        r = np.clip((p[:, 1] // TILE_PX).astype(np.int64), 0, lat.nrows - 1)
        return self.region[r, c]

    def _area_lattice(self, rng, density):
        lat = self.lat
        rr, cc = np.nonzero(self.region)
        n_per = rng.poisson(density * TILE_UM * TILE_UM, size=len(rr))
        rows = np.repeat(rr, n_per); cols = np.repeat(cc, n_per)
        u = rng.random((len(rows), 2))
        return lat.origin + (np.stack([cols, rows], axis=1) + u) * TILE_UM

    def extent(self):
        lat = self.lat
        return lat.origin, lat.origin + np.array([lat.ncols, lat.nrows]) * TILE_UM

    def _affine(self, pert):
        kind = pert["kind"]
        if kind == "rotation":
            th = 2 * math.asin(min(1.0, pert["m"] / (2 * self.r_med))) * pert["sign"]
            return rot(th)
        if kind == "scale":
            return np.eye(2) * (1 + pert["sign"] * pert["m"] / self.r_med)
        if kind == "affine":
            return np.asarray(pert["A"], float)
        return None

    def u_func(self, pert, shapes):
        """Return callable q -> u(q) for a perturbation."""
        kind = pert["kind"]
        if kind == "const":
            d = np.asarray(pert["d"], float)
            return lambda q: np.broadcast_to(d, (len(q), 2))
        A = self._affine(pert)
        if A is not None:
            return lambda q: affine_u(q, A, self.c)
        if kind in ("shape", "raw"):
            sh = shapes[pert["shape"]]
            if kind == "shape":
                f = pert["m"] / calib_median(eval_grid(sh, self.C)) if pert["m"] else 0.0
            else:
                f = pert["factor"]
            cache = self._cache(pert["shape"], sh)

            def u(q):
                # unit-shape values are cached for the fixed point sets (same maths, fewer interpolations)
                hit = cache.get(id(q))
                if hit is not None and hit[0] is q:
                    return f * hit[1]
                return f * eval_grid(sh, q)
            return u
        raise ValueError(kind)

    def _cache(self, name, sh):
        if getattr(self, "_cname", None) != name:
            self._cname = name
            self._cval = {id(v): (v, eval_grid(sh, v)) for v in
                          [x for x in self.sets.values() if x is not None] + [self.bins]}
        return self._cval

    def inv_func(self, pert, u):
        """p -> x with x + u(x) = p: exact for constant and affine, fixed point otherwise."""
        kind = pert["kind"]
        if kind == "const":
            d = np.asarray(pert["d"], float)
            return lambda p: p - d
        A = self._affine(pert)
        if A is not None:
            Ai = np.linalg.inv(A)
            return lambda p: self.c + (p - self.c) @ Ai.T

        def fp(p):
            x = p - u(p)
            for _ in range(INV_ITERS - 1):
                x = p - u(x)
            return x
        return fp

    def evaluate(self, pert, shapes):
        """Per-kept-tile metrics [n_kept, len(METRICS)], flip-in (bins, lattice), median |u|, inverse residual."""
        lat = self.lat
        nf = lat.n_full
        kept = lat.kept
        resid = (0.0, 0.0)
        if pert["kind"] == "perm":
            pm = np.full(nf, -1, np.int64)
            pm[kept] = kept[self.perm]
            inv = np.full(nf, -1, np.int64)
            inv[kept[self.perm]] = kept
            b = {k: np.where(v >= 0, pm[np.maximum(v, 0)], -1) for k, v in self.a.items() if k != "bins"}
            bm = np.where(self.a["bins"] >= 0, inv[np.maximum(self.a["bins"], 0)], -1)
            lm = np.where(self.a["lat"] >= 0, inv[np.maximum(self.a["lat"], 0)], -1)
            achieved = float("nan")
        else:
            u = self.u_func(pert, shapes)
            inv = self.inv_func(pert, u)
            b = {k: lat.tile(self.sets[k] + u(self.sets[k])) for k in self.a if k != "bins"}
            xb = inv(self.bins)
            bm = lat.tile(xb)
            lm = lat.tile(inv(self.sets["lat"]))
            if pert["kind"] in ("shape", "raw") and len(xb):
                r = xb + u(xb) - self.bins
                rr = np.hypot(r[:, 0], r[:, 1])
                resid = (float(np.quantile(rr, 0.99)), float(np.max(rr)))
            uc = u(self.C)
            achieved = float(np.median(np.hypot(uc[:, 0], uc[:, 1])))
        out = np.full((len(kept), len(METRICS)), np.nan, dtype=np.float64)
        A, B, I = overlap(self.a["lat"], b["lat"], nf)
        out[:, 0] = jaccard(A, B, I)[kept]
        A, B, I = overlap(self.a["pool"], b["pool"], nf)
        out[:, 1] = _div(I, A)[kept]
        out[:, 2] = _div(B - I, B)[kept]
        out[:, 3] = jaccard(A, B, I)[kept]
        if "nucpool" in b:
            A, B, I = overlap(self.a["nucpool"], b["nucpool"], nf)
            out[:, 4] = jaccard(A, B, I)[kept]
        A, B, I = overlap(self.a["nuc"], b["nuc"], nf)
        out[:, 5] = _div(I, A)[kept]
        out[:, 6] = jaccard(A, B, I)[kept]
        At, Bt, It = overlap(self.a["bins"], bm, nf, self.bt)
        _, Bp, _ = overlap(self.a["bins"], bm, nf, self.bp)
        out[:, 7] = _div(It, At)[kept]
        pf = _div(Bt, Bp)
        out[:, 8] = pf[kept]
        Aw, Bw, Iw = overlap(self.a["lat"], lm, nf, self.lw)
        _, Bv, _ = overlap(self.a["lat"], lm, nf, self.lv)
        out[:, 9] = _div(Iw, Aw)[kept]
        pfl = _div(Bw, Bv)
        out[:, 10] = pfl[kept]
        # corrected: exact production fraction + (lattice estimate - identity lattice estimate)
        pflc = self.frac_exact + np.nan_to_num(pfl - self.pfl0, nan=0.0)
        pflc = np.where(np.isfinite(pfl) | np.isfinite(self.pfl0), pflc, self.frac_exact)
        out[:, 11] = pflc[kept]
        nonkept = ~lat.keep
        flip_in = (int(np.sum(nonkept & (pf >= MIN_TISSUE))), int(np.sum(nonkept & (pflc >= MIN_TISSUE))))
        return out, flip_in, achieved, resid
