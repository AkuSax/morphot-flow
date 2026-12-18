"""Registration peak sharpness and axis shift sensitivity utilities (alignment-s01)."""
import numpy as np

DEFAULT_AXIS_SHIFTS_UM = [(-2, 0), (2, 0), (0, -2), (0, 2), (-4, 0), (4, 0), (0, -4), (0, 4)]


def summarize_corr_grid(corr, shifts, tol_um=4.0):
    """Independently summarize a 2D registration correlation grid.

    ``corr[i, j]`` corresponds to ``dy = shifts[i], dx = shifts[j]``.
    """
    c = np.asarray(corr, dtype=np.float64)
    sh = np.asarray(shifts, dtype=np.float64)
    if c.ndim != 2 or c.shape[0] != c.shape[1] or len(sh) != c.shape[0]:
        raise ValueError("corr must be square and match shifts length")
    if len(sh) < 3 or len(sh) % 2 == 0:
        raise ValueError("shifts must have odd length >= 3")
    if not np.isfinite(c).any():
        raise ValueError("corr has no finite entries")

    center = len(sh) // 2
    i, j = np.unravel_index(np.nanargmax(c), c.shape)
    dx, dy, r_peak = float(sh[j]), float(sh[i]), float(c[i, j])
    r_zero = float(c[center, center])
    r_med = float(np.nanmedian(c))
    r_mad = float(np.nanmedian(np.abs(c - r_med)))
    peak_z = (r_peak - r_med) / (1.4826 * r_mad) if r_mad > 0 else float("nan")

    step = float(np.median(np.diff(sh)))
    drop_1 = [r_peak - float(c[i + di, j + dj])
              for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]
              if 0 <= i + di < len(sh) and 0 <= j + dj < len(sh) and np.isfinite(c[i + di, j + dj])]
    drop_2 = [r_peak - float(c[i + di, j + dj])
              for di, dj in [(-2, 0), (2, 0), (0, -2), (0, 2)]
              if 0 <= i + di < len(sh) and 0 <= j + dj < len(sh) and np.isfinite(c[i + di, j + dj])]
    mask = np.ones_like(c, dtype=bool)
    mask[max(0, i - 1):i + 2, max(0, j - 1):j + 2] = False
    r_out = float(np.nanmax(c[mask])) if mask.any() else float("nan")
    edge = bool(i in (0, len(sh) - 1) or j in (0, len(sh) - 1))

    return dict(
        dx_um=dx,
        dy_um=dy,
        radial_um=float(np.hypot(dx, dy)),
        step_um=step,
        r_peak=r_peak,
        r_zero=r_zero,
        r_diff_zero=r_peak - r_zero,
        r_median=r_med,
        peak_z=peak_z,
        drop_1step_mean=float(np.mean(drop_1)) if drop_1 else float("nan"),
        drop_2step_mean=float(np.mean(drop_2)) if drop_2 else float("nan"),
        margin_outside_3x3=r_peak - r_out,
        peak_on_edge=edge,
        passed_per_axis=bool(abs(dx) <= tol_um and abs(dy) <= tol_um and not edge),
    )


def shift_sensitivity_counts(x_um, y_um, gene_idx, n_genes, keep_mask, ncols, nrows,
                             tile_um, shifts=None):
    """Quantify tile reassignment, edge loss/gain, and gene-count L1 shifts.

    Separates edge losses (leaving the kept-tile footprint) from reassignment within the
    common footprint (transcripts present in kept tiles both before and after shifting).
    """
    if shifts is None:
        shifts = DEFAULT_AXIS_SHIFTS_UM
    x = np.asarray(x_um, dtype=np.float64)
    y = np.asarray(y_um, dtype=np.float64)
    g = np.asarray(gene_idx, dtype=np.int64)
    km = np.asarray(keep_mask, dtype=bool).reshape(nrows, ncols)
    if x.shape != y.shape or x.shape != g.shape or x.ndim != 1:
        raise ValueError("x_um, y_um, gene_idx must be 1D arrays of equal length")
    if n_genes < 1 or tile_um <= 0:
        raise ValueError("n_genes must be >= 1 and tile_um > 0")

    kept_flat = np.flatnonzero(km.ravel())
    n_kept = len(kept_flat)
    if n_kept == 0:
        raise ValueError("keep_mask keeps zero tiles")
    grid_to_kept = np.full(nrows * ncols, -1, dtype=np.int32)
    grid_to_kept[kept_flat] = np.arange(n_kept, dtype=np.int32)

    def assign(xs, ys):
        c = np.floor(xs / tile_um).astype(np.int64)
        r = np.floor(ys / tile_um).astype(np.int64)
        ok = (c >= 0) & (c < ncols) & (r >= 0) & (r < nrows)
        out = np.full(len(xs), -1, dtype=np.int32)
        out[ok] = grid_to_kept[r[ok] * ncols + c[ok]]
        return out

    t0 = assign(x, y)
    in0 = t0 >= 0
    n0 = int(in0.sum())
    if n0 == 0:
        raise ValueError("no transcripts fall in kept tiles at zero shift")

    Y0 = np.zeros((n_kept, n_genes), dtype=np.int64)
    np.add.at(Y0, (t0[in0], g[in0]), 1)
    tot0 = Y0.sum(axis=1).astype(np.float64)

    out = {}
    for dx, dy in shifts:
        ts = assign(x + dx, y + dy)
        ins = ts >= 0
        common = in0 & ins
        lost = in0 & ~ins
        gained = ~in0 & ins
        reassigned = common & (ts != t0)

        Y0c = np.zeros((n_kept, n_genes), dtype=np.int64)
        Ysc = np.zeros((n_kept, n_genes), dtype=np.int64)
        np.add.at(Y0c, (t0[common], g[common]), 1)
        np.add.at(Ysc, (ts[common], g[common]), 1)
        n_com = int(common.sum())
        l1_com = int(np.abs(Ysc - Y0c).sum())

        Ys = np.zeros((n_kept, n_genes), dtype=np.int64)
        np.add.at(Ys, (ts[ins], g[ins]), 1)
        l1_all = int(np.abs(Ys - Y0).sum())

        t0c, tsc = Y0c.sum(axis=1), Ysc.sum(axis=1)
        r_com = (float(np.corrcoef(t0c, tsc)[0, 1])
                 if np.std(t0c) > 0 and np.std(tsc) > 0 else float("nan"))
        r_all = (float(np.corrcoef(tot0, Ys.sum(axis=1))[0, 1])
                 if np.std(tot0) > 0 and np.std(Ys.sum(axis=1)) > 0 else float("nan"))

        out[f"({dx:+d},{dy:+d})"] = dict(
            dx_um=dx, dy_um=dy,
            n_in_base=n0,
            n_in_shifted=int(ins.sum()),
            n_common=n_com,
            edge_loss_n=int(lost.sum()),
            edge_loss_pct=100.0 * lost.sum() / n0,
            edge_gain_n=int(gained.sum()),
            edge_gain_pct=100.0 * gained.sum() / n0,
            reassigned_n=int(reassigned.sum()),
            reassigned_pct_of_common=(100.0 * reassigned.sum() / n_com) if n_com else 0.0,
            l1_common_frac=(l1_com / n_com) if n_com else 0.0,
            l1_all_frac=l1_all / n0,
            r_tile_total_common=r_com,
            r_tile_total_all=r_all,
        )
    return out
