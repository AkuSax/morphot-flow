"""VM stage 2 (separate venv: tensorflow-cpu + stardist): nuclei count N_b and mean haematoxylin OD per footprint.

python nuclei.py WORKER NWORKERS
StarDist 2D_versatile_he, shipped thresholds; image at 0.50 um/px; blocks of 2048 px (1792 core + 128 halo), percentile 1 / 99.8 per block and
channel; a nucleus belongs to the block that holds its centroid; kept if area >= 48 px; counted if the centroid is inside the footprint."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

W = Path("/ssd/work")
CORE, HALO = 1792, 128
HE_REF = np.array([[0.5626, 0.2159], [0.7201, 0.8012], [0.4062, 0.5581]])
IO = 240.0


def log(*a):
    print(time.strftime("%H:%M:%S"), "nuclei", *a, flush=True)


def footprint_index(meta, u, x05, y05, um05=0.5):
    """For points given in 0.50 um/px coordinates: index of the unit whose footprint holds them (-1 none); HD also central 48 um flag."""
    n = len(u["px"])
    mpp = meta["mpp"]
    if meta["kind"] == "visium":
        cx, cy = u["px"] * mpp / um05, u["py"] * mpp / um05
        d, j = cKDTree(np.c_[cx, cy]).query(np.c_[x05, y05], k=1)
        return np.where(d <= 27.5 / um05, j, -1), None
    Minv = np.linalg.inv(np.array(meta["lattice"]["M"]))
    t = np.array(meta["lattice"]["t"])
    uv = (np.c_[x05, y05] * um05 / mpp - t) @ Minv.T                 # lattice um (bin centres at multiples of 8)
    col = np.floor(uv[:, 0] / 8.0 + 0.5).astype(int)
    row = np.floor(uv[:, 1] / 8.0 + 0.5).astype(int)
    lut = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(u["arow"], u["acol"]))}
    idx = np.array([lut.get((r // 12, c // 12), -1) for r, c in zip(row.tolist(), col.tolist())], dtype=int)
    central = (row % 12 >= 3) & (row % 12 <= 8) & (col % 12 >= 3) & (col % 12 <= 8)
    return idx, central


def od_means(meta, u, img):
    """Mean haematoxylin concentration (fixed Macenko vectors) in each footprint; for HD also the central 48 um."""
    pinv = np.linalg.pinv(HE_REF)[0]
    n = len(u["px"])
    out, out2 = np.full(n, np.nan), np.full(n, np.nan)
    mpp = meta["mpp"]
    half = 27.5 / 0.5 if meta["kind"] == "visium" else 48.0 / 0.5 * 1.5
    H, Wd = img.shape[:2]
    for k in range(n):
        cx, cy = u["px"][k] * mpp / 0.5, u["py"][k] * mpp / 0.5
        x0, x1 = max(int(cx - half) - 1, 0), min(int(cx + half) + 2, Wd)
        y0, y1 = max(int(cy - half) - 1, 0), min(int(cy + half) + 2, H)
        a = img[y0:y1, x0:x1].astype(np.float32)
        h = (-np.log((a + 1) / IO)) @ pinv.astype(np.float32)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        xc, yc = xx + 0.5, yy + 0.5
        if meta["kind"] == "visium":
            sel = (xc - cx) ** 2 + (yc - cy) ** 2 <= (27.5 / 0.5) ** 2
            out[k] = h[sel].mean()
        else:
            Minv = np.linalg.inv(np.array(meta["lattice"]["M"]))
            t = np.array(meta["lattice"]["t"])
            uv = (np.stack([xc, yc], -1) * 0.5 / mpp - t) @ Minv.T
            col = np.floor(uv[..., 0] / 8.0 + 0.5).astype(int)
            row = np.floor(uv[..., 1] / 8.0 + 0.5).astype(int)
            sel = (row // 12 == u["arow"][k]) & (col // 12 == u["acol"][k])
            out[k] = h[sel].mean()
            c = sel & (row % 12 >= 3) & (row % 12 <= 8) & (col % 12 >= 3) & (col % 12 <= 8)
            out2[k] = h[c].mean()
    return out, out2


def run(model, sid):
    from csbdeep.utils import normalize
    from scipy import ndimage as ndi
    t0 = time.time()
    d = W / sid
    meta = json.loads((d / "meta.json").read_text())
    u = dict(np.load(d / "units.npz"))
    img = np.load(d / "img05.npy", mmap_mode="r")
    H, Wd = img.shape[:2]
    mpp = meta["mpp"]
    cx, cy = u["px"] * mpp / 0.5, u["py"] * mpp / 0.5
    reach = 27.5 / 0.5 if meta["kind"] == "visium" else 48.0 / 0.5 * 1.5
    need = set()
    for dx in (-reach, reach):
        for dy in (-reach, reach):
            need |= set(zip(np.clip((cy + dy) // CORE, 0, (H - 1) // CORE).astype(int).tolist(),
                            np.clip((cx + dx) // CORE, 0, (Wd - 1) // CORE).astype(int).tolist()))
    xs, ys = [], []
    for by, bx in sorted(need):
        y0, x0 = by * CORE, bx * CORE
        ya, xa = max(y0 - HALO, 0), max(x0 - HALO, 0)
        block = np.asarray(img[ya:min(y0 + CORE + HALO, H), xa:min(x0 + CORE + HALO, Wd)])
        lab, _ = model.predict_instances(normalize(block, 1, 99.8, axis=(0, 1)), verbose=False, show_tile_progress=False)
        k = int(lab.max())
        if not k:
            continue
        flat = lab.ravel()
        nz = np.flatnonzero(flat)
        ids = flat[nz]
        area = np.bincount(ids, minlength=k + 1)
        yy, xx = np.divmod(nz, lab.shape[1])
        sy = np.bincount(ids, weights=yy, minlength=k + 1)
        sx = np.bincount(ids, weights=xx, minlength=k + 1)
        ok = area >= 48
        ok[0] = False
        gy = sy[ok] / area[ok] + 0.5 + ya
        gx = sx[ok] / area[ok] + 0.5 + xa
        own = (gy >= y0) & (gy < y0 + CORE) & (gx >= x0) & (gx < x0 + CORE)
        xs.append(gx[own])
        ys.append(gy[own])
    x = np.concatenate(xs) if xs else np.zeros(0)
    y = np.concatenate(ys) if ys else np.zeros(0)
    n = len(u["px"])
    idx, central = footprint_index(meta, u, x, y)
    N = np.bincount(idx[idx >= 0], minlength=n).astype(np.float64)
    out = dict(N=N, n_nuclei_total=len(x))
    if central is not None:
        out["N2"] = np.bincount(idx[(idx >= 0) & central], minlength=n).astype(np.float64)
    od, od2 = od_means(meta, u, img)
    out["od"] = od
    if central is not None:
        out["od2"] = od2
    np.savez(d / "nuclei.npz", **out)
    (d / "NUC_DONE").touch()
    log(sid, "blocks", len(need), "nuclei", len(x), "median N", float(np.median(N)), round(time.time() - t0), "s")


if __name__ == "__main__":
    import common as C
    from stardist.models import StarDist2D
    worker, nw = int(sys.argv[1]), int(sys.argv[2])
    model = StarDist2D(None, name="2D_versatile_he", basedir="/ssd/stardist")
    log("thresholds", model.thresholds)
    todo = [s["sid"] for s in C.sections()]
    for i, sid in enumerate(todo):
        if i % nw != worker:
            continue
        d = W / sid
        while not (d / "PREP_DONE").exists() and not (d / "FAILED").exists() and not (d / "SCORE_DONE").exists():
            time.sleep(10)
        if (d / "NUC_DONE").exists() or not (d / "PREP_DONE").exists():
            continue
        try:
            run(model, sid)
        except Exception as e:  # noqa
            import traceback
            traceback.print_exc()
            (d / "FAILED").write_text("nuclei: " + repr(e))
    log("ALL", worker)
