"""Independent implementation of SlideCal Phase B placement and public / ridge / fixed / local scores (SPEC.md 1-4).

    ./run.ps1 python -m explore.v2.phase_b.verify.independent NE08 explore/v2/phase_b/verify/NE08.json

Input: the layout of SPEC section 1 under env PB. Without PB, NE08 only, from the old local cache (no nuclei per tile: no density design).
Public heads: env PB_HEAD_FROZEN / PB_HEAD_LORA, else W_new.npz of a3 and data/gpu/head.npz of last_runs.tar.
Nothing is imported from the repository. Written without reading bench/.
"""
import io
import json
import os
import sys
import tarfile
import time
import zlib
from pathlib import Path

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[4]
ALLOWED = ("NE08", "NG01")
TILE, SIDE, GAP, NWIN, NRAND, NREP = 56.0, 300.0, 200.0, 4, 20, 5
GRID = [0.0] + [10.0 ** (k / 6) for k in range(-24, 1)]
FIXED_A = 2e-5
PREDICTORS = ("lora", "frozen")
ARMS = ("ridge", "fixed", "local")


# ---------------------------------------------------------------- input
def tar_array(name):
    with tarfile.open(ROOT / "local/explore/runs23dec/last_runs.tar") as t:
        buf = io.BytesIO(t.extractfile(name).read())
    out = np.load(buf)
    return out if isinstance(out, np.ndarray) else {k: out[k] for k in out.files}


def head(predictor):
    path = os.environ.get(f"PB_HEAD_{predictor.upper()}")
    if path:
        z = np.load(path)
    elif predictor == "frozen":
        z = np.load(ROOT / "explore/v2/a3_calibration/cache/W_new.npz")
    else:
        z = tar_array("data/gpu/head.npz")
    return np.asarray(z["W"]), [str(g) for g in z["genes"]]


def load(section):
    if section not in ALLOWED:
        raise SystemExit(f"this check opens only {ALLOWED}")
    pb = os.environ.get("PB")
    if pb:
        pb = Path(pb)
        cells = np.load(pb / "cells" / f"{section}.npz")
        tiles = np.load(pb / "tiles" / f"{section}.npz")
        d = dict(source=str(pb), um=cells["um"].astype(np.float64), genes=[str(g) for g in cells["genes"]],
                 counts=sparse.load_npz(pb / "counts" / f"{section}.npz").tocsr(),
                 tile_um=tiles["um"].astype(np.float64), tissue=int(tiles["tissue"]),
                 nuclei=tiles["nuclei"].astype(np.float64) if "nuclei" in tiles.files else None,
                 tile_z=np.load(pb / "tilef" / "frozen" / f"{section}.npy").astype(np.float64),
                 feat={p: np.load(pb / "feat" / p / f"{section}.npy") for p in PREDICTORS})
    else:
        if section != "NE08":
            raise SystemExit("without PB only NE08 is complete")
        new = ROOT / "local/explore/new"
        cells = np.load(new / "x/NE08.cells.npz")
        tiles = tar_array("data/tiles/NE08.npz")
        d = dict(source="old local cache", um=cells["um"].astype(np.float64), genes=[str(g) for g in cells["genes"]],
                 counts=sparse.load_npz(new / "x/NE08.counts.npz").tocsr(),
                 tile_um=tiles["um"].astype(np.float64), tissue=int(tiles["tissue"]), nuclei=None,
                 tile_z=tar_array("data/tilef/NE08.npy").astype(np.float64),
                 feat=dict(frozen=np.load(new / "features/uni2h_56/NE08.npy"), lora=tar_array("data/gpu/lora/NE08.npy")))
    d["id"] = section
    n = len(d["um"])
    assert d["counts"].shape == (n, len(d["genes"])), "counts shape"
    assert len(d["tile_um"]) == d["tissue"] == len(d["tile_z"]), "incomplete tile coverage"
    for p in PREDICTORS:
        d["feat"][p] = np.asarray(d["feat"][p], np.float64)
        assert d["feat"][p].shape == (n, 512) and np.isfinite(d["feat"][p]).all(), f"{p} features"
    assert np.isfinite(d["um"]).all() and np.isfinite(d["tile_z"]).all()
    return d


# ---------------------------------------------------------------- geometry and selection (tiles only)
def split(tile_um):
    """Longer axis of the tile centres, median cut."""
    extent = tile_um.max(0) - tile_um.min(0)
    axis = 1 if extent[1] > extent[0] else 0
    return axis, float(np.median(tile_um[:, axis]))


def side_rows(um, axis, cut, half):
    """Rows of the evaluation side of direction `half`: 0 above the guard band, 1 below."""
    keep = um[:, axis] > cut + GAP / 2 if half == 0 else um[:, axis] < cut - GAP / 2
    return np.flatnonzero(keep)


def in_window(um, lo):
    return np.flatnonzero((um[:, 0] >= lo[0]) & (um[:, 0] < lo[0] + SIDE) & (um[:, 1] >= lo[1]) & (um[:, 1] < lo[1] + SIDE))


def candidates(section, tile_um, axis, cut, half):
    """Lattice of step 150 um, centred in the acquisition rectangle; order x major, then y."""
    lo = tile_um.min(0) - TILE / 2
    hi = tile_um.max(0) + TILE / 2
    if half == 0:
        hi[axis] = cut - GAP / 2
    else:
        lo[axis] = cut + GAP / 2
    step = SIDE / 2
    corners = []
    for a in range(2):
        room = hi[a] - lo[a]
        k = int(np.floor((room - SIDE) / step + 1e-9)) + 1 if room >= SIDE else 0
        start = lo[a] + (room - SIDE - (k - 1) * step) / 2
        corners.append(start + step * np.arange(k))
    found = []
    for x in corners[0]:
        for y in corners[1]:
            members = in_window(tile_um, (x, y))
            if len(members) >= 2 and min(1.0, len(members) * TILE ** 2 / SIDE ** 2) >= 0.5:
                found.append(((float(x), float(y)), members))
    total = len(found)
    if total > 100:
        rng = np.random.default_rng([zlib.crc32(section.encode()), half, int(SIDE)])
        found = [found[i] for i in sorted(rng.permutation(total)[:100])]
    return [f[0] for f in found], [f[1] for f in found], total


def overlaps(a, b):
    return abs(a[0] - b[0]) < SIDE - 1e-6 and abs(a[1] - b[1]) < SIDE - 1e-6


def pack_size(los, free):
    """Disjoint windows obtained corner by corner, sorted by y then x (the feasibility bound of selector.py)."""
    taken, left = 0, set(free)
    for j in sorted(range(len(los)), key=lambda i: (los[i][1], los[i][0])):
        if j in left:
            taken += 1
            left -= {i for i in left if overlaps(los[i], los[j])}
    return taken


def options(los, chosen):
    free = [j for j in range(len(los)) if not any(overlaps(los[j], los[c]) for c in chosen)]
    need = NWIN - len(chosen) - 1
    most = max(sum(overlaps(a, b) for b in los) for a in los)
    if need <= 0 or len(free) > need * most:
        return free
    return [j for j in free if pack_size(los, [i for i in free if not overlaps(los[i], los[j])]) >= need]


def greedy(los, value):
    """value(chosen, options) -> one number per option; largest wins, first on ties."""
    chosen = []
    for _ in range(NWIN):
        opts = options(los, chosen)
        if not opts:
            raise ValueError("no room for four windows")
        chosen.append(opts[int(np.argmax(value(chosen, opts)))])
    return chosen


def voptimal(tile_z, target, los, members):
    """gain(P) = tr[C (aI - (I/a + kappa Zp'Zp)^-1)], every candidate evaluated from scratch at every step."""
    zt = tile_z[target] - tile_z[target].mean(0)
    C = zt.T @ zt / len(target)
    a, kappa, p = 0.1 / np.trace(C), 2.5, tile_z.shape[1]
    margins = []

    def value(chosen, opts):
        out = []
        for j in opts:
            z = tile_z[np.concatenate([members[c] for c in chosen + [j]])]
            z = z - z.mean(0)
            S = np.linalg.inv(np.eye(p) / a + kappa * (z.T @ z))
            out.append(a * np.trace(C) - float(np.sum(C * S)))
        top = sorted(out)[::-1]
        if len(top) > 1:
            margins.append((top[0] - top[1]) / abs(top[0]))
        return out

    return greedy(los, value), margins


def place(d):
    um = d["tile_um"]
    axis, cut = split(um)
    crc = zlib.crc32(d["id"].encode())
    out = dict(axis=axis, cut_um=cut, directions=[])
    for half in (0, 1):
        los, members, found = candidates(d["id"], um, axis, cut, half)
        target = side_rows(um, axis, cut, half)
        if len(los) < 8 or pack_size(los, range(len(los))) < NWIN:
            raise SystemExit(f"half {half}: candidate pool cannot hold the design")
        chosen, margins = voptimal(d["tile_z"], target, los, members)
        designs = {"vopt": chosen}
        for draw in range(NRAND):
            rng = np.random.default_rng([crc, half, int(SIDE), draw])
            designs[f"random:{draw}"] = greedy(los, lambda ch, opts, rng=rng: rng.random(len(opts)))
        if d["nuclei"] is not None:
            count = [float(d["nuclei"][m].sum()) for m in members]
            designs["density"] = greedy(los, lambda ch, opts: [count[j] for j in opts])
        out["directions"].append(dict(half=half, found=found, pool=len(los), target_tiles=len(target),
                                      vopt_smallest_relative_margin=min(margins),
                                      windows={k: [list(los[j]) for j in v] for k, v in designs.items()}))
    return out


def design_number(name):
    return 0 if name == "vopt" else 21 if name == "density" else 1 + int(name.split(":")[1])


def equal_subsamples(section, half, designs, um):
    """designs: name -> lower corners. Returns (window rows per design, m, subsamples per design). No counts involved."""
    rows = {k: [in_window(um, lo) for lo in v] for k, v in designs.items()}
    m = min(sum(map(len, r)) for r in rows.values())
    crc = zlib.crc32(section.encode())
    subs = {}
    for name, windows in rows.items():
        union = np.sort(np.concatenate(windows))
        reps = []
        for rep in range(NREP):
            rng = np.random.default_rng([crc, half, int(SIDE), 77, design_number(name), rep])
            pick = union[rng.choice(len(union), size=m, replace=False)]
            reps.append([np.sort(w[np.isin(w, pick)]) for w in windows])
        subs[name] = reps
    return rows, m, subs


# ---------------------------------------------------------------- RNA
def lognorm(x, panel):
    return np.log1p(100.0 * x[:, panel] / np.maximum(x.sum(1, keepdims=True), 1))


def labels(counts, rows, panel):
    return lognorm(counts[rows].toarray().astype(np.float64), panel)


def scoring_halves(counts, rows, panel, seed):
    """Stream [seed, 1], binomial over the dense rows x all genes in row order; drawn in blocks, which keeps the stream."""
    rng = np.random.default_rng([seed, 1])
    B, C = np.empty((len(rows), len(panel))), np.empty((len(rows), len(panel)))
    for s in range(0, len(rows), 1000):
        x = counts[rows[s:s + 1000]].toarray().astype(np.int64)
        half = rng.binomial(x, 0.5)
        B[s:s + 1000] = lognorm(half, panel)
        C[s:s + 1000] = lognorm(x - half, panel)
    return B, C


# ---------------------------------------------------------------- fits
def standard(Z, Y, P, mask):
    """z, R = (Y - mean)/sd - (P - mean), and what is needed for held-out cells."""
    zm, ym, ys, pm = Z.mean(0), Y[:, mask].mean(0), np.maximum(Y[:, mask].std(0), 1e-6), P[:, mask].mean(0)
    R = (Y[:, mask] - ym) / ys - (P[:, mask] - pm)
    return Z - zm, R, (zm, ym, ys, pm)


def seen(Y):
    return np.flatnonzero((Y > 0).sum(0) >= max(3, 0.01 * len(Y)))


def fold_losses(Z, Y, P, train, test):
    """Held-out mean squared residual for every strength, or None if the fold is not usable.

    pred = B W S with W = (K + I/a)^-1; dual (K = zz', B = zv z', S = R) for n < p, primal (K = z'z, B = zv, S = z'R) otherwise."""
    if not len(train) or not len(test):
        return None
    mask = seen(Y[train])
    if not len(mask):
        return None
    z, R, (zm, ym, ys, pm) = standard(Z[train], Y[train], P[train], mask)
    size = float((z ** 2).sum()) / len(z)
    if not 0 < size < np.inf:
        return None
    zv = Z[test] - zm
    Rv = (Y[np.ix_(test, mask)] - ym) / ys - (P[np.ix_(test, mask)] - pm)
    if len(z) < z.shape[1]:
        K, B, S = z @ z.T, zv @ z.T, R
    else:
        K, B, S = z.T @ z, zv, z.T @ R
    SS, E, F = S @ S.T, (B.T @ Rv) @ S.T, B.T @ B
    base = float((Rv ** 2).sum())
    out = [base / Rv.size]
    for g in GRID[1:]:
        W = np.linalg.inv(K + np.eye(len(K)) * (size / g))
        out.append((base - 2 * float((W * E).sum()) + float(((W @ F @ W) * SS).sum())) / Rv.size)
    return np.array(out)


def weights(z, R, a):
    """D = (z'z + I/a)^-1 z'R, through the smaller of the two systems."""
    if len(z) < z.shape[1]:
        return z.T @ np.linalg.solve(z @ z.T + np.eye(len(z)) / a, R)
    return np.linalg.solve(z.T @ z + np.eye(z.shape[1]) / a, z.T @ R)


def fit_cv(Z, Y, P, folds):
    """Returns dict(status, g, center, D (p x genes), reason, folds_used). Z, Y, P: labelled cells; folds: row numbers per window."""
    p, G = Z.shape[1], Y.shape[1]
    fail = lambda why, used=0: dict(status="failed", g=0.0, center=np.zeros(p), D=np.zeros((p, G)), reason=why, folds_used=used)
    every = np.arange(len(Z))
    losses = [fold_losses(Z, Y, P, np.setdiff1d(every, v), v) for v in folds]
    valid = [x for x in losses if x is not None and np.isfinite(x).all()]
    if len(valid) < 2:
        return fail(f"{len(valid)} valid folds", len(valid))
    pick = int(np.argmin(np.mean(valid, axis=0)))
    mask = seen(Y)
    if not len(mask):
        return fail("no gene seen in training", len(valid))
    z, R, (zm, *_) = standard(Z, Y, P, mask)
    size = float((z ** 2).sum()) / len(z)
    if not 0 < size < np.inf:
        return fail("features do not vary", len(valid))
    D = np.zeros((p, G))
    if pick:
        D[:, mask] = weights(z, R, GRID[pick] / size)
    if not np.isfinite(D).all():
        return fail("nonfinite weights", len(valid))
    return dict(status="fitted" if pick else "zero", g=GRID[pick], center=zm, D=D, reason=None, folds_used=len(valid))


def fit_fixed(Z, Y, P, masked=False):
    """A2 / H22 (run_pilot.py:255): a = 2e-5, every gene of the nominal panel. masked=True: diagnostic with the training gene mask."""
    p, G = Z.shape[1], Y.shape[1]
    if not len(Z):
        return dict(status="failed", g=0.0, center=np.zeros(p), D=np.zeros((p, G)), reason="no training cells", folds_used=0)
    mask = seen(Y) if masked else np.arange(G)
    z, R, (zm, *_) = standard(Z, Y, P, mask)
    D = np.zeros((p, G))
    D[:, mask] = weights(z, R, FIXED_A)
    return dict(status="fitted", g=None, center=zm, D=D, reason=None, folds_used=0)


def fit_arm(arm, Z, Y, P, folds):
    if arm == "ridge":
        return fit_cv(Z, Y, P, folds)
    if arm == "local":
        return fit_cv(Z, Y, np.zeros_like(P), folds)
    return fit_fixed(Z, Y, P, masked=arm == "fixed_masked")


def predict(arm, fit, Zt, Pt):
    base = 0.0 if arm == "local" else Pt
    if fit["status"] != "fitted":
        return None if arm == "local" else Pt
    return base + (Zt - fit["center"]) @ fit["D"]


# ---------------------------------------------------------------- scores
def corr(x, y):
    x = x - x.mean(0)
    y = y - y.mean(0)
    scale = np.sqrt((x * x).sum(0)) * np.sqrt((y * y).sum(0))
    out = np.zeros(x.shape[1])
    ok = scale > 1e-9
    out[ok] = (x * y).sum(0)[ok] / scale[ok]
    return out


class Scorer:
    def __init__(self, B, C):
        self.B, self.C = B, C
        self.rel = corr(B, C)
        self.good = self.rel >= 0.10

    def __call__(self, pred):
        if pred is None:                                    # local, zero or failed
            return 0.0, 0.0
        r = (corr(pred, self.B) + corr(pred, self.C)) / 2
        corrected = float(np.mean(r[self.good] / np.sqrt(self.rel[self.good]))) if self.good.any() else None
        return float(r.mean()), corrected


def mean_or_none(values):
    return None if any(v is None for v in values) else float(np.mean(values))


# ---------------------------------------------------------------- run
class Predictor:
    def __init__(self, d, name):
        W, genes = head(name)
        at = {g: k for k, g in enumerate(genes)}
        self.panel = np.array([k for k, g in enumerate(d["genes"]) if g in at])
        self.W = W[:, [at[d["genes"][k]] for k in self.panel]].astype(np.float64)
        self.Z = d["feat"][name]

    def public(self, rows):
        return self.Z[rows] @ self.W


def train_and_predict(arm, pred, counts, windows, Zt, Pt):
    """One fit on the cells of four windows, and its prediction of the evaluation cells. Reads the counts of the window cells only."""
    rows = np.concatenate(windows)
    folds = np.split(np.arange(len(rows)), np.cumsum([len(w) for w in windows])[:-1])
    fit = fit_arm(arm, pred.Z[rows], labels(counts, rows, pred.panel), pred.public(rows), folds)
    return fit, predict(arm, fit, Zt, Pt)


def run(section, out, log=print):
    start = time.time()
    d = load(section)
    plan = place(d)
    log(f"placement done in {time.time() - start:.0f} s")
    axis, cut = plan["axis"], plan["cut_um"]
    result = dict(section=section, source=d["source"], cells=len(d["um"]), axis=axis, cut_um=cut,
                  selection=plan["directions"], directions=[], records=[], diagnostics=[])
    for name in PREDICTORS:
        pred = Predictor(d, name)
        for direction in plan["directions"]:
            half = direction["half"]
            seed = 20261224 + half
            target = side_rows(d["um"], axis, cut, half)
            rows, m, subs = equal_subsamples(section, half, direction["windows"], d["um"])
            B, C = scoring_halves(d["counts"], target, pred.panel, seed)
            score = Scorer(B, C)
            Zt, Pt = pred.Z[target], pred.public(target)
            result["directions"].append(dict(predictor=name, direction=half, panel=len(pred.panel), target_cells=len(target),
                                             genes=int(score.good.sum()), few_genes=bool(score.good.sum() < 15), m=int(m), m_below_20=bool(m < 20),
                                             designs=list(direction["windows"])))
            base = dict(predictor=name, direction=half)
            raw, corrected = score(Pt)
            result["records"].append(dict(base, arm="public", design="none", counts="all", windows=[], cells=[], status="ok", raw=raw, corrected=corrected))
            for design, corners in direction["windows"].items():
                head_ = dict(base, design=design, windows=corners)
                for arm in ARMS + ("fixed_masked",):
                    sink = result["diagnostics" if arm == "fixed_masked" else "records"]
                    fit, p = train_and_predict(arm, pred, d["counts"], rows[design], Zt, Pt)
                    raw, corrected = score(p)
                    sink.append(dict(head_, arm=arm, counts="all", cells=[len(w) for w in rows[design]], status=fit["status"],
                                     g=fit["g"], folds_used=fit["folds_used"], reason=fit["reason"], raw=raw, corrected=corrected))
                    if arm == "fixed_masked":
                        continue
                    reps = []
                    for windows in subs[design]:
                        fit, p = train_and_predict(arm, pred, d["counts"], windows, Zt, Pt)
                        reps.append((fit, windows, score(p)))
                    sink.append(dict(head_, arm=arm, counts="equal", cells=[[len(w) for w in ws] for _, ws, _ in reps],
                                     status=[f["status"] for f, _, _ in reps], g=[f["g"] for f, _, _ in reps],
                                     raw=mean_or_none([s[0] for *_, s in reps]), corrected=mean_or_none([s[1] for *_, s in reps]),
                                     raw_reps=[s[0] for *_, s in reps], corrected_reps=[s[1] for *_, s in reps]))
                log(f"{name} half {half} {design}: {time.time() - start:.0f} s")
    result["seconds"] = round(time.time() - start, 1)
    Path(out).write_text(json.dumps(result, allow_nan=False, indent=1))
    log(f"wrote {out} in {result['seconds']} s")
    return result


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    with threadpool_limits(4):
        run(sys.argv[1], sys.argv[2], log=lambda s: print(s, flush=True))
