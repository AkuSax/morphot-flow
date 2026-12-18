"""Stage 2a Step 0: do we reproduce the stored HEST CellViT labels? Protocol: docs/STAGE2A_PROTOCOL.md.

    python -m streams.vision.cellvit.step0 tiles   SLIDE N       -> local/stage2a/tiles_SLIDE.npz
    python -m streams.vision.cellvit.step0 compare SLIDE RUN_DIR -> results/vision/cellvit_step0/<run>.json
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
LOCAL = ROOT / "local" / "stage2a"
RES = ROOT / "results" / "vision" / "cellvit_step0"
CODE = LOCAL / "src" / "CellViT"
SIZE, MARGIN, SEED, PX = 960, 32, 48317, 0.5
MATCH_UM = 6.0
GATE = {"f1": 0.85, "class_agreement": 0.90}
TYPES = {1: "Neoplastic", 2: "Inflammatory", 3: "Connective", 4: "Dead", 5: "Epithelial"}


def open_patches(slide):
    import h5py
    from tools.project import path_for
    return h5py.File(path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches" / f"{slide}.h5", "r")


def make_tiles(slide, n):
    """n random fully covered 480 um squares. Origins are in 0.5 um pixels of the whole slide."""
    with open_patches(slide) as f:
        img = f["img"]; scale = float(img.attrs["downsample"]); xy = np.rint(f["coords"][:] / scale).astype(int)
        o = xy.min(0); W, H = xy.max(0) - o + 224
        cov = np.zeros((H, W), bool)
        for x, y in xy - o:
            cov[y:y + 224, x:x + 224] = True
        S = np.pad(cov.astype(np.int64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
        best = []
        for oy in range(0, SIZE, 120):               # grid phase with the most complete squares
            for ox in range(0, SIZE, 120):
                g = [(x, y) for y in range(oy, H - SIZE + 1, SIZE) for x in range(ox, W - SIZE + 1, SIZE)
                     if S[y + SIZE, x + SIZE] - S[y, x + SIZE] - S[y + SIZE, x] + S[y, x] == SIZE ** 2]
                best = max(best, g, key=len)
        pick = np.random.default_rng(SEED).permutation(len(best))[:n]
        ims, names, org = [], [], []
        for k in sorted(pick):
            x0, y0 = best[k]; a = np.zeros((SIZE, SIZE, 3), np.uint8); seen = np.zeros((SIZE, SIZE), bool)
            for i in np.flatnonzero((abs(xy[:, 0] - o[0] - x0 - 368) < 592) & (abs(xy[:, 1] - o[1] - y0 - 368) < 592)):
                px, py = xy[i] - o - (x0, y0)
                l, r, t, b = max(px, 0), min(px + 224, SIZE), max(py, 0), min(py + 224, SIZE)
                a[t:b, l:r] = img[i][t - py:b - py, l - px:r - px]; seen[t:b, l:r] = True
            if not seen.all():
                raise RuntimeError("tile not fully covered")
            ims.append(a); names.append(f"{slide}_{k:03d}"); org.append((x0 + o[0], y0 + o[1]))
    np.savez_compressed(LOCAL / f"tiles_{slide}.npz", images=np.stack(ims), names=np.array(names),
                        origin=np.array(org), scale=scale, available=len(best))
    print(slide, "tiles", len(ims), "of", len(best), "complete squares")


def hest_nuclei(slide):
    """Centroids in 0.5 um whole-slide pixels, and class names."""
    import pyarrow.parquet as pq
    from tools.project import path_for
    p = next(path_for("MORPH_HEST").rglob(f"{slide}_cellvit_seg.parquet"))
    with open_patches(slide) as f:
        scale = float(f["img"].attrs["downsample"])
    c, k = [], []
    for b in pq.ParquetFile(p).iter_batches(30000, columns=["geometry", "class"]):
        for g in b.column(0).to_pylist():
            v = np.frombuffer(g, offset=13, dtype="<f8").reshape(-1, 2)
            x, y = v[:-1].T; x2, y2 = v[1:].T; cr = x * y2 - x2 * y; A = cr.sum() / 2
            c.append((((x + x2) * cr).sum() / (6 * A), ((y + y2) * cr).sum() / (6 * A)) if abs(A) > 1e-9 else v.mean(0))
        k += b.column(1).to_pylist()
    return np.array(c) / scale, np.array(k)


def postprocess(path, res):
    """Authors' watershed on one window. Returns centroids in window pixels and classes."""
    import scipy.ndimage as nd
    for old in ("measurements", "morphology"):       # names removed in recent scipy
        sys.modules.setdefault(f"scipy.ndimage.{old}", nd)
        if not hasattr(nd, old):
            setattr(nd, old, nd)
    sys.path.insert(0, str(CODE))
    from cell_segmentation.utils.post_proc_cellvit import DetectionCellPostProcessor
    z = np.load(path)
    m = np.concatenate([z["type"][..., None], z["binary"][..., None], z["hv"].transpose(1, 2, 0)], -1).astype("f4")
    _, d = DetectionCellPostProcessor(nr_types=6, magnification=40 if res == 0.25 else 20).post_process_cell_segmentation(m)
    d = [v for v in d.values() if v["type"] != 0]
    return np.array([v["centroid"] for v in d]).reshape(-1, 2), np.array([TYPES[v["type"]] for v in d], dtype=object)


def tile_nuclei(args):
    """Nuclei of one tile in tile pixels at 0.5 um. Each window owns the half nearest its own centre."""
    run, name, res = args
    if res == 0.5:
        c, k = postprocess(Path(run) / f"{name}_w0.npz", res)
        return c - 32, k
    C, K = [], []
    for i in (0, 1):
        for j in (0, 1):
            c, k = postprocess(Path(run) / f"{name}_w{i}{j}.npz", res)
            c = (c + (896 * j, 896 * i) + 0.5) / 2 - 0.5
            own = ((c[:, 0] >= 480) == bool(j)) & ((c[:, 1] >= 480) == bool(i))
            C.append(c[own]); K.append(k[own])
    return np.vstack(C), np.concatenate(K)


def match(a, b, r):
    """One-to-one nearest matching within r, closest pairs first."""
    from scipy.spatial import cKDTree
    if not len(a) or not len(b):
        return np.zeros((0, 2), int)
    m = cKDTree(a).sparse_distance_matrix(cKDTree(b), r, output_type="coo_matrix")
    ua, ub, out = set(), set(), []
    for k in np.argsort(m.data, kind="stable"):
        i, j = int(m.row[k]), int(m.col[k])
        if i not in ua and j not in ub:
            ua.add(i); ub.add(j); out.append((i, j))
    return np.array(out, int).reshape(-1, 2)


def agreement(pred, ref):
    """Lists over tiles of (centroids, classes) in tile pixels. Counts only nuclei away from tile edges."""
    inside = lambda c: ((c >= MARGIN) & (c < SIZE - MARGIN)).all(1)
    np_, nr, tp, tr, pairs, dist = 0, 0, 0, 0, [], []
    for (pc, pk), (rc, rk) in zip(pred, ref):
        m = match(pc, rc, MATCH_UM / PX); ip, ir = inside(pc), inside(rc)
        np_ += ip.sum(); nr += ir.sum(); tp += ip[m[:, 0]].sum(); tr += ir[m[:, 1]].sum()
        keep = m[ir[m[:, 1]]]
        pairs += list(zip(rk[keep[:, 1]], pk[keep[:, 0]])); dist += list(np.linalg.norm(pc[keep[:, 0]] - rc[keep[:, 1]], axis=1) * PX)
    prec, rec = tp / max(np_, 1), tr / max(nr, 1)
    names = list(TYPES.values()); conf = np.zeros((5, 5), int)
    for a, b in pairs:
        conf[names.index(a), names.index(b)] += 1
    n = conf.sum(); po = np.trace(conf) / max(n, 1); pe = (conf.sum(0) * conf.sum(1)).sum() / max(n, 1) ** 2
    return {"nuclei_ours": int(np_), "nuclei_hest": int(nr), "precision": float(prec), "recall": float(rec),
            "f1": float(2 * prec * rec / max(prec + rec, 1e-12)), "class_agreement": float(po),
            "kappa": float((po - pe) / max(1 - pe, 1e-12)), "median_distance_um": float(np.median(dist)) if dist else None,
            "classes": names, "confusion_rows_hest": conf.tolist()}


def compare(slide, run, workers=6):
    run = Path(run); info = json.loads((run / "run.json").read_text()); t = np.load(LOCAL / f"tiles_{slide}.npz")
    names = [str(s) for s in t["names"]][:info["tiles"]]
    with ProcessPoolExecutor(workers) as ex:
        pred = list(ex.map(tile_nuclei, [(str(run), n, info["res"]) for n in names]))
    c, k = hest_nuclei(slide); ref = []
    for x, y in t["origin"][:len(names)]:
        q = c - (x, y); w = ((q >= -12) & (q < SIZE + 12)).all(1); ref.append((q[w], k[w]))
    out = {"slide": slide, "run": info, **agreement(pred, ref)}
    out["per_tile_f1"] = [agreement([p], [r])["f1"] for p, r in zip(pred, ref)]
    out["gate"] = {g: bool(out[g] >= v) for g, v in GATE.items()}; out["pass"] = all(out["gate"].values())
    RES.mkdir(parents=True, exist_ok=True)
    (RES / f"{run.name}.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(run.name, {g: round(out[g], 3) for g in ("precision", "recall", "f1", "class_agreement", "kappa", "median_distance_um")}, "PASS" if out["pass"] else "FAIL")


if __name__ == "__main__":
    if sys.argv[1] == "tiles":
        make_tiles(sys.argv[2], int(sys.argv[3]))
    else:
        compare(sys.argv[2], sys.argv[3])
