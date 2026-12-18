"""Stage 2a Step 0 retest: reproduce HEST's labels with HEST's own tiles, from the original scans.

Rules: docs/STAGE2A_RETEST.md. The squares, metric and thresholds are those of step0.py (locked, unchanged).
HEST ran cellvit-light: tiles of 1024 px every 960 px at about 0.25 um, with the resize factor rounded to
1/32. Tile k starts at (960 k - 32) * scale source pixels.

    python -m streams.vision.cellvit.retest fetch   SLIDE          original pixels of the needed blocks only
    python -m streams.vision.cellvit.retest tiles   SLIDE          -> local/stage2a/tiles2_SLIDE.npz
    python -m streams.vision.cellvit.retest compare SLIDE RUN_DIR  -> results/vision/cellvit_retest/<run>.json
"""
import collections
import hashlib
import json
import logging
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from streams.vision.cellvit import step0 as s0

LOCAL, RES = s0.LOCAL, s0.ROOT / "results" / "vision" / "cellvit_retest"
LIGHT = LOCAL / "src" / "cellvit_light" / "0.0.3" / "cellvit_light" / "cell_segmentation" / "inference" / "cell_detection.py"
B = "https://cf.10xgenomics.com/samples/spatial-exp/"
SCANS = {   # step = rounded 32 * 0.25 / HEST pixel size, confirmed on every stored outline vertex
    "TENX152": dict(url=B + "3.0.0/Visium_V2_Human_Colon_Cancer_P2/Visium_V2_Human_Colon_Cancer_P2_tissue_image.btf",
                    bytes=11249471785, w=76190, h=49099, step=29),
    "TENX29": dict(url=B + "1.2.0/Parent_Visium_Human_ColorectalCancer/Parent_Visium_Human_ColorectalCancer_image.tif",
                   bytes=533412808, w=13332, h=13332, step=11)}
IMAGE_TOLERANCE = 6.0     # mean grey-level difference from the stored patches; more means the wrong scan


def needed_tiles(slide):
    """HEST tiles (col, row) touching the scored part of the same squares, plus the matching radius."""
    z = np.load(LOCAL / f"tiles_{slide}.npz"); sc = float(z["scale"]); g = SCANS[slide]["step"] / 32
    lo, hi = (s0.MARGIN - 12) * sc, (s0.SIZE - s0.MARGIN + 12) * sc
    def idx(p):
        return [k for k in range(int(p // (960 * g)) - 2, int((p + hi) // (960 * g)) + 3)
                if (960 * k - 32) * g < p + hi and (960 * k + 992) * g > p + lo]
    return sorted({(c, r) for x, y in z["origin"] * sc for c in idx(x) for r in idx(y)})


def source_box(slide, c, r):
    k = SCANS[slide]["step"]
    return (30 * k * c - k, 30 * k * r - k, 32 * k)      # x, y, size in source pixels


def tiff_index(read):
    """Offsets of the first image of an uncompressed classic or big TIFF. read(start, length) -> bytes."""
    import struct
    h = read(0, 16); e = "<" if h[:2] == b"II" else ">"; big = struct.unpack(e + "H", h[2:4])[0] == 43
    o = struct.unpack(e + "Q", h[8:16])[0] if big else struct.unpack(e + "I", h[4:8])[0]
    n = struct.unpack(e + ("Q" if big else "H"), read(o, 8 if big else 2))[0]; L, H = (20, 12) if big else (12, 8)
    b = read(o + (8 if big else 2), n * L); d = {}
    for k in range(n):
        t, ty, c = struct.unpack(e + ("HHQ" if big else "HHI"), b[k * L:k * L + H]); f = {3: "H", 4: "I", 16: "Q"}.get(ty)
        if f is None:
            continue
        raw = b[k * L + H:k * L + L]; size = struct.calcsize(f) * c
        if size > len(raw):
            raw = read(struct.unpack(e + ("Q" if big else "I"), raw)[0], size)
        d[t] = np.frombuffer(raw[:size], e + f.replace("H", "u2").replace("I", "u4").replace("Q", "u8")).astype(np.int64)
    if d.get(259, [1])[0] != 1 or d[277][0] != 3 or d.get(284, [1])[0] != 1:
        raise RuntimeError("expected uncompressed RGB")
    if 324 in d:
        return int(d[256][0]), int(d[257][0]), int(d[322][0]), int(d[323][0]), d[324]
    if d.get(278, [1])[0] != 1:
        raise RuntimeError("expected one row per strip")
    return int(d[256][0]), int(d[257][0]), int(d[256][0]), 1, d[273]


def plan_ranges(slide, index):
    """Byte ranges covering the needed tiles, merged when the gap is small."""
    w, h, tw, th, off = index; want = {}
    for c, r in needed_tiles(slide):
        x, y, n = source_box(slide, c, r)
        if x < 0 or y < 0 or x + n > w or y + n > h:
            raise RuntimeError("tile leaves the scan; padding is not implemented")
        if th > 1:
            for j in range(y // th, (y + n - 1) // th + 1):
                for i in range(x // tw, (x + n - 1) // tw + 1):
                    a = int(off[j * -(-w // tw) + i]); want[a] = max(want.get(a, 0), tw * th * 3)
        else:
            for j in range(y, y + n):
                a = int(off[j]) + 3 * x; want[a] = max(want.get(a, 0), 3 * n)
    out = []
    for a in sorted(want):
        e = a + want[a]
        if out and a - out[-1][1] <= 65536:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([a, e])
    return out


def http_reader(slide):
    import urllib.request
    s = SCANS[slide]
    def read(a, n):
        q = urllib.request.Request(s["url"], headers={"Range": f"bytes={a}-{a + n - 1}", "User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(q, timeout=120) as f:
            if f.status != 206 or int(f.headers["Content-Range"].split("/")[1]) != s["bytes"]:
                raise RuntimeError("server did not return the expected part")
            b = f.read()
        if len(b) != n:
            raise RuntimeError("short read")
        return b
    return read


def fetch(slide, workers=8):
    """Sparse local copy: only the needed byte ranges, with their hashes."""
    from concurrent.futures import ThreadPoolExecutor
    read = http_reader(slide); index = tiff_index(read); R = plan_ranges(slide, index); d = LOCAL / "scan" / slide
    if index[:2] != (SCANS[slide]["w"], SCANS[slide]["h"]):
        raise RuntimeError("scan size differs from HEST")
    d.mkdir(parents=True, exist_ok=True)
    def one(r):
        f = d / f"{r[0]}.bin"
        if not (f.is_file() and f.stat().st_size == r[1] - r[0]):
            b = read(r[0], r[1] - r[0]); t = f.with_suffix(".tmp"); t.write_bytes(b); t.replace(f)
        return [r[0], r[1], hashlib.sha256(f.read_bytes()).hexdigest()]
    with ThreadPoolExecutor(workers) as ex:
        got = list(ex.map(one, R))
    (d / "index.json").write_text(json.dumps({"url": SCANS[slide]["url"], "w": index[0], "h": index[1], "tw": index[2], "th": index[3],
                                              "offsets": index[4].tolist(), "ranges": got}))
    print(slide, "ranges", len(got), "MB", round(sum(b - a for a, b, _ in got) / 1e6))


class Scan:
    def __init__(self, slide):
        self.d = LOCAL / "scan" / slide; m = json.loads((self.d / "index.json").read_text()); self.m = m
        self.off = m["offsets"]; self.starts = np.array([a for a, _, _ in m["ranges"]])

    def get(self, a, n):
        s = int(self.starts[np.searchsorted(self.starts, a, "right") - 1])
        with open(self.d / f"{s}.bin", "rb") as f:
            f.seek(a - s); b = f.read(n)
        if len(b) != n:
            raise RuntimeError("missing pixels")
        return b

    def box(self, x, y, n):
        m = self.m; tw, th = m["tw"], m["th"]; a = np.empty((n, n, 3), np.uint8)
        if th == 1:
            for j in range(n):
                a[j] = np.frombuffer(self.get(self.off[y + j] + 3 * x, 3 * n), np.uint8).reshape(n, 3)
            return a
        for j in range(y // th, (y + n - 1) // th + 1):
            for i in range(x // tw, (x + n - 1) // tw + 1):
                t = np.frombuffer(self.get(self.off[j * -(-m["w"] // tw) + i], tw * th * 3), np.uint8).reshape(th, tw, 3)
                X, Y = i * tw, j * th; l, r, u, v = max(x, X), min(x + n, X + tw), max(y, Y), min(y + n, Y + th)
                a[u - y:v - y, l - x:r - x] = t[u - Y:v - Y, l - X:r - X]
        return a


def resize(tile):
    """HEST: Lanczos to 1024 px."""
    from PIL import Image
    return np.asarray(Image.fromarray(tile).resize((1024, 1024), Image.LANCZOS))


def make_tiles(slide):
    from PIL import Image
    S, T = Scan(slide), needed_tiles(slide); ims = [S.box(*source_box(slide, c, r)) for c, r in T]
    z = np.load(LOCAL / f"tiles_{slide}.npz"); sc = float(z["scale"]); diff = []      # right scan, right place?
    for (c, r), im in zip(T, ims):
        x, y, n = source_box(slide, c, r)
        for q, (ox, oy) in zip(z["images"], z["origin"]):
            l, t = max(x / sc, ox), max(y / sc, oy); R, b = min((x + n) / sc, ox + 960), min((y + n) / sc, oy + 960)
            if R - l > 200 and b - t > 200:
                w = int(min(R - l, b - t)) - 4; l, t = np.ceil(l) + 1, np.ceil(t) + 1
                box = tuple(float(v) for v in (l * sc - x, t * sc - y, (l + w) * sc - x, (t + w) * sc - y))
                a = np.asarray(Image.fromarray(im).resize((w, w), Image.BICUBIC, box=box)).astype(int)
                i, j = int(t - oy), int(l - ox); diff.append(abs(a - q[i:i + w, j:j + w]).mean()); break
    print(slide, "tiles", len(T), "difference from stored patches: median", round(float(np.median(diff)), 2), "max", round(max(diff), 2))
    if np.median(diff) > IMAGE_TOLERANCE:
        raise SystemExit("STOP: original scan does not match the stored patches")
    np.savez_compressed(LOCAL / f"tiles2_{slide}.npz", images=np.stack([resize(a) for a in ims]), names=np.array([f"{slide}_c{c}_r{r}" for c, r in T]))


def tile_cells(path):
    """Authors' watershed at the 40x setting, then HEST's per-tile record."""
    import scipy.ndimage as nd
    for old in ("measurements", "morphology"):
        sys.modules.setdefault(f"scipy.ndimage.{old}", nd); setattr(nd, old, nd)
    sys.path.insert(0, str(s0.CODE))
    from cell_segmentation.utils.post_proc_cellvit import DetectionCellPostProcessor
    z = np.load(path); c, r = (int(v[1:]) for v in Path(path).stem.split("_")[-2:])
    m = np.concatenate([z["type"][..., None], z["binary"][..., None], z["hv"].transpose(1, 2, 0)], -1).astype("f4")
    _, d = DetectionCellPostProcessor(nr_types=6, magnification=40).post_process_cell_segmentation(m)
    H = light(); off = np.array([960 * r - 32, 960 * c - 32]); out = []
    for v in d.values():
        if v["type"] == 0:
            continue
        e = {"bbox": (v["bbox"] + off).tolist(), "centroid": (v["centroid"] + off[::-1]).tolist(), "contour": (v["contour"] + off[::-1]).tolist(),
             "type_prob": v["type_prob"], "type": v["type"], "patch_coordinates": [r, c], "offset_global": off.tolist(),
             "cell_status": H["get_cell_position_marging"](v["bbox"], 1024, 64), "edge_position": False}
        if np.max(v["bbox"]) == 1024 or np.min(v["bbox"]) == 0:
            pos = H["get_cell_position"](v["bbox"], 1024)
            e.update(edge_position=True, edge_information={"position": pos, "edge_patches": H["get_edge_patch"](pos, r, c)})
        out.append(e)
    return out


def light():
    """HEST's own cell-cleaning class and helpers, taken verbatim from cellvit-light 0.0.3."""
    import pandas as pd
    from shapely import strtree
    from shapely.geometry import MultiPolygon, Polygon
    src = LIGHT.read_text(encoding="utf-8"); a = src.index("class CellPostProcessor"); b = src.index("class InferenceWSIParser")
    pd.DataFrame.parallel_apply = pd.DataFrame.apply       # same result, one process
    ns = dict(np=np, pd=pd, logging=logging, deque=collections.deque, Polygon=Polygon, MultiPolygon=MultiPolygon, strtree=strtree,
              List=list, Tuple=tuple, Union=None, Path=Path)
    exec("from __future__ import annotations\n" + src[a:b], ns)
    return ns


def nuclei(slide, run, workers=6):
    """Cleaned nuclei of all tiles: centroids in 0.5 um whole-slide pixels, and classes."""
    files = [Path(run) / f"{slide}_c{c}_r{r}.npz" for c, r in needed_tiles(slide)]
    with ProcessPoolExecutor(workers) as ex:
        cells = [e for t in ex.map(tile_cells, files) for e in t]
    df = light()["CellPostProcessor"](cells, logging.getLogger("hest")).post_process_cells()
    sc = float(np.load(LOCAL / f"tiles_{slide}.npz")["scale"])
    return np.array(df["centroid"].tolist()) * SCANS[slide]["step"] / 32 / sc, np.array([s0.TYPES[t] for t in df["type"]], dtype=object)


def score(slide, run):
    z = np.load(LOCAL / f"tiles_{slide}.npz"); P, H = nuclei(slide, run), s0.hest_nuclei(slide)
    def cut(c, k):
        out = []
        for o in z["origin"]:
            q = c - o; w = ((q >= -12) & (q < s0.SIZE + 12)).all(1); out.append((q[w], k[w]))
        return out
    return s0.agreement(cut(*P), cut(*H))


def compare(slide, run):
    run = Path(run); out = {"slide": slide, "run": [json.loads(p.read_text()) for p in sorted(run.glob("run_*.json"))], **score(slide, run)}
    if len({r["checkpoint_sha256"] for r in out["run"]}) != 1:
        raise RuntimeError("mixed checkpoints")
    out["gate"] = {g: bool(out[g] >= v) for g, v in s0.GATE.items()}; out["pass"] = all(out["gate"].values())
    RES.mkdir(parents=True, exist_ok=True); (RES / f"{run.name}.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(run.name, {g: round(out[g], 3) for g in ("precision", "recall", "f1", "class_agreement", "kappa")}, "PASS" if out["pass"] else "FAIL")


if __name__ == "__main__":
    {"fetch": fetch, "tiles": make_tiles, "compare": compare}[sys.argv[1]](*sys.argv[2:])
