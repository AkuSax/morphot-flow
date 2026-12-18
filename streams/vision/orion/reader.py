"""Partial reader for the Orion H&E whole-slide images: JPEG-tiled BigTIFF, 0.325 um per pixel.

Only the tiles overlapping a requested region are fetched, hashed and kept. Nothing else of the
12 GB of images is downloaded. Uncompressed TIFFs are handled too, so the same code serves the
10x scans used in Step 0.
"""
from __future__ import annotations

import hashlib
import io
import json
import struct
from pathlib import Path

import numpy as np

FMT = {1: "B", 2: "B", 3: "H", 4: "I", 7: "B", 16: "Q"}
NEEDED = {256: "w", 257: "h", 258: "bits", 259: "compr", 262: "photo", 273: "strips", 277: "spp",
          278: "rows_per_strip", 279: "strip_bytes", 284: "planar", 322: "tw", 323: "th",
          324: "tile_offsets", 325: "tile_bytes", 347: "jpeg_tables"}


class TiffError(RuntimeError):
    pass


def read_index(read):
    """Directory of the first image. read(start, length) -> bytes."""
    h = read(0, 16); e = "<" if h[:2] == b"II" else ">"
    big = struct.unpack(e + "H", h[2:4])[0] == 43
    if not big and struct.unpack(e + "H", h[2:4])[0] != 42:
        raise TiffError("not a TIFF")
    o = struct.unpack(e + "Q", h[8:16])[0] if big else struct.unpack(e + "I", h[4:8])[0]
    n = struct.unpack(e + ("Q" if big else "H"), read(o, 8 if big else 2))[0]
    L, H = (20, 12) if big else (12, 8)
    body = read(o + (8 if big else 2), n * L); raw = {}
    for k in range(n):
        tag, ty, c = struct.unpack(e + ("HHQ" if big else "HHI"), body[k * L:k * L + H])
        if tag not in NEEDED:
            continue
        f = FMT.get(ty)
        if f is None:
            continue
        size = struct.calcsize(f) * c; field = body[k * L + H:k * L + L]
        raw[NEEDED[tag]] = (f, c, read(struct.unpack(e + ("Q" if big else "I"), field)[0], size)
                            if size > (8 if big else 4) else field[:size])
    def one(key, default=None):
        if key not in raw:
            return default
        f, _, b = raw[key]; return int(struct.unpack(e + f, b[:struct.calcsize(f)])[0])
    def arr(key):
        f, _, b = raw[key]
        return np.frombuffer(b, e + {"H": "u2", "I": "u4", "Q": "u8"}[f]).astype(np.int64)
    ix = {"endian": e, "w": one("w"), "h": one("h"), "compr": one("compr", 1), "photo": one("photo", 2),
          "spp": one("spp", 1), "planar": one("planar", 1),
          "jpeg_tables": bytes(raw["jpeg_tables"][2]) if "jpeg_tables" in raw else b""}
    if ix["spp"] != 3 or ix["planar"] != 1:
        raise TiffError("expected interleaved RGB")
    if ix["compr"] not in (1, 7):
        raise TiffError(f"unsupported compression {ix['compr']}")
    if "tile_offsets" in raw:
        ix.update(tw=one("tw"), th=one("th"), offsets=arr("tile_offsets"), counts=arr("tile_bytes"))
    else:
        if one("rows_per_strip", 1) != 1:
            raise TiffError("expected one row per strip")
        ix.update(tw=ix["w"], th=1, offsets=arr("strips"),
                  counts=arr("strip_bytes") if "strip_bytes" in raw else None)
    ix["across"] = -(-ix["w"] // ix["tw"])
    return ix


def blocks_for(ix, boxes):
    """Indices of the tiles or rows covering each box (x, y, size)."""
    out = set()
    for x, y, n in boxes:
        if x < 0 or y < 0 or x + n > ix["w"] or y + n > ix["h"]:
            raise TiffError("box leaves the image")
        for j in range(y // ix["th"], (y + n - 1) // ix["th"] + 1):
            for i in range(x // ix["tw"], (x + n - 1) // ix["tw"] + 1):
                out.add(j * ix["across"] + i)
    return sorted(out)


def plan_ranges(ix, blocks, gap=65536):
    """Byte ranges for those blocks, merged across small gaps."""
    out = []
    for b in blocks:
        a = int(ix["offsets"][b])
        n = int(ix["counts"][b]) if ix["counts"] is not None else ix["tw"] * ix["th"] * 3
        if out and a - out[-1][1] <= gap:
            out[-1][1] = max(out[-1][1], a + n)
        else:
            out.append([a, a + n])
    return out


def http_reader(url, expect_bytes=None):
    import urllib.request
    def read(a, n):
        q = urllib.request.Request(url, headers={"Range": f"bytes={a}-{a + n - 1}", "User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(q, timeout=180) as f:
            if f.status != 206:
                raise TiffError("server ignored the range request")
            if expect_bytes is not None and int(f.headers["Content-Range"].split("/")[1]) != expect_bytes:
                raise TiffError("file size differs from the one recorded")
            b = f.read()
        if len(b) != n:
            raise TiffError("short read")
        return b
    return read


def fetch(url, boxes, out_dir, expect_bytes=None, workers=8):
    """Download only the blocks covering boxes; record every range with its hash."""
    from concurrent.futures import ThreadPoolExecutor
    read = http_reader(url, expect_bytes); ix = read_index(read)
    ranges = plan_ranges(ix, blocks_for(ix, boxes)); d = Path(out_dir); d.mkdir(parents=True, exist_ok=True)
    def one(r):
        f = d / f"{r[0]}.bin"
        if not (f.is_file() and f.stat().st_size == r[1] - r[0]):
            tmp = f.with_suffix(".tmp"); tmp.write_bytes(read(r[0], r[1] - r[0])); tmp.replace(f)
        return [r[0], r[1], hashlib.sha256(f.read_bytes()).hexdigest()]
    with ThreadPoolExecutor(workers) as ex:
        got = list(ex.map(one, ranges))
    meta = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in ix.items()
            if k not in ("jpeg_tables", "endian")}
    meta.update(url=url, ranges=got, jpeg_tables=ix["jpeg_tables"].hex())
    (d / "index.json").write_text(json.dumps(meta))
    return sum(b - a for a, b, _ in got)


class Local:
    """Reads regions from the fetched blocks only."""

    def __init__(self, folder):
        self.d = Path(folder); m = json.loads((self.d / "index.json").read_text()); self.m = m
        self.starts = np.array([a for a, _, _ in m["ranges"]])
        self.offsets = np.asarray(m["offsets"]); self.counts = m["counts"] and np.asarray(m["counts"])
        self.tables = bytes.fromhex(m["jpeg_tables"])

    def _bytes(self, a, n):
        k = int(np.searchsorted(self.starts, a, "right") - 1)
        if k < 0:
            raise TiffError("block was not fetched")
        s = int(self.starts[k])
        with open(self.d / f"{s}.bin", "rb") as f:
            f.seek(a - s); b = f.read(n)
        if len(b) != n:
            raise TiffError("block was not fetched")
        return b

    def block(self, i):
        m = self.m; a = int(self.offsets[i])
        n = int(self.counts[i]) if self.counts is not None else m["tw"] * m["th"] * 3
        b = self._bytes(a, n)
        if m["compr"] == 1:
            return np.frombuffer(b, np.uint8).reshape(m["th"], m["tw"], 3)
        from PIL import Image
        if self.tables:
            b = self.tables[:-2] + b[2:]
        im = Image.open(io.BytesIO(b))
        im.draft(None, None)
        return np.asarray(im.convert("RGB"))

    def region(self, x, y, n):
        m = self.m; out = np.empty((n, n, 3), np.uint8); tw, th = m["tw"], m["th"]
        for j in range(y // th, (y + n - 1) // th + 1):
            for i in range(x // tw, (x + n - 1) // tw + 1):
                t = self.block(j * m["across"] + i); X, Y = i * tw, j * th
                l, r = max(x, X), min(x + n, X + t.shape[1]); u, v = max(y, Y), min(y + n, Y + t.shape[0])
                out[u - y:v - y, l - x:r - x] = t[u - Y:v - Y, l - X:r - X]
        return out
