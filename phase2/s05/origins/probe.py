"""Bounded probe for registered TMA5 crop origins. Reads cached heads only.

Uses cached 64 KiB H&E TIFF heads, the cached 256 KiB head of the H&E annotation
archive (geometry only, no label text), and cached coordinate-range heads. It never
opens expression tables, transcript rows, or the full raw TMA5 archive.
"""
import csv
import gzip
import json
import re
import struct
import zlib
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
LOCAL = ROOT / "local/phase2/s05"
HEADERS = LOCAL / "cache/gse250346_headers"
OUT = LOCAL / "origins"
PUBLIC_PX_UM = (0.2125, 0.5029)  # registered-crop and whole-slide scales from TMA5.md


def gunzip_prefix(data):
    """Return the decompressed prefix of a possibly truncated gzip stream."""
    return zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)


def gzip_head(path):
    return gunzip_prefix(Path(path).read_bytes())


def tiff_first_ifd(data):
    """Parse image dimensions and the description tag of the first little-endian IFD."""
    if data[:2] == b"II":
        e = "<"
    elif data[:2] == b"MM":
        e = ">"
    else:
        raise ValueError("Not a classic TIFF head")
    if struct.unpack(e + "H", data[2:4])[0] != 42:
        raise ValueError("Not a classic TIFF head")
    offset = struct.unpack(e + "I", data[4:8])[0]
    count = struct.unpack(e + "H", data[offset:offset + 2])[0]
    tags = {}
    for i in range(count):
        tag, typ, n = struct.unpack(e + "HHI", data[offset + 2 + 12 * i: offset + 10 + 12 * i])
        raw = data[offset + 10 + 12 * i: offset + 14 + 12 * i]
        val = struct.unpack(e + "I", raw)[0]
        if typ == 3 and n == 1:
            val = struct.unpack(e + "H", raw[:2])[0]
        if tag in (256, 257) and typ in (3, 4):
            tags[tag] = val
        if tag == 270 and typ == 2 and n <= 8000 and val + n <= len(data):
            tags[tag] = data[val:val + n].split(b"\0")[0].decode("latin1")
    desc = tags.get(270, "")
    mpp = re.findall(r"MPP\s*=\s*([0-9.]+)", desc)
    return {"width": tags.get(256), "height": tags.get(257), "mpp": mpp, "has_description": bool(desc)}


def tar_members(data):
    """Yield (name, size, offset, complete) for each tar entry visible in a prefix."""
    pos = 0
    while pos + 512 <= len(data):
        header = data[pos:pos + 512]
        if header == b"\0" * 512:
            break
        name = header[0:100].split(b"\0")[0].decode("utf8", "replace")
        size = int(header[124:136].split(b"\0")[0].strip() or b"0", 8)
        complete = pos + 512 + size <= len(data)
        yield name, size, pos + 512, complete
        pos += 512 + ((size + 511) // 512) * 512


def polygon_bbox(text):
    """Return the bounding box of all coordinate pairs in one GeoJSON text."""
    pairs = [(float(a), float(b)) for a, b in re.findall(r"\[(-?[0-9.]+),\s*(-?[0-9.]+)\]", text)]
    if not pairs:
        return None
    xs, ys = zip(*pairs)
    return [min(xs), min(ys), max(xs), max(ys)], len(pairs)


def load_samples():
    """Eligible samples: registered H&E present, diagnosis IPF or Control, and new to the cohort."""
    with (LOCAL / "tma5_release_map.csv").open(encoding="utf-8") as f:
        release = list(csv.DictReader(f))
    names = json.loads((HEADERS / "tma5_private_names.json").read_text(encoding="utf-8"))
    ord_of = {n["sample_col"]: n["ord"] for n in names if n["sample_col"]}
    eligible = []
    for row in release:
        if row["image"] and row["diagnosis"] in ("IPF", "Control"):
            eligible.append({"sample": row["sample"], "diagnosis": row["diagnosis"],
                             "accession": row["accession"], "ord": ord_of[row["sample"]]})
    return eligible


def main():
    samples = load_samples()
    assert len(samples) == 6, len(samples)
    he_archive = gzip_head(HEADERS / "HE_annotations.tar.gz.head256k")
    members = [m for m in tar_members(he_archive) if m[0].endswith(".geojson")]
    report = []
    for i, s in enumerate(samples, 1):
        head = tiff_first_ifd(gzip_head(HEADERS / f"ord{s['ord']}_tma5_he.head64k"))
        hits = [m for m in members if s["sample"] in m[0]]
        boxes = []
        for name, size, off, complete in hits:
            if not complete:
                continue
            text = he_archive[off:off + size].decode("utf8", "replace")
            boxes.append(polygon_bbox(text))
        tx = json.loads((HEADERS / f"ord{s['ord']}_tma5_tx_coord_head.json").read_text(encoding="utf-8"))
        report.append({
            "label": f"E{i}", "diagnosis": s["diagnosis"],
            "tiff_width": head["width"], "tiff_height": head["height"], "tiff_mpp": head["mpp"],
            "crop_um_at_0.2125": [round(head["width"] * PUBLIC_PX_UM[0]), round(head["height"] * PUBLIC_PX_UM[0])],
            "annotation_members": len(hits), "annotation_members_complete": len(boxes),
            "annotation_polygon_vertices": sum(b[1] for b in boxes if b),
            "annotation_bbox_px": [round(min(b[0][0] for b in boxes if b)), round(min(b[0][1] for b in boxes if b)),
                                   round(max(b[0][2] for b in boxes if b)), round(max(b[0][3] for b in boxes if b))]
            if any(boxes) else None,
            "tx_head_x_um": tx["head_x_range_um"], "tx_head_y_um": tx["head_y_range_um"],
        })
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "probe_summary.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print("Eligible samples:", len(samples), "diagnoses:", dict(Counter(s["diagnosis"] for s in samples)))
    print("Annotation members in head:", len(members), "complete:", sum(m[3] for m in members))
    for r in report:
        print(r)


if __name__ == "__main__":
    main()
