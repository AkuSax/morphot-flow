"""Resolve S-BSST1410 Visium gene coverage and image alignment for 25 records (s05).

Reads only:
  * cached ZIP directory tails (images and Space Ranger) and cached JPEG headers;
  * cached image-alignment JSON files (oligo spot coordinates only);
  * public EBI ZIP member byte ranges: tissue positions, scale factors, the
    hi-res PNG header, and each filtered H5 member, of which only the
    features/id and features/name datasets are read.
No matrix dataset is read. Public outputs use ordinal indices (00-24) only;
sample keys stay in local/ (git-ignored).

Run from the repository root with the project venv (Python 3.12, h5py 3.16):
    local\\stage2a\\venv\\Scripts\\python.exe -B -W error phase2\\s05\\sweden\\resolve_sbsst1410.py
"""
import csv
import gzip
import hashlib
import http.client
import io
import json
import struct
import zlib
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
LOCAL = ROOT / "local/phase2/s05/sweden"
PRIV = LOCAL / "private"
DONOR = ROOT / "local/phase2/donor-review"
ALIGN = ROOT / "local/phase2/s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip"
PANEL = ROOT / "local/phase2/reconstruction-s01/panel_T8_sorted.json"
REF = ROOT / "local/phase2/reference-s01/GSE136831_AllCells.GeneIDs.txt.gz"
SUMMARY = Path(__file__).resolve().parent / "summary.json"

HOST = "https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/410/S-BSST1410/Files/"
IMAGES = ("hs_he_fullrers_images.zip", 757472562)
SPATIAL = ("hs_visium_spaceranger_output.zip", 1093092912)
TAIL = 131072
SPOTS = 4992

# Thresholds fixed before the run.
PX_TOL = 2.0        # max affine residual, image pixels
SCALE_TOL = 0.02    # relative tolerance for scale-factor consistency
GENE_TARGET = 336   # primary panel genes shared with the atlas reference


def get(name, total, start, end, attempts=4):
    """Fetch an inclusive byte range, retrying transient network errors."""
    import time
    for attempt in range(attempts):
        try:
            req = Request(HOST + name, headers={"Range": f"bytes={start}-{end}"})
            with urlopen(req, timeout=300) as r:
                if r.status != 206:
                    raise ValueError("Server ignored the Range header")
                if not r.headers["Content-Range"].endswith(f"/{total}"):
                    raise ValueError("Unexpected archive size")
                data = r.read()
            if len(data) != end - start + 1:
                raise ValueError("Short range read")
            return data
        except (TimeoutError, OSError, http.client.HTTPException):
            if attempt == attempts - 1:
                raise
            time.sleep(5 * (attempt + 1))


def read_member(name, total, info, tail):
    """Return the uncompressed bytes of one ZIP member by byte range."""
    base = info.header_offset + total - len(tail)
    head = get(name, total, base, base + 29)
    if head[:4] != b"PK\x03\x04":
        raise ValueError("Local header signature missing")
    n, m = struct.unpack_from("<HH", head, 26)
    if get(name, total, base + 30, base + 29 + n).decode() != info.filename:
        raise ValueError("ZIP member name changed")
    start = base + 30 + n + m
    raw = get(name, total, start, start + info.compress_size - 1) if info.compress_size else b""
    data = zlib.decompressobj(-15).decompress(raw) if info.compress_type == 8 else raw
    if len(data) != info.file_size:
        raise ValueError("Member size mismatch")
    return data


def png_dims(name, total, info, tail):
    base = info.header_offset + total - len(tail)
    start = base + 30
    head = get(name, total, base, base + 29)
    n, m = struct.unpack_from("<HH", head, 26)
    start = base + 30 + n + m
    end = min(start + 65535, start + info.compress_size - 1)
    chunk = get(name, total, start, end)
    data = zlib.decompressobj(-15).decompress(chunk, 64)
    if data[:8] != b"\x89PNG\r\n\x1a\n" or data[12:16] != b"IHDR":
        raise ValueError("Not a PNG")
    width, height = struct.unpack_from(">II", data, 16)
    return width, height


def jpeg_dims(data):
    if data[:2] != b"\xff\xd8":
        raise ValueError("Missing JPEG signature")
    pos = 2
    while pos + 9 < len(data) and data[pos] == 255:
        marker = data[pos + 1]
        length = int.from_bytes(data[pos + 2:pos + 4], "big")
        if length < 2 or marker == 218:
            break
        if marker in (192, 193, 194):
            height, width = struct.unpack_from(">HH", data, pos + 5)
            return width, height
        pos += 2 + length
    raise ValueError("No JPEG frame dimensions")


def primary_genes():
    """Symbols on the primary panel that the atlas reference also covers, with Ensembl IDs."""
    panel = set(json.loads(PANEL.read_text(encoding="utf-8")))
    rows = list(csv.reader(gzip.decompress(REF.read_bytes()).decode().splitlines(), delimiter="\t"))
    if rows[0][0] == "Ensembl_GeneID":
        rows.pop(0)
    pairs = [(r[0], r[1]) for r in rows]
    shared = panel & {sym for _, sym in pairs}
    if len(shared) != GENE_TARGET:
        raise ValueError("Primary panel overlap changed")
    ids = {ens.split(".")[0] for ens, sym in pairs if sym in shared}
    return shared, ids


def strip(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def gene_check(h5_bytes, shared, ids):
    with h5py.File(io.BytesIO(h5_bytes), "r") as f:
        names = [strip(x) for x in f["matrix/features/name"][:]]
        feature_ids = [strip(x) for x in f["matrix/features/id"][:]]
    if len(names) != len(feature_ids):
        raise ValueError("features/name and features/id differ in length")
    id_set = {x.split(".")[0] for x in feature_ids}
    name_set = set(names)
    return dict(
        features=len(names),
        symbol_hits=len(shared & name_set),
        id_hits=len(ids & id_set),
        missing_symbols=sorted(shared - name_set),
        feature_list_hash=hashlib.sha256("\n".join(feature_ids).encode()).hexdigest()[:16],
    )


def alignment_check(oligo, rows, scale_factors, jpeg_wh, hires_wh, transform):
    pos = {(int(r[2]), int(r[3])): r for r in rows}
    spots = {(s["row"], s["col"]): s for s in oligo}
    matched = [k for k in spots if k in pos]
    if len(spots) != len(oligo) or set(spots) != set(pos):
        raise ValueError("Spot grid does not match positions")
    tissue_agree = sum(bool(spots[k].get("tissue")) == (pos[k][1] == "1") for k in matched)
    A = np.array([[int(pos[k][5]), int(pos[k][4]), 1.0] for k in matched])
    tx = np.array([spots[k]["imageX"] for k in matched])
    ty = np.array([spots[k]["imageY"] for k in matched])
    cx, *_ = np.linalg.lstsq(A, tx, rcond=None)
    cy, *_ = np.linalg.lstsq(A, ty, rcond=None)
    resid = np.maximum(np.abs(A @ cx - tx), np.abs(A @ cy - ty))
    M = np.array([cx[:2], cy[:2]])
    scale_fit = float(np.sqrt(abs(np.linalg.det(M))))
    dia = float(np.median([s["dia"] for s in oligo]))
    dia_rel = abs(dia / scale_factors["spot_diameter_fullres"] - scale_fit) / scale_fit
    T = np.array(transform, dtype=float)
    xy1 = np.array([[s["x"], s["y"], 1.0] for s in oligo])
    internal = np.maximum(np.abs(xy1 @ T[:2, :].T[:, 0] - [s["imageX"] for s in oligo]),
                          np.abs(xy1 @ T[:2, :].T[:, 1] - [s["imageY"] for s in oligo]))
    w, h = jpeg_wh
    outside = sum(not (0 <= s["imageX"] < w and 0 <= s["imageY"] < h) for s in oligo)
    hires_rel = abs(hires_wh[0] / w - scale_factors["tissue_hires_scalef"]) / scale_factors["tissue_hires_scalef"]
    return dict(
        spots=len(oligo),
        matched=len(matched),
        tissue_agree=int(tissue_agree),
        max_residual_px=round(float(resid.max()), 4),
        scale_fit=round(scale_fit, 6),
        scale_from_dia_rel_err=round(float(dia_rel), 6),
        json_transform_max_px=round(float(internal.max()), 4),
        hires_scale_rel_err=round(float(hires_rel), 6),
        imagexy_outside_jpeg=int(outside),
    )


def main():
    LOCAL.mkdir(parents=True, exist_ok=True)
    PRIV.mkdir(parents=True, exist_ok=True)
    img_tail = (DONOR / "hs_he_fullrers_images.zip.tail").read_bytes()
    sp_tail = (DONOR / "hs_visium_spaceranger_output.zip.tail").read_bytes()
    with ZipFile(io.BytesIO(img_tail)) as z:
        img_members = [i for i in z.infolist() if i.filename.endswith(".jpg") and not i.filename.startswith("__MACOSX/")]
    with ZipFile(io.BytesIO(sp_tail)) as z:
        grouped = {}
        for info in z.infolist():
            if info.filename.startswith("__MACOSX/") or info.filename.endswith("/"):
                continue
            key, _, rest = info.filename.partition("/")
            grouped.setdefault(key, {})[rest] = info
    keys = sorted(grouped)
    if len(keys) != 25 or {Path(i.filename).stem for i in img_members} != set(keys):
        raise ValueError("Image and spatial records do not match")
    ord_key = {f"{i:02}": k for i, k in enumerate(keys)}
    (PRIV / "ord_key.json").write_text(json.dumps(ord_key, indent=1), encoding="utf-8")

    key_to_img = {Path(i.filename).stem: n for n, i in enumerate(img_members)}
    shared, ids = primary_genes()
    results = {}
    with ZipFile(ALIGN) as az:
        records_dir = LOCAL / "records"
        records_dir.mkdir(exist_ok=True)
        for i, key in enumerate(keys):
            cached = records_dir / f"{i:02}.json"
            if cached.exists():
                results[f"{i:02}"] = json.loads(cached.read_text(encoding="utf-8"))
                print(f"record {i:02} cached", flush=True)
                continue
            members = grouped[key]
            need = ["spatial/tissue_positions_list.csv", "spatial/scalefactors_json.json",
                    "spatial/tissue_hires_image.png", "filtered_feature_bc_matrix.h5"]
            if set(need) - set(members):
                raise ValueError("Record is missing a required member")
            pos_text = read_member(SPATIAL[0], SPATIAL[1], members[need[0]], sp_tail).decode("utf-8-sig")
            rows = list(csv.reader(io.StringIO(pos_text)))
            if rows and rows[0][0] == "barcode":
                rows = rows[1:]
            scale_factors = json.loads(read_member(SPATIAL[0], SPATIAL[1], members[need[1]], sp_tail))
            hires = png_dims(SPATIAL[0], SPATIAL[1], members[need[2]], sp_tail)
            h5 = read_member(SPATIAL[0], SPATIAL[1], members[need[3]], sp_tail)
            gene = gene_check(h5, shared, ids)
            del h5

            jpeg_data = (DONOR / "headers" / f"{key_to_img[key]:02}.jpg.head").read_bytes()
            jpeg_wh = jpeg_dims(jpeg_data)
            align = json.loads(az.read(f"image_alignment_jsons/{key}.json"))
            if len(rows) != SPOTS:
                raise ValueError("Unexpected position table size")
            check = alignment_check(align["oligo"], rows, scale_factors, jpeg_wh, hires, align["transform"])
            check["pass"] = bool(
                check["matched"] == SPOTS and check["tissue_agree"] == SPOTS
                and check["max_residual_px"] <= PX_TOL
                and check["scale_from_dia_rel_err"] <= SCALE_TOL
                and check["hires_scale_rel_err"] <= SCALE_TOL
                and check["imagexy_outside_jpeg"] == 0)
            gene["gene_pass"] = bool(gene["symbol_hits"] == GENE_TARGET and gene["id_hits"] == GENE_TARGET)
            results[f"{i:02}"] = dict(gene=gene, alignment=check, jpeg_wh=list(jpeg_wh), hires_wh=list(hires))
            cached.write_text(json.dumps(results[f"{i:02}"], indent=1), encoding="utf-8")
            print(f"record {i:02} gene_pass={gene['gene_pass']} align_pass={check['pass']}", flush=True)

    hashes = Counter(r["gene"]["feature_list_hash"] for r in results.values())
    summary = dict(
        records=len(results),
        thresholds=dict(px_tol=PX_TOL, scale_tol=SCALE_TOL, gene_target=GENE_TARGET),
        gene_pass_records=sum(r["gene"]["gene_pass"] for r in results.values()),
        align_pass_records=sum(r["alignment"]["pass"] for r in results.values()),
        distinct_feature_lists=len(hashes),
        feature_list_sizes=dict(Counter(r["gene"]["features"] for r in results.values())),
        total_spots=sum(r["alignment"]["spots"] for r in results.values()),
        records_detail=results,
    )
    SUMMARY.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print({k: v for k, v in summary.items() if k != "records_detail"})


if __name__ == "__main__":
    main()
