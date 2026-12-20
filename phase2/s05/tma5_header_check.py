"""Aggregate, offline TMA5 checks on cached GSE250346 header fragments.

Reads only local/phase2/s05/cache and local/phase2/reconstruction-s01 metadata.
Prints counts and summaries. Donor codes, sample titles and tar member names are not printed.
Run from the repository root: python -I -B -W error phase2/s05/tma5_header_check.py
"""
import json
import re
import struct
import zlib
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HDR = ROOT / "local/phase2/s05/cache/gse250346_headers"
BASE = ROOT / "local/phase2/reconstruction-s01"
HE_ORD = re.compile(r"^ord(\d+)_tma(\d)_he\.head64k$")
TX_ORD = re.compile(r"^ord(\d+)_tma(\d)_tx_coord_head\.json$")
SIZE = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 12: 8}


def gzip_member_name(raw):
    """FNAME field of a gzip member header; the body is not decompressed."""
    if raw[:2] != b"\x1f\x8b" or not raw[3] & 0x08:
        return None
    return raw[10:raw.index(b"\0", 10)].decode("latin-1")


def decompress_head(raw):
    return zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(raw)


def first_ifd(buf):
    """Return {tag: value} for the first classic TIFF IFD if it lies inside the head."""
    e = "<" if buf[:2] == b"II" else ">"
    if buf[:2] not in (b"II", b"MM") or struct.unpack(e + "H", buf[2:4])[0] != 42:
        return None
    off = struct.unpack(e + "I", buf[4:8])[0]
    if off + 2 > len(buf):
        return None
    n = struct.unpack(e + "H", buf[off:off + 2])[0]
    if off + 2 + 12 * n > len(buf):
        return None
    tags = {}
    for i in range(n):
        q = off + 2 + 12 * i
        tag, typ, cnt = struct.unpack(e + "HHI", buf[q:q + 8])
        size = SIZE.get(typ, 1) * cnt
        loc = q + 8 if size <= 4 else struct.unpack(e + "I", buf[q + 8:q + 12])[0]
        if loc + size > len(buf):
            continue
        data = buf[loc:loc + size]
        if typ == 2:
            tags[tag] = data.rstrip(b"\0").decode("latin-1")
        elif typ == 3:
            tags[tag] = struct.unpack(e + "%dH" % cnt, data)[0]
        elif typ == 4:
            tags[tag] = struct.unpack(e + "%dI" % cnt, data)[0]
        elif typ == 5:
            a, b = struct.unpack(e + "II", data[:8])
            tags[tag] = a / b if b else None
    return tags


def tar_members(buf):
    """Yield (typeflag, size) for complete 512-byte tar entries in the decompressed head."""
    pos = 0
    while pos + 512 <= len(buf) and buf[pos:pos + 512] != b"\0" * 512:
        h = buf[pos:pos + 512]
        size = int(h[124:136].split(b"\0")[0].strip() or b"0", 8)
        yield h[156:157], size
        pos += 512 + (size + 511) // 512 * 512


def norm_title_run(title):
    run = re.search(r"Run(\d)", title)
    mm = re.search(r"(\d)mm", title)
    return (run.group(1) if run else None, mm.group(1) if mm else None)


def load_metadata():
    samples = json.loads((BASE / "samples_parsed.json").read_text(encoding="utf-8"))
    inferred = json.loads((BASE / "inferred_sample_to_donor.json").read_text(encoding="utf-8"))
    documented = json.loads((BASE / "documented_gsm_to_donor_lungmap.json").read_text(encoding="utf-8"))
    return samples, inferred, documented


def main():
    he = sorted(p for p in HDR.iterdir() if HE_ORD.match(p.name))
    samples, inferred, documented = load_metadata()
    by_gsm = {s["gsm"]: s for s in samples}

    print("H&E head files by TMA:", dict(sorted(Counter(HE_ORD.match(p.name).group(2) for p in he).items())))
    tma5_he = [p for p in he if HE_ORD.match(p.name).group(2) == "5"]
    fname_ok = 0
    ifd_rows = []
    gsm_map = Counter()
    for p in he:
        raw = p.read_bytes()
        name = gzip_member_name(raw) or ""
        m = re.match(r"(GSM\d+)_", name)
        tma = HE_ORD.match(p.name).group(2)
        if m and name.endswith("_registered_HE.tif"):
            fname_ok += 1
            gsm = m.group(1)
            s = by_gsm.get(gsm)
            gsm_map[(tma, s is not None and str(s["ch"].get("tma")) == tma,
                     gsm in documented, gsm in inferred)] += 1
        if tma == "5":
            ifd_rows.append(first_ifd(decompress_head(raw)))
    print("registered H&E gzip names:", fname_ok, "of", len(he))
    print("H&E GSM vs metadata (tma matches, in documented, in inferred):", dict(sorted(gsm_map.items())))

    ok = [t for t in ifd_rows if t and 256 in t]
    print("TMA5 H&E first-IFD parsed:", len(ok), "of", len(ifd_rows))
    print("TMA5 H&E resolution (px/unit, unit):", Counter((round(t[282], 4), t[296]) for t in ok),
          Counter(re.search(r"unit=(\w+)", t[270]).group(1) for t in ok))
    um = [(round(t[256] / t[282]), round(t[257] / t[282])) for t in ok]
    print("TMA5 H&E extents in micrometres (width, height) range:",
          (min(w for w, _ in um), max(w for w, _ in um)), (min(h for _, h in um), max(h for _, h in um)))

    tar = HDR / "IPFTMA5.tar.gz.head512k"
    members = list(tar_members(decompress_head(tar.read_bytes())))
    print("TMA5 tar head complete entries:", len(members),
          "directories:", sum(t == b"5" for t, _ in members),
          "largest entry MB:", round(max(s for _, s in members) / 1e6, 1))

    tx = sorted(HDR.glob("ord*_tma5_tx_coord_head.json"))
    rows = [json.loads(p.read_text(encoding="utf-8")) for p in tx]
    print("TMA5 transcript heads:", len(rows), "sample column differs from old name:",
          sum(not r["sample_eq_old"] for r in rows), "rows checked:", sum(r["head_rows_checked"] for r in rows))

    print("TMA5 GEO titles vs metadata run/punch:")
    mismatch = Counter()
    for s in samples:
        tma = str(s["ch"].get("tma"))
        t_run, t_mm = norm_title_run(s["title"])
        meta_run = str(s["ch"].get("run"))
        meta_mm = str(s["ch"].get("punch size")).replace("mm", "")
        mismatch[(tma, (t_run, t_mm) == (meta_run, meta_mm))] += 1
    print("  (tma, agrees):", dict(sorted(mismatch.items())))
    print("  series listed per sample:", sorted({tuple(s["series"]) for s in samples}))

    donors = defaultdict(set)
    dx = {}
    for s in samples:
        donor = documented.get(s["gsm"]) or inferred.get(s["gsm"])
        donors[(str(s["ch"].get("tma")), donor)].add(s["ch"].get("clinical diagnosis"))
        dx[(str(s["ch"].get("tma")), donor)] = next(iter(donors[(str(s["ch"].get("tma")), donor)]))
    per_tma = Counter(k[0] for k in donors)
    ipf = Counter(k[0] for k in donors if dx[k] == "IPF")
    ctrl = Counter(k[0] for k in donors if dx[k] == "Control")
    print("donors per TMA:", dict(sorted(per_tma.items())))
    print("IPF donors per TMA:", dict(sorted(ipf.items())), "Control:", dict(sorted(ctrl.items())))
    print("diagnosis consistent within donor:", all(len(v) == 1 for v in donors.values()))
    he_gsm = set()
    for p in HDR.glob("ord*_tma5_he.head64k"):
        he_gsm.add(re.match(r"(GSM\d+)_", gzip_member_name(p.read_bytes())).group(1))
    by_gsm = {s["gsm"]: s for s in samples}
    print("TMA5 samples with H&E head by diagnosis:",
          dict(sorted(Counter(by_gsm[g]["ch"]["clinical diagnosis"] for g in he_gsm).items())))


if __name__ == "__main__":
    main()

