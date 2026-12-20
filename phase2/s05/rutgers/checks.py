"""Record-level checks for the Rutgers GSE248082 external-validation review (s05).

Reads only: the cached GEO SOFT and file listing, the private ordinal map, the
per-record Space Ranger scale factors and hi-res PNG headers, spot position
tables, gene/feature tables and the public per-spot barcode lists (about 25 KB
each). Expression matrices are never opened; their sizes come from the GEO
file listing only.

Outputs contain ordinals (1-17) and batch labels only. No GEO sample, SRA,
BioSample, barcode or slide identifier is printed or written to outputs/.

Run from the repository root:
    python -B -W error phase2/s05/rutgers/checks.py
    python -B -W error phase2/s05/rutgers/checks.py --fetch   # first run only: fetch barcode lists
"""
import csv
import gzip
import hashlib
import json
import sys
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CACHE = ROOT / "local/phase2/s05/cache"
RUT = CACHE / "rutgers_gse248082"
GEO = CACHE / "geo/GSE248082_family.soft.gz"
FILELIST = CACHE / "geo/GSE248082_filelist.txt"
SCRATCH = ROOT / "local/phase2/s05/rutgers"
OUT = HERE / "outputs"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def soft_by_gsm():
    """Map each GSM record to the fields used here. Output stays private."""
    text = gzip.decompress(GEO.read_bytes()).decode("utf-8", "replace")
    out = {}
    for block in text.split("^SAMPLE = ")[1:]:
        gsm = block.split("\n", 1)[0].strip()
        fields = defaultdict(list)
        for line in block.splitlines():
            if line.startswith("!Sample_"):
                key, _, value = line.partition(" = ")
                fields[key].append(value)
        barcode_url = [line.split(" = ", 1)[1].strip()
                       for line in block.splitlines()
                       if line.startswith("!Sample_supplementary_file")
                       and line.rstrip().endswith("barcodes.tsv.gz")]
        out[gsm] = {
            "source": fields["!Sample_source_name_ch1"][0],
            "submitted": fields["!Sample_submission_date"][0],
            "released": fields["!Sample_status"][0],
            "tissue": [c for c in fields["!Sample_characteristics_ch1"] if c.startswith("tissue:")][0],
            "barcode_url": barcode_url[0],
        }
    return out


def ordinal_map():
    rows = json.loads((RUT / "private_gsm_tokens.json").read_text(encoding="utf-8"))
    return {row["gsm"]: row["ord"] for row in rows}


def filelist_sizes():
    """Per-GSM file sizes (compressed bytes) from the GEO listing, keyed by file tail."""
    sizes = defaultdict(dict)
    for line in FILELIST.read_text(encoding="utf-8").splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 5 or parts[0] != "File":
            continue
        gsm, _, tail = parts[1].partition("_")
        if gsm.startswith("GSM"):
            sizes[gsm][tail] = int(parts[3])
    return sizes


def sizes_for(sizes, gsm):
    """Return the bytes for the matrix, barcode and HDF5 files of one record."""
    d = sizes[gsm]
    pick = lambda name: next((v for k, v in d.items() if k.endswith(name)), None)
    return {"matrix": pick("matrix.mtx.gz"), "barcodes": pick("barcodes.tsv.gz"),
            "h5": pick("filtered_feature_bc_matrix.h5")}


def submitted_on(text):
    return datetime.strptime(text, "%b %d %Y")


def gene_rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return sum(1 for _ in csv.reader(handle, delimiter="\t"))


def positions(ordinal):
    with (RUT / f"ord{ordinal:02}_positions.csv").open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def fetch_barcodes(soft, ordinals):
    """Download only the public barcode list of each record when it is missing."""
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for gsm, info in soft.items():
        url = info["barcode_url"]
        if not url.startswith("ftp://ftp.ncbi.nlm.nih.gov/geo/samples/"):
            raise ValueError("Unexpected host")
        dest = SCRATCH / f"_scratch_barcodes_{ordinals[gsm]:02}.tsv.gz"
        if not dest.exists():
            with urllib.request.urlopen(url.replace("ftp:", "https:", 1), timeout=60) as response:
                dest.write_bytes(response.read())


def barcode_set(ordinal):
    path = SCRATCH / f"_scratch_barcodes_{ordinal:02}.tsv.gz"
    if not path.exists():
        return None
    text = gzip.decompress(path.read_bytes()).decode("utf-8")
    return {line.strip() for line in text.splitlines() if line.strip()}


def build(fetch=False):
    soft = soft_by_gsm()
    index = ordinal_map()
    ordinal_of = {gsm: index[gsm] for gsm in soft}
    if len(soft) != 17 or sorted(index.values()) != list(range(1, 18)):
        raise ValueError("Expected 17 records and ordinals 1-17")
    if fetch:
        fetch_barcodes(soft, ordinal_of)
    sizes = filelist_sizes()
    summary = json.loads((RUT / "rutgers_spatial_summary.json").read_text(encoding="utf-8"))

    submitted_dates = sorted({v["submitted"] for v in soft.values()}, key=submitted_on)
    batch_of_date = {d: "ABCDEFG"[i] for i, d in enumerate(submitted_dates)}

    rows = {}
    for gsm, info in soft.items():
        o = ordinal_of[gsm]
        s = summary[f"ord{o:02}"]
        sf = s["scalefactors"]
        png = s["hires_png"]
        scale = sf["tissue_hires_scalef"]
        est_w, est_h = png["width"] / scale, png["height"] / scale
        pos = positions(o)
        in_tissue = {r["barcode"] for r in pos if r["in_tissue"] == "1"}
        oob = sum(1 for r in pos if not (0 <= int(r["pxl_row_in_fullres"]) < est_h
                                         and 0 <= int(r["pxl_col_in_fullres"]) < est_w))
        bc = barcode_set(o)
        sz = sizes_for(sizes, gsm)
        rows[o] = {
            "ord": o,
            "batch": batch_of_date[info["submitted"]],
            "submitted": info["submitted"],
            "released": info["released"],
            "diagnosis": "control" if "Normal" in info["tissue"] else "IPF",
            "platform": "CytAssist" if "regist_target_img_scalef" in sf else "Visium",
            "spot_px": round(sf["spot_diameter_fullres"]),
            "hires": [png["width"], png["height"]],
            "est_full": [round(est_w), round(est_h)],
            "spots": len(pos),
            "in_tissue": len(in_tissue),
            "oob_positions": oob,
            "barcodes": len(bc) if bc is not None else None,
            "barcodes_match_tissue": (bc == in_tissue) if bc is not None else None,
            "feature_rows": gene_rows(RUT / f"list{o:02}.tsv.gz"),
            "matrix_bytes": sz["matrix"],
            "barcode_bytes": sz["barcodes"],
            "positions_sha": sha256(RUT / f"ord{o:02}_positions.csv")[:12],
        }

    # Same capture: identical position table and identical hi-res geometry.
    groups = defaultdict(list)
    for o, r in rows.items():
        groups[(r["positions_sha"], tuple(r["hires"]), r["spot_px"])].append(o)
    same_capture = [sorted(g) for g in groups.values() if len(g) > 1]

    decisions = {}
    for o, r in rows.items():
        qc_pass = r["barcodes_match_tissue"] is not False
        decisions[o] = {"qc_pass": qc_pass, "retained": qc_pass, "reason": "passes tissue QC" if qc_pass
                        else "barcode list differs from in-tissue calls"}
    for group in same_capture:
        passing = [o for o in group if decisions[o]["qc_pass"]]
        keep = min(passing, key=lambda o: (submitted_on(rows[o]["submitted"]), o))
        for o in group:
            if o != keep and decisions[o]["retained"]:
                decisions[o]["retained"] = False
                decisions[o]["reason"] = f"same capture as ord{keep:02}; earlier upload retained"
        decisions[keep]["reason"] += "; kept as earliest passing record of a same-capture group"

    same_data = {}
    for group in same_capture:
        a, b = group[0], group[1]
        ba, bb = barcode_set(a), barcode_set(b)
        same_data[tuple(group)] = {
            "barcodes_identical": ba == bb if ba is not None and bb is not None else None,
            "features_identical": rows[a]["feature_rows"] == rows[b]["feature_rows"],
            "matrix_bytes_identical": rows[a]["matrix_bytes"] == rows[b]["matrix_bytes"],
        }

    retained = [o for o in rows if decisions[o]["retained"]]
    eligible_groups = Counter((rows[o]["diagnosis"], rows[o]["platform"], rows[o]["spot_px"])
                              for o in retained)
    return rows, decisions, same_capture, same_data, retained, eligible_groups, soft, sizes


def main(fetch=False):
    rows, decisions, same_capture, same_data, retained, eligible_groups, soft, _ = build(fetch)
    dx = Counter(r["diagnosis"] for r in rows.values())
    print("Records by batch:", dict(sorted(Counter(r["batch"] for r in rows.values()).items())))
    print("Submission date by batch:", {b: sorted({r["submitted"] for r in rows.values() if r["batch"] == b})
                                        for b in sorted({r["batch"] for r in rows.values()})})
    print("Release status:", dict(Counter(r["released"] for r in rows.values())))
    print("Records by diagnosis:", dict(dx))
    print("Platform by diagnosis:", dict(Counter((r["diagnosis"], r["platform"]) for r in rows.values())))
    print("Same-capture groups (ordinals):", same_capture)
    for key, value in same_data.items():
        print("Same-capture data comparison", list(key), value)
    print("Barcode lists fetched:", sum(r["barcodes"] is not None for r in rows.values()), "of 17")
    qc_fail = [o for o, r in rows.items() if r["barcodes_match_tissue"] is False]
    print("Tissue-call mismatches (barcodes vs in-tissue flags):", qc_fail)
    print("Positions outside estimated full-res bounds (records):", sum(r["oob_positions"] > 0 for r in rows.values()))
    print("Positions outside estimated full-res bounds (spots):", sum(r["oob_positions"] for r in rows.values()))
    print("In-tissue spot fraction (min/max):",
          round(min(r["in_tissue"] / r["spots"] for r in rows.values()), 3),
          round(max(r["in_tissue"] / r["spots"] for r in rows.values()), 3))
    print("Feature-table rows per record (distinct counts):", sorted(Counter(r["feature_rows"] for r in rows.values()).items()))
    print("Matrix bytes, same-capture pair 1 (ord05,ord15):", rows[5]["matrix_bytes"], rows[15]["matrix_bytes"])
    print("Matrix bytes, same-capture pair 2 (ord07,ord16):", rows[7]["matrix_bytes"], rows[16]["matrix_bytes"])
    print("Spot diameter px, rounded (distinct values):", sorted({r["spot_px"] for r in rows.values()}))
    print("Retained records:", len(retained), sorted(retained))
    print("Excluded records:", {o: decisions[o]["reason"] for o in sorted(rows) if not decisions[o]["retained"]})
    print("Retained IPF / control:", dict(Counter(rows[o]["diagnosis"] for o in retained)))
    print("Eligibility groups (diagnosis, platform, spot px) -> retained records:")
    for k, v in sorted(eligible_groups.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
        print("  ", k, v, sorted(o for o in retained if (rows[o]["diagnosis"], rows[o]["platform"], rows[o]["spot_px"]) == k))
    ipf_b = [o for o in rows if rows[o]["diagnosis"] == "IPF" and rows[o]["batch"] == "A"]
    ipf_b2 = [o for o in rows if rows[o]["diagnosis"] == "IPF" and rows[o]["batch"] != "A"]
    print("IPF records, batch A:", len(ipf_b), "| batch B:", len(ipf_b2))
    print("Distinct IPF layouts after dedup:", len({rows[o]["positions_sha"] for o in rows if rows[o]["diagnosis"] == "IPF"}))
    print("Control layouts (distinct positions):", len({rows[o]["positions_sha"] for o in rows if rows[o]["diagnosis"] == "control"}))
    print("Median full-res megapixels by diagnosis:",
          {d: round(median(r["est_full"][0] * r["est_full"][1] for r in rows.values() if r["diagnosis"] == d) / 1e6, 1)
           for d in ("IPF", "control")})

    OUT.mkdir(exist_ok=True)
    table = [{k: v for k, v in rows[o].items() if k != "png_sha"} | {"retained": decisions[o]["retained"],
              "decision": decisions[o]["reason"]} for o in sorted(rows)]
    receipt = {
        "inputs_sha256": {
            "geo_soft_gz": sha256(GEO),
            "geo_filelist": sha256(FILELIST),
            "spatial_summary": sha256(RUT / "rutgers_spatial_summary.json"),
        },
        "barcode_lists_present": sum(r["barcodes"] is not None for r in rows.values()),
    }
    (OUT / "records.json").write_text(json.dumps(table, indent=2), encoding="utf-8")
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main(fetch="--fetch" in sys.argv)
