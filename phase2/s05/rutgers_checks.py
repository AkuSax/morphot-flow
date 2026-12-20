"""Aggregate checks for the Rutgers GSE248082 spatial cache (s05).

Reads only local metadata: GEO SOFT sample fields, Space Ranger scale factors,
image headers and spot position tables. No count matrix or expression value is
opened. Prints aggregate findings only; no sample, barcode or donor identifiers.

Run from the repository root:
    python -B -W error phase2/s05/rutgers_checks.py
"""
import csv
import gzip
import hashlib
import json
import re
from statistics import median
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "local/phase2/s05/cache"
RUT = CACHE / "rutgers_gse248082"
GEO = CACHE / "geo/GSE248082_family.soft.gz"
TOKENS = RUT / "private_gsm_tokens.json"
SUMMARY = RUT / "rutgers_spatial_summary.json"


def soft_samples():
    """Return one dict per GSM record with the fields used here."""
    text = gzip.decompress(GEO.read_bytes()).decode("utf-8", "replace")
    out = {}
    for block in text.split("^SAMPLE = ")[1:]:
        gsm = block.split("\n", 1)[0].strip()
        fields = defaultdict(list)
        for line in block.splitlines():
            if line.startswith("!Sample_"):
                key, _, value = line.partition(" = ")
                fields[key].append(value)
        out[gsm] = {
            "title": fields["!Sample_title"][0],
            "source": fields["!Sample_source_name_ch1"][0],
            "description": fields["!Sample_description"][0],
            "characteristics": fields["!Sample_characteristics_ch1"],
        }
    return out


def ord_index():
    """Map each ordinal to its record without exposing the record key."""
    rows = json.loads(TOKENS.read_text(encoding="utf-8"))
    return {row["ord"]: row["gsm"] for row in rows}


def diagnosis(title):
    return "control" if title.startswith("N") else "IPF"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def positions(ordinal):
    path = RUT / f"ord{ordinal:02}_positions.csv"
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows


def main():
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    samples = soft_samples()
    index = ord_index()
    if len(index) != 17 or len(samples) != 17:
        raise ValueError("Expected 17 GEO records and 17 ordinals")

    per = []
    for key in sorted(summary):
        ordinal = int(key[3:])
        meta = samples[index[ordinal]]
        info = summary[key]
        sf = info["scalefactors"]
        hires = info["hires_png"]
        hires_scale = sf["tissue_hires_scalef"]
        full_w = hires["width"] / hires_scale
        full_h = hires["height"] / hires_scale
        rows = positions(ordinal)
        in_tissue = [r for r in rows if r["in_tissue"] == "1"]
        rr = [int(r["pxl_row_in_fullres"]) for r in rows]
        cc = [int(r["pxl_col_in_fullres"]) for r in rows]
        out_of_bounds = sum(
            1 for r in rows
            if not (0 <= int(r["pxl_row_in_fullres"]) < full_h
                    and 0 <= int(r["pxl_col_in_fullres"]) < full_w))
        outside_tissue = sum(1 for r in in_tissue
                             if not (0 <= int(r["pxl_row_in_fullres"]) < full_h
                                     and 0 <= int(r["pxl_col_in_fullres"]) < full_w))
        per.append({
            "outside_tissue": outside_tissue,
            "ord": ordinal,
            "dx": diagnosis(meta["title"]),
            "source": meta["source"],
            "description": meta["description"],
            "platform_field": any("platform" in c for c in meta["characteristics"]),
            "cytassist": "regist_target_img_scalef" in sf,
            "hires": (hires["width"], hires["height"]),
            "est_full": (round(full_w), round(full_h)),
            "spot_px": round(sf["spot_diameter_fullres"], 1),
            "fid_px": round(sf["fiducial_diameter_fullres"], 1),
            "spots": len(rows),
            "in_tissue": len(in_tissue),
            "row_span": (min(rr), max(rr)),
            "col_span": (min(cc), max(cc)),
            "oob": out_of_bounds,
            "sha": sha(RUT / f"ord{ordinal:02}_positions.csv"),
        })

    print("Tissue spots outside estimated bounds:", sum(r["outside_tissue"] for r in per))
    print("Records by diagnosis:", dict(Counter(p["dx"] for p in per)))
    print("Records by source label:", dict(Counter((p["dx"], p["source"]) for p in per)))
    print("Records by description:", dict(Counter((p["dx"], p["description"]) for p in per)))
    print("CytAssist scale-factor records:", sum(p["cytassist"] for p in per))
    spot = sorted(p["spot_px"] for p in per)
    print("Spot diameter in full-res px (min/median/max):", spot[0], spot[len(spot) // 2], spot[-1])
    print("Distinct spot diameter values:", len({p["spot_px"] for p in per}))
    est = [p["est_full"] for p in per]
    print("Estimated full-res width range:", min(e[0] for e in est), max(e[0] for e in est))
    print("Estimated full-res height range:", min(e[1] for e in est), max(e[1] for e in est))
    print("Estimated full-res megapixels (min/max):",
          round(min(e[0] * e[1] for e in est) / 1e6, 1),
          round(max(e[0] * e[1] for e in est) / 1e6, 1))
    print("Hires PNG dimensions (distinct):", len({p["hires"] for p in per}))
    print("Spots per array (distinct counts):", sorted(Counter(p["spots"] for p in per).items()))
    print("In-tissue spot fraction (min/max):",
          round(min(p["in_tissue"] / p["spots"] for p in per), 3),
          round(max(p["in_tissue"] / p["spots"] for p in per), 3))
    print("Positions outside estimated full-res bounds (records):", sum(p["oob"] > 0 for p in per))
    print("Positions outside estimated full-res bounds (spots):", sum(p["oob"] for p in per))
    dupes = Counter(p["sha"] for p in per)
    print("Byte-identical positions tables (groups of >1):",
          sum(1 for v in dupes.values() if v > 1))
    print("Records sharing an identical positions table:", sum(v for v in dupes.values() if v > 1))
    ipf = [p for p in per if p["dx"] == "IPF"]
    print("IPF records:", len(ipf), "| distinct positions tables among IPF:", len({p["sha"] for p in ipf}))
    print("IPF platform descriptions:", dict(Counter((p["source"], p["description"], p["cytassist"]) for p in ipf)))
    ctrl = [p for p in per if p["dx"] == "control"]
    print("Control records:", len(ctrl), "| distinct positions tables among controls:", len({p["sha"] for p in ctrl}))
    print("Control platform descriptions:", dict(Counter((p["source"], p["description"], p["cytassist"]) for p in ctrl)))
    print("Spot diameter px by diagnosis:",
          {dx: sorted(Counter(p["spot_px"] for p in per if p["dx"] == dx).items()) for dx in ("IPF", "control")})
    print("Full-res area by diagnosis (median MP):",
          {dx: round(median(p["est_full"][0] * p["est_full"][1] for p in per if p["dx"] == dx)
                     / 1e6, 1) for dx in ("IPF", "control")})


if __name__ == "__main__":
    main()
