"""Compare cached E-MTAB-14121 spatial outputs with S-BSST1410 Loupe inputs.

Use only cached geometry and the cached BioStudies record. Skip oversized entries
before opening a local file.
Writes phase2/s07/sweden/cross_release.json (aggregates + ordinal rows; s05 ordinals, no keys).
Run from repo root: local\\stage2a\\venv\\Scripts\\python.exe -B -I phase2\\s07\\sweden\\cross_release.py
"""
import csv, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
ZIP = ROOT / "local/phase2/s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip"
ORD = ROOT / "local/phase2/s05/sweden/private/ord_key.json"
CACHE = ROOT / "local/phase2/s07/sweden/cache"
OUT = Path(__file__).with_name("cross_release.json")
MAX_BYTES = 1_000_000  # positions ~185 kB, scalefactors <1 kB; anything larger is not what the name says


RECORD = ROOT / "local/phase2/s07/sweden/E-MTAB-14121.record.json"  # live BioStudies API JSON, 2026-12-21


def declared_sizes():
    out = {}
    def walk(o):
        if isinstance(o, dict):
            if o.get("type") == "file" and "path" in o: out[o["path"]] = o.get("size")
            for v in o.values(): walk(v)
        elif isinstance(o, list):
            for v in o: walk(v)
    walk(json.loads(RECORD.read_text(encoding="utf-8")))
    return out


SIZES = declared_sizes()


def get(name):
    """Read the expected local text file or skip an oversized deposit entry."""
    if SIZES[name] > MAX_BYTES:
        return None
    p = CACHE / name
    if p.stat().st_size != SIZES[name]:
        raise ValueError(f"Cached file size differs from the release record: {name}")
    return p.read_bytes()


def circle_overlap(r, d):
    if d >= 2 * r: return 0.0
    return (2 * r * r * math.acos(d / (2 * r)) - 0.5 * d * math.sqrt(4 * r * r - d * d)) / (math.pi * r * r)


def main():
    keys = json.loads(ORD.read_text())
    z = zipfile.ZipFile(ZIP)
    rows, anomalies = [], []
    for o, key in sorted(keys.items()):
        aj = json.loads(z.read(f"image_alignment_jsons/{key}.json"))
        pos_b = get(f"{key}_spatial_tissue_positions_list.csv")
        sf_b = get(f"{key}_spatial_scalefactors_json.json")
        sf = json.loads(sf_b)
        if pos_b is None:
            anomalies.append({"ordinal": o, "file": "tissue_positions_list.csv",
                              "declared_bytes": SIZES[f"{key}_spatial_tissue_positions_list.csv"],
                              "issue": "release record exceeds the text-file size limit; skipped offline"})
            continue
        first = pos_b.decode().splitlines()[0]
        header = not first.split(",")[1].strip().isdigit()
        recs = list(csv.reader(io.StringIO(pos_b.decode())))[1 if header else 0:]
        pos = {(int(r[2]), int(r[3])): (int(r[1]), float(r[4]), float(r[5])) for r in recs}
        loupe_keys = {(s["row"], s["col"]) for s in aj["oligo"]}
        if len(pos) != len(recs) or len(loupe_keys) != len(aj["oligo"]) or pos.keys() != loupe_keys:
            raise ValueError(f"Spot keys differ or repeat in section {o}")
        loupe, ranger, flag_agree = [], [], 0
        for s in aj["oligo"]:
            t, prow, pcol = pos[(s["row"], s["col"])]
            loupe.append((s["imageX"], s["imageY"]))
            ranger.append((pcol, prow))
            flag_agree += int(t == int(bool(s.get("tissue"))))
        loupe = np.asarray(loupe)
        ranger = np.asarray(ranger)
        delta = ranger - loupe
        dx = np.linalg.norm(delta, axis=1)
        shift = np.median(delta, axis=0)
        design = np.column_stack((loupe - loupe.mean(axis=0), np.ones(len(loupe))))
        affine, *_ = np.linalg.lstsq(design, ranger, rcond=None)
        odia = float(np.median([s["dia"] for s in aj["oligo"]]))
        fdia = float(np.median([s["dia"] for s in aj["fiducial"]]))
        rows.append({
            "ordinal": o, "n_positions": len(recs), "header_row": header,
            "flags_agree": flag_agree, "max_px_diff_vs_loupe": round(max(dx), 4),
            "median_px_diff_vs_loupe": round(float(np.median(dx)), 4),
            "max_axis_px_diff": round(float(np.max(np.abs(delta))), 4),
            "median_xy_shift_px": shift.round(4).tolist(),
            "max_residual_after_shift_px": round(float(np.linalg.norm(delta - shift, axis=1).max()), 4),
            "max_residual_after_affine_px": round(float(np.linalg.norm(ranger - design @ affine, axis=1).max()), 4),
            "spot_diameter_fullres": sf["spot_diameter_fullres"], "loupe_oligo_dia": round(odia, 4),
            "spot_dia_rel_diff": abs(sf["spot_diameter_fullres"] - odia) / odia,
            "fiducial_diameter_fullres": sf["fiducial_diameter_fullres"], "loupe_fid_dia": round(fdia, 4),
            "fid_dia_rel_diff": abs(sf["fiducial_diameter_fullres"] - fdia) / fdia,
            "fid_over_spot": sf["fiducial_diameter_fullres"] / sf["spot_diameter_fullres"],
            "positions_sha256": hashlib.sha256(pos_b).hexdigest()[:16],
            "scalefactors_sha256": hashlib.sha256(sf_b).hexdigest()[:16],
        })
    agg = {
        "sections_checked": len(rows), "anomalies": anomalies,
        "record_files": len(SIZES),
        "all_4992_positions": all(r["n_positions"] == 4992 for r in rows),
        "header_rows": sum(r["header_row"] for r in rows),
        "positions_compared": sum(r["n_positions"] for r in rows),
        "sections_with_rounding_sized_deltas_and_identical_flags": sum(
            r["max_axis_px_diff"] <= 0.5 and r["flags_agree"] == r["n_positions"] for r in rows
        ),
        "flags_agree_total": sum(r["flags_agree"] for r in rows),
        "max_px_diff_vs_loupe": max(r["max_px_diff_vs_loupe"] for r in rows),
        "max_spot_dia_rel_diff": max(r["spot_dia_rel_diff"] for r in rows),
        "max_fid_dia_rel_diff": max(r["fid_dia_rel_diff"] for r in rows),
        "fid_over_spot_range": [min(r["fid_over_spot"] for r in rows), max(r["fid_over_spot"] for r in rows)],
    }
    # Support sensitivity: fraction of a 55 um capture disc (or a 112 um square patch) retained
    # under a rigid offset d; pure geometry, no data.
    support = {f"{d}um": {"disc55_overlap": round(circle_overlap(27.5, d), 3),
                         "square112_overlap_axis": round((112 - d) / 112, 3),
                         "square112_overlap_diag": round(((112 - d / 2**0.5) / 112) ** 2, 3)}
               for d in (5, 10, 11.6, 15, 20, 27.5, 50)}
    OUT.write_text(json.dumps({"source": "E-MTAB-14121 spatial files vs S-BSST1410 alignment JSON (local caches)",
                               "alignment_zip_sha256": hashlib.sha256(ZIP.read_bytes()).hexdigest(),
                               "aggregate": agg, "support_overlap": support, "per_ordinal": rows}, indent=1))
    print(json.dumps(agg, indent=1)); print(json.dumps(support, indent=1))


if __name__ == "__main__":
    main()
