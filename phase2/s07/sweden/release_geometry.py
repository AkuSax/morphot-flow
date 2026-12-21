"""s07 G: derive Visium geometry conventions from the released Loupe alignment JSONs (S-BSST1410).

Reads only the cached hs_image_alignment_jsons.zip (no images, no expression). Writes
phase2/s07/sweden/release_geometry.json with per-ordinal aggregates (no sample keys).
Run from repo root: local\\stage2a\\venv\\Scripts\\python.exe -B -I phase2\\s07\\sweden\\release_geometry.py
"""
import hashlib, json, sys, zipfile
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
ZIP = ROOT / "local/phase2/s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip"
OUT = Path(__file__).with_name("release_geometry.json")
PITCH_UM = 100.0  # 10x Visium v1 centre-to-centre (vendor spec, see EVIDENCE.json)


def analyse(d):
    o, fi = d["oligo"], d["fiducial"]
    X = np.array([[s["x"], s["y"]] for s in o], float)
    P = np.array([[s["imageX"], s["imageY"]] for s in o], float)
    idx = {(s["row"], s["col"]): i for i, s in enumerate(o)}
    ds, dp = [], []
    for i, s in enumerate(o):
        j = idx.get((s["row"], s["col"] + 2))  # same-row neighbour on the hex grid
        if j is not None:
            ds.append(np.linalg.norm(X[j] - X[i])); dp.append(np.linalg.norm(P[j] - P[i]))
    ds, dp = float(np.median(ds)), float(np.median(dp))
    um_px = PITCH_UM / dp
    odia = float(np.median([s["dia"] for s in o])); fdia = float(np.median([s["dia"] for s in fi]))
    t = np.array(d["transform"], float)
    return {
        "n_oligo": len(o), "n_fiducial": len(fi),
        "rows": max(s["row"] for s in o) + 1, "cols": max(s["col"] for s in o) + 1,
        "in_tissue": int(sum(bool(s.get("tissue")) for s in o)),
        "pitch_slide_units": ds, "pitch_px": dp, "um_per_px_from_100um_pitch": um_px,
        "oligo_dia_px": odia, "oligo_dia_um": odia * um_px, "oligo_dia_over_pitch": odia / dp,
        "fiducial_dia_px": fdia, "fiducial_dia_um": fdia * um_px,
        "slide_unit_um": PITCH_UM / ds,
        "transform_det": float(np.linalg.det(t[:2, :2])) if t.shape == (3, 3) else None,
        "fid_names": sorted({s.get("fidName", "") for s in fi}),
        "keys": sorted(d.keys()),
    }


def main():
    z = zipfile.ZipFile(ZIP)
    names = sorted(n for n in z.namelist() if n.endswith(".json") and "__MACOSX" not in n)
    per = [analyse(json.loads(z.read(n))) for n in names]
    def rng(k):
        v = [p[k] for p in per]; return [min(v), float(np.median(v)), max(v)]
    num = [k for k, v in per[0].items() if isinstance(v, (int, float)) and v is not None]
    out = {
        "source": "S-BSST1410 hs_image_alignment_jsons.zip (local cache)",
        "zip_sha256": hashlib.sha256(ZIP.read_bytes()).hexdigest(),
        "n_sections": len(per), "pitch_um_assumed": PITCH_UM,
        "range_min_median_max": {k: rng(k) for k in num},
        "json_keys": per[0]["keys"], "fiducial_names": per[0]["fid_names"],
        "per_ordinal": [{k: (round(v, 5) if isinstance(v, float) else v) for k, v in p.items() if k not in ("keys",)} for p in per],
    }
    OUT.write_text(json.dumps(out, indent=1))
    for k, v in out["range_min_median_max"].items():
        print(f"{k:32s} {v[0]:.4f} {v[1]:.4f} {v[2]:.4f}")


if __name__ == "__main__":
    sys.exit(main())
