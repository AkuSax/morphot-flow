"""s07 Workstream E: production prediction geometry and analytic displacement budget.

    python -I -m phase2.s07.standards.geometry_budget [--out phase2/s07/standards/geometry_budget.json]

Reads production constants from code, analytic overlap of shifted units, binomial operating
characteristics of the 10-of-12 landmark rule, and (when the private local outputs exist)
aggregate nucleus density and B1 tile tissue fractions. No expression values or gene data are
read: only s06 nucleus counts / tissue areas and B1 tile tissue fractions. Output is aggregated
by slide; no sample codes are written.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SHIFTS_UM = (0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 25, 30, 50)


def square_retained(dx: float, dy: float, side: float) -> float:
    """Area fraction of a square unit that stays inside after translation (dx, dy)."""
    return max(0.0, 1 - abs(dx) / side) * max(0.0, 1 - abs(dy) / side)


def square_retained_isotropic(s: float, side: float) -> float:
    """Mean retained fraction over uniformly random shift directions of magnitude s (s <= side)."""
    x = s / side
    return 1 - 4 * x / math.pi + x * x / math.pi


def disk_retained(s: float, diameter: float) -> float:
    """Overlap fraction of a disk with its copy translated by s."""
    u = s / diameter
    if u >= 1:
        return 0.0
    return (2 / math.pi) * (math.acos(u) - u * math.sqrt(1 - u * u))


def solve(fn, target: float, hi: float) -> float:
    lo = 0.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fn(mid) > target else (lo, mid)
    return (lo + hi) / 2


def binom_ge(n: int, k: int, p: float) -> float:
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def production_constants() -> dict:
    from phase2.feasibility.reconstruction import BOUNDARY_RULE, XENIUM_PIXEL_UM
    from phase2.feasibility.reconstruction.single_sample import PROTOCOL, TISSUE_OD_MIN
    from phase2.production.features.extractor import INPUT_TILE_PX, MODEL_INPUT_PX, NATIVE_UM_PER_PX
    return dict(
        pixel_um=XENIUM_PIXEL_UM, tile_px=PROTOCOL["tile_px"], tile_um=PROTOCOL["tile_px"] * XENIUM_PIXEL_UM,
        stride_px=PROTOCOL["tile_px"], lattice_origin_px=[0, 0], min_tissue_fraction=PROTOCOL["min_tissue"],
        tissue_od_min=TISSUE_OD_MIN, qv_min=PROTOCOL["qv_min"], boundary_rule=BOUNDARY_RULE,
        encoder_input_px=INPUT_TILE_PX, model_input_px=MODEL_INPUT_PX,
        model_um_per_px=INPUT_TILE_PX * NATIVE_UM_PER_PX / MODEL_INPUT_PX,
        landmark_tol_um=PROTOCOL["landmark_tol_um"], landmark_min=PROTOCOL["landmark_min"])


# Representative unit diameters (µm). Nucleus and cell values are placeholders to be replaced by
# the cited W3 morphometry in PREDICTION_GEOMETRY.md; tile and Visium are exact by construction/spec.
UNITS = {
    "nucleus_d7": ("disk", 7.0), "cell_d15": ("disk", 15.0), "visium_spot_d55": ("disk", 55.0),
    "morphot_tile_54p4": ("square", 54.4), "neighbourhood_d100": ("disk", 100.0),
    "neighbourhood_d200": ("disk", 200.0)}


def unit_table() -> dict:
    out = {}
    for name, (kind, size) in UNITS.items():
        if kind == "disk":
            f = lambda s, d=size: disk_retained(s, d)
        else:
            f = lambda s, d=size: square_retained_isotropic(min(s, d), d)
        row = {"kind": kind, "size_um": size, "retained_by_shift": {str(s): round(f(s), 4) for s in SHIFTS_UM}}
        for t in (0.95, 0.9, 0.8, 0.5):
            row[f"shift_for_{int(t * 100)}pct_um"] = round(solve(f, t, size), 3)
        out[name] = row
    side = UNITS["morphot_tile_54p4"][1]
    out["morphot_tile_54p4"]["axial_retained"] = {str(s): round(square_retained(s, 0, side), 4) for s in SHIFTS_UM}
    out["morphot_tile_54p4"]["diagonal_retained"] = {
        str(s): round(square_retained(s / math.sqrt(2), s / math.sqrt(2), side), 4) for s in SHIFTS_UM}
    return out


def landmark_rule() -> dict:
    ps = (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99)
    return {"n": 12, "k": 10, "p_sample_pass_given_per_landmark_pass_rate": {str(p): round(binom_ge(12, 10, p), 4) for p in ps}}


def density() -> dict | None:
    files = sorted(glob.glob(str(ROOT / "local/phase2/s06/geometry/samples/*.json")))
    rows = []
    for f in files:
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        if "xenium" in d and "image" in d and d["image"].get("tissue_area_mm2"):
            a = d["image"]["tissue_area_mm2"]
            rows.append((d["slide"], d["xenium"]["nuclei"] / a, d["he"]["on_tissue"] / a))
    if not rows:
        return None
    import numpy as np
    tile_mm2 = (256 * 0.2125 / 1000) ** 2
    out = {"source": "local/phase2/s06/geometry/samples/*.json (s06 detectors; method-dependent sensitivity)",
           "n_samples": len(rows), "tile_area_mm2": tile_mm2, "by_group": {}}
    groups = {"original_TMA1-4": [r for r in rows if r[0] != "TMA5"], "TMA5": [r for r in rows if r[0] == "TMA5"]}
    for g, rr in groups.items():
        if not rr:
            continue
        xe = np.array([r[1] for r in rr]); he = np.array([r[2] for r in rr])
        out["by_group"][g] = {
            "n": len(rr),
            "xenium_nuclei_per_mm2": {"median": float(np.median(xe)), "min": float(xe.min()), "max": float(xe.max())},
            "he_nuclei_per_mm2": {"median": float(np.median(he)), "min": float(he.min()), "max": float(he.max())},
            "he_nuclei_per_tile_median": float(np.median(he) * tile_mm2),
            "poisson_mean_nn_um_from_he_median": float(0.5 / math.sqrt(np.median(he) / 1e6))}
    return out


def tissue_fractions() -> dict | None:
    dirs = sorted(glob.glob(str(ROOT / "local/phase2/b1-s01/run1/*/tile_tissue_fraction.npy")))
    if not dirs:
        return None
    import numpy as np
    a = np.concatenate([np.load(f) for f in dirs]); k = a[a >= 0.5]
    return {"source": "local/phase2/b1-s01/run1/*/tile_tissue_fraction.npy", "n_samples": len(dirs),
            "n_full_tiles": int(len(a)), "n_kept": int(len(k)),
            "kept_fraction_quantiles": dict(zip(("p5", "p25", "p50", "p75", "p95"),
                                                [round(float(v), 3) for v in np.percentile(k, [5, 25, 50, 75, 95])])),
            "kept_below_0.6": round(float((k < 0.6).mean()), 4),
            "near_miss_0.4_to_0.5_over_kept": round(float(((a >= 0.4) & (a < 0.5)).sum() / len(k)), 4)}


def main(argv=None) -> dict:
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=str(ROOT / "phase2/s07/standards/geometry_budget.json"))
    a = p.parse_args(argv)
    res = {"constants": production_constants(), "units": unit_table(), "landmark_rule": landmark_rule(),
           "density": density(), "tissue_fraction": tissue_fractions()}
    Path(a.out).write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


if __name__ == "__main__":
    main()
