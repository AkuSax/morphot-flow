"""How much does the CellViT checkpoint alone change the composition features?

Same tiles, same pixels, only the checkpoint differs. The TENX29 version of this check (0.17 at
35 um, 0.40 at 150 um) was run on the coarsest slide in the cohort; this repeats it on TENX152,
whose scan is fine, and re-runs TENX29 through the same code so the two are comparable.

    python -m streams.methods.orion_ckpt SLIDE RUN_A RUN_B
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from streams.methods import orion_eval as oe
from streams.vision.cellvit import retest as rt
from streams.vision.cellvit import step0 as s0

CELL = ("Neoplastic", "Inflammatory", "Connective", "Epithelial")
RADII = (35.0, 150.0)
RES = Path("results/methods")


def squares(slide):
    """The scored 960 px squares, in micrometres."""
    z = np.load(rt.LOCAL / f"tiles_{slide}.npz")
    return np.asarray(z["origin"], float) * s0.PX, s0.SIZE * s0.PX


def spot_xy(slide):
    from streams.baseline.data import development_slides, load_slide
    ref = next(r for r in development_slides() if r.slide_id == slide)
    return load_slide(slide, ref.n_spots)[1]


def inside(pts, org, side, margin=0.0):
    ok = np.zeros(len(pts), bool)
    for o in org:
        ok |= ((pts >= o + margin) & (pts < o + side - margin)).all(1)
    return ok


def compare(slide, run_a, run_b, label_a=None, label_b=None):
    org, side = squares(slide)
    sp = spot_xy(slide)
    keep = inside(sp, org, side)
    out = {"slide": slide, "runs": [str(run_a), str(run_b)], "spots_used": int(keep.sum()),
           "spots_total": int(len(sp)), "radii": list(RADII), "per_radius": {}}
    F = {}
    for tag, run in (("a", run_a), ("b", run_b)):
        xy, kind = rt.nuclei(slide, Path(run))
        xy = xy * s0.PX
        k = inside(xy, org, side)
        F[tag], _ = oe.fractions(xy[k], kind[k], sp[keep], radii=RADII, classes=CELL)
        out[f"nuclei_{tag}"] = int(k.sum())
        out[f"mean_fractions_{tag}"] = {c: float(F[tag][:, j].mean()) for j, c in enumerate(CELL)}
    n = len(CELL)
    for i, r in enumerate(RADII):
        m, cols = oe.agreement(F["a"][:, i * n:(i + 1) * n], F["b"][:, i * n:(i + 1) * n])
        out["per_radius"][str(int(r))] = {"mean_r2": m, "per_class": dict(zip(CELL, cols))}
    out["labels"] = [label_a or Path(run_a).name, label_b or Path(run_b).name]
    RES.mkdir(parents=True, exist_ok=True)
    (RES / f"ckpt_{slide}.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    print(slide, out["spots_used"], "spots", {k: round(v["mean_r2"], 3) for k, v in out["per_radius"].items()})
    return out


if __name__ == "__main__":
    compare(*sys.argv[1:])
