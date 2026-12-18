"""Assemble the Stage 1 inputs the three simulation modes need, and run them.

`orion_sim` holds the modes; this module only builds `data_parts` from the frozen Stage 1 loader
and injects, per checkpoint, the composition error that Orion actually measured.

    python -m streams.methods.orion_sim_drive MODE [RELIABILITY_SAMH RELIABILITY_256]
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

from core.eval import zscore
from streams.baseline.features import base_blocks
from streams.methods import correlated_noise as cn
from streams.methods import nonlinear_eval as nl
from streams.methods import orion_sim as sim

RES = Path("results/methods")
CACHE = Path("local/stage2a/score/sim_trees")
ELL_UM = 300.0                      # the measured range of the composition error
MEASURED = {"SAM-H-x40": 0.424, "256-x40": 0.289}


def releases():
    p = Path(json.loads(Path("local/paths.json").read_text(encoding="utf-8-sig"))["MORPH_HEST"]) / "HEST_v1_3_0.csv"
    rel = {"v1_0_0": "SAM-H-x40", "v1_1_0": "256-x40"}
    with p.open(encoding="utf-8-sig", newline="") as f:
        return {r["id"]: rel[r["hest_version_added"]] for r in csv.DictReader(f) if r["hest_version_added"] in rel}


def parts():
    """(slides, rows, study_of, Y, cells_by, xy_by, genes, comp_clean), plus arms and checkpoints."""
    from streams.baseline.data import development_slides, load_slide
    data, spots, _, info = nl.load_real()
    cells_by, xy_by = {}, {}
    for ref in development_slides():
        _, xy, cells, _ = load_slide(ref.slide_id, ref.n_spots)
        cells_by[ref.slide_id] = cells.astype(np.float64); xy_by[ref.slide_id] = xy
    comp = {s: zscore(np.asarray(base_blocks(cells_by[s], xy_by[s])["combined"], np.float64)) for s in data.slides}
    arms = {"phikon": nl.load_arm("phikon", spots), "imagenet_dino_vitb16": nl.load_arm("imagenet_dino_vitb16", spots)}
    ck = {s: releases()[s] for s in data.slides}
    dp = (data.slides, data.rows, data.study_of, data.Y, cells_by, xy_by, data.genes, comp)
    return dp, arms, ck, info


def spec_for(dp, ck, targets, ell=ELL_UM):
    """Region noise calibrated separately for each checkpoint's slides."""
    slides, _, _, _, cells_by, xy_by, _, _ = dp
    spec, cal = {}, {}
    for c, t in targets.items():
        group = [s for s in slides if ck[s] == c]
        if not group:
            continue
        cal[c] = sim.calibrate(cells_by, xy_by, group, "region", t, ell=ell)
        for s in group:
            spec[s] = ("region", (ell, cal[c]))
    return spec, cal


def fraction_reliability(dp, ck, spec, seed):
    """Reliability on the 10 fraction columns the calibration actually targets, per checkpoint.

    Mirrors `orion_sim.inject` exactly, so this measures the error that was injected rather than a
    fresh draw. `inject` perturbs counts and rebuilds the cell table; fractions are read back off the
    rebuilt table the same way `correlated_noise.calibrate_kind` reads them.
    """
    slides, _, _, _, cells_by, xy_by, _, _ = dp
    clean, noisy = {}, {}
    for sid in slides:
        kind, param = spec[sid]
        rng = np.random.default_rng([nl.SEED, 21, seed, cn.kind_code(kind)])
        n35, n150 = cn.raw_counts(cells_by[sid])
        n35n, n150n = cn._perturb(kind, n35, n150, param, xy_by[sid], rng)
        clean[sid] = cn.fractions_from(cells_by[sid])
        noisy[sid] = cn.fractions_from(cn.rebuild_cells(cells_by[sid], n35n, n150n))
    cols = slice(0, 10)
    out = {"all": float(cn.reliability(clean, noisy, cols))}
    for c in sorted(set(ck.values())):
        g = [s for s in slides if ck[s] == c]
        out[c] = float(cn.reliability({s: clean[s] for s in g}, {s: noisy[s] for s in g}, cols))
    out["per_slide"] = {s: float(cn.reliability({s: clean[s]}, {s: noisy[s]}, cols)) for s in slides}
    return out


def baseline_scores(out):
    """Mean baseline score over study folds, with the chosen family's value per fold."""
    per = {}
    for study, fold in out["folds"].items():
        fam = fold.get("primary_family") or sorted(fold["families"])[0]
        per[study] = float(fold["families"][fam]["baseline"])
    return {"mean": float(np.mean(list(per.values()))), "per_study": per}


def main(mode, r_samh=None, r_256=None, families="ridge,kernel", seed=1, noise=1.0):
    targets = dict(MEASURED)
    if r_samh:
        targets = {"SAM-H-x40": float(r_samh), "256-x40": float(r_256)}
    dp, arms, ck, info = parts()
    spec, cal = spec_for(dp, ck, targets)
    print("calibrated noise", {k: round(float(v), 4) for k, v in cal.items()}, flush=True)
    out = sim.run(mode, dp, spec, arms, CACHE, seed=seed, families=tuple(families.split(",")),
                  ckpt=ck, noise=float(noise))
    out["seed"] = int(seed); out["synthetic_noise"] = float(noise)
    out["achieved_fraction_reliability"] = fraction_reliability(dp, ck, spec, seed)
    out["baseline_score"] = baseline_scores(out)
    out["targets"] = targets; out["calibration"] = {k: float(v) for k, v in cal.items()}; out["ell_um"] = ELL_UM
    RES.mkdir(parents=True, exist_ok=True)
    tag = (f"{mode}_{targets['SAM-H-x40']:.3f}_{targets['256-x40']:.3f}"
           f"_n{float(noise):.2f}_s{int(seed)}_{families.replace(',', '-')}")
    (RES / f"stage2a_sim_{tag}.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    print("achieved reliability", round(out["achieved_reliability"], 3), out["achieved_by_checkpoint"], flush=True)
    for a, s in out["summary"].items():
        print(f"   {a:28} mean {s['mean']:+.4f} lcb {s['lcb']:+.4f} ucb {s['ucb']:+.4f}", flush=True)
    return out


if __name__ == "__main__":
    main(*sys.argv[1:])
