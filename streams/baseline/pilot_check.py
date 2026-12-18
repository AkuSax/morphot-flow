"""Reproduce the exploratory pilot (fractions, alpha 100, seven groups plus TENX70) from local/data.

This is a separate regression check. It does not produce any new result.
"""
import csv

import numpy as np

from .config import EXTRA_SLIDE, PILOT_ALPHA, PILOT_SLIDES, ROOT
from .model import Fitter, groups_of


def pilot_reference():
    """Per-slide fractions PCC values saved by the original pilot audit."""
    ref = {}
    for name in ("training_panel_by_slide.csv", "extra_slide.csv"):
        with (ROOT / "pilot" / name).open(encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                ref[r["slide_ids"]] = float(r["fractions_z"])
    return ref


def run_pilot(store):
    fitter = Fitter(store, "pooled")
    groups = groups_of(store, PILOT_SLIDES)
    per_slide = {}
    group_means = []
    for g, members in groups.items():
        train = [s for s in PILOT_SLIDES if s not in members]
        W, P = fitter.fit(train, "fractions", PILOT_ALPHA)
        vals = [fitter.slide_pcc(s, "fractions", W, P)[0] for s in members]
        per_slide.update(dict(zip(members, vals)))
        group_means.append(np.mean(vals))
    W, P = fitter.fit(PILOT_SLIDES, "fractions", PILOT_ALPHA)
    per_slide[EXTRA_SLIDE] = fitter.slide_pcc(EXTRA_SLIDE, "fractions", W, P)[0]
    return {"per_slide": per_slide, "seven_group_mean": float(np.mean(group_means)),
            "extra": per_slide[EXTRA_SLIDE], "n_groups": len(groups)}
