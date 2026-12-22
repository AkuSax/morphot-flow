"""Boring explanations for the H11 gap, one variant each.

python skeptic.py DATA FEATURES ENCODER_FOV OUT.json VARIANT
donors  10x studies of one organ that number their patients alike are treated as one study
panel   training sections must share the panel of the test section (gene lists overlap by 95%)
apart   train on one outer third, test on the other, so the middle third separates them
raw     log counts without depth normalisation
"""
import json
import sys
from pathlib import Path

import numpy as np

import ladder as L

ARMS = ("within", "organ", "other_organ", "all_public", "patient", "study")
PAIRS = L.rungs


def outer(s, mode):
    if mode != "far":
        return [(np.arange(0), np.arange(0))] * 2
    p = s["um"]
    ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
    lo, hi = np.quantile(p[:, ax], [1 / 3, 2 / 3])
    a, b = np.flatnonzero(p[:, ax] < lo), np.flatnonzero(p[:, ax] > hi)
    return [(a, b), (b, a)]


def same_panel(S, t):
    own = set(S[t]["genes"])
    like = lambda x: len(own & set(x["genes"])) >= 0.95 * len(own | set(x["genes"]))
    return {k: [x for x in v if like(x)] for k, v in PAIRS(S, t).items()}


def main(data, feats, enc, out, variant):
    if variant == "raw":
        L.scale = lambda Y: np.log1p(Y).astype(np.float32)
    S = L.load(data, Path(feats) / enc)
    if variant == "donors":
        for s in S:                                          # 10x numbers patients across its own datasets of an organ
            if s["patient"] and s["id"].startswith("TENX") and s["patient"].split("|")[1].startswith("patient"):
                num = s["patient"].split("|")[1].replace(" ", "")
                s["study"], s["patient"] = f"10x {s['organ']}", f"10x {s['organ']}|{num}"
    if variant == "panel":
        L.rungs = same_panel
    if variant == "apart":
        L.halves = outer
    rows = L.run(S)
    for r in rows:
        r["r"] = {a: v for a, v in r["r"].items() if a in ARMS}
    t = L.summarize(rows)
    Path(out).write_text(json.dumps(dict(variant=variant, table=t)))
    for k, v in t.items():
        print(variant, k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()})


if __name__ == "__main__":
    main(*sys.argv[1:6])
