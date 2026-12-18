"""Image-block power proxy: per-study paired difference fractions_patch_z minus fractions_z.

Source: pilot/training_panel_by_study.csv (exploratory pilot, seven groups, handcrafted
patch features). Appends rows to results/baseline/power.csv and writes the per-study deltas.
Does not refit any model.
"""
import csv

import numpy as np

from .analysis import min_detectable
from .config import RESULTS, ROOT

LABEL = "fractions_patch_z"
BASE = "fractions_z"


def main():
    with (ROOT / "pilot" / "training_panel_by_study.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    deltas = [(r["slide_ids"], float(r[LABEL]) - float(r[BASE])) for r in rows]
    d = np.array([x for _, x in deltas])
    sd = float(d.std(ddof=1))
    with (RESULTS / "patch_proxy_delta.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["pilot_study_group", "delta_patch_minus_fractions"])
        wr.writerows([[g, round(x, 8)] for g, x in deltas])
        wr.writerow(["MEAN", round(float(d.mean()), 8)])
        wr.writerow(["SD", round(sd, 8)])
    new = []
    for n in (3, 4, 6, 8, 12):
        mde = min_detectable(sd, n)
        new.append(["image_block_proxy_" + LABEL, BASE, round(sd, 6), n, round(mde, 6),
                    round(mde - 0.01, 6), round(mde - 0.03, 6)])
    path = RESULTS / "power.csv"
    with path.open(encoding="utf-8") as f:
        kept = [r for r in csv.reader(f) if not r[0].startswith("image_block_proxy_")]
    with path.open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerows(kept)
        wr.writerows(new)
    print("groups", len(d), "mean", round(float(d.mean()), 5), "sd", round(sd, 5))
    for r in new:
        print(r)


if __name__ == "__main__":
    main()
