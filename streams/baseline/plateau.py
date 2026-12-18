"""Check whether the largest tuned penalties are a scale-free plateau rather than a real optimum.

Outer leave-one-study-out means at fixed alpha for three comparators. Pearson is scale-invariant,
so scores should converge as alpha grows if the large-penalty limit is a plateau.
Writes results/baseline/alpha_plateau.csv.
"""
import csv

import numpy as np

from .config import RESULTS
from .data import development_slides
from .model import Fitter, groups_of
from .store import build_store

ALPHAS = (1e2, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9)
KEYS = ("fractions", "combined", "all28")


def loso_mean(store, key, alpha):
    fitter = Fitter(store, "pooled")
    groups = groups_of(store, list(store))
    vals = []
    for g, members in groups.items():
        train = [s for s in store if s not in members]
        W, P = fitter.fit(train, key, alpha)
        vals.append(np.mean([fitter.slide_pcc(s, key, W, P)[0] for s in members]))
    return float(np.mean(vals))


def main():
    store = build_store(development_slides())
    rows = []
    for key in KEYS:
        for a in ALPHAS:
            rows.append([key, f"{a:g}", round(loso_mean(store, key, a), 8)])
        print(key, [round(r[2], 5) for r in rows if r[0] == key], flush=True)
    with (RESULTS / "alpha_plateau.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["method", "alpha", "loso_mean_equal_groups"])
        wr.writerows(rows)


if __name__ == "__main__":
    main()
