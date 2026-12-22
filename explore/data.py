"""Shared inputs so a probe is a short script. Exploration pool only: nine approved donors.

Sealed donors are refused here. Runs listed in local/explore/sham.json get shuffled RNA, silently.
"""
import json
import zlib

import numpy as np

from explore.swarm import PRIVATE
from phase2.s09.prepare import pair
from phase2.s10 import core

ROOT = PRIVATE.parents[1]
POOL = ("B04", "B18", "B20", "B23", "extra0", "extra1", "extra2", "extra3", "extra5")
DIR = ROOT / "local/phase2/s09"


def _sham(run):
    f = PRIVATE / "sham.json"
    return f.exists() and run in json.loads(f.read_text())


def load(code, run):
    """xy (um) and Y (cells x 343 counts) for all cells; X (Phikon CLS 0:768, centre 768:) for cells idx."""
    if code not in POOL:
        raise PermissionError(f"{code} is sealed")
    c, f = np.load(DIR / f"{code}.counts.npz"), np.load(DIR / f"{code}.feat.npz")
    Y = c["Y"].astype(np.int64)
    # feat.npz indexes H&E nuclei, not RNA cells; pair() is the s09 mapping between them
    idx = pair(np.load(DIR / f"{code}.he.npz")["xy"], c["xy"])[f["idx"]]
    if (idx < 0).any():
        raise ValueError(f"{code}: an embedded nucleus has no paired cell")
    if _sham(run):
        Y = Y[np.random.default_rng(zlib.crc32(f"{run}|{code}".encode())).permutation(len(Y))]
    return dict(code=code, xy=c["xy"], Y=Y, genes=c["genes"], idx=idx, X=f["X"])


def halves(Y, seed=0):
    """Two independent halves of the counts, for noise-free variances and ceilings."""
    B = np.random.default_rng(seed).binomial(Y, 0.5)
    return B, Y - B


scale = core.scale          # counts -> log1p(100 x fraction)
donor_ci = core.t_summary   # mean and t interval with the donor as the unit


def predict_out(D, target, cols=slice(None)):
    """Leave-one-donor-out ridge. target(d) gives rows for d['idx']. Returns predictions per donor."""
    out = []
    for k, test in enumerate(D):
        tr = [d for j, d in enumerate(D) if j != k]
        X = np.concatenate([d["X"][:, cols] for d in tr])
        m, s = X.mean(0), X.std(0) + 1e-6
        W = core.ridge([(d["X"][:, cols] - m) / s for d in tr], [target(d) for d in tr])
        out.append((test["X"][:, cols] - m) / s @ W)
    return out
