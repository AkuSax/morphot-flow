"""Replace the evaluation cells' RNA with noise: windows, subsamples, fits and predictions must stay bit-identical.

    ./run.ps1 python -m explore.v2.phase_b.verify.check_invariance NE08

For every predictor and direction, all designs, arms ridge / fixed / local, all cells and the first equal-count subsample.
Also one slow check: the fold losses against an explicit fit and residual at every strength.
"""
import sys

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from . import independent as I


def noisy(counts, rows, rng):
    """Every gene of the rows gets a Poisson count; other rows are untouched."""
    out = counts.tolil(copy=True)
    for r in rows:
        out[r] = rng.poisson(2.0, counts.shape[1])
    return out.tocsr().astype(counts.dtype)


def slow_losses(Z, Y, P, train, test):
    mask = I.seen(Y[train])
    z, R, (zm, ym, ys, pm) = I.standard(Z[train], Y[train], P[train], mask)
    size = (z ** 2).sum() / len(z)
    Rv = (Y[np.ix_(test, mask)] - ym) / ys - (P[np.ix_(test, mask)] - pm)
    out = []
    for g in I.GRID:
        D = np.linalg.solve(z.T @ z + np.eye(z.shape[1]) * size / g, z.T @ R) if g else np.zeros((z.shape[1], len(mask)))
        out.append(((Rv - (Z[test] - zm) @ D) ** 2).mean())
    return np.array(out)


def main(section):
    d = I.load(section)
    rng = np.random.default_rng(1)
    plan = I.place(d)
    bad = compared = 0
    for name in I.PREDICTORS:
        pred = I.Predictor(d, name)
        for direction in plan["directions"]:
            half = direction["half"]
            target = I.side_rows(d["um"], plan["axis"], plan["cut_um"], half)
            fake = noisy(d["counts"], target, rng)
            assert (fake[target] != d["counts"][target]).nnz > 0
            # the whole pipeline before scoring, from a section whose evaluation RNA is noise
            plan2 = I.place(dict(d, counts=fake))
            bad += plan2 != plan
            rows, m, subs = I.equal_subsamples(section, half, direction["windows"], d["um"])
            Zt, Pt = pred.Z[target], pred.public(target)
            for design in direction["windows"]:
                for windows in (rows[design], subs[design][0]):
                    assert not np.intersect1d(np.concatenate(windows), target).size
                    for arm in I.ARMS:
                        a, pa = I.train_and_predict(arm, pred, d["counts"], windows, Zt, Pt)
                        b, pb = I.train_and_predict(arm, pred, fake, windows, Zt, Pt)
                        same = (a["status"], a["g"]) == (b["status"], b["g"]) and np.array_equal(a["D"], b["D"]) and np.array_equal(a["center"], b["center"])
                        same = same and ((pa is None and pb is None) or np.array_equal(pa, pb))
                        bad += not same
                        compared += 1
            # the noise must reach the scores, or the check proves nothing
            seed = 20261224 + half
            real = I.Scorer(*I.scoring_halves(d["counts"], target, pred.panel, seed))(Pt)
            fake_score = I.Scorer(*I.scoring_halves(fake, target, pred.panel, seed))(Pt)
            assert real != fake_score
            print(f"{name} half {half}: public raw {real[0]:.6f}, with noise {fake_score[0]:.6f}", flush=True)
            if half == 0:
                windows = rows["vopt"]
                r = np.concatenate(windows)
                Y, P = I.labels(d["counts"], r, pred.panel), pred.public(r)
                folds = np.split(np.arange(len(r)), np.cumsum([len(w) for w in windows])[:-1])
                train = np.setdiff1d(np.arange(len(r)), folds[1])
                for tr in (train, train[:200]):                                  # primal and dual branch
                    a = I.fold_losses(pred.Z[r], Y, P, tr, folds[1])
                    b = slow_losses(pred.Z[r], Y, P, tr, folds[1])
                    print(f"  fold losses against explicit residuals, {len(tr)} training cells: largest difference {np.abs(a - b).max():.1e}", flush=True)
                    assert np.abs(a - b).max() < 1e-9
    print(f"{compared} fits compared, {bad} differences")
    raise SystemExit(1 if bad else 0)


if __name__ == "__main__":
    with threadpool_limits(4):
        main(sys.argv[1])
