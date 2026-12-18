"""Donor-level split enumeration for B1. Pure functions; no data access, no outcomes.

Compares three schemes on a two-group cohort (IPF, control):

* ``reserve22``: fixed 2 final + 2 development donors per group (EXPERIMENT.md as written).
* ``reserve11``: fixed 1 final + 1 development donor per group.
* ``nested_cv``: outer leave-one-pair-out folds (one IPF and one control donor tested per
  fold, every donor tested, equal donor weighting); inner selection uses only the fold's
  training donors.

Draws are balanced (half IPF, half control). A k-donor draw is *matched* to an 8-donor draw
when it is a subset of it. Repeated draws reuse donors and are never independent donors.

    python -m phase2.b1.splits 7 6     # counts for 7 IPF and 6 control donors
"""
from collections import Counter
from itertools import combinations
import json
import sys


def balanced_sets(ipf, ctrl, k):
    """All k-donor sets with k/2 donors from each group, as sorted tuples."""
    if k % 2:
        raise ValueError("balanced sets need an even k")
    h = k // 2
    if h > len(ipf) or h > len(ctrl):
        return []
    return sorted(tuple(sorted(a + b)) for a in combinations(sorted(ipf), h)
                  for b in combinations(sorted(ctrl), h))


def nested_pairs(small, large):
    """(i, j) index pairs where small[i] is a subset of large[j]."""
    sets = [set(s) for s in large]
    return [(i, j) for i, s in enumerate(small) for j, l in enumerate(sets) if set(s) <= l]


def outer_folds(ipf, ctrl):
    """Leave-one-pair-out folds covering every donor; the smaller group cycles."""
    ipf, ctrl = sorted(ipf), sorted(ctrl)
    n = max(len(ipf), len(ctrl))
    return [(ipf[i % len(ipf)], ctrl[i % len(ctrl)]) for i in range(n)]


def donor_weights(folds):
    """Weight of each (fold, donor) test appearance so that every donor sums to 1."""
    seen = Counter(d for f in folds for d in f)
    return [{d: 1.0 / seen[d] for d in f} for f in folds]


def assemble(train, test, donor_of_row):
    """Row indices for training (X and Y) and test (X only). Test Y is for scoring only."""
    train, test = set(train), set(test)
    if train & test:
        raise ValueError("training and test donors overlap")
    unknown = (train | test) - set(donor_of_row)
    if unknown:
        raise ValueError("unknown donor")
    rows_train = [i for i, d in enumerate(donor_of_row) if d in train]
    rows_test = [i for i, d in enumerate(donor_of_row) if d in test]
    return dict(model_inputs=dict(X_train=rows_train, Y_train=rows_train, X_query=rows_test),
                scoring_only=dict(Y_test=rows_test))


def _pool_summary(pool_ipf, pool_ctrl):
    s4, s8 = balanced_sets(pool_ipf, pool_ctrl, 4), balanced_sets(pool_ipf, pool_ctrl, 8)
    pairs = nested_pairs(s4, s8)
    covered = {i for i, _ in pairs}
    return dict(pool=[len(pool_ipf), len(pool_ctrl)], sets4=len(s4), sets8=len(s8),
                matched_pairs=len(pairs), sets4_nested_in_some_8=len(covered),
                five_distinct_4=len(s4) >= 5, four_vs_eight=len(s8) >= 1)


def reserve(ipf, ctrl, n_final, n_dev):
    """Fixed reservation: the first donors in sorted order stand in for a seeded choice."""
    ipf, ctrl = sorted(ipf), sorted(ctrl)
    r = n_final + n_dev
    if r > len(ipf) or r > len(ctrl):
        return dict(feasible=False)
    out = _pool_summary(ipf[r:], ctrl[r:])
    out.update(feasible=True, final=[n_final, n_final], development=[n_dev, n_dev],
               eval_donors=2 * r, tuning_on_eval_donors="development donors only")
    return out


def nested_cv(ipf, ctrl, inner_dev=True):
    """Outer leave-one-pair-out; inner pool excludes the test pair (and an inner dev pair)."""
    folds = outer_folds(ipf, ctrl)
    weights = donor_weights(folds)
    per_fold = []
    for t_ipf, t_ctrl in folds:
        rest_i = [d for d in sorted(ipf) if d != t_ipf]
        rest_c = [d for d in sorted(ctrl) if d != t_ctrl]
        if inner_dev:
            rest_i, rest_c = rest_i[1:], rest_c[1:]
        per_fold.append(_pool_summary(rest_i, rest_c))
    total = Counter()
    for w in weights:
        for d, v in w.items():
            total[d] += v
    return dict(folds=len(folds), per_fold=per_fold[0], uniform=all(p == per_fold[0] for p in per_fold),
                tested_donors=len(total), equal_weights=all(abs(v - 1) < 1e-12 for v in total.values()),
                repeated_test_donors=sum(1 for d, c in Counter(x for f in folds for x in f).items() if c > 1),
                inner_dev=inner_dev, eval_donors=len(total),
                tuning_on_eval_donors="none: inner selection uses fold training donors only")


def compare(n_ipf, n_ctrl):
    ipf = [f"I{i:02d}" for i in range(n_ipf)]
    ctrl = [f"C{i:02d}" for i in range(n_ctrl)]
    return dict(cohort=[n_ipf, n_ctrl],
                reserve22=reserve(ipf, ctrl, 2, 2), reserve11=reserve(ipf, ctrl, 1, 1),
                reserve11_final_only_then_cv=nested_cv(ipf[1:], ctrl[1:], inner_dev=True),
                nested_cv_inner_dev=nested_cv(ipf, ctrl, inner_dev=True),
                nested_cv_tune_within_training=nested_cv(ipf, ctrl, inner_dev=False))


if __name__ == "__main__":
    print(json.dumps(compare(int(sys.argv[1]), int(sys.argv[2])), indent=1))
