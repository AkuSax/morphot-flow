"""Replace evaluation RNA on a historical simulated design. Never score it."""
import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from explore.v2.a3_calibration.run_benchmark import D, Public, design_rows
from .acquired import predict, prepare


def check(section):
    if section not in ("NB01", "NE01"):
        raise ValueError("outside historical smoke test")
    s = D.Section(section, rna=False)
    head = Public(s, "frozen")
    x = sparse.load_npz(D.NEW / "x" / f"{section}.counts.npz").tocsr()[s.keep]
    train, test = s.halves()[0]
    with np.load(D.CACHE / "designs.npz") as old:
        _, acquired, folds = list(design_rows(s, 0, train, old[f"{section}|0|chosen"]))[-1]
    # Keep memory bounded. Substitute before any RNA preprocessing.
    order = np.r_[test[:128], acquired]
    z = s.Z[order]
    p = head(z)
    target = np.arange(128)
    windows = folds + 128
    original = x[order].toarray()
    changed = original.copy()
    changed[target] = np.random.default_rng(77).poisson(2, changed[target].shape)
    a, b = [prepare(v, windows.ravel(), head.col, 12) for v in (original, changed)]
    for first, second in zip(a, b):
        np.testing.assert_array_equal(first, second)
    for method in ("ridge", "cap800"):
        (f, y), (g, other) = [predict(v, z, p, windows, target, head.col, 12, method)
                              for v in (original, changed)]
        if f.status != g.status or f.status == "failed" or f.failures or f.index != g.index:
            raise RuntimeError((section, method, f.reason, f.failures))
        for left, right in [(f.losses, g.losses), (f.D, g.D), (y, other)]:
            np.testing.assert_array_equal(left, right)
        print(section, method, f.status, len(head.col), "genes, identical training data, losses, weights and predictions")


if __name__ == "__main__":
    with threadpool_limits(1):
        for name in ("NB01", "NE01"):
            check(name)
