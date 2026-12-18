"""Patient selection and patient-level metrics for the Phase 2 niche benchmark."""

from collections.abc import Mapping
from itertools import zip_longest

import numpy as np


__all__ = ["draw", "score"]


def _label(value):
    return isinstance(value, str) and bool(value.strip())


def _ids(values, name, *, unique=False):
    if unique and isinstance(values, (set, frozenset)):
        values = list(values)
    ids = np.asarray(values, dtype=object)
    if ids.ndim != 1 or not all(_label(value) for value in ids):
        raise ValueError(f"{name} must be a 1D sequence of nonempty strings")
    if unique and len(set(ids)) != len(ids):
        raise ValueError(f"duplicate ID in {name}")
    return ids


def _integer(value):
    return isinstance(value, (int, np.integer)) and not isinstance(value, bool)


def draw(patients, strata, heldout, k, seed):
    """Return the sorted IDs in a prefix of a seeded, balanced patient order."""
    ids = _ids(patients, "patients", unique=True)
    excluded = set(_ids(heldout, "heldout", unique=True))
    if not excluded.issubset(ids):
        raise ValueError("unknown heldout ID")
    if not isinstance(strata, Mapping):
        raise ValueError("strata must map each patient to a disease group")
    if not _integer(seed) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")

    groups = {}
    for pid in sorted(ids):
        if pid not in strata or not _label(strata[pid]):
            raise ValueError("missing or invalid stratum")
        if pid not in excluded:
            groups.setdefault(strata[pid], []).append(pid)

    n = len(ids) - len(excluded)
    if isinstance(k, str) and k == "all":
        k = n
    if not _integer(k) or not 0 <= k <= n:
        raise ValueError("k must be 'all' or an integer within the eligible pool")

    rng = np.random.default_rng(seed)
    pools = list(groups.values())
    rng.shuffle(pools)
    for pool in pools:
        rng.shuffle(pool)
    # Alternate groups until a pool empties. Continue with the remaining groups.
    order = [pid for row in zip_longest(*pools) for pid in row if pid is not None]
    return tuple(sorted(order[:k]))


def _matrix(values, n):
    matrix = np.asarray(values)
    if (matrix.ndim != 2 or matrix.shape[0] != n or matrix.shape[1] == 0
            or matrix.dtype.kind not in "iuf"):
        raise ValueError("expected a real [N, G] matrix with at least one gene")
    matrix = matrix.astype(np.float64, copy=False)
    if not np.isfinite(matrix).all():
        raise ValueError("all observations must be finite")
    return matrix


def _unit_columns(matrix):
    # Binary scaling preserves small differences on a large common offset.
    _, exponent = np.frexp(np.max(np.abs(matrix), axis=0))
    scaled = np.ldexp(matrix, -exponent)
    scaled -= scaled[0]
    scaled -= scaled.mean(axis=0)
    return scaled / np.linalg.norm(scaled, axis=0)


def _sample_score(y, p):
    variable = np.any(y != y[0], axis=0)
    regular = variable & np.any(p != p[0], axis=0)
    n_degenerate = int((~regular).sum())
    pcc = None
    if variable.any():
        # Constant predictions contribute zero to the sum and retain their weight.
        corr = (_unit_columns(y[:, regular]) * _unit_columns(p[:, regular])).sum(axis=0)
        pcc = float(np.clip(corr, -1, 1).sum() / variable.sum())
    with np.errstate(over="raise", invalid="raise"):
        try:
            mse = float(np.mean(np.square(y - p)))
        except FloatingPointError as exc:
            raise ValueError("MSE exceeds float64 range") from exc
    return pcc, mse, n_degenerate


def score(patient, sample, truth, pred):
    """Average sample metrics per patient. Omit undefined PCCs only from PCC."""
    patients = _ids(patient, "patient")
    samples = _ids(sample, "sample")
    if len(patients) == 0 or len(samples) != len(patients):
        raise ValueError("expected aligned, nonempty patient and sample IDs")
    y = _matrix(truth, len(patients))
    p = _matrix(pred, len(patients))
    if y.shape != p.shape:
        raise ValueError("truth and pred must have the same shape")

    owners = {}
    rows = {}
    for i, (pid, sid) in enumerate(zip(patients, samples)):
        if owners.setdefault(sid, pid) != pid:
            raise ValueError("a sample cannot belong to multiple patients")
        rows.setdefault(pid, {}).setdefault(sid, []).append(i)

    result = {}
    for pid, by_sample in rows.items():
        metrics = [_sample_score(y[idx], p[idx]) for idx in by_sample.values()]
        pccs = [r for r, _, _ in metrics if r is not None]
        result[pid] = {
            "pcc": float(np.mean(pccs)) if pccs else None,
            "mse": sum(mse / len(metrics) for _, mse, _ in metrics),
            "n_degenerate": sum(count for _, _, count in metrics),
        }
    return result
