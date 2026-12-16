"""Low-memory evaluation helpers. All inputs to prediction must exclude test RNA."""
import numpy as np


def loso(studies, donors=None):
    """Yield complete groups. Donors must be canonical, globally scoped IDs or None."""
    if len(set(studies.values())) < 2 or not all(studies.values()):
        raise ValueError("need at least two named studies")
    donors = donors or {}
    for group in sorted(set(studies.values())):
        test = sorted(i for i in studies if studies[i] == group)
        train = sorted(set(studies) - set(test))
        def known(rows):
            return {donors[i] for i in rows if donors.get(i)}
        if known(train) & known(test):
            raise ValueError("donor overlap across studies")
        yield group, train, test


def panel(train, variances, n=100):
    """One row per slide. Columns follow the frozen, sorted assay universe."""
    if not train or len(set(train)) != len(train):
        raise ValueError("need unique training slide IDs")
    v = np.stack([variances[i] for i in train]).astype(float)
    if v.ndim != 2 or not 0 < n <= v.shape[1] or not np.isfinite(v).all() or (v < 0).any():
        raise ValueError("invalid variance matrix or panel size")
    return np.argsort(-v.mean(axis=0), kind="stable")[:n]


def center(x):
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or len(x) < 2 or not x.shape[1] or not np.isfinite(x).all():
        raise ValueError("need finite 2D matrix with at least two rows")
    return x - x.mean(axis=0)


def zscore(x):
    z = center(x)
    s = z.std(axis=0)
    return z / np.where(s < 1e-10, 1., s)


def predict(train, test, features, train_y, alpha=100.):
    """Per-slide feature standardization and centered training targets."""
    if set(train) != set(train_y) or test in train or len(set(train)) != len(train):
        raise ValueError("supply training labels only, exactly once")
    if not train or not np.isfinite(alpha) or alpha <= 0:
        raise ValueError("invalid training set or alpha")
    if any(len(features[i]) != len(train_y[i]) for i in train):
        raise ValueError("training row mismatch")
    x = np.vstack([zscore(features[i]) for i in train])
    y = np.vstack([center(train_y[i]) for i in train])
    w = np.linalg.solve(x.T @ x + alpha * np.eye(x.shape[1]), x.T @ y)
    return zscore(features[test]) @ w


def correlations(y, pred):
    """Return per-gene within-slide PCC and the count of degenerate pairs."""
    a, b = center(y), center(pred)
    if a.shape != b.shape:
        raise ValueError("incompatible target and prediction")
    den = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    valid = den > 1e-11
    r = np.divide((a*b).sum(axis=0), den, out=np.zeros_like(den), where=valid)
    return r, int((~valid).sum())


def paired(studies, baseline, candidate):
    """One organ. Enforce a shared slide set and give each study equal weight."""
    if not studies or set(studies) != set(baseline) or set(studies) != set(candidate):
        raise ValueError("unpaired slide IDs")
    out = {}
    for group in sorted(set(studies.values())):
        delta = [candidate[i]-baseline[i] for i in studies if studies[i] == group]
        if not all(np.isfinite(x) for x in delta):
            raise ValueError("invalid score")
        out[group] = float(np.mean(delta))
    return out, float(np.mean(list(out.values())))
