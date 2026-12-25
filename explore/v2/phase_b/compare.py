"""One retrospective direction. Use only after coverage and provenance checks."""
import numpy as np
from .acquired import predict, prepare
from .windows import cell_rows, DRAWS


def corr(x, y):
    x, y = x - x.mean(0), y - y.mean(0)
    scale = np.linalg.norm(x, axis=0) * np.linalg.norm(y, axis=0)
    return np.divide((x * y).sum(0), scale, out=np.zeros_like(scale), where=scale > 1e-9)


def compare(plan, half, cell_um, counts, features, public, panel, seed):
    """Return individual draw records. No inference or filtering on outcomes."""
    selection = cell_rows(plan, half, cell_um)
    target = selection["target"]
    if len(target) < 2 or len(selection["random"]) != DRAWS:
        raise ValueError("incomplete direction")
    if not np.isfinite(public).all() or not np.isfinite(features).all():
        raise ValueError("invalid predictors")
    designs = [selection["vopt"], *selection["random"]]
    records = []
    for draw, windows in enumerate(designs):
        fit, pred = predict(counts, features, public, windows, target, panel, seed)
        # Score only after the fit. Reuse the same scoring halves for every arm.
        if draw == 0:
            _, b, c = prepare(counts, target, panel, seed, scoring=True)
            rel = corr(b, c)
            good = rel >= .10

        def score(values):
            raw = (corr(values, b) + corr(values, c)) / 2
            corrected = float((raw[good] / np.sqrt(rel[good])).mean()) if good.any() else None
            return dict(raw=float(raw.mean()), corrected=corrected)

        records.append(dict(arm="random" if draw else "vopt", draw=draw,
                            cells=list(map(len, windows)), transcripts=int(counts[np.concatenate(windows)].sum()),
                            status=fit.status, reason=fit.reason, failures=fit.failures, **score(pred)))
    return dict(half=half, genes=int(good.sum()), public=score(public[target]), records=records,
                gain=records[0]["corrected"] - sum(r["corrected"] for r in records[1:]) / DRAWS
                if good.any() else None)
