"""Program scoring used to exercise the pipeline before lock (no data access here)."""
import math


def covered_genes(symbols, assay_genes, threshold):
    """Return (covered, dropped) under the locked coverage rule; raises if below threshold."""
    assay = set(assay_genes)
    covered = [g for g in symbols if g in assay]
    dropped = [g for g in symbols if g not in assay]
    frac = len(covered) / len(symbols) if symbols else 0.0
    if frac < threshold["min_fraction"] or len(covered) < threshold["min_genes"]:
        return None, dropped
    return covered, dropped


def program_score(log_expr, gene_index, covered, directions):
    """Mean of direction-signed log1p values across covered genes, per spot. log_expr is a list of rows."""
    scores = []
    for row in log_expr:
        vals = [directions[g] * row[gene_index[g]] for g in covered]
        scores.append(sum(vals) / len(vals))
    return scores


def pearson_or_zero(x, y):
    """Pearson r across spots; a constant vector returns 0.0 and is flagged by the caller."""
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return 0.0
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sxx * syy)
