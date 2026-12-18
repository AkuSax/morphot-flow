"""Panel selection, ridge fits from accumulated statistics, scoring and tuning.

Scoring identity used throughout (exact, not an approximation): with features Z_t centred
per slide, predictions P = Z_t W are centred, so for gene g
  sum_n P_ng Yc_ng = W[:,g] . C_t[:,g]   and   sum_n P_ng^2 = W[:,g]' G_t W[:,g],
where C_t = Z_t'Y_t and the centred sum of squares of Y_t comes from s1, s2.
This is the Pearson correlation of core.eval.correlations, computed without dense RNA.
"""
from collections import OrderedDict

import numpy as np

from core.eval import panel as core_panel

from .config import LINEAR_ALPHAS, PANEL_SIZE, RFF_ALPHAS, RFF_LENGTHSCALES, COMPARATORS
from .store import feature_keys


def safe(key):
    return key.replace("|", "_")


def groups_of(store, slides):
    by = OrderedDict()
    for s in sorted(slides):
        by.setdefault(str(store[s]["study"]), []).append(s)
    return by


def comparator_settings(name):
    """Grid of (feature key, alpha) for one comparator name, in deterministic order."""
    if name in COMPARATORS and not COMPARATORS[name][1]:
        return [(name, a) for a in LINEAR_ALPHAS]
    if name in COMPARATORS:
        return [(f"{name}|l{ell:g}", a) for ell in RFF_LENGTHSCALES for a in RFF_ALPHAS]
    raise KeyError(name)


class Fitter:
    """Fits and scores on a store. Everything is memoised by training set and setting."""

    def __init__(self, store, weighting="pooled"):
        if weighting not in {"pooled", "slide"}:
            raise ValueError("weighting must be pooled or slide")
        self.store = store
        self.weighting = weighting
        self._panel = {}
        self._fit = {}

    def panel(self, train):
        key = tuple(sorted(train))
        if key not in self._panel:
            if not key:
                raise ValueError("need training slides")
            variances = {s: self.store[s]["v"] for s in key}
            self._panel[key] = core_panel(list(key), variances, PANEL_SIZE)
        return self._panel[key]

    def fit(self, train, key, alpha):
        """Return (W, panel index). Only training slides' statistics are touched."""
        tkey = tuple(sorted(train))
        memo = (tkey, key, float(alpha))
        if memo in self._fit:
            return self._fit[memo]
        if len(tkey) < 2:
            raise ValueError("need at least two training slides")
        P = self.panel(tkey)
        s = safe(key)
        p = self.store[tkey[0]][f"G__{s}"].shape[0]
        A = np.zeros((p, p))
        B = np.zeros((p, len(P)))
        if self.weighting == "slide":
            mean_n = np.mean([float(self.store[t]["n"]) for t in tkey])
        for t in tkey:
            c = 1.0 if self.weighting == "pooled" else mean_n / float(self.store[t]["n"])
            A += c * self.store[t][f"G__{s}"]
            B += c * self.store[t][f"C__{s}"][:, P].astype(np.float64)
        A[np.diag_indices(p)] += alpha
        W = np.linalg.solve(A, B)
        self._fit[memo] = (W, P)
        return W, P

    def score(self, test, key, W, P):
        """Per-gene Pearson r on the panel, degenerate count, and predictions (N by 100)."""
        s = safe(key)
        Z = self.store[test][f"Z__{s}"].astype(np.float64)
        pred = Z @ W
        C = self.store[test][f"C__{s}"][:, P].astype(np.float64)     # p by panel genes
        G = self.store[test][f"G__{s}"]
        num = np.einsum("jg,jg->g", W, C)
        pss = np.einsum("jg,jk,kg->g", W, G, W)
        yss = self.store[test]["ss"][P]
        den2 = np.maximum(pss, 0.0) * yss
        valid = np.sqrt(den2) > 1e-11
        r = np.zeros(len(P))
        r[valid] = num[valid] / np.sqrt(den2[valid])
        return r, int((~valid).sum()), pred

    def slide_pcc(self, test, key, W, P):
        r, nd, _ = self.score(test, key, W, P)
        return float(r.mean()), nd


def loso_setting_scores(fitter, train, key, alpha):
    """Inner leave-one-study-out on training slides. Panel recomputed in every inner fold."""
    groups = groups_of(fitter.store, train)
    if len(groups) < 2:
        raise ValueError("inner LOSO needs at least two training studies")
    per_group = OrderedDict()
    for g, members in groups.items():
        inner = [s for s in train if s not in members]
        W, P = fitter.fit(inner, key, alpha)
        per_group[g] = float(np.mean([fitter.slide_pcc(s, key, W, P)[0] for s in members]))
    return float(np.mean(list(per_group.values()))), per_group


def tune(fitter, train, name):
    """Pick the comparator setting with the best inner LOSO mean. Ties go to grid order."""
    best = None
    table = []
    for key, alpha in comparator_settings(name):
        score, _ = loso_setting_scores(fitter, train, key, alpha)
        table.append((key, alpha, score))
        if best is None or score > best[2] + 1e-15:
            best = (key, alpha, score)
    return {"key": best[0], "alpha": best[1], "inner_score": best[2]}, table


def nested_choice(fitter, train, names):
    """Choose a comparator from inner scores only. Each inner held-out study gets its own tuning."""
    groups = groups_of(fitter.store, train)
    if len(groups) < 3:
        raise ValueError("nested selection needs at least three training studies")
    scores = {}
    for name in names:
        per_group = []
        for g, members in groups.items():
            inner = [s for s in train if s not in members]
            setting, _ = tune(fitter, inner, name)
            W, P = fitter.fit(inner, setting["key"], setting["alpha"])
            per_group.append(np.mean([fitter.slide_pcc(s, setting["key"], W, P)[0] for s in members]))
        scores[name] = float(np.mean(per_group))
    chosen = max(names, key=lambda n: (scores[n], -names.index(n)))
    return chosen, scores


def pilot_fixed(name):
    """Settings fixed in advance (no tuning): the pilot alpha of 100 for each linear key."""
    return (name, 100.0)
