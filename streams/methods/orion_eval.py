"""Stage 2a measures on Orion: protein classes, composition agreement, and the primary endpoint.

The primary endpoint asks whether Phikon predicts protein-derived composition beyond the CellViT
composition. It is scored through the Stage 1 machinery itself (`streams.methods.nonlinear_eval`),
so the baseline families, their grids, the image arm and the leave-one-out structure match Stage 1
exactly; patients take the place of studies. Nothing here edits a locked file.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from streams.methods import nonlinear_eval as nl

CKPT_STUDY_WEIGHT = {"SAM-H-x40": 6 / 8, "256-x40": 2 / 8}   # Step 0: equal weight over 8 studies
EPITHELIAL = ("Pan-CK", "E-cadherin")
IMMUNE = ("CD45", "CD3e", "CD4", "CD8a", "CD20", "CD68", "CD163")
STROMAL = ("SMA", "CD31")
CLASSES = ("Epithelial", "Immune", "Stromal")
GROUPS = CLASSES + ("ambiguous", "none")
RANGE_DROP = 1 / math.e                                       # error correlation falls below this
MAX_DIP = 0.9                                                 # the fitted density must fall this far between modes
MIN_SHARE = 0.001                                             # and the bright component must not be empty


# ------------------------------------------------------------------ protein classes
def otsu_threshold(v):
    """Otsu's cut on a histogram: always defined, deterministic, no convergence to fail."""
    h, e = np.histogram(v, 256)
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h); w1 = w0[-1] - w0
    s0 = np.cumsum(h * c); tot = s0[-1]
    m0 = s0 / np.maximum(w0, 1); m1 = (tot - s0) / np.maximum(w1, 1)
    between = w0[:-1] * w1[:-1] * (m0[:-1] - m1[:-1]) ** 2
    return float(c[int(np.argmax(between))])


def positive(x, seed=nl.SEED, method="gmm_valley"):
    """Two-component Gaussian mixture on log intensity; True for the brighter component.

    Returns (flags, quality). The fit is refused, and every cell called negative, when the mixture
    does not converge, when the bright component is empty, or when the fitted density has no real
    valley between the two means: a two-component fit splits unimodal data happily, and a split is
    not a threshold. A refused marker never silently becomes a positive call.
    """
    from sklearn.mixture import GaussianMixture
    v = np.log1p(np.clip(np.asarray(x, float), 0, None)).reshape(-1, 1)
    q = {"n": int(len(v)), "ok": False, "reason": "", "gap_sd": float("nan"), "share": float("nan"),
         "method": method}
    if len(v) < 50 or float(v.std()) < 1e-9:
        q["reason"] = "too few cells or no spread"
        return np.zeros(len(v), bool), q
    if method == "otsu":
        thr = otsu_threshold(v.ravel()); flags = v.ravel() > thr
        q.update(threshold=thr, share=float(flags.mean()))
        if not (MIN_SHARE <= q["share"] <= 1 - MIN_SHARE):
            q["reason"] = "every cell on one side of the cut"
            return np.zeros(len(v), bool), q
        q["ok"] = True
        return flags, q
    if method != "gmm_valley":
        raise ValueError(method)
    g = GaussianMixture(2, random_state=seed, n_init=2).fit(v)
    mu = g.means_.ravel(); sd = np.sqrt(g.covariances_.ravel())
    hot = int(np.argmax(mu)); flags = g.predict(v) == hot
    pooled = float(np.sqrt((sd ** 2).mean())) or 1e-9
    lo, hi = float(min(mu)), float(max(mu))
    grid = np.linspace(lo, hi, 201).reshape(-1, 1)
    dens = np.exp(g.score_samples(grid))
    dip = float(dens.min() / max(min(dens[0], dens[-1]), 1e-300))
    q.update(converged=bool(g.converged_), gap_sd=float(abs(mu[1] - mu[0]) / pooled),
             share=float(flags.mean()), dip=dip)
    if not g.converged_:
        q["reason"] = "mixture did not converge"
    elif not (MIN_SHARE <= q["share"] <= 1 - MIN_SHARE):
        q["reason"] = "bright component empty or everything"
    elif dip > MAX_DIP:
        q["reason"] = "components not separated: no valley between them"
    else:
        q["ok"] = True
    return (flags if q["ok"] else np.zeros(len(v), bool)), q


def classify(table, markers=None, method="gmm_valley"):
    """Protein classes, with marker-negative and ambiguous cells named rather than absorbed.

    Epithelial: an epithelial marker and no immune marker. Immune: the reverse. Stromal: neither
    panel positive but SMA or CD31 positive. ambiguous: both panels positive. none: nothing
    positive at all, including every cell whose markers were all refused.
    """
    markers = markers or {}
    first = next(iter(markers.values())) if markers else np.asarray(table[EPITHELIAL[0]])
    n = len(first)
    flags, quality = {}, {}
    for m in EPITHELIAL + IMMUNE + STROMAL:
        if m in markers:
            flags[m] = np.asarray(markers[m], bool)
        else:
            flags[m], quality[m] = positive(table[m], method=method)
    any_of = lambda names: np.logical_or.reduce([flags[m] for m in names])
    ep, im, st = any_of(EPITHELIAL), any_of(IMMUNE), any_of(STROMAL)
    lab = np.full(n, "none", dtype=object)
    lab[~ep & ~im & st] = "Stromal"
    lab[ep & ~im] = "Epithelial"
    lab[im & ~ep] = "Immune"
    lab[ep & im] = "ambiguous"
    share = {k: float((lab == k).mean()) for k in GROUPS}
    refused = sorted(m for m, q in quality.items() if not q["ok"])
    share["markers_refused"] = refused
    panels = {"Epithelial": EPITHELIAL, "Immune": IMMUNE, "Stromal": STROMAL}
    share["panels_lost"] = sorted(c for c, ms in panels.items() if all(m in refused for m in ms))
    share["classes_absent"] = sorted(c for c in CLASSES if share[c] == 0.0)
    share["usable"] = not share["panels_lost"] and not share["classes_absent"]
    return lab, share


class UnusableTarget(RuntimeError):
    """A protein class that no marker can report, or that no cell carries."""


def check_targets(F, names, min_spots=1):
    """Refuse a target block holding a column that cannot vary. An absent class is not a zero class."""
    dead = [names[j] for j in range(F.shape[1]) if float(np.nanstd(F[:, j])) < 1e-12]
    if dead:
        raise UnusableTarget(f"constant target columns: {dead}")
    thin = [names[j] for j in range(F.shape[1]) if int((F[:, j] > 0).sum()) < min_spots]
    if thin:
        raise UnusableTarget(f"target columns with no positive spot: {thin}")
    return True


def resolve(lab, rule):
    """Sensitivity variants for the two explicit groups."""
    out = lab.copy()
    if rule == "drop":
        return out
    if rule == "none_is_stromal":
        out[out == "none"] = "Stromal"; return out
    if rule == "ambiguous_is_epithelial":
        out[out == "ambiguous"] = "Epithelial"; return out
    raise ValueError(rule)


# ------------------------------------------------------------------ spots and fractions
def spot_grid(x0, y0, size_um, pitch=100.0):
    n = int(size_um // pitch)
    c = (np.arange(n) + 0.5) * pitch
    return np.array([(x0 + a, y0 + b) for b in c for a in c])


def fractions(xy_um, labels, spots, radii=(35.0, 150.0), classes=CLASSES):
    """Per-spot class fractions and counts; rows with no cell in a radius stay zero."""
    code = {c: i for i, c in enumerate(classes)}
    keep = np.array([l in code for l in labels])
    pts = np.asarray(xy_um)[keep]; k = np.array([code[l] for l in np.asarray(labels)[keep]])
    tree = cKDTree(pts) if len(pts) else None
    F = np.zeros((len(spots), len(radii) * len(classes))); N = np.zeros((len(spots), len(radii)))
    for a, r in enumerate(radii):
        if tree is None:
            continue
        for j, nb in enumerate(tree.query_ball_point(spots, r)):
            if nb:
                cnt = np.bincount(k[nb], minlength=len(classes))
                F[j, a * len(classes):(a + 1) * len(classes)] = cnt / len(nb); N[j, a] = len(nb)
    return F, N


def agreement(A, B):
    """Mean squared correlation per column: the reliability used in correlated_noise.py."""
    out = []
    for j in range(A.shape[1]):
        x, y = A[:, j] - A[:, j].mean(), B[:, j] - B[:, j].mean()
        d = math.sqrt(float((x * x).sum() * (y * y).sum()))
        out.append(float((x @ y / d) ** 2) if d > 1e-12 else np.nan)
    return float(np.nanmean(out)), out


def error_range(spots, err, edges=(0, 100, 200, 400, 700, 1100)):
    """Distance at which the correlation of the error falls below 1/e."""
    e = np.asarray(err, float); e = (e - e.mean(0)) / np.where(e.std(0) < 1e-12, 1, e.std(0))
    d = np.linalg.norm(spots[:, None, :] - spots[None, :, :], axis=-1)
    iu = np.triu_indices(len(spots), 1); dd = d[iu]; cc = (e @ e.T)[iu] / e.shape[1]
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (dd >= a) & (dd < b)
        out.append(((a + b) / 2, float(cc[m].mean()) if m.any() else np.nan, int(m.sum())))
    beyond = [c for _, c, _ in out]
    for (mid, c, _), nxt in zip(out, beyond[1:] + [np.nan]):
        if c < RANGE_DROP:
            return mid, out
    return float(edges[-1]), out


# ------------------------------------------------------------------ registration
def one_to_one(a, b, radius_um):
    """Closest-first one-to-one matching, as in Step 0."""
    if not len(a) or not len(b):
        return np.zeros((0, 2), int)
    m = cKDTree(a).sparse_distance_matrix(cKDTree(b), radius_um, output_type="coo_matrix")
    ua, ub, out = set(), set(), []
    for k in np.argsort(m.data, kind="stable"):
        i, j = int(m.row[k]), int(m.col[k])
        if i not in ua and j not in ub:
            ua.add(i); ub.add(j); out.append((i, j))
    return np.array(out, int).reshape(-1, 2)


def registration(cellvit_xy, protein_xy, radius_um=6.0, shifts=((20, 0), (0, 20), (-20, 0), (0, -20), (60, 60))):
    """Matched share, and the same under spatial shifts that should destroy a true registration."""
    n = max(len(cellvit_xy), 1)
    real = len(one_to_one(cellvit_xy, protein_xy, radius_um)) / n
    ctrl = [len(one_to_one(cellvit_xy + np.array(s), protein_xy, radius_um)) / n for s in shifts]
    return {"matched": float(real), "shifted_max": float(max(ctrl)),
            "shifted": [float(c) for c in ctrl], "excess": float(real - max(ctrl))}


def registration_by_checkpoint(by_ckpt, protein_xy, **kw):
    """Each checkpoint's nuclei are registered against the protein table on its own.

    A patient is used only where every checkpoint passes, so the two arms are compared on the same
    cells; per-checkpoint numbers are kept so a one-sided failure is visible rather than averaged away.
    """
    out = {c: registration(xy, protein_xy, **kw) for c, xy in by_ckpt.items()}
    out["passes"] = {c: bool(v["matched"] >= 0.70 and v["excess"] >= 0.40) for c, v in out.items()}
    out["all_pass"] = all(out["passes"].values())
    return out


# ------------------------------------------------------------------ bounds and scenarios
def bounds(v, alpha=0.05):
    """One-sided 95% bounds on a mean over patients, and the two-sided interval."""
    from scipy import stats
    v = np.asarray(v, float); n = len(v); se = v.std(ddof=1) / math.sqrt(n)
    t1 = stats.t.ppf(1 - alpha, n - 1); t2 = stats.t.ppf(1 - alpha / 2, n - 1)
    return {"mean": float(v.mean()), "n": n, "ucb": float(v.mean() + t1 * se), "lcb": float(v.mean() - t1 * se),
            "ci": [float(v.mean() - t2 * se), float(v.mean() + t2 * se)]}


def paired_difference(a, b):
    """Bounds on a minus b over the patients both share: the comparator contrast."""
    keys = sorted(set(a) & set(b))
    if not keys:
        raise ValueError("no shared patients")
    return {**bounds([a[k] - b[k] for k in keys]), "patients": keys}


def mixed_scenario(by_ckpt, weights=None):
    """Combine per-checkpoint false gains with the real study weighting (6/8 and 2/8)."""
    w = weights or CKPT_STUDY_WEIGHT
    if set(by_ckpt) != set(w):
        raise ValueError("need a value for each checkpoint")
    return float(sum(w[k] * by_ckpt[k] for k in w))


# ------------------------------------------------------------------ primary endpoint
def tree_cache(root, tag):
    """A cache of its own per run. Refuses a folder already holding another run's trees."""
    import hashlib, json as _json
    from pathlib import Path
    d = Path(root) / hashlib.sha256(tag.encode()).hexdigest()[:16]
    d.mkdir(parents=True, exist_ok=True)
    stamp = d / "fingerprint.json"
    if stamp.is_file():
        if _json.loads(stamp.read_text())["tag"] != tag:
            raise RuntimeError(f"tree cache {d} belongs to another run")
    else:
        stamp.write_text(_json.dumps({"tag": tag}))
    return d


def increment(X, Y, arms, patients, rows, names, cache, workers=4, families=("ridge", "kernel", "trees"),
              rff_d=nl.RFF_D, tag=None, comparator=None, study_of=None, n_panel=None):
    """Stage 1's own procedure with patients in place of studies.

    X: composition columns, Y: protein fraction columns, both stacked over patients.
    arms: name -> {patient: array}. Returns the per-arm gain over the chosen baseline.
    """
    var = {p: np.var(Y[rows[p]], axis=0, ddof=1) for p in patients}
    data = nl.Data(slides=list(patients), study_of=study_of or {p: p for p in patients}, rows=rows,
                   X=np.asarray(X, "f4"), Y=np.asarray(Y, "f4"), genes=np.asarray(names).astype(str),
                   var=var, n_panel=n_panel or Y.shape[1])
    fam = {}
    if "ridge" in families:
        fam["ridge"] = nl.ridge_family(data)
    if "kernel" in families:
        fam["kernel"] = nl.kernel_family(data, rff_d)
    if "trees" in families:
        fam["trees"] = nl.TreeFamily(data, tree_cache(cache, tag or repr(sorted(arms))), workers)
    res = nl.evaluate(data, fam, arms, log=lambda m: None)
    out = {"folds": res["folds"], "summary": {}, "gains": {}}
    for a in arms:
        g = nl.gains(res, a)
        out["gains"][a] = g
        out["summary"][a] = {**nl.paired(g), **bounds(list(g.values()))}
    if comparator and comparator in out["gains"]:
        for a in out["gains"]:
            if a != comparator:
                out["summary"][f"{a}_minus_{comparator}"] = paired_difference(out["gains"][a], out["gains"][comparator])
    return out
