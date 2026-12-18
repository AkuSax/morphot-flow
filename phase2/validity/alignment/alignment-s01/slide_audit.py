"""Leave-one-slide-out split enumeration and donor-disjoint slide probe (alignment-s01).

Distinguishes slide predictability (features encoding slide identity) from prediction bias
(systematic error on downstream RNA targets). Never fits on real frozen features here; real
probe execution remains pending user encoder selection.
"""
import numpy as np


def enumerate_loso_splits(records):
    """Enumerate leave-one-slide-out splits with strict donor-level exclusion.

    Each record is a dict with keys: ``code``, ``tma``, ``group``, ``donor``, ``tiles``.
    Removes EVERY sample of every held-out donor from training, including samples on other slides.
    """
    if not records:
        raise ValueError("records must be non-empty")
    required = {"code", "tma", "group", "donor", "tiles"}
    for r in records:
        if not required.issubset(r):
            raise ValueError(f"record missing keys: {sorted(required - set(r))}")

    slides = sorted({r["tma"] for r in records})
    out = []
    for slide in slides:
        test_s = [r for r in records if r["tma"] == slide]
        test_d = {r["donor"] for r in test_s}
        cross_removed = [r for r in records if r["tma"] != slide and r["donor"] in test_d]
        train_s = [r for r in records if r["donor"] not in test_d]
        train_d = {r["donor"] for r in train_s}
        if test_d & train_d:
            raise AssertionError("donor leakage detected")

        def by_group(rows, grp):
            return {r["donor"] for r in rows if r["group"] == grp}

        tr_i, tr_c, tr_o = by_group(train_s, "IPF"), by_group(train_s, "Control"), by_group(train_s, "Other ILD")
        te_i, te_c, te_o = by_group(test_s, "IPF"), by_group(test_s, "Control"), by_group(test_s, "Other ILD")
        out.append(dict(
            held_out_tma=slide,
            test_samples=len(test_s),
            test_donors=dict(IPF=len(te_i), Control=len(te_c), Other_ILD=len(te_o), total=len(test_d)),
            test_tiles=sum(r["tiles"] for r in test_s),
            cross_slide_samples_removed=len(cross_removed),
            train_samples=len(train_s),
            train_donors=dict(IPF=len(tr_i), Control=len(tr_c), Other_ILD=len(tr_o), total=len(train_d)),
            train_ipf_control_donors=len(tr_i) + len(tr_c),
            train_tiles_ipf_control=sum(r["tiles"] for r in train_s if r["group"] in ("IPF", "Control")),
            feasible_4v8=bool(len(tr_i) >= 4 and len(tr_c) >= 4),
            max_balanced_per_arm=min(len(tr_i), len(tr_c)),
        ))
    return out


def cramers_v_from_table(table):
    """Compute chi-square statistic and Cramer's V from a non-negative 2D count table."""
    obs = np.asarray(table, dtype=np.float64)
    if obs.ndim != 2 or (obs < 0).any() or obs.sum() == 0:
        raise ValueError("table must be a non-negative 2D array with positive sum")
    n = obs.sum()
    row_s = obs.sum(axis=1, keepdims=True)
    col_s = obs.sum(axis=0, keepdims=True)
    exp = row_s * col_s / n
    nz = exp > 0
    chi2 = float(((obs[nz] - exp[nz]) ** 2 / exp[nz]).sum())
    k = min(obs.shape) - 1
    v = float(np.sqrt(chi2 / (n * k))) if k > 0 else 0.0
    return dict(chi2=chi2, cramers_v=v, n=int(n))


def donor_disjoint_slide_probe(X, slides, donors, n_perm=200, seed=0):
    """Leave-one-donor-out nearest-centroid slide classifier with donor-level permutation null.

    Evaluates balanced accuracy across unique slides. Under the null hypothesis, slide labels
    are permuted across donor-level units (preserving within-donor correlation).
    """
    X = np.asarray(X, dtype=np.float64)
    slides = np.asarray(slides)
    donors = np.asarray(donors)
    if X.ndim != 2 or len(X) != len(slides) or len(X) != len(donors):
        raise ValueError("X, slides, and donors must have matching length")
    if n_perm < 1:
        raise ValueError("n_perm must be >= 1")
    uniq_donors = np.unique(donors)
    uniq_slides = np.unique(slides)
    if len(uniq_donors) < 3 or len(uniq_slides) < 2:
        raise ValueError("need at least 3 donors and 2 slides")

    def _lodo_bal_acc(y):
        preds = np.empty_like(y)
        for d in uniq_donors:
            te = donors == d
            tr = ~te
            # Standardize inside training fold only
            mu = X[tr].mean(axis=0)
            sd = X[tr].std(axis=0)
            sd = np.where(sd > 0, sd, 1.0)
            Xtr = (X[tr] - mu) / sd
            Xte = (X[te] - mu) / sd
            present = np.unique(y[tr])
            cents = np.stack([Xtr[y[tr] == s].mean(axis=0) for s in present], axis=0)
            dists = np.linalg.norm(Xte[:, None, :] - cents[None, :, :], axis=2)
            preds[te] = present[np.argmin(dists, axis=1)]
        recalls = []
        for s in uniq_slides:
            m = y == s
            if m.any():
                recalls.append(float((preds[m] == s).mean()))
        return float(np.mean(recalls))

    obs = _lodo_bal_acc(slides)
    rng = np.random.default_rng(seed)
    # One primary slide label per donor for permutation (first observed in sample order)
    donor_slides = np.array([slides[donors == d][0] for d in uniq_donors])
    null_vals = np.empty(n_perm, dtype=np.float64)
    for p in range(n_perm):
        perm = rng.permutation(donor_slides)
        mapping = dict(zip(uniq_donors, perm))
        y_perm = np.array([mapping[d] for d in donors])
        null_vals[p] = _lodo_bal_acc(y_perm)
    p_val = float((1 + (null_vals >= obs).sum()) / (1 + n_perm))
    return dict(
        observed_balanced_acc=round(obs, 4),
        chance_balanced_acc=round(1.0 / len(uniq_slides), 4),
        null_mean=round(float(null_vals.mean()), 4),
        null_p95=round(float(np.percentile(null_vals, 95)), 4),
        perm_p_value=round(p_val, 4),
        n_donors=int(len(uniq_donors)),
        n_slides=int(len(uniq_slides)),
        n_perm=int(n_perm),
        interpretation="slide predictability only; does not by itself establish RNA prediction bias",
    )
