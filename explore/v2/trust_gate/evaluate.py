"""Fit the trust models on HEST, apply them once to the 39 external sections, write results.json. python evaluate.py"""
import json

import numpy as np

import core as K
from core import CACHE, FAMILIES, HERE, IDS, KEEP, NAMES_F, SLIDE, UID

GRID = np.arange(5, 101, 5) / 100
SHOW = (.10, .20, .30, .50, .75, 1.)
ALPHAS = 10. ** np.arange(-4, 3)
GENE = ("coverage", "stability")
ABLATIONS = {"coverage family": ("coverage",), "stability family": ("stability",), "coverage + stability (no slide)": GENE, "shift family": ("shift",), "ensemble family": ("ensemble",),
             "matched history family": ("matched",), "all slide families": SLIDE, "no slide + shift": (*GENE, "shift"), "no slide + ensemble": (*GENE, "ensemble"),
             "no slide + matched": (*GENE, "matched"), "all minus coverage": ("stability", *SLIDE), "all minus stability": ("coverage", *SLIDE), "all": tuple(FAMILIES)}


# ---------- pieces with unit tests ----------

def curve(score, value, grid=GRID):
    """Mean value of the best-scored fraction. Ties get the mean value of their group, the expectation under random tie-breaking."""
    order = np.argsort(-score, kind="stable")
    s, v = score[order], value[order].astype(float)
    start = np.r_[0, np.flatnonzero(np.diff(s)) + 1]
    size = np.diff(np.r_[start, len(s)])
    v = np.repeat(np.add.reduceat(v, start) / size, size)
    k = np.maximum(np.ceil(np.round(np.asarray(grid) * len(v), 9)).astype(int), 1)
    return np.cumsum(v)[k - 1] / k


def blocks(meta):
    """Connected components of sections that share a donor or a glass slide inside a study. {section: block number}"""
    root = {m["id"]: m["id"] for m in meta}

    def find(a):
        while root[a] != a:
            a = root[a]
        return a
    first = {}
    for m in meta:
        for kind in ("donor", "slide"):
            if m[kind] not in (None, ""):
                key = (m["study"], kind, m[kind])
                root[find(m["id"])] = find(first.setdefault(key, m["id"]))
    tops = sorted({find(i) for i in root})
    return {i: tops.index(find(i)) for i in root}


def average(values, group):
    """{section: number or array} -> {study: mean over blocks of the mean over sections}; sections without a value (None) are left out."""
    tree = {}
    for i, v in values.items():
        if v is not None:
            tree.setdefault(group[i][0], {}).setdefault(group[i][1], []).append(v)
    return {u: np.mean([np.mean(s, 0) for s in b.values()], 0) for u, b in sorted(tree.items())}


def signflip(d):
    d = np.asarray(d, float)
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((signs @ d >= d.sum() - 1e-12).mean())


def ranks(x):
    from scipy.stats import rankdata
    return rankdata(x)


def spearman(a, b):
    a, b = ranks(a), ranks(b)
    return float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else 0.


def auroc(score, y):
    n = y.sum()
    return None if n in (0, len(y)) else float((ranks(score)[y].sum() - n * (n + 1) / 2) / n / (len(y) - n))


def auprc(score, y):
    from sklearn.metrics import average_precision_score
    return None if y.sum() in (0, len(y)) else float(average_precision_score(y, score))


class Ridge:
    """Weighted ridge on standardized features. Missing values get the training median and a flag, all from HEST."""

    def __init__(self, cols, alpha):
        self.cols, self.alpha = list(cols), alpha

    def _x(self, X):
        X = X[:, self.cols]
        return np.hstack([np.where(np.isfinite(X), X, self.med), ~np.isfinite(X[:, self.miss])])

    def fit(self, X, y, w):
        Q = X[:, self.cols]
        self.med, self.miss = np.nanmedian(Q, 0), np.flatnonzero(~np.isfinite(Q).all(0))
        A, w = self._x(X), w / w.sum()
        self.m = w @ A
        self.s = np.maximum(np.sqrt(w @ (A - self.m) ** 2), 1e-9)
        A, self.b0 = (A - self.m) / self.s, w @ y
        self.b = np.linalg.solve((A * w[:, None]).T @ A + self.alpha * np.eye(A.shape[1]), (A * w[:, None]).T @ (y - self.b0))
        return self

    def predict(self, X):
        return (self._x(X) - self.m) / self.s @ self.b + self.b0


class Trees:
    def __init__(self, cols, logistic=False):
        from sklearn.ensemble import HistGradientBoostingClassifier as C, HistGradientBoostingRegressor as R
        self.cols, self.logistic = list(cols), logistic
        self.f = (C if logistic else R)(max_iter=200, learning_rate=.05, max_leaf_nodes=15, min_samples_leaf=200, l2_regularization=1., early_stopping=False, random_state=0)

    def fit(self, X, y, w):
        self.f.fit(X[:, self.cols], y, sample_weight=w / w.mean())
        return self

    def predict(self, X):
        return self.f.predict_proba(X[:, self.cols])[:, 1] if self.logistic else self.f.predict(X[:, self.cols])


# ---------- data ----------

def cols(families):
    return [NAMES_F.index(f) for q in families for f in FAMILIES[q]]


def accuracy_of(i):
    """Per gene: raw r (all counts), noise-corrected r (NaN below reliability 0.10) of every arm, mean over halves."""
    z, out = np.load(CACHE / f"outcomes/{i}.npz"), {}
    halves = [q for q in "01" if f"{q}|rel" in z]
    for a in {k.split("|")[1] for k in z.files if "|" in k} - {"rel"}:
        out[a] = np.mean([z[f"{q}|{a}"][0] for q in halves], 0)
        c = np.stack([np.where(z[f"{q}|rel"] >= .10, z[f"{q}|{a}"][1] / np.sqrt(np.maximum(z[f"{q}|rel"], .10)), np.nan) for q in halves])
        n = np.isfinite(c).sum(0)
        out[f"{a}*"] = np.where(n > 0, np.nansum(c, 0) / np.maximum(n, 1), np.nan)
    return z["g"], out


def load(ids):
    X, R, E = {}, {}, {}
    for i in ids:
        f = np.load(CACHE / f"features/{i}.npz")
        g, R[i] = accuracy_of(i)
        assert np.array_equal(g, f["g"])
        X[i], R[i]["g"] = f["X"], g
        if "every" in f:
            E[i] = f["every"]
    return X, R, E


def weights(ids, unit, n):
    """Equal units, then sections, then genes."""
    return np.concatenate([np.full(n[i], 1 / n[i] / sum(unit[j] == unit[i] for j in ids)) for i in ids])


def fit_hest(make, families, X, R, label="public", ids=None):
    ids, unit = ids or IDS, dict(zip(IDS, UID))
    x, y, w = np.concatenate([X[i] for i in ids]), np.concatenate([label_of(R[i], label) for i in ids]), weights(ids, unit, {i: len(X[i]) for i in ids})
    ok = np.isfinite(y)
    return make(cols(families)).fit(x[ok], y[ok], w[ok])


def label_of(r, label):
    if label == "gap":
        return r["within"] - r["public"]
    if label == "gap300":
        return r["cal300"] - r["public"]
    if label == "reliable":
        return (r["public"] >= .15).astype(float)
    return r[label]


def hest_cv(make, families, X, R):
    """Leave one unit out on HEST: mean AUAC over units. Section histories already leave the target unit out; they may contain the other training units."""
    unit, got = dict(zip(IDS, UID)), {}
    for u in range(len(K.NAMES)):
        m = fit_hest(make, families, X, R, ids=[i for i in IDS if unit[i] != u])
        got[u] = np.mean([curve(m.predict(X[i]), R[i]["public"]).mean() for i in IDS if unit[i] == u])
    return float(np.mean(list(got.values())))


# ---------- the evaluation ----------

def table(scores, value, group, picks=None):
    """scores: {section: vector}, value: {section: vector, NaN = not evaluated} -> curve and rank correlation per study."""
    C, S = {}, {}
    for i, s in scores.items():
        ok = np.isfinite(value[i])
        enough = ok.sum() >= 15
        C[i] = curve(s[ok], value[i][ok]) if enough else None
        S[i] = spearman(s[ok], value[i][ok]) if enough else None
    c, r = average(C, group), average(S, group)
    m = np.mean(list(c.values()), 0)
    at = [int(np.argmin(np.abs(GRID - q))) for q in SHOW]
    return dict(curve={f"{q:.0%}": float(m[k]) for q, k in zip(SHOW, at)}, auac=float(m.mean()), aurc=float(1 - m.mean()), spearman=float(np.mean(list(r.values()))),
                by_study={u: dict(auac=float(v.mean()), spearman=float(r[u]), curve={f"{q:.0%}": float(v[k]) for q, k in zip(SHOW, at)}) for u, v in c.items()},
                sections={i: float(v.mean()) for i, v in C.items() if v is not None})


def compare(a, b, group, draws=10000):
    """Paired difference in AUAC. Interval: bootstrap of studies, then of blocks inside each."""
    us = sorted(a["by_study"])
    d = np.array([a["by_study"][u]["auac"] - b["by_study"][u]["auac"] for u in us])
    per = {}
    for i in a["sections"]:
        per.setdefault(group[i][0], {}).setdefault(group[i][1], []).append(a["sections"][i] - b["sections"][i])
    B, rng = [np.array([np.mean(x) for x in per[u].values()]) for u in us], np.random.default_rng(0)
    drawn = np.stack([b[rng.integers(len(b), size=(draws, len(us), len(b)))].mean(2) for b in B], 2)            # draws x places x studies
    boot = np.take_along_axis(drawn, rng.integers(len(us), size=(draws, len(us), 1)), 2).mean((1, 2))
    return dict(gain=float(d.mean()), low=float(np.quantile(boot, .025)), high=float(np.quantile(boot, .975)), wins=int((d > 1e-12).sum()), studies=len(us), p=signflip(d))


def classify(scores, label, group):
    A, P, B = {}, {}, {}
    for i, s in scores.items():
        ok = np.isfinite(label[i])
        y = label[i][ok] > .5
        A[i], P[i], B[i] = auroc(s[ok], y), auprc(s[ok], y), float(y.mean()) if 0 < y.sum() < len(y) else None
    a, p, b = (average(x, group) for x in (A, P, B))
    m = lambda x: float(np.mean(list(x.values())))
    return dict(auroc=m(a), auprc=m(p), prevalence=m(b), studies=len(a), sections=sum(v is not None for v in A.values()), auroc_by_study={u: float(v) for u, v in a.items()})


def calibration(pred, value, group, cut=.15):
    """Predicted against observed raw r, and the rule 'keep a map if its predicted r is at least the cut'."""
    out = {}
    for i in pred:
        p, v = pred[i], value[i]
        k = p >= cut
        out[i] = np.array([p.mean() - v.mean(), np.abs(p - v).mean(), np.polyfit(p, v, 1)[0], k.mean(), (v[k] >= cut).mean() if k.any() else np.nan, (v >= cut).mean(), v[k].mean() if k.any() else np.nan])
    names = ("bias", "abs_error", "slope", "kept", "precision", "base_rate", "mean_r_kept")
    s = average(out, group)
    return dict(zip(names, np.nanmean(list(s.values()), 0).tolist()), by_study={u: dict(zip(names, np.round(v, 4).tolist())) for u, v in s.items()},
                sections_with_none_kept=int(sum(np.isnan(v[4]) for v in out.values())))


def ece(prob, label, group, bins=10):
    out, brier = {}, {}
    for i in prob:
        b = np.minimum((prob[i] * bins).astype(int), bins - 1)
        out[i] = float(sum(abs(prob[i][b == k].mean() - label[i][b == k].mean()) * (b == k).mean() for k in np.unique(b)))
        brier[i] = float(((prob[i] - label[i]) ** 2).mean())
    return dict(ece=float(np.mean(list(average(out, group).values()))), brier=float(np.mean(list(average(brier, group).values()))))


def external_groups():
    m = json.loads((HERE.parent / "a1_data_audit/manifest.json").read_text(encoding="utf-8"))["retained_sections"]
    meta = [dict(id=x["id"], study=x["study"], donor=x["donor"], slide=x["glass_slide_key"]) for x in m if x["id"] in set(KEEP)]
    b = blocks(meta)
    return {x["id"]: (x["study"], b[x["id"]]) for x in meta}


def choose(X, R):
    """Penalty and model type from HEST only."""
    file = CACHE / "hest_choice.json"                                    # five minutes, mostly trees; delete the file to repeat
    if file.exists():
        return tuple(json.loads(file.read_text()))
    log = {f"ridge {a:g}": hest_cv(lambda c, a=a: Ridge(c, a), tuple(FAMILIES), X, R) for a in ALPHAS}
    log["trees"] = hest_cv(Trees, tuple(FAMILIES), X, R)
    alpha = max(ALPHAS, key=lambda a: log[f"ridge {a:g}"])
    out = float(alpha), "trees" if log["trees"] > log[f"ridge {alpha:g}"] else "ridge", log
    file.write_text(json.dumps(out))
    return out


def swapped(X, R, E, group):
    """Features of every external section with the slide families taken from slides of the other studies: one table per wrong study."""
    k, out = cols(SLIDE), {i: [] for i in X}
    for i in X:
        for u in sorted({g[0] for g in group.values()} - {group[i][0]}):
            j = sorted(q for q in X if group[q][0] == u)[0]
            Q = X[i].copy()
            Q[:, k] = E[j][R[i]["g"]]
            out[i].append(Q)
    return out


def post_hoc(X, R, E, group, S, model, value):
    """Not in PLAN.md, added after the first reading. Is the gain a property of the gene, of the tissue or of the slide?

    other studies' mean: slide features averaged over one slide of each other study, so they are a smooth gene-level prior.
    sibling: slide features of the other donor/glass-slide blocks of the same study (score averaged over their slides); studies with one block drop out.
    """
    k, out = cols(SLIDE), {}

    def swap(i, F):
        Q = X[i].copy()
        Q[:, k] = F[R[i]["g"]]
        return model.predict(Q)
    first = {u: sorted(q for q in X if group[q][0] == u)[0] for u in {g[0] for g in group.values()}}
    with np.errstate(all="ignore"):
        mean = {i: swap(i, np.mean([E[j] for u, j in sorted(first.items()) if u != group[i][0]], 0)) for i in X}
    T, base = {n: table(S[n], value, group) for n in ("combined", "historical mean only", "predicted SD only", "gene-level model (no slide)")}, table(mean, value, group)
    out["mean of other studies' slides"] = dict(auac=base["auac"], combined_gains=compare(T["combined"], base, group), vs_no_slide=compare(base, T["gene-level model (no slide)"], group))
    out["combined vs predicted SD only"] = compare(T["combined"], T["predicted SD only"], group)
    sib = {i: [j for j in sorted(X) if group[j][0] == group[i][0] and group[j][1] != group[i][1]] for i in X}
    ids = [i for i in X if sib[i]]
    C = {i: np.mean([curve(swap(i, E[j])[ok], value[i][ok]) for j in sib[i]], 0) for i in ids for ok in [np.isfinite(value[i])] if ok.sum() >= 15}
    a = dict(by_study={u: dict(auac=float(v.mean())) for u, v in average(C, group).items()}, sections={i: float(v.mean()) for i, v in C.items()})
    cut = lambda t: dict(by_study={u: t["by_study"][u] for u in a["by_study"]}, sections={i: t["sections"][i] for i in a["sections"]})
    m = lambda t: float(np.mean([v["auac"] for v in t["by_study"].values()]))
    out["sibling slide of the same study"] = dict(auac=m(a), combined_same_studies=m(cut(T["combined"])), history_same_studies=m(cut(T["historical mean only"])),
                                                  combined_gains=compare(cut(T["combined"]), a, group), vs_history=compare(a, cut(T["historical mean only"]), group))
    return out


def main():
    Xh, Rh, _ = load(IDS)
    alpha, kind, log = choose(Xh, Rh)
    print("HEST choice", kind, alpha, {k: round(v, 4) for k, v in log.items()}, flush=True)
    lin = lambda c: Ridge(c, alpha)
    make = Trees if kind == "trees" else lin
    X, R, E = load(KEEP)                                                # external scores are read from here on
    group = external_groups()
    one = lambda f: lambda i: X[i][:, NAMES_F.index(f)]
    fill = {f: np.nanmedian(np.concatenate([Xh[i][:, NAMES_F.index(f)] for i in IDS])) for f in NAMES_F}
    single = lambda f: {i: np.nan_to_num(one(f)(i), nan=fill[f]) for i in KEEP}
    models = {n: fit_hest(make, f, Xh, Rh) for n, f in ABLATIONS.items()}
    other = fit_hest(lin if kind == "trees" else Trees, tuple(FAMILIES), Xh, Rh)
    apply = lambda m, X=X: {i: m.predict(X[i]) for i in KEEP}
    S = {"random": {i: np.zeros(len(X[i])) for i in KEEP}, "coverage only (units)": single("n_units"), "historical mean only": single("hist_mean"), "ensemble agreement only": single("agree_mean"),
         "predicted SD only": single("pred_sd"), "matched history only": single("hist_matched"), "combined": apply(models["all"]), "gene-level model (no slide)": apply(models["coverage + stability (no slide)"]),
         f"combined, {'ridge' if kind == 'trees' else 'trees'}": apply(other)}
    wrong = swapped(X, R, E, group)
    pick = lambda name: {i: R[i][name] for i in KEEP}
    raw, cor = pick("public"), pick("public*")
    out = dict(plan="PLAN.md", hest_choice=dict(model=kind, ridge_alpha=alpha, leave_one_unit_out_auac=log), counts=dict(
        studies=len({g[0] for g in group.values()}), blocks=len({g for g in group.values()}), sections=len(KEEP), maps=int(sum(len(X[i]) for i in KEEP)), maps_corrected=int(sum(np.isfinite(cor[i]).sum() for i in KEEP)),
        hest_maps=int(sum(len(Xh[i]) for i in IDS)), blocks_by_study={u: len({g for g in group.values() if g[0] == u}) for u in sorted({g[0] for g in group.values()})}))
    out["selective"] = {}
    for name, val in dict(raw=raw, corrected=cor, lora_raw=pick("lora"), lora_corrected=pick("lora*")).items():
        T = {n: table(s, val, group) for n, s in S.items()}
        T["oracle"] = table({i: np.nan_to_num(val[i]) for i in KEEP}, val, group)
        w = [table({i: models["all"].predict(wrong[i][k]) for i in KEEP}, val, group) for k in range(7)]
        T["combined, wrong slide"] = dict(curve={q: float(np.mean([x["curve"][q] for x in w])) for q in w[0]["curve"]}, auac=float(np.mean([x["auac"] for x in w])), aurc=float(np.mean([x["aurc"] for x in w])),
                                          spearman=float(np.mean([x["spearman"] for x in w])), sections={i: float(np.mean([x["sections"][i] for x in w])) for i in w[0]["sections"]},
                                          by_study={u: {k: float(np.mean([x["by_study"][u][k] for x in w])) for k in ("auac", "spearman")} for u in w[0]["by_study"]})
        c = {f"combined vs {b}": compare(T["combined"], T[b], group) for b in ("random", "coverage only (units)", "historical mean only", "ensemble agreement only", "matched history only", "gene-level model (no slide)", "combined, wrong slide")}
        c.update({f"{a} vs historical mean only": compare(T[a], T["historical mean only"], group) for a in ("gene-level model (no slide)", "ensemble agreement only", "predicted SD only", "matched history only")})
        for t in T.values():
            t["share_of_oracle"] = (t["auac"] - T["random"]["auac"]) / (T["oracle"]["auac"] - T["random"]["auac"])
        out["selective"][name] = dict(methods=T, comparisons=c)
    out["post_hoc"] = {n: post_hoc(X, R, E, group, S, models["all"], v) for n, v in (("raw", raw), ("corrected", cor))}
    out["ablation"] = {}
    base = {}
    for n, m in models.items():
        t = {v: table(apply(m), val, group) for v, val in (("raw", raw), ("corrected", cor))}
        base[n] = t
        out["ablation"][n] = {v: dict(auac=x["auac"], spearman=x["spearman"], top20=x["curve"]["20%"]) for v, x in t.items()}
    for n in base:
        for v in ("raw", "corrected"):
            out["ablation"][n][v]["vs_no_slide"] = compare(base[n][v], base["coverage + stability (no slide)"][v], group)
    # maps of all sections of a study in one list: does the image tell good slides from bad ones?
    pooled = {}
    for n in ("coverage only (units)", "historical mean only", "ensemble agreement only", "gene-level model (no slide)", "combined"):
        pooled[n] = {}
        for u in sorted({g[0] for g in group.values()}):
            ids = [i for i in KEEP if group[i][0] == u]
            pooled[n][u] = float(curve(np.concatenate([S[n][i] for i in ids]), np.concatenate([raw[i] for i in ids])).mean())
    out["pooled_within_study"] = {n: dict(auac=float(np.mean(list(v.values()))), by_study=v) for n, v in pooled.items()}
    mean = lambda x: np.array([x[i].mean() for i in KEEP])
    out["section_level"] = {n: spearman(mean(S[n]), mean(raw)) for n in ("historical mean only", "gene-level model (no slide)", "combined", "predicted SD only", "ensemble agreement only")}
    # classification
    b = lambda v, f: {i: np.where(np.isfinite(v[i]), f(v[i]), np.nan) for i in KEEP}
    gap = {i: R[i]["within*"] - R[i]["public*"] for i in KEEP}
    labels = {"raw r >= 0.15": b(raw, lambda x: x >= .15), "corrected r >= 0.30": b(cor, lambda x: x >= .30), "LoRA raw r >= 0.15": b(pick("lora"), lambda x: x >= .15)}
    out["classification"] = {l: {n: classify(S[n], y, group) for n in S} for l, y in labels.items()}
    out["share_reliable_among_kept"] = {l: {n: table(S[n], y, group)["curve"] for n in ("random", "historical mean only", "predicted SD only", "combined")} for l, y in labels.items()}
    out["share_reliable_by_study"] = {l: {u: v["curve"] for u, v in table(S["combined"], y, group)["by_study"].items()} for l, y in labels.items()}
    out["calibration"] = {n: calibration(apply(models[m]), raw, group) for n, m in (("combined", "all"), ("gene-level model (no slide)", "coverage + stability (no slide)"))}
    prob = apply(fit_hest(lambda c: Trees(c, True), tuple(FAMILIES), Xh, Rh, "reliable"))
    base_rate = float(np.average(np.concatenate([label_of(Rh[i], "reliable") for i in IDS]), weights=weights(IDS, dict(zip(IDS, UID)), {i: len(Xh[i]) for i in IDS})))
    lab = {i: (raw[i] >= .15).astype(float) for i in KEEP}
    out["probability"] = dict(ece(prob, lab, group), constant_hest_rate=dict(rate=base_rate, **ece({i: np.full(len(raw[i]), base_rate) for i in KEEP}, lab, group)))
    # genes that need measurement
    G = {}
    for lab, want in (("gap", {i: R[i]["within"] - R[i]["public"] for i in KEEP}), ("gap300", {i: R[i]["cal300"] - R[i]["public"] for i in KEEP})):
        hist = unit_mean(Rh, lab)
        h0 = np.ma.masked_invalid(hist).mean(0).filled(np.nan)
        g = {"random": S["random"], "coverage only (fewest units first)": {i: -S["coverage only (units)"][i] for i in KEEP}, "historical mean gap": {i: np.nan_to_num(h0[R[i]["g"]], nan=np.nanmedian(h0)) for i in KEEP},
             "low trust score": {i: -S["combined"][i] for i in KEEP}, "gap model, no slide": apply(fit_hest(make, GENE, Xh, Rh, lab)), "gap model, all": apply(fit_hest(make, tuple(FAMILIES), Xh, Rh, lab))}
        T = {n: table(s, want, group) for n, s in g.items()}
        high = {i: np.where(np.isfinite(gap[i]), gap[i] >= .10, np.nan) for i in KEEP}
        needs = {i: np.where(np.isfinite(cor[i]) & (cor[i] < .30), R[i]["within*"] >= .30, np.nan) for i in KEEP}
        G[lab] = dict(methods=T, comparisons={f"gap model, all vs {n}": compare(T["gap model, all"], T[n], group) for n in g if n != "gap model, all"},
                      high_gap={n: classify(s, high, group) for n, s in g.items()}, fixable_among_failing={n: classify(s, needs, group) for n, s in g.items()})
    out["measurement_benefit"] = G
    out["check_paper_means"] = {a: float(np.mean(list(average({i: float(np.nanmean(R[i][a + "*"])) for i in KEEP}, group).values()))) for a in ("public", "within", "cal300", "lora")}
    out["feature_rank_correlation"] = {f: table(single(f), raw, group)["spearman"] for f in NAMES_F}
    m = models["all"]
    if isinstance(m, Ridge):
        out["ridge_weights"] = {n: float(b) for n, b in zip([NAMES_F[c] for c in m.cols] + [f"missing {NAMES_F[m.cols[k]]}" for k in m.miss], m.b)}
    for v in out["selective"].values():
        for t in v["methods"].values():
            t.pop("sections", None)
    for v in G.values():
        for t in v["methods"].values():
            t.pop("sections", None)
    (HERE / "results.json").write_text(json.dumps(out, indent=1))
    report(out)


def unit_mean(R, label):
    """HEST units x genes: mean gap."""
    n = len(np.load(CACHE / "hest.npz")["genes"])
    rows = np.full((len(IDS), n), np.nan)
    for j, i in enumerate(IDS):
        rows[j, R[i]["g"]] = label_of(R[i], label)
    out = np.full((len(K.NAMES), n), np.nan)
    for k in range(len(K.NAMES)):
        x = rows[UID == k]
        c = np.isfinite(x).sum(0)
        out[k] = np.where(c > 0, np.nansum(x, 0) / np.maximum(c, 1), np.nan)
    return out


def report(o):
    f = lambda x: f"{x:.3f}"
    print(json.dumps(o["counts"]))
    for name, v in o["selective"].items():
        print("\n==", name)
        for n, t in v["methods"].items():
            print(f"{n:32s}", *(f(t["curve"][q]) for q in t["curve"]), "AUAC", f(t["auac"]), "rho", f(t["spearman"]), "oracle share", f(t["share_of_oracle"]))
        for n, c in v["comparisons"].items():
            print(f"  {n:60s} {c['gain']:+.4f} ({c['low']:+.4f}, {c['high']:+.4f}) {c['wins']}/{c['studies']} p={c['p']:.4f}")
    print("\n== ablation")
    for n, a in o["ablation"].items():
        c = a["raw"]["vs_no_slide"]
        print(f"{n:34s} raw {f(a['raw']['auac'])} rho {f(a['raw']['spearman'])} cor {f(a['corrected']['auac'])}  vs no slide {c['gain']:+.4f} {c['wins']}/8 p={c['p']:.3f}")
    for k in ("pooled_within_study", "section_level", "calibration", "probability", "check_paper_means", "feature_rank_correlation", "ridge_weights"):
        print("\n==", k, json.dumps(o.get(k), indent=None)[:3000])
    for l, v in o["classification"].items():
        print("\n==", l, {n: (round(c["auroc"], 3), round(c["auprc"], 3), round(c["prevalence"], 3), c["studies"]) for n, c in v.items()})
    for l, v in o["measurement_benefit"].items():
        print("\n==", l)
        for n, t in v["methods"].items():
            print(f"{n:36s}", *(f(t["curve"][q]) for q in t["curve"]), "AUAC", f(t["auac"]), "rho", f(t["spearman"]), "high gap AUROC", f(v["high_gap"][n]["auroc"]), "fixable AUROC", f(v["fixable_among_failing"][n]["auroc"]))
        for n, c in v["comparisons"].items():
            print(f"  {n:60s} {c['gain']:+.4f} ({c['low']:+.4f}, {c['high']:+.4f}) {c['wins']}/{c['studies']} p={c['p']:.4f}")


if __name__ == "__main__":
    main()
