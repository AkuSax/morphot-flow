"""Power of the Phase B study-level tests, from the paired study differences that already exist.

.\\run.ps1 python explore/v2/a6_protocol/power_analysis.py            writes power.json, under a minute on 6 processes
.\\run.ps1 python explore/v2/a6_protocol/power_analysis.py selftest   checks the fast exact tests against plain enumeration and scipy

Unit: the study. Difference: noise-corrected correlation of the rule minus that of a rival, same studies, cells, genes and calibration.

Attenuation. Multiplying every difference by 0.7 multiplies its mean and its spread, and no test against zero notices. That is mode "scale".
The conservative reading is that dense physical ROIs shrink the mean and leave the spread between studies as it is: mode "shift",
d - (1 - f) mean(d). All power figures quoted in PROTOCOL_V2.md use "shift".

Populations of future studies:
  boot        studies drawn with replacement from the observed ones
  normal      N(f m, s^2) with the observed mean and SD taken as true (three anchor contrasts; need_t gives the t-test equivalent for all)
  predictive  as normal, but m and s drawn from their posterior under the flat prior (n = 8 is little). Mean power is then assurance.
None of them knows about selection: H22 was looked at before these contrasts were chosen for Phase B.
"""
import itertools
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE.parents[1] / "results"
GRID, FINE, FACTORS = (6, 8, 10, 12, 16, 20), tuple(range(5, 21)), (1.0, .7, .5)
NSIM, EPS = 2000, 1e-12                              # Monte Carlo SE 0.9 points at 80% power
LEVELS = {"one-sided .05": (1, .05), "two-sided .05": (2, .05), "two-sided .05/2": (2, .025), "two-sided .05/3": (2, .05 / 3)}


# ---------- exact tests, vectorised over simulated data sets (rows) ----------
def signs(k):
    return (1 - 2 * ((np.arange(2 ** k)[:, None] >> np.arange(k)) & 1)).astype(float)


def flip(D):
    """Exact one-sided sign-flip p of the mean for every row, by splitting the flips in two halves. Two-sided is 2 min(p, p of -D)."""
    D = np.atleast_2d(np.asarray(D, float))
    n, k = D.shape
    h = k // 2
    A, B, s = D[:, :h] @ signs(h).T, np.sort(D[:, h:] @ signs(k - h).T, 1), D.sum(1) - EPS
    m = B.shape[1]
    return np.array([(m - np.searchsorted(B[i], s[i] - A[i])).sum() for i in range(n)]) / 2 ** k


def both(D, f=flip):
    """One- and two-sided p. The exact flip distribution is symmetric, so rows are turned to a positive statistic and enumerated once.
    A row with a negative statistic gets one-sided p = 1: it can never support the claim."""
    D = np.atleast_2d(np.asarray(D, float))
    stat = dict(signtest=lambda: np.sign(D).sum(1), wilcoxon=lambda: (np.sign(D) * stats.rankdata(np.abs(D), axis=1)).sum(1)).get(f.__name__, lambda: D.sum(1))()
    p = f(np.where(stat[:, None] < 0, -D, D))
    return np.where(stat < 0, 1., p), np.minimum(1, 2 * p)


def wilcoxon(D):
    r = stats.rankdata(np.abs(D), axis=1)
    return flip(np.where(D == 0, 0, np.sign(D) * r))


def signtest(D):
    return stats.binom.sf((D > 0).sum(1) - 1, D.shape[1], .5)


def ttest(D):
    s = D.std(1, ddof=1)
    return stats.t.sf(D.mean(1) / np.maximum(s, 1e-15) * D.shape[1] ** .5, D.shape[1] - 1)


def boot_low(D, level, rng, draws=2000):
    """Lower percentile limit of the mean when studies are resampled."""
    k = D.shape[1]
    W = rng.multinomial(k, np.full(k, 1 / k), size=draws) / k
    return np.concatenate([np.quantile(D[i:i + 500] @ W.T, level, axis=1) for i in range(0, len(D), 500)])


# ---------- data ----------
def load():
    j = lambda p: json.loads((RES / p).read_text())
    h19, h21, h22, h24, fu, gr = j("H19.json")["table"], j("H21.json")["metrics"]["by_study"], j("H22.json")["metrics"]["by_study"], j("H24.json")["metrics"]["by_study"], j("paper/followup.json"), j("paper/grid.json")["by_study"]
    new, hest = fu["new"]["by_study"], fu["hest"]["by_study"]
    G, H, T = (h19["within"], h19["all_public"]), (hest["within"], hest["public"]), (h24["lora|within"], h24["lora|public"])
    C = {}

    def add(name, source, family, t, a, b, gap, n="new"):
        us = sorted(t[a])
        C[name] = dict(source=source, family=family, cohort=n, studies=us, d=np.array([t[a][u] - t[b][u] for u in us]), gap=np.array([gap[0][u] - gap[1][u] for u in us]))
    add("random: V-opt vs random", "H22, both corrections as frozen", "random", h22, "4x75|chosen|both", "4x75|random|both", G)
    add("random: V-opt (identity) vs random, ridge", "H22", "random", h22, "4x75|identity|ridge", "4x75|random|ridge", G)
    add("random: V-opt vs distance-matched random", "H22", "random", h22, "4x75|chosen|both", "4x75|matched|both", G)
    add("random: disjoint discs", "followup.json", "random", new, "rules chosen_apart", "rules random_apart", G)
    add("random: image tiles, identity, ridge", "grid.json", "random", gr, "tiles identity|ridge", "tiles random|ridge", G)
    add("random: fine-tuned encoder, ridge", "H24.json", "random", h24, "lora|4x75|chosen|ridge", "lora|4x75|random|ridge", T)
    add("random: disjoint discs, HEST", "followup.json", "random", hest, "rules chosen_apart", "rules random_apart", H, "hest")
    add("rival: S2-omics score", "H22", "rival", h22, "4x75|chosen|both", "4x75|s2omics|both", G)
    add("rival: S2-omics score, disjoint", "followup.json", "rival", new, "rules chosen_apart", "rules s2omics_apart", G)
    add("rival: S2-omics score, fine-tuned, ridge", "H24.json", "rival", h24, "lora|4x75|chosen|ridge", "lora|4x75|s2omics|ridge", T)
    add("rival: S2-omics score, disjoint, HEST", "followup.json", "rival", hest, "rules chosen_apart", "rules s2omics_apart", H, "hest")
    add("rival: cluster mix of the whole section", "H22", "rival", h22, "4x75|chosen|both", "4x75|mix|both", G)
    add("rival: target-matched mix", "followup.json", "rival", new, "rules chosen", "rules mix_target", G)
    add("rival: target-matched mix, disjoint", "followup.json", "rival", new, "rules chosen_apart", "rules mix_target_apart", G)
    add("rival: target-matched mix, disjoint, HEST", "followup.json", "rival", hest, "rules chosen_apart", "rules mix_target_apart", H, "hest")
    add("context: transfer gap", "H19", "context", h19, "within", "all_public", G)
    add("context: 300 spread cells, ridge vs public", "H19", "context", h19, "adapted_300", "all_public", G)
    add("context: shift prior vs ridge, 300 cells", "H21", "context", h21, "both_300", "ridge_300", G)
    add("context: 300 spread cells vs public, fine-tuned", "H24.json", "context", h24, "lora|ridge_300", "lora|public", T)
    return C


ANCHOR = dict(random="random: disjoint discs", s2="rival: S2-omics score, disjoint", mix="rival: target-matched mix, disjoint")     # closest to physical ROIs


def shifted(d, f):
    return d - (1 - f) * d.mean(0)


def draw(d, f, k, pop, rng, n=NSIM):
    """n future cohorts of k studies. d: studies, or studies x contrasts (then drawn jointly)."""
    x = shifted(np.asarray(d, float), f)
    m0 = len(x)
    if pop == "boot":
        return x[rng.integers(m0, size=(n, k))]
    if x.ndim > 1:
        S = np.cov(x.T)
        if pop == "normal":
            return x.mean(0) + rng.standard_normal((n, k, x.shape[1])) @ np.linalg.cholesky(S).T
        out = np.empty((n, k, x.shape[1]))
        for i, V in enumerate(stats.invwishart.rvs(m0 - 1, S * (m0 - 1), size=n, random_state=rng)):
            L = np.linalg.cholesky(V)
            mu = d.mean(0) + L @ rng.standard_normal(x.shape[1]) / m0 ** .5
            out[i] = f * mu + rng.standard_normal((k, x.shape[1])) @ L.T
        return out
    m, s = np.asarray(d).mean(), x.std(ddof=1)
    if pop == "normal":
        return f * m + s * rng.standard_normal((n, k))
    s = s * np.sqrt((m0 - 1) / rng.chisquare(m0 - 1, n))
    mu = m + s * rng.standard_normal(n) / m0 ** .5
    return f * mu[:, None] + s[:, None] * rng.standard_normal((n, k))


def t_power(dz, k, sides, a):
    t = stats.t.isf(a / sides, k - 1)
    return float(np.nan_to_num(stats.nct.sf(t, k - 1, dz * k ** .5), nan=1.) + (stats.nct.cdf(-t, k - 1, dz * k ** .5) if sides == 2 else 0))


def t_need(dz, target, sides, a):
    return next((k for k in range(4, 400) if t_power(dz, k, sides, a) >= target), None)


# ---------- jobs ----------
def job_curves(a):
    """Exact sign-flip power for one contrast over the study counts."""
    name, d, seed = a
    out = {}
    for pop in ("boot", "normal", "predictive") if name in ANCHOR.values() else ("boot", "predictive"):
        for f in FACTORS:
            for k in GRID:
                p1, p2 = both(draw(d, f, k, pop, np.random.default_rng([seed, k])))
                out.setdefault(pop, {}).setdefault(str(f), {})[k] = {n: round(float(((p1 if s == 1 else p2) <= al + 1e-12).mean()), 3) for n, (s, al) in LEVELS.items()}
    return "curves", name, out


def job_tests(a):
    """All tests on the same simulated cohorts, and their size when the mean is zero."""
    name, d, seed, group = a
    out = {}
    z = (d - d.mean())
    for k in GRID:
        rng = np.random.default_rng([seed, k, 1])
        cases = {f"power x{f}": draw(d, f, k, "boot", rng) for f in FACTORS} if group == "power" else {}
        if group == "size":
            cases["size, normal"] = z.std(ddof=1) * rng.standard_normal((NSIM, k))
            cases["size, symmetric"] = z[rng.integers(len(z), size=(NSIM, k))] * rng.choice([-1, 1], size=(NSIM, k))
            cases["size, skewed"] = z[rng.integers(len(z), size=(NSIM, k))]
        for c, D in cases.items():
            r = {}
            for t, f in (("sign flip", flip), ("Wilcoxon", wilcoxon), ("sign test", signtest), ("t test", ttest)):
                p1, p2 = both(D, f)
                r[t] = [round(float((p1 <= .05 + 1e-12).mean()), 3), round(float((p2 <= .05 + 1e-12).mean()), 3)]
            r["study bootstrap CI"] = [round(float((boot_low(D, q, rng) > 0).mean()), 3) for q in (.05, .025)]
            out.setdefault(c, {})[k] = r
    return "tests", f"{name}|{group}", out


def holm(P, a=.05):
    """Rejections per claim, Holm over the columns."""
    o = np.argsort(P, 1)
    s = np.take_along_axis(P, o, 1)
    ok = np.cumprod(s <= a / (P.shape[1] - np.arange(P.shape[1])) + 1e-12, 1).astype(bool)
    out = np.zeros_like(ok)
    np.put_along_axis(out, o, ok, 1)
    return out


def job_family(a):
    """C1 V-opt over random and C2 over both rivals on fresh Xenium, C3 over random on the second platform. Two-sided exact p, Holm."""
    D, f, fv, pop, seed = a
    out = {}
    pv = {}
    for kv in (4, 6, 8, 10, 12):
        pv[kv] = both(draw(D[:, 0], fv, kv, pop, np.random.default_rng([seed, kv, 2])))[1]
    alone = {}
    for k in GRID:
        X = draw(D, f, k, pop, np.random.default_rng([seed, k, 3]))
        p = [both(X[:, :, c])[1] for c in range(3)]
        c2 = np.maximum(p[1], p[2])
        alone[k] = {n: dict(C1=round(float((p[0] <= al + 1e-12).mean()), 3), C2=round(float((c2 <= al + 1e-12).mean()), 3), S2_omics=round(float((p[1] <= al + 1e-12).mean()), 3), target_mix=round(float((p[2] <= al + 1e-12).mean()), 3)) for n, (s, al) in LEVELS.items() if s == 2}
        for kv in pv:
            R, q = holm(np.c_[p[0], c2, pv[kv]]), np.c_[p[0], pv[kv], c2] <= .05 + 1e-12
            S = np.cumprod(q, 1).astype(bool)
            out[f"{k}|{kv}"] = dict(holm=dict(C1=round(float(R[:, 0].mean()), 3), C2=round(float(R[:, 1].mean()), 3), C3=round(float(R[:, 2].mean()), 3), all=round(float(R.all(1).mean()), 3)),
                                    fixed_order=dict(C1=round(float(S[:, 0].mean()), 3), C3=round(float(S[:, 1].mean()), 3), C2=round(float(S[:, 2].mean()), 3)))
    out["each claim alone"] = alone
    return "family", f"{pop}|xenium x{f}|visium x{fv}", out


def job_pooled(a):
    """One claim over all fresh studies of both platforms, equal weight per study: V-opt over random. Flips are independent, so no strata are needed."""
    D, f, fv, pop, seed = a
    out = {}
    for kx, kv in ((1, 5), (2, 4), (2, 6), (3, 4), (3, 6), (4, 4), (4, 6), (5, 5), (6, 6), (8, 8), (0, 8), (0, 10), (0, 12), (0, 16), (2, 10), (3, 10), (3, 12), (3, 16), (5, 12)):
        rng = np.random.default_rng([seed, kx, kv, 4])
        p = both(np.c_[draw(D[:, 0], f, kx, pop, rng), draw(D[:, 0], fv, kv, pop, rng)])[1]
        out[f"{kx} Xenium + {kv} Visium"] = {"two-sided .05": round(float((p <= .05).mean()), 3), "two-sided .05/2": round(float((p <= .025).mean()), 3)}
    return "pooled", f"{pop}|xenium x{f}|visium x{fv}", out


def components(rows, a, b):
    """Method of moments for y = m + study + section, unequal sizes. rows: [(study, difference)]."""
    g = {}
    for u, y in rows:
        g.setdefault(u, []).append(y)
    n, N, k = np.array([len(v) for v in g.values()]), len(rows), len(g)
    m = np.array([np.mean(v) for v in g.values()])
    w = sum(((np.array(v) - np.mean(v)) ** 2).sum() for v in g.values()) / (N - k)
    b_ = (n * (m - np.average(m, weights=n)) ** 2).sum() / (k - 1)
    return dict(contrast=f"{a} - {b}", studies=k, sections=N, sd_section=float(w ** .5), sd_study=float(max(0, (b_ - w) / ((N - (n ** 2).sum() / N) / (k - 1))) ** .5), mean=float(m.mean()))


def job_donor(a):
    """What a sign flip over donors does when only few studies exist. Null: the mean over studies is zero, each study may differ from it."""
    tau, sig, mean, seed = a
    out = {}
    for k in (2, 3, 4, 5, 6):
        for m in (4, 8):
            if k * m > 20:
                continue
            rng = np.random.default_rng([seed, k, m])
            e, b = sig * rng.standard_normal((NSIM, k, m)), tau * rng.standard_normal((NSIM, k, 1))
            r = lambda D: round(float((both(D.reshape(NSIM, -1))[1] <= .05).mean()), 3)
            s = lambda D: round(float((both(D.mean(2))[1] <= .05).mean()), 3)
            out[f"{k} studies x {m} donors"] = dict(donor_flip_false_positive_no_study_effects=r(e), donor_flip_false_positive_for_new_studies=r(e + b), study_flip_false_positive=s(e + b),
                                                    donor_flip_power={str(f): r(f * mean + b + e) for f in FACTORS}, study_flip_power={str(f): s(f * mean + b + e) for f in FACTORS})
    return "donor", "all", out


def job_shares(a):
    """Closure is a ratio of means over studies. Per-study ratios are shown to say why they are not tested."""
    name, d, g, future = a
    q = d / g
    o = dict(points=round(100 * d.mean() / g.mean(), 1), per_study_points=[round(100 * x, 1) for x in q], per_study_dz=round(q.mean() / q.std(ddof=1), 2), absolute_dz=round(d.mean() / d.std(ddof=1), 2))
    for f in FACTORS if future else ():
        for k in GRID:
            i = np.random.default_rng(k).integers(len(d), size=(NSIM, k))
            r = 100 * shifted(d, f)[i].mean(1) / g[i].mean(1)
            Q = shifted(d, f)[i] / g[i]
            o.setdefault("future", {}).setdefault(str(f), {})[k] = dict(points_95=[round(float(x), 1) for x in np.quantile(r, [.025, .975])], chance_10_points=round(float((r >= 10).mean()), 3), power_if_shares_were_tested=round(float((both(Q)[1] <= .05).mean()), 3))
    return "closure", name, o


def selftest():
    rng = np.random.default_rng(1)
    for k in (5, 8, 11):
        D = rng.normal(.4, 1, (20, k))
        S = np.array(list(itertools.product([1, -1], repeat=k)))
        p = np.array([(S @ d >= d.sum() - EPS).mean() for d in D])
        two = np.array([(np.abs(S @ d) >= abs(d.sum()) - EPS).mean() for d in D])
        w = np.array([stats.wilcoxon(d, alternative="greater", method="exact").pvalue for d in D])
        b = np.array([stats.binomtest(int((d > 0).sum()), k, alternative="greater").pvalue for d in D])
        t = np.array([stats.ttest_1samp(d, 0, alternative="greater").pvalue for d in D])
        for n, x, y in (("flip", flip(D), p), ("flip two-sided", both(D)[1], np.minimum(1, two)), ("wilcoxon", wilcoxon(D), w), ("sign", signtest(D), b), ("t", ttest(D), t)):
            assert np.abs(x - y).max() < 1e-10, n
    h = json.loads((RES / "H22.json").read_text())["metrics"]
    C = load()
    assert abs(flip(C["random: V-opt vs random"]["d"])[0] - h["over_random_p"]) < 1e-12
    assert abs(flip(C["context: shift prior vs ridge, 300 cells"]["d"])[0] - json.loads((RES / "H21.json").read_text())["metrics"]["gain_p"]) < 1e-12
    assert abs(flip(C["context: 300 spread cells vs public, fine-tuned"]["d"])[0] - json.loads((RES / "H24.json").read_text())["metrics"]["ridge_p"]) < 1e-12
    assert (holm(np.array([[.01, .04, .03], [.01, .02, .03], [.2, .001, .2]])) == [[1, 0, 0], [1, 1, 1], [0, 1, 0]]).all()
    x = C["random: disjoint discs"]["d"]
    assert (np.abs(flip(x) - flip(.5 * x)) < 1e-15).all()              # a common factor changes no p value
    print("self-test passed: exact tests, frozen p values of H21, H22 and H24, Holm")


def main():
    t0, C = time.time(), load()
    selftest()
    sec = json.loads((HERE / "section_contrasts.json").read_text())["sections"]
    pairs = {"V-opt vs random, disjoint": ("chosen_apart|both", "random_apart|both"), "V-opt vs S2-omics, disjoint": ("chosen_apart|both", "s2omics_apart|both"), "V-opt vs target mix, disjoint": ("chosen_apart|both", "mix_target_apart|both"), "V-opt vs random": ("4x75|chosen|both", "4x75|random|both")}
    comp = {n: components([(r["unit"], r["arms"][a] - r["arms"][b]) for r in sec.values() if r["kind"] == "new"], a, b) for n, (a, b) in pairs.items()}
    v = comp["V-opt vs random, disjoint"]
    D = np.stack([C[ANCHOR[k]]["d"] for k in ("random", "s2", "mix")], 1)
    A = [(ANCHOR[k], C[ANCHOR[k]]["d"]) for k in ANCHOR]
    jobs = [(job_donor, (v["sd_study"], v["sd_section"], v["mean"], 90))]                                            # long ones first
    jobs += [(job_tests, (n, d, 50 + i, g)) for i, (n, d) in enumerate(A) for g in ("power", "size")]
    jobs += [(job_curves, (n, c["d"], i)) for i, (n, c) in enumerate(C.items())]
    jobs += [(job_shares, (n, c["d"], c["gap"], n in ANCHOR.values())) for n, c in C.items() if c["family"] != "context"]
    jobs += [(j, (D, f, fv, pop, 70)) for j in (job_family, job_pooled) for pop in ("boot", "predictive") for f, fv in ((1., .7), (.7, .7), (.7, .5), (.5, .5))]
    with Pool(6) as pool:
        done = pool.starmap(call, jobs, chunksize=1)
    R = {}
    for kind, name, r in done:
        R.setdefault(kind, {})[name] = r
    need = lambda c, f, a, goal, pop: next((k for i, k in enumerate(GRID) if all(R["curves"][c][pop][str(f)][q][a] >= goal for q in GRID[i:])), None)
    eff = {}
    for n, c in C.items():
        d = c["d"]
        p1, p2 = both(d[None])
        dz = d.mean() / d.std(ddof=1)
        eff[n] = dict(source=c["source"], family=c["family"], cohort=c["cohort"], studies=c["studies"], differences=[round(float(x), 5) for x in d], gaps=[round(float(x), 5) for x in c["gap"]], mean=float(d.mean()), sd=float(d.std(ddof=1)), dz=float(dz), positive=int((d > 0).sum()), n=len(d),
                      p_one_sided=float(p1[0]), p_two_sided=float(p2[0]), closure_points=float(100 * d.mean() / c["gap"].mean()),
                      need_t={f"x{f}": {f"{int(100 * g)}% {a}": t_need(f * dz, g, *LEVELS[a]) for g in (.8, .9) for a in ("two-sided .05", "two-sided .05/3")} for f in FACTORS},
                      need_grid={pop: {f"x{f}": {f"80% {a}": need(n, f, a, .8, pop) for a in LEVELS} for f in FACTORS} for pop in ("boot", "predictive")})
    s_study = {f"{m} sections": round(float((v["sd_study"] ** 2 + v["sd_section"] ** 2 / m) ** .5), 5) for m in (1, 2, 4, 8, 16)}
    out = dict(schema="slidecal.power.v1", created="2026-12-23", settings=dict(grid=GRID, factors=FACTORS, simulations=NSIM, monte_carlo_se_at_80=round((.16 / NSIM) ** .5, 4), levels={k: list(x) for k, x in LEVELS.items()}, anchor=ANCHOR,
               note="Factors shrink the mean and keep the spread (shift). A common factor on every difference (scale) changes no p value and no power."),
               smallest_p={str(k): dict(one_sided=2. ** -k, two_sided=2. ** (1 - k), can_pass_two_sided={"alone": 2. ** (1 - k) <= .05, "first of 2 (Holm)": 2. ** (1 - k) <= .025, "first of 3 (Holm)": 2. ** (1 - k) <= .05 / 3}) for k in range(3, 13)},
               effects=eff, power=R["curves"], tests=R["tests"], family=R["family"], pooled=R["pooled"], closure=R["closure"], variance=dict(components=comp, sd_of_a_study_mean=s_study,
               note="V-opt vs random, disjoint. Sections of the external cohort, unweighted by donor."), donor_level=R["donor"]["all"])
    (HERE / "power.json").write_text(json.dumps(out, indent=1))
    print("power.json written,", round(time.time() - t0), "s")


def call(f, a):
    t = time.time()
    r = f(a)
    print(f"{f.__name__:11s} {time.time() - t:5.1f} s", r[1], flush=True)
    return r


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main()
