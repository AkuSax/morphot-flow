"""Tests of the allocation score and of the saved results.  Run: python -m pytest -q test_allocation_audit.py
The last block reads results.json (made by the run); it fails, rather than skips, if that file is missing."""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import allocation as A  # noqa: E402
import data as X  # noqa: E402

D, S2 = X.D, X.S2


# ----------------------------------------------------------------------------- exact reference
def all_tables(total):
    return [t for t in itertools.product(range(total + 1), repeat=4) if sum(t) <= total]


@pytest.mark.parametrize("t", [-8.0, -2.5, -0.3, -1e-9, 0.0, 1e-9, 0.4, 1.7, 6.0])
def test_vectorised_matches_brute_force_exhaustive(t):
    cells = np.array(all_tables(12)).T
    got = A.score_counts(*cells, t)
    ref = np.array([A.brute_force_score(*(int(v) for v in c), t) for c in cells.T])
    assert np.max(np.abs(got - ref)) < 1e-12


def test_vectorised_matches_brute_force_random_up_to_20():
    rng = np.random.default_rng(1)
    cells = rng.integers(0, 11, size=(4, 3000))
    cells = cells[:, cells.sum(0) <= 40]
    cells = cells[:, (cells[0] + cells[1] <= 20) & (cells[2] + cells[3] <= 20)]
    t = rng.normal(0, 3, cells.shape[1])
    got = A.score_counts(*cells, t)
    ref = np.array([A.brute_force_score(*(int(v) for v in c), float(x)) for c, x in zip(cells.T, t)])
    assert cells.shape[1] > 1000 and np.max(np.abs(got - ref)) < 1e-12


def test_chunked_blocks_give_the_same_values(monkeypatch):
    rng = np.random.default_rng(2)
    cells = rng.poisson(20, size=(4, 500))
    t = rng.normal(0, 1, 500)
    full = A.score_counts(*cells, t)
    monkeypatch.setattr(A.Tables, "CHUNK", 64)
    assert np.max(np.abs(A.score_counts(*cells, t) - full)) < 1e-12


def test_large_counts_neither_overflow_nor_lose_accuracy():
    import mpmath as mp
    mp.mp.dps = 50
    for c, t in [((900, 100, 200, 800), 3.0), ((900, 100, 200, 800), -40.0), ((5, 3000, 2500, 4), 0.01),
                 ((1500, 1500, 1500, 1500), 1e-6)]:
        cig, cih, cjg, cjh = c
        Ri, Rj, K = cig + cih, cjg + cjh, cig + cjg
        xs = list(A.support(Ri, Rj, K))
        w = [mp.binomial(Ri, x) * mp.binomial(Rj, K - x) for x in xs]
        mt = mp.mpf(t)
        ref = cig * mt - mp.log(mp.fsum(wi * mp.exp(x * mt) for x, wi in zip(xs, w)) / mp.fsum(w))
        got = float(A.score_counts(*c, t)[0])
        assert math.isfinite(got) and abs(got - float(ref)) < 1e-8 * max(1.0, abs(float(ref)))
    big = A.score_counts(10**6, 10**6, 10**6, 10**6, 700.0)
    assert np.isfinite(big).all()


def test_degenerate_tables_score_exactly_zero():
    cells = np.array([[0, 0, 3, 4], [3, 4, 0, 0], [0, 5, 0, 2], [5, 0, 2, 0], [0, 0, 0, 0]]).T
    T = A.Tables.from_cells(*cells)
    assert not T.informative.any()
    assert np.all(T.score(np.array([50.0, -50.0, 3.0, 1.0, 2.0])) == 0.0)


def test_zero_log_odds_scores_exactly_zero():
    cells = np.random.default_rng(3).poisson(50, size=(4, 1000))
    assert np.all(A.score_counts(*cells, 0.0) == 0.0)


# ----------------------------------------------------------------------------- invariances
def toy(seed, n=60, G=12, lam=3.0):
    rng = np.random.default_rng(seed)
    C = rng.poisson(lam, size=(n, G))
    um = np.c_[np.arange(n) % 10, np.arange(n) // 10] * 100.0
    half = (um[:, 0] > 450).astype(int)
    smp = A.sample_tables(um, half, G, np.arange(G) % 3, [np.array([(g + 1) % G]) for g in range(G)], 4000, seed)
    return rng, C, A.Tables(C, smp["i"], smp["j"], smp["g"], smp["h"])


def test_row_and_column_scaling_of_rates_changes_nothing():
    rng, C, T = toy(4)
    R = np.exp(rng.normal(0, 0.5, C.shape))
    base = T.score(T.log_odds(np.log(R)))
    spot, gene = np.exp(rng.normal(0, 1, (len(C), 1))), np.exp(rng.normal(0, 1, (1, C.shape[1])))
    for scaled in (R * spot, R * gene, R * spot * gene, R / R.sum(1, keepdims=True)):
        assert np.max(np.abs(T.score(T.log_odds(np.log(scaled))) - base)) < 1e-14
    assert np.abs(base).max() > 0.1


def test_separable_and_spot_only_predictors_score_exactly_zero():
    rng, C, T = toy(5, lam=30.0)
    spot, gene = np.exp(rng.normal(0, 2, len(C))), np.exp(rng.normal(0, 2, C.shape[1]))
    for R in (np.outer(spot, gene), np.repeat(spot[:, None], C.shape[1], 1), np.repeat(gene[None, :], len(C), 0)):
        t = T.log_odds(np.log(R))
        assert np.all(t == 0.0) and np.all(T.score(t) == 0.0)


def test_floor_and_pseudocount_applied_after_scaling_break_invariance():
    rng, C, T = toy(6)
    pred = rng.normal(0.2, 0.6, C.shape)                       # log1p-like predictions, some below zero
    R = A.rates_from_log1p(pred, 1e-3)
    base = T.score(T.log_odds(np.log(R)))
    exact = T.score(T.log_odds(np.log(100 * R / R.sum(1, keepdims=True))))
    floored_after = T.score(T.log_odds(np.log(np.maximum(100 * np.maximum(np.expm1(pred), 0)
                                                        / np.maximum(np.expm1(pred), 0).sum(1, keepdims=True), 1e-3))))
    pseudo = T.score(T.log_odds(np.log(100 * R / R.sum(1, keepdims=True) + 1.0)))
    assert np.max(np.abs(exact - base)) < 1e-13
    assert np.abs(floored_after - base).max() > 1e-2 and np.abs(pseudo - base).max() > 1e-2


def test_rates_are_floored_and_finite():
    r = A.rates_from_log1p(np.array([-5.0, 0.0, 1.0, 100.0]), 1e-2)
    assert r[0] == r[1] == 1e-2 and abs(r[2] - (math.e - 1)) < 1e-15 and np.isfinite(r[3])
    with pytest.raises(ValueError):
        A.log_rates(np.array([0.0, 1.0]))


# ----------------------------------------------------------------------------- properness and counterexamples
def test_expected_score_is_maximised_at_the_truth():
    for Ri, Rj, K, eta in [(7, 9, 6, 0.8), (3, 3, 3, -1.5), (15, 5, 8, 0.0)]:
        grid = eta + np.linspace(-2, 2, 41)
        vals = [A.expected_score(Ri, Rj, K, eta, t) for t in grid]
        assert int(np.argmax(vals)) == 20 and vals[20] >= 0
        xs, p = A.brute_force_law(Ri, Rj, K, eta)
        _, q = A.brute_force_law(Ri, Rj, K, eta + 1.0)
        kl = sum(a * math.log(a / b) for a, b in zip(p, q))
        assert abs((A.expected_score(Ri, Rj, K, eta, eta) - A.expected_score(Ri, Rj, K, eta, eta + 1.0)) - kl) < 1e-12


def test_odds_ratio_example_of_the_plan():
    """All margins 1, true odds 3: probability 0.75, optimal gain 0.130812; predicting odds 9 gives 0.038481."""
    xs, p = A.brute_force_law(1, 1, 1, math.log(3))
    assert xs == [0, 1] and abs(p[1] - 0.75) < 1e-15
    assert abs(A.expected_score(1, 1, 1, math.log(3), math.log(3)) - 0.130812) < 5e-7
    assert abs(A.expected_score(1, 1, 1, math.log(3), math.log(9)) - 0.038481) < 5e-7


def test_goodhart_counterexample_d_rewards_the_distorted_maps_and_s_does_not():
    h = np.array([[1, 1], [1, -1]])
    H = np.kron(np.kron(h, h), h).astype(float)                # 8 x 8 Hadamard
    a, z = H[:, 1] / math.sqrt(8), H[:, 2] / math.sqrt(8)      # centred, orthogonal, unit norm
    truth = np.c_[0.8 * a + 0.6 * z, 0.8 * a - 0.6 * z]
    distorted = np.c_[z, -z]
    Q = np.zeros((8, 0))
    V = A.standardise_then_residualise(truth, Q)
    groups = [np.arange(2)]
    stats = {}
    for name, P in (("truth", truth), ("distorted", distorted)):
        U = A.standardise_then_residualise(P, Q)
        C = U.T @ V
        stats[name] = (np.mean(np.diag(C)), (C[0, 1] + C[1, 0]) / 2, A.delta_identity_linear(U, V, groups), float(U[:, 0] @ U[:, 1]))
    assert np.allclose(stats["truth"], (1.0, 0.28, 0.72, 0.28), atol=1e-12)
    assert np.allclose(stats["distorted"], (0.6, -0.6, 1.2, -1.0), atol=1e-12)
    # counts: the standardised maps scaled to log rates.  S is scored by its exact conditional expectation.
    rng = np.random.default_rng(7)
    f = 2.0 + 2.0 * truth
    g = 2.0 + 2.0 * distorted
    total = {"truth": 0.0, "distorted": 0.0}
    n = 0
    for i, j in itertools.combinations(range(8), 2):
        for _ in range(4):
            c = rng.poisson(np.exp(f[[i, j]]))
            Ri, Rj, K = int(c[0].sum()), int(c[1].sum()), int(c[:, 0].sum())
            eta = f[i, 0] - f[i, 1] - f[j, 0] + f[j, 1]
            t = {"truth": eta, "distorted": g[i, 0] - g[i, 1] - g[j, 0] + g[j, 1]}
            for name in total:
                total[name] += A.expected_score(Ri, Rj, K, float(eta), float(t[name]))
            n += 1
    assert total["truth"] > 0 and total["truth"] > total["distorted"]
    assert stats["distorted"][2] > stats["truth"][2]           # D prefers the distorted maps


# ----------------------------------------------------------------------------- D identity
def test_d_linear_identity_matches_explicit_and_both_frozen_scorers():
    rng = np.random.default_rng(8)
    n, G = 120, 30
    cov = rng.random(n)
    Y = np.log1p(rng.poisson(2.0, (n, G))).astype(float)
    P = 0.3 * Y + rng.normal(size=(n, G))
    stats = np.c_[rng.random(G), rng.random(G), rng.random(G)]
    groups = D.strata(stats)
    Q = D.basis(cov)
    U, V = A.standardise_then_residualise(P, Q), A.standardise_then_residualise(Y, Q)
    for name in ("all", "prevalence"):
        lin = A.delta_identity_linear(U, V, groups[name])
        assert abs(lin - A.delta_identity_explicit(U, V, groups[name])) < 1e-13
        assert abs(lin - D.identity_scores(P, Y, dict(hne=Q), groups)["hne_residual_delta_" + name]) < 1e-12
    Qs = S2.projector_basis(cov)
    U, V = A.standardise_then_residualise(P, Qs), A.standardise_then_residualise(Y, Qs)
    lab = np.repeat(np.arange(5), 6)
    _, Rr = S2.cross_scores(P, Y, Qs)
    _, d = S2.delta_identity(Rr * 0, Rr, np.ones(G, bool), lab)
    assert abs(A.delta_identity_linear(U, V, [np.flatnonzero(lab == k) for k in range(5)]) - d.mean()) < 1e-12


# ----------------------------------------------------------------------------- spectral gap
def random_graph(n, rng, extra):
    edges = [(int(rng.integers(0, v)), v) for v in range(1, n)]
    edges += [tuple(int(x) for x in rng.choice(n, 2, replace=False)) for _ in range(extra)]
    return edges


def test_spectral_gap_inequality_on_random_connected_graphs():
    rng = np.random.default_rng(9)
    for _ in range(500):
        n, G = int(rng.integers(3, 9)), int(rng.integers(3, 7))
        Bs, Bg = A.incidence(n, random_graph(n, rng, 3)), A.incidence(G, random_graph(G, rng, 2))
        E = rng.normal(size=(n, G))
        lhs = np.sum((Bs @ E @ Bg.T) ** 2)
        rhs = A.lambda2(Bs) * A.lambda2(Bg) * np.sum(A.double_centre(E) ** 2)
        assert A.lambda2(Bs) > 1e-9 and lhs >= rhs * (1 - 1e-12)


def test_expected_regret_bound_and_disconnected_mask():
    rng = np.random.default_rng(10)
    for _ in range(20):
        n, G = 4, 3
        es, eg = random_graph(n, rng, 1), random_graph(G, rng, 1)
        f = rng.normal(0, 0.5, (n, G))
        E = rng.normal(0, 0.6, (n, G))
        regrets, v = 0.0, np.inf
        for (i, j), (g, h) in itertools.product(es, eg):
            Ri, Rj, K = 6, 7, 6                                   # fixed informative margins
            eta = f[i, g] - f[i, h] - f[j, g] + f[j, h]
            t = eta + E[i, g] - E[i, h] - E[j, g] + E[j, h]
            regrets += A.expected_score(Ri, Rj, K, float(eta), float(eta)) - A.expected_score(Ri, Rj, K, float(eta), float(t))
            for s in np.linspace(min(eta, t), max(eta, t), 50):
                xs, p = A.brute_force_law(Ri, Rj, K, float(s))
                m = np.dot(xs, p)
                v = min(v, float(np.dot((np.array(xs) - m) ** 2, p)))
        Bs, Bg = A.incidence(n, es), A.incidence(G, eg)
        middle = v / 2 * np.sum((Bs @ E @ Bg.T) ** 2)
        low = v / 2 * A.lambda2(Bs) * A.lambda2(Bg) * np.sum(A.double_centre(E) ** 2)
        assert v > 0 and regrets >= middle * (1 - 1e-9) and middle >= low * (1 - 1e-12)
    assert A.lambda2(A.incidence(4, [(0, 1), (2, 3)])) < 1e-12   # two gene groups that never meet: no bound


# ----------------------------------------------------------------------------- count-model simulations
def simulate(noise, seed=11, n=400, G=20, depth=3.0, scale=1.0):
    """Counts with a known log-rate matrix f (plus spot and gene factors); the predictor is scale x f."""
    rng = np.random.default_rng(seed)
    f = rng.normal(0, 0.5, (n, G)) + rng.normal(0, 0.7, (n, 1)) + rng.normal(0, 0.7, (1, G))
    mu = depth * np.exp(f)
    bias = np.linspace(-1, 1, n)[:, None] * rng.normal(0, 1.0, (1, G))   # spatially varying gene capture
    if noise == "nb":
        mu = mu * rng.gamma(2.0, 0.5, (n, G))
    if noise == "lognormal":
        mu = mu * np.exp(rng.normal(-0.5, 1.0, (n, G)))
    if noise == "bias":
        mu = mu * np.exp(bias)
    C = rng.poisson(mu)
    if noise == "zi":
        C = np.where(rng.random((n, G)) < 0.3, 0, C)
    i, j = rng.integers(0, n, 40000), rng.integers(0, n, 40000)
    g = rng.integers(0, G, 40000)
    h = (g + rng.integers(1, G, 40000)) % G
    keep = i != j
    T = A.Tables(C, i[keep], j[keep], g[keep], h[keep])
    t = T.log_odds(scale * f)
    curve = A.temperature_curve(T, t)
    return dict(S=float(T.score(t).mean()), best=A.best_temperature(curve), over=float(T.score(2 * t).mean()),
                under=float(T.score(0.5 * t).mean()), informative=float(T.informative.mean()),
                S_with_bias=float(T.score(T.log_odds(f + bias)).mean()), per_var=float(T.score(t).sum() / T.null_moments()[1].sum()))


def test_poisson_truth_is_calibrated_and_beats_over_and_under_confidence():
    r = simulate("poisson")
    assert abs(r["best"] - 1) < 0.05 and r["S"] > 0 and r["S"] > r["over"] and r["S"] > r["under"]


def test_temperature_recovers_a_misscaled_predictor():
    assert abs(simulate("poisson", scale=3.0)["best"] - 1 / 3) < 0.02


@pytest.mark.parametrize("noise", ["nb", "lognormal", "zi"])
def test_independent_extra_poisson_noise_lowers_the_score_not_the_best_temperature(noise):
    """Cell-level multiplicative noise and random dropout that do not depend on f cancel in expectation in the log
    odds ratio: the information per table falls, the calibration does not."""
    base, r = simulate("poisson"), simulate(noise)
    assert 0 < r["S"] < 0.92 * base["S"] and abs(r["best"] - 1) < 0.1


def test_spatially_varying_gene_bias_is_not_cancelled():
    """A spot-by-gene capture ramp is an interaction: a predictor that learns it is rewarded as if it were biology."""
    r = simulate("bias")
    assert r["S_with_bias"] > r["S"] + 0.05


def test_uniform_depth_loss_keeps_calibration_but_shrinks_the_score():
    base, low = simulate("poisson"), simulate("poisson", depth=0.3)
    assert abs(low["best"] - 1) < 0.1 and low["S"] < 0.2 * base["S"] and low["informative"] < base["informative"]
    assert 0.6 < low["per_var"] / base["per_var"] < 1.4          # gain per unit null variance moves far less


# ----------------------------------------------------------------------------- sampling
def test_sampling_is_deterministic_stratified_and_blind_to_outcomes():
    rng = np.random.default_rng(12)
    um = rng.uniform(0, 3000, (300, 2))
    half = np.where(um[:, 0] < 1400, 0, np.where(um[:, 0] > 1600, 1, -1))
    strata = np.arange(20) % 4
    partners = [np.array([(g + 2) % 20, (g + 4) % 20]) if g < 10 else np.zeros(0, int) for g in range(20)]
    a = A.sample_tables(um, half, 20, strata, partners, 24000, 5)
    b = A.sample_tables(um, half, 20, strata, partners, 24000, 5)
    assert all(np.array_equal(a[k], b[k]) for k in a)
    assert (half[a["i"]] == half[a["j"]]).all() and (half[a["i"]] == a["half"]).all() and (a["g"] != a["h"]).all()
    d = np.sqrt(((um[a["i"]] - um[a["j"]]) ** 2).sum(1))
    for k, (lo, hi) in enumerate(A.BANDS_UM):
        assert (d[a["band"] == k] > lo).all() and (d[a["band"] == k] <= hi + 1e-6).all()
    assert len(np.unique(A.cell_codes(a))) == 2 * 4 * 3 and len(set(np.bincount(np.unique(A.cell_codes(a), return_inverse=True)[1]))) == 1
    m = a["type"] == 1
    assert (strata[a["g"][m]] == strata[a["h"][m]]).all()
    c = a["type"] == 2
    assert all(h in partners[g] for g, h in zip(a["g"][c], a["h"][c]))


def test_strata_estimate_weights_strata_equally():
    codes = np.r_[np.zeros(10), np.ones(1000)].astype(int)
    st = A.Strata(codes, np.ones(1010, bool))
    v = np.r_[np.full(10, 2.0), np.zeros(1000)]
    assert abs(st.per_sampled(v)[0] - 1.0) < 1e-15


# ----------------------------------------------------------------------------- sealed data
def test_no_sealed_dependency():
    accession = "GSE" + "250346"
    with pytest.raises(RuntimeError):
        X.guard(Path("x") / accession / "a.npz")
    with pytest.raises(RuntimeError):
        X.guard("archive/phase2_lung_sealed/a.npz")
    for p in HERE.iterdir():
        if p.suffix in (".py", ".sh"):
            assert accession not in p.read_text(encoding="utf-8"), p.name
    inputs = HERE / "inputs_manifest.txt"
    text = inputs.read_text()
    assert len(text.splitlines()) > 100 and accession not in text and "sealed" not in text


# ----------------------------------------------------------------------------- the saved run
def results():
    return json.loads((HERE / "results.json").read_text())


def test_results_controls_and_composition_identity():
    R = results()
    assert set(R["cohorts"]) == {"P1", "L", "B-V", "B-HD", "H"}
    for name, c in R["cohorts"].items():
        for ctl in ("A1", "A1p", "sep"):
            for tag, row in c["leaderboard"][ctl].items():
                assert row["max_abs_S"] == 0.0 and row["max_abs_t"] == 0.0, (name, ctl, tag)
                assert row["uncal"]["per_sampled"]["mean"] == 0.0
        assert c["composition_vs_base"]["comp_exact"]["max_abs"] < 1e-11
        assert c["composition_vs_base"]["comp_exact"]["mean_abs"] < 1e-14
        assert c["composition_vs_base"]["comp_pipeline"]["max_abs"] > 1e-3
        assert c["factorial"]["max_abs_S_change"] < 1e-11


def test_results_reproduce_the_frozen_priority_outputs():
    R = results()
    assert R["p1_published_check"]["max_abs_gap"] < 1e-5
    for name, c in R["cohorts"].items():
        assert all(v["linear_D_gap"] < 1e-9 for v in c["maps"].values()), name
        if name != "P1":
            assert c["a4_minus_a3"]["frozen_scorer_recomputed"]["max_gap_to_score_json"] < 1e-6, name
