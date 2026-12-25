"""Offline tests on synthetic arrays and a synthetic release root. No Partition F data is opened."""

import base64
import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timedelta, timezone
from itertools import product

import numpy as np
import pytest

import phase4_eval as ev

HERE = ev.HERE
P3 = HERE / "phase3_shootout"
if not P3.is_dir():
    P3 = HERE.parent / "phase3_shootout"
P3_LOCK = ev.PROTOCOL["phase3"]
NEEDED = {g for v in [*P3_LOCK["programs"].values(), *P3_LOCK["pairs"]] for g in v}
KEPT = sorted(NEEDED | {5, 1000})  # A cohort panel in original Phase 3 indices.
GENES = len(KEPT)
PROGRAMS = ev.remap_programs(KEPT)
UNBOUND = {"rule_A_winner": None, "rule_B_winner": None}


@pytest.fixture(autouse=True)
def unbound_protocol(monkeypatch):
    """Synthetic winners must not depend on the binding of the protocol on disk."""
    monkeypatch.setitem(ev.PROTOCOL, "winners", dict(UNBOUND))


def score_section(C, R, p, T, programs=PROGRAMS, panel_indices=KEPT, **kwargs):
    return ev.score_section(C, R, p, T, programs, panel_indices=panel_indices, **kwargs)


@pytest.fixture
def section():
    rng = np.random.default_rng(3)
    C = rng.poisson(rng.gamma(2, 2, (60, 1)) * rng.gamma(1, 1, GENES), (60, GENES)).astype(float)
    C[[4, 17]] = 0
    R = np.exp(rng.normal(0, 1, (60, GENES))) + 0.05 * C
    p = rng.dirichlet(np.ones(GENES) * 3)
    return C, R, p


# ---------------------------------------------------------------- section scores


def test_offdiag_matches_brute_force(section):
    C, R, p = section
    C[:, 3] = 2  # Constant genes contribute zero.
    R[:, 5] = 0.7
    keep = C.sum(1) > 0
    x, y = np.log1p(R[keep]), np.log1p(C[keep])
    total = 0
    for i in range(GENES):
        for j in range(GENES):
            if i != j and x[:, i].std() > 1e-9 and y[:, j].std() > 1e-9:
                total += np.corrcoef(x[:, i], y[:, j])[0, 1]
    s = score_section(C, R, p, 1.0)
    assert s["offdiag_raw_r"] == pytest.approx(total / (GENES * (GENES - 1)), abs=1e-13)
    assert s["H1"] == s["offdiag_raw_r"] - 0.5 * s["raw_r"]
    assert s["H2"] == s["raw_r"] - s["panel_r"]
    assert s["wrong_minus_correct"] == s["offdiag_raw_r"] - s["raw_r"]


@pytest.mark.parametrize("T", [0.0, 0.5, 1.0, 2.0])
def test_scores_match_phase3_reference(section, T):
    C, R, p = section
    units = np.random.default_rng(0).normal(size=(60, 3))
    units[:, 2] = C.sum(1) + 5
    cfg = dict(programs={k: v for k, v in PROGRAMS.items() if k != "near_identical"},
               pairs=PROGRAMS["near_identical"])
    ref = ev.metrics.section_scores(C, R, p, units, np.ones(60), cfg, 0, T)
    s = score_section(C, R, p, T)
    assert s["n_units"] == ref["spots"] == 58 and s["zero_total_units"] == 2
    for ours, theirs in (("G_s", "G"), ("G_T1", "G_T1"), ("panel_r", "panel"), ("raw_r", "raw_r")):
        assert s[ours] == pytest.approx(ref[theirs], abs=1e-13)
    assert set(s["program_errors"]) == set(ev.PROGRAM_SETS) and len(ev.PROGRAM_SETS) == 10
    for k, v in ref["programs"].items():
        error = sum(abs(v["pred"][q] - v["obs"][q]) for q in ("cov", "contrast"))
        assert s["program_errors"][k] == pytest.approx(error, abs=1e-12)


def test_h2_uses_unit_temperature(section):
    C, R, p = section
    one, two = score_section(C, R, p, 1.0), score_section(C, R, p, 2.0)
    assert one["panel_r"] == one["panel_r_T1"] == two["panel_r_T1"] != two["panel_r"]
    assert one["H2"] == two["H2"] == one["raw_r"] - one["panel_r"]


def test_program_error_and_gain_by_hand(section):
    C, R, p = section
    s = score_section(C, R, p, 0.5)
    keep = C.sum(1) > 0
    c, q = C[keep], np.sqrt(R[keep])
    q /= q.sum(1, keepdims=True)
    assert s["G_s"] == pytest.approx((c * np.log(q / p)).sum() / c.sum(), abs=1e-13)
    maps = [np.log1p(1e4 * q), np.log1p(1e4 * c / c.sum(1, keepdims=True))]
    stats = []
    for a in maps:
        z = a - a.mean(0)
        pairs = PROGRAMS["near_identical"]
        stats.append((np.mean([(z[:, i] * z[:, j]).mean() for i, j in pairs]),
                      np.mean([((z[:, i] - z[:, j]) ** 2).mean() for i, j in pairs])))
    expected = abs(stats[0][0] - stats[1][0]) + abs(stats[0][1] - stats[1][1])
    assert s["program_errors"]["near_identical"] == pytest.approx(expected, abs=1e-12)


def test_separable_gain_is_zero(section):
    C, R, p = section
    M = R.sum(1, keepdims=True)
    uniform = np.full(GENES, 1 / GENES)
    exact = score_section(C, np.repeat(M, GENES, 1), uniform, 1.0, separable=True)
    assert exact["G_s"] == exact["G_T1"] == exact["panel_r"] == 0
    s = score_section(C, M * p, p, 1.0, separable=True)
    assert abs(s["G_s"]) <= 1e-12 and s["panel_r"] == 0
    with pytest.raises(ValueError, match="Separable"):
        score_section(C, R, p, 1.0, separable=True)


def test_section_rejects_invalid_inputs(section):
    C, R, p = section

    def score(c=C, r=R, ref=p, t=1.0):
        return score_section(c, r, ref, t)

    one = np.zeros_like(C)
    one[0] = 1
    two = one.copy()
    two[1] = 2
    assert score(two)["n_units"] == 2
    zero_rate, nan_rate, zero_ref = R.copy(), R.copy(), p.copy()
    zero_rate[4, 0], nan_rate[0, 0], zero_ref[0] = 0, np.nan, 0
    bad = [dict(c=one), dict(c=C - 1), dict(c=C + 0.5), dict(c=C[:, :5]), dict(r=zero_rate),
           dict(r=nan_rate), dict(ref=zero_ref), dict(ref=p * 2), dict(t=-1), dict(t=np.nan)]
    for kwargs in bad:
        with pytest.raises(ValueError):
            score(**kwargs)
    extreme = R.copy()
    extreme[0, 0] = 1e-300
    with pytest.raises(ValueError, match="underflowed"):
        score(r=extreme, t=2.0)


def test_remap_programs():
    p3 = ev.PROTOCOL["phase3"]
    assert set(PROGRAMS) == set(ev.PROGRAM_SETS)
    for name, genes in p3["programs"].items():
        assert [KEPT[i] for i in PROGRAMS[name]] == genes
    assert [[KEPT[i] for i in pair] for pair in PROGRAMS["near_identical"]] == p3["pairs"]
    assert ev.remap_programs(np.array(KEPT)) == PROGRAMS
    for bad in (sorted(NEEDED - {1293}), KEPT[::-1], KEPT + [KEPT[-1]], KEPT + [1321], [-1] + KEPT,
                [float(i) for i in KEPT], [True] + KEPT, [np.True_] + KEPT, [str(i) for i in KEPT]):
        with pytest.raises(ValueError):
            ev.remap_programs(bad)


def test_programs_must_match_the_frozen_map(section):
    C, R, p = section
    cyclin, pairs = PROGRAMS["cyclin"], PROGRAMS["near_identical"]
    as_numpy = {k: np.array(v) for k, v in PROGRAMS.items()}
    assert score_section(C, R, p, 1.0, as_numpy) == score_section(C, R, p, 1.0)
    one = next(k for k, v in PROGRAMS.items() if k != "near_identical" and 1 in v)
    as_bool = [True if i == 1 else i for i in PROGRAMS[one]]
    changes = [
        {"cyclin": cyclin[:-1]}, {"cyclin": cyclin[::-1]}, {"cyclin": cyclin + cyclin[:1]},
        {"cyclin": [*cyclin[:-1], 99]}, {"cyclin": [*cyclin[:-1], -1]},
        {"cyclin": [float(i) for i in cyclin]}, {one: as_bool},
        {"near_identical": pairs[:2]}, {"near_identical": pairs + pairs[:1]},
        {"near_identical": [pairs[1], pairs[0], pairs[2]]}, {"extra": [0, 1]},
        {"near_identical": [[float(i) for i in q] for q in pairs]},
    ]
    bad = [dict(PROGRAMS, **c) for c in changes]
    bad.append({k: v for k, v in PROGRAMS.items() if k != "cyclin"})
    for programs in bad:
        with pytest.raises(ValueError):
            score_section(C, R, p, 1.0, programs)
    with pytest.raises(ValueError, match="columns"):
        longer = sorted(set(KEPT) | {1001})
        score_section(C, R, p, 1.0, ev.remap_programs(longer), panel_indices=longer)


def test_section_record(section):
    C, R, p = section
    keys = [f"u{i}" for i in range(60)]
    args = dict(section="S", donor="D", slide="V", seed=0, arm="molf", analysis="primary",
                unit_keys=keys, barcodes=keys, panel=KEPT, panel_indices=KEPT, C=C, R=R, p_ref=p,
                T=1.0, programs=PROGRAMS)
    a = ev.section_record(**args)
    b = ev.section_record(**dict(args, arm="stpath", R=R * 2))
    assert a["scores"] == score_section(C, R, p, 1.0) and a["n_units"] == 58 and a["T"] == 1
    assert all(ev._is_digest(a[k]) and a[k] == b[k] for k in ev.DIGESTS)
    assert a["prediction_sha256"] != b["prediction_sha256"]
    order = np.r_[1, 0, 2:60]
    c = ev.section_record(**dict(args, unit_keys=[keys[i] for i in order], C=C[order], R=R[order]))
    assert c["unit_keys_sha256"] != a["unit_keys_sha256"] and c["totals_sha256"] != a["totals_sha256"]
    for bad in (dict(unit_keys=keys[:-1] + keys[:1]), dict(barcodes=keys[1:]), dict(panel=KEPT[1:])):
        with pytest.raises(ValueError):
            ev.section_record(**dict(args, **bad))


# ---------------------------------------------------------------- yield swap


@pytest.mark.parametrize("T_a,T_b", [(1.0, 1.0), (0.5, 1.5)])
def test_yield_swap_invariance(section, T_a, T_b):
    C, R, p = section
    R_b = R[::-1] * np.random.default_rng(1).lognormal(0, 2, (60, 1))
    out = ev.yield_swap_pair(C, R, T_a, R_b, T_b, p)
    keep = C.sum(1) > 0
    c, a, b = C[keep], R[keep], R_b[keep]
    M_a, M_b = a.sum(1, keepdims=True), b.sum(1, keepdims=True)

    def raw(r):
        return ev.metrics.pearson(np.log1p(r), np.log1p(c))

    for r, m, t in ((a, M_b, T_a), (b, M_a, T_b)):
        swapped = r / r.sum(1, keepdims=True) * m
        x, y = [ev._composition_scores(c, z, t, p) for z in (r, swapped)]
        assert np.abs(np.subtract(x, y)).max() <= 1e-12
    assert out["own_raw_diff"] == pytest.approx(raw(a) - raw(b), abs=1e-14)
    assert out["swapped_raw_diff"] == pytest.approx(
        raw(a / M_a * M_b) - raw(b / M_b * M_a), abs=1e-14)


def test_yield_swap_rank_flip(section):
    C, _, p = section
    C = C + 1
    good, bad = C.sum(1, keepdims=True), 1 / C.sum(1, keepdims=True)
    q = np.random.default_rng(2).dirichlet(np.ones(GENES) * 50, 60)
    r = np.random.default_rng(5).dirichlet(np.ones(GENES) * 50, 60)
    out = ev.yield_swap_pair(C, q * good, 1, r * bad * 1e3, 1, p)
    assert out["own_raw_diff"] > 0 > out["swapped_raw_diff"] and out["rank_flip"] is True
    same = ev.yield_swap_pair(C, q * good, 1, q * good, 1, p)
    assert same == dict(own_raw_diff=0, swapped_raw_diff=0, rank_flip=False)
    # Equal yields leave the order alone.
    keep = ev.yield_swap_pair(C, (0.5 * q + 0.5 * C / good) * good, 1, r * good, 1, p)
    assert keep["own_raw_diff"] > 0 and keep["rank_flip"] is False


def test_yield_swap_stops_on_broken_invariance(section, monkeypatch):
    C, R, p = section
    # Refloor after the exchange, which the protocol forbids.
    monkeypatch.setattr(ev, "_exchange", lambda Q, M: np.maximum(Q * M, 0.5))
    with pytest.raises(ValueError, match="changed by"):
        ev.yield_swap_pair(C, R, 1.0, R[::-1], 1.0, p)


# ---------------------------------------------------------------- slide inference


def brute_p(d):
    cutoff = abs(sum(d)) - 1e-13 * sum(map(abs, d))
    return sum(
        abs(sum(a * b for a, b in zip(s, d))) >= cutoff for s in product((-1, 1), repeat=len(d))
    ) / 2 ** len(d)


@pytest.mark.parametrize("n,floor", [(6, 0.03125), (7, 0.015625)])
def test_sign_flip_floors(n, floor):
    assert ev.exact_sign_flip([1] * n) == ev.exact_sign_flip([-0.1] * n) == floor
    assert ev.exact_sign_flip([1] * (n - 1) + [0]) == 2 * floor
    assert ev.exact_sign_flip([0] * n) == 1
    assert ev.exact_sign_flip([0.1, 0.2, -0.3] + [0] * (n - 3)) == 1
    rng = np.random.default_rng(n)
    for d in [*rng.normal(0.3, 1, (20, n)), *rng.integers(-2, 3, (20, n)) * 0.1]:
        assert ev.exact_sign_flip(d) == brute_p(d)


def test_sign_flip_large_n_and_errors():
    # Equal magnitudes have a binomial null, for both algorithms.
    from math import comb

    for n in (24, 25, 26):
        d = np.r_[np.ones(n - 6), -np.ones(6)] * 0.1
        tail = 2 * sum(comb(n, k) for k in range(7)) / 2**n
        assert ev.exact_sign_flip(d) == tail
    d = np.random.default_rng(0).normal(0.2, 1, 24)
    assert ev.exact_sign_flip(np.r_[d, 0]) == ev.exact_sign_flip(d)
    for bad in ([], [np.nan], [np.inf, 1], [[1, 2]], [1] * 41):
        with pytest.raises(ValueError):
            ev.exact_sign_flip(bad)


def test_nesting_and_sensitivities():
    # Slide s1: donor d1 has sections x and y, donor d2 has z. Slide s2: donor d3 has w.
    values = {("s1", "d1", "x"): (1, 3), ("s1", "d1", "y"): (4, 4), ("s1", "d2", "z"): (9, 9),
              ("s2", "d3", "w"): (0, 2)}
    rows = [(*k, seed, v) for k, vs in values.items() for seed, v in enumerate(vs)]
    slides = ev.aggregate_slides(rows[::-1])
    assert slides == {"s1": 6, "s2": 1} and list(slides) == ["s1", "s2"]
    assert ev.equal_donor_sensitivity(rows) == pytest.approx((3 + 9 + 1) / 3)
    assert ev.leave_one_slide_out(slides) == {"s1": 1, "s2": 6}
    for bad in (rows + rows[:1], rows[:-1], rows + [("s2", "d1", "v", 0, 1), ("s2", "d1", "v", 1, 1)],
                rows + [("s1", "d2", "x", 2, 1)], [], [("s", "d", "x", 0, np.nan)]):
        with pytest.raises(ValueError):
            ev.aggregate_slides(bad)


def test_bootstrap_is_deterministic_and_shares_draws():
    ids = ["HD8", "HD2", "HD3", "HD7", "HD4", "HD6"]
    x = np.random.default_rng(9).normal(size=(6, 3))
    x[:, 2] = 2 * x[:, 0] + 1
    limits = ev.slide_bootstrap(ids, x)
    order = np.argsort(ids)
    index = np.random.Generator(np.random.PCG64(0)).integers(0, 6, size=(10000, 6))
    expected = np.quantile(x[order][index].mean(1), [0.025, 0.975], axis=0)
    np.testing.assert_allclose(limits, expected, rtol=0, atol=1e-14)
    np.testing.assert_array_equal(limits, ev.slide_bootstrap(np.array(ids)[order], x[order]))
    for j in range(3):  # Every contrast uses the same draws.
        np.testing.assert_array_equal(limits[:, j], ev.slide_bootstrap(ids, x[:, j]))
    np.testing.assert_allclose(limits[:, 2], 2 * limits[:, 0] + 1, atol=1e-13)
    assert not np.array_equal(limits, ev.slide_bootstrap(ids, x, seed=1))
    with pytest.raises(ValueError):
        ev.slide_bootstrap(["a", "a"], [1, 2])


# ---------------------------------------------------------------- cohort evaluation


WINNERS = {"rule_A_winner": "raw", "rule_B_winner": "cp"}
BASE = dict(T=1.0, n_units=50, G_s=0.1, G_T1=0.1, panel_r=0.2, panel_r_T1=0.2, raw_r=0.3,
            offdiag_raw_r=0.2)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def cohort_records(cohort="F1", analysis="primary", predictions={}, **changes):
    """Records with constant arms. changes: arm -> {metric: value or f(slide)}."""
    arms = {a: dict(BASE) for a in ev.PROTOCOL["comparators"]}
    arms["separable"].update(G_s=0.0, G_T1=0.0, panel_r=0.0, raw_r=0.35)
    arms["rule_B_winner"].update(G_s=0.11, G_T1=0.11, panel_r=0.21, raw_r=0.25)
    out = []
    for section, (donor, slide) in ev.cohort_support(cohort, analysis).items():
        for arm, base in arms.items():
            s = dict(base, program_errors=dict.fromkeys(ev.PROGRAM_SETS, 0.5))
            for key, v in changes.get(arm, {}).items():
                v = v(slide) if callable(v) else v
                if key in ev.PROGRAM_SETS:
                    s["program_errors"][key] = v
                else:
                    s[key] = v
            for seed in (0, 1, 2):
                out.append(dict(
                    section=section, donor=donor, slide=slide, arm=arm, seed=seed,
                    analysis=analysis, T=s["T"], n_units=s["n_units"],
                    **{k: sha((k + section * (k != "panel_sha256")).encode()) for k in ev.DIGESTS},
                    prediction_sha256=sha((section + predictions.get(arm, arm)).encode()),
                    scores=copy.deepcopy(s),
                ))
    return out


def run(cohort="F1", winners=WINNERS, analysis="primary", **changes):
    return ev.evaluate_cohort(
        cohort, cohort_records(cohort, analysis, **changes), winners, analysis
    )


@pytest.mark.parametrize("cohort,n,p,holm", [("F1", 6, 0.03125, 0.1875), ("F2", 7, 0.015625, 0.09375)])
def test_confirmatory_success_and_secondary_floor(cohort, n, p, holm):
    r = run(cohort)
    assert len(r["slides"]) == n and r["p_floor"] == p
    first, second = r["H_F1"]["stages"]
    assert (first["endpoint"], second["endpoint"]) == ("G_s", "panel_r")
    for s in (first, second):
        assert s["p"] == s["adj_p"] == p and s["passed"] and s["confirmatory"]
    assert r["H_F1_success"] is True and all(r["H_F1"]["practical"].values())
    assert list(r["secondary"]) == ev.INFERENCE["secondary"]["family"]
    for s in r["secondary"].values():
        assert s["p"] == p and s["adj_p"] == holm and s["confirmatory"] is False
    assert all(f["reversal"] is True for f in r["H_F2"].values())
    assert r["provenance"] == ev.PROTOCOL["cohorts"][cohort]["provenance"]
    json.dumps(r, allow_nan=False)


def flip(slides, up, down):
    return lambda s: down if s in slides else up


def test_stage_one_failure_closes_stage_two():
    r = run(rule_B_winner={"G_s": flip(["HD2"], 0.11, 0.09)})
    first, second = r["H_F1"]["stages"]
    # One reversed slide: 14 of 64 assignments are at least as extreme for equal magnitudes.
    assert first["estimate"] > 0 and first["p"] == first["adj_p"] == 14 / 64 and not first["passed"]
    assert second["p"] == 0.03125 and second["adj_p"] is None
    assert not second["confirmatory"] and not second["passed"] and r["H_F1_success"] is False


def test_significant_harm_never_passes():
    r = run(rule_B_winner={"G_s": 0.05})
    first, second = r["H_F1"]["stages"]
    assert first["p"] == 0.03125 and first["estimate"] < 0 and not first["passed"]
    assert not second["confirmatory"] and r["H_F1_success"] is False
    assert not any(f["reversal"] for f in r["H_F2"].values())


def test_stage_two_failure():
    r = run(rule_B_winner={"panel_r": flip(["HD2"], 0.21, 0.199)})
    first, second = r["H_F1"]["stages"]
    assert first["passed"] and second["confirmatory"] and not second["passed"]
    assert second["adj_p"] == second["p"] == 0.0625 and r["H_F1_success"] is False


def test_adjusted_p_is_running_maximum():
    r = run("F2", rule_B_winner={"G_s": flip(["Visium2"], 0.11, 0.0999)})
    first, second = r["H_F1"]["stages"]
    assert first["p"] == 0.03125 and first["passed"]
    assert second["p"] == 0.015625 and second["adj_p"] == 0.03125 and second["passed"]


@pytest.mark.parametrize("name", ev.PROGRAM_SETS)
def test_program_guard_veto(name):
    r = run(rule_B_winner={name: 0.5 + 1e-9})
    assert all(s["passed"] for s in r["H_F1"]["stages"])
    assert r["H_F1"]["program_vetoes"] == [name] and r["H_F1_success"] is False
    assert run(rule_B_winner={name: 0.4})["H_F1_success"] is True


def test_practical_flags_do_not_change_success():
    r = run(rule_B_winner={"G_s": 0.1005, "panel_r": 0.204})
    assert r["H_F1_success"] is True and r["H_F1"]["practical"] == {"G_s": False, "panel_r": False}


def test_same_winner():
    same = {"rule_A_winner": "raw", "rule_B_winner": "raw"}
    a = {k: BASE[k] for k in ("G_s", "G_T1", "panel_r", "raw_r")}
    reused = {"rule_A_winner": "one", "rule_B_winner": "one"}
    r = run(winners=same, predictions=reused, rule_B_winner=a)
    assert r["same_winner"] and r["H_F1_success"] is False
    assert all(s["estimate"] == 0 and s["p"] == 1 and not s["passed"] for s in r["H_F1"]["stages"])
    assert r["secondary"]["raw_A_minus_B"]["p"] == 1
    assert not any(f["reversal"] for f in r["H_F2"].values())
    # Different scores, different T with equal scores, or a different prediction.
    for kwargs in (dict(predictions=reused), dict(predictions=reused, rule_B_winner=dict(a, T=0.5)),
                   dict(rule_B_winner=a)):
        with pytest.raises(ValueError, match="reuse one prediction"):
            run(winners=same, **kwargs)


@pytest.mark.parametrize("change", [
    dict(n_units=49), dict(n_units=1), dict(n_units=50.0), dict(n_units=None), dict(analysis="dense"),
    dict(T=0.5), dict(T=None), dict(prediction_sha256="abc"), dict(prediction_sha256=None),
    *[{k: v} for k in ev.DIGESTS for v in ("0" * 64, None)],
])
def test_misaligned_record_stops_the_cohort(change):
    rows = cohort_records()
    rows[7].update(change)
    if type(change.get("n_units")) is int:
        rows[7]["scores"].update(change)  # Consistent within the record, wrong against its pairs.
    with pytest.raises(ValueError, match="Record"):
        ev.evaluate_cohort("F1", rows, WINNERS)
    for key in change:
        del rows[7][key]
    with pytest.raises(ValueError, match="Record"):
        ev.evaluate_cohort("F1", rows, WINNERS)


def test_alignment_covers_whole_sections_and_the_panel():
    rows = cohort_records()
    for r in rows:
        if r["section"] == rows[0]["section"]:
            r["panel_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="different panels"):
        ev.evaluate_cohort("F1", rows, WINNERS)
    rows = cohort_records()
    for r in rows:  # One seed scored on other units, consistently across arms.
        if r["seed"] == 2:
            r["totals_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="not aligned"):
        ev.evaluate_cohort("F1", rows, WINNERS)


def test_failed_assumptions_are_descriptive():
    rows = cohort_records()
    r = ev.evaluate_cohort("F1", rows, WINNERS, assumptions_met=False)
    good = ev.evaluate_cohort("F1", rows, WINNERS)
    assert good["assumptions_met"] and not good["descriptive_only"]
    assert r["descriptive_only"] and r["assumptions_met"] is False and r["H_F1_success"] is None
    for s in [*r["H_F1"]["stages"], *r["secondary"].values()]:
        assert s["p"] is None and s["adj_p"] is None and s["confirmatory"] is False
    for k, v in good["contrasts"].items():
        assert r["contrasts"][k]["estimate"] == v["estimate"] and r["contrasts"][k]["p"] is None
    json.dumps(r, allow_nan=False)
    with pytest.raises(ValueError):
        ev.evaluate_cohort("F1", rows, WINNERS, assumptions_met=None)


def test_f2_repeat_comparison():
    names = ("primary", "without_GSM8283912", "dense", "dense_without_GSM8283912")
    results = [run("F2", analysis=n, rule_B_winner={"panel_r": v})
               for n, v in zip(names, (0.21, 0.19, 0.21, 0.22))]
    out = ev.compare_f2_repeat(*results)
    assert list(out["thresholds"]) == ["0.50", "0.95"] and out["descriptive_only"]
    a, b = [v["B_minus_A:panel_r"] for v in out["thresholds"].values()]
    assert a["difference"] == pytest.approx(-0.02) and a["sign_change"] is True
    assert b["difference"] == pytest.approx(0.01) and b["sign_change"] is False
    assert a["primary_p"] == a["repeat_p"] == 0.015625
    assert set(out["thresholds"]["0.95"]) == set(results[0]["contrasts"])
    json.dumps(out, allow_nan=False)
    with pytest.raises(ValueError):
        ev.compare_f2_repeat(*results[::-1])


def test_raw_tie_is_no_reversal():
    r = run(rule_B_winner={"raw_r": 0.3})
    assert r["H_F2"]["raw_A_minus_B"]["reversal"] is False
    assert r["H_F2"]["raw_separable_minus_B"]["reversal"] is True


def test_retention_threshold():
    r = run(molf={"raw_r": 0.02, "offdiag_raw_r": 0.01}, stpath={"raw_r": 0.021, "offdiag_raw_r": 0.0105})
    assert r["H_F3"]["molf"]["retention_percent"] is None
    assert r["H_F3"]["stpath"]["retention_percent"] == pytest.approx(50)
    assert r["H_F3"]["stpath"]["H1"] == pytest.approx(0)
    assert r["H_F3"]["stpath"]["wrong_minus_correct"] == pytest.approx(-0.0105)
    assert r["H_F3"]["molf"]["H2"] == pytest.approx(0.02 - 0.2)


def test_holm_steps():
    p = dict(a=0.04, b=0.01, c=0.02, d=0.5, e=0.02, f=1.0)
    out = ev.holm_bonferroni(p)
    assert list(out) == list(p)
    assert out == pytest.approx(dict(b=0.06, c=0.1, e=0.1, a=0.12, d=1.0, f=1.0))


def test_sensitivity_is_descriptive():
    r = ev.evaluate_cohort("F1", cohort_records(analysis="all_16"), WINNERS, "all_16")
    assert r["descriptive_only"] and r["H_F1_success"] is None and r["p_floor"] == 0.0078125
    assert all(s["adj_p"] is None and not s["confirmatory"] for s in r["H_F1"]["stages"])
    assert all(s["adj_p"] is None for s in r["secondary"].values())
    dense = ev.cohort_support("F2", "dense_without_GSM8283912")
    assert len(dense) == 22 and "GSM8283912" not in dense
    with pytest.raises(ValueError):
        ev.cohort_support("F1", "invented")


def test_cohort_fails_closed():
    good = cohort_records()

    def edited(change):
        rows = copy.deepcopy(good)
        change(rows)
        return rows

    def first(rows, arm):
        return next(r for r in rows if r["arm"] == arm)

    bad = [
        good[:-1],
        good + good[:1],
        [r for r in good if r["slide"] != "HD2"],
        [r for r in good if r["arm"] != "stpath"],
        cohort_records(analysis="all_16"),
        edited(lambda x: x[0].update(slide="HD8")),
        edited(lambda x: x[0]["scores"].update(raw_r=float("nan"))),
        edited(lambda x: x[0]["scores"]["program_errors"].pop("cyclin")),
        edited(lambda x: first(x, "molf")["scores"].update(T=0.5)),
        edited(lambda x: first(x, "rule_A_winner")["scores"].update(T=0.5)),
        edited(lambda x: first(x, "separable")["scores"].update(G_s=1e-9)),
    ]
    for rows in bad:
        with pytest.raises(ValueError):
            ev.evaluate_cohort("F1", rows, WINNERS)
    with pytest.raises(ValueError):
        ev.evaluate_cohort("F1", good, {"rule_A_winner": "raw", "rule_B_winner": None})


def test_swap_aggregation():
    pairs = ev.PROTOCOL["hypotheses"]["H-F3"]["swap_pairs"]
    rows = [
        dict(section=s, donor=d, slide=v, seed=k, pair=p,
             swap=dict(own_raw_diff=0.1, swapped_raw_diff=-0.2 if p[1] == "molf" else 0.0))
        for s, (d, v) in ev.cohort_support("F1").items() for k in (0, 1, 2) for p in pairs
    ]
    out = ev.evaluate_swaps("F1", rows)
    assert list(out["pairs"]) == [f"{a}__vs__{b}" for a, b in pairs] and len(out["pairs"]) == 6
    assert all(v["rank_flip"] is k.endswith("molf") for k, v in out["pairs"].items())
    assert (out["cohort"], out["provenance"], out["analysis"]) == ("F1", "PROVEN_DISJOINT", "primary")
    json.dumps(out, allow_nan=False)
    with pytest.raises(ValueError):
        ev.evaluate_swaps("F1", rows[1:])


# ---------------------------------------------------------------- freeze


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json.dumps(obj).encode())


def openssl(*args):
    return subprocess.run([ev._openssl(), *map(str, args)], check=True, capture_output=True).stdout


def key_pair(folder, algorithm="ed25519"):
    private = folder / f"{algorithm}.pem"
    openssl("genpkey", "-algorithm", algorithm, "-out", private)
    return private, openssl("pkey", "-in", private, "-pubout")


@pytest.fixture(scope="session")
def keys(tmp_path_factory):
    """Throwaway keys: (private path, public PEM) of the coordinator and of an attacker."""
    return [key_pair(tmp_path_factory.mktemp(name)) for name in ("coordinator", "attacker")]


def signature(private, message, tmp):
    (tmp / "message").write_bytes(message)
    openssl("pkeyutl", "-sign", "-inkey", private, "-rawin", "-in", tmp / "message",
            "-out", tmp / "signature")
    return base64.b64encode((tmp / "signature").read_bytes()).decode()


def sign(root, private, sig=None, auth=None):
    """Sign the freeze and authorize it. sig and auth change fields before signing."""
    raw = (root / "FREEZE.sha256").read_bytes()
    meta = dict(freeze_sha256=sha(raw), utc_ts="2026-12-25T12:00:00Z", signer="coordinator")
    meta.update(sig or {})
    dump(root / "FREEZE.sig.json", dict(meta, signature=signature(private, raw, root.parent)))
    body = dict(meta, utc_ts="2026-12-25T13:00:00Z", authorized_release=True, freeze_sha256=sha(raw))
    body.update(auth or {})
    message = ev.authorization_message(body)
    dump(root / "release_authorization.json",
         dict(body, signature=signature(private, message, root.parent)))


def member(root, path, **extra):
    return dict(path=path, sha256=sha((root / path).read_bytes()), **extra)


def edit(root, name, change):
    obj = json.loads((root / name).read_bytes())
    change(obj)
    dump(root / name, obj)


@pytest.fixture
def root(tmp_path):
    """A complete release root: real pinned design files, synthetic everything else."""
    root = tmp_path / "release"
    for name in ev.FREEZE["fixed"]:
        source = P3 / name.split("/")[1] if name.startswith("phase3_shootout/") else HERE / name
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        if source.is_file():
            shutil.copyfile(source, root / name)
        else:
            (root / name).write_bytes(b"synthetic\n")
    manifest = json.loads((P3 / "MANIFEST_V1.json").read_bytes())
    a, b = sorted(k for k, v in manifest["arms"].items() if v == "candidate")[:2]
    dump(root / "phase4_protocol.json",
         dict(ev.PROTOCOL, winners={"rule_A_winner": a, "rule_B_winner": b}))
    dump(root / "selection.json", {"rule_A": a, "rule_B": b})
    tests = dict(passed=9, failed=0, skipped=0)
    dump(root / "preflight.json", dict(
        offline_tests=tests, synthetic_tests=tests, hest_replay_tests=tests, restart_checks=tests,
        zero_rna_count_access=True, code_sha256=P3_LOCK["code_sha256"],
        manifest_sha256=P3_LOCK["manifest_sha256"],
    ))
    panel = dict(symbols=[manifest["panel"][i] for i in KEPT], programs=PROGRAMS)
    predictions = dict(arms=ev.PROTOCOL["comparators"], seeds=[0, 1, 2])
    curve = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5, 0.2, 0.1]
    extra = {
        "phase3_checkpoints.json": dict(
            n_checkpoints=170, n_paired_records=39678, n_independent_components=12),
        "hest_oof.json": dict(winners={k: dict(T=1.0, curve=curve) for k in (a, b)}),
        "panel_F1.json": panel, "panel_F2.json": panel,
        "predictions_F1.json": predictions, "predictions_F2.json": predictions,
    }
    (root / "data").mkdir()
    (root / "data/shared.pth").write_bytes(b"shared")
    for name in ev.FREEZE["inventories"]:
        paths = [f"data/{name[:-5]}.npz"]
        if name == "phase3_checkpoints.json":
            paths = [f"data/done/{i}.json" for i in range(170)]
            (root / "data/done").mkdir()
        for path in paths:
            (root / path).write_bytes(path.encode())
        members = [member(root, p) for p in paths]
        if name in ("hest_fits.json", "external_models.json"):
            members.append(member(root, "data/shared.pth", shared=True))
        dump(root / name, dict(extra.get(name, {}), members=members))
    return root


@pytest.fixture
def signed(root, keys):
    ev.build_freeze_manifest(root)
    sign(root, keys[0][0])
    return root


OPENED = []
WATCH = []


def _audit(event, args):
    # Sees every open in this process: builtins.open, io.open, os.open and pathlib.
    if WATCH and event == "open" and isinstance(args[0], (str, bytes, os.PathLike)):
        OPENED.append(os.fsdecode(args[0]))


sys.addaudithook(_audit)


class no_reads:
    """Fail if any path containing one of the names is opened. '' matches every path."""

    def __init__(self, *names):
        self.names = names

    def __enter__(self):
        OPENED.clear()
        WATCH.append(1)

    def __exit__(self, *_):
        WATCH.clear()
        hits = [p for p in OPENED if any(n in p for n in self.names)]
        assert not hits, hits


def rejects(root, pem, message, *names):
    """Both entry points must refuse, and neither may open a path containing names."""
    with no_reads(*names), pytest.raises(ValueError, match=message):
        ev.verify_freeze_manifest(root, pem)
    for name in ev.CONTROL:
        (root / name).unlink(missing_ok=True)
    with no_reads(*names), pytest.raises(ValueError, match=message):
        ev.build_freeze_manifest(root)
    assert not (root / "FREEZE.sha256").exists()


def test_read_guard_sees_opens(root):
    with pytest.raises(AssertionError), no_reads("shared.pth"):
        (root / "data/shared.pth").read_bytes()


def test_freeze_round_trip(root, keys):
    private, pem = keys[0]
    text = ev.build_freeze_manifest(root)
    raw = (root / "FREEZE.sha256").read_bytes()
    assert raw == text.encode() and b"\r" not in raw and raw.endswith(b"\n")
    lines = text.splitlines()
    paths = [line[66:] for line in lines]
    assert paths == sorted(set(paths)) and len(paths) == 24 + 14 + 170 + 13 + 1
    assert set(ev.FREEZE["fixed"] + ev.FREEZE["inventories"]) <= set(paths)
    assert all(line == f"{sha((root / line[66:]).read_bytes())}  {line[66:]}" for line in lines)
    sign(root, private)
    out = ev.verify_freeze_manifest(root, pem)
    assert out == dict(freeze_sha256=sha(raw), files=222, signer="coordinator",
                       utc_ts="2026-12-25T13:00:00Z", authorized_release=True)
    assert ev.verify_freeze_manifest(str(root), pem.decode()) == out
    with pytest.raises(ValueError, match="already exists"):
        ev.build_freeze_manifest(root)


# ---- signatures


def test_trusted_key_is_required(signed, keys, tmp_path):
    with pytest.raises(TypeError):
        ev.verify_freeze_manifest(signed)
    x25519 = key_pair(tmp_path, "x25519")[1]
    for bad in (None, "", b"junk", x25519, keys[0][0].read_bytes(), keys[0][1] + keys[1][1]):
        with pytest.raises(ValueError, match="trusted"):
            ev.verify_freeze_manifest(signed, bad)
    with pytest.raises(ValueError, match="Invalid signature"):
        ev.verify_freeze_manifest(signed, keys[1][1])


def test_forged_signatures_fail(signed, keys):
    (private, pem), (attacker, _) = keys
    good = {n: (signed / n).read_bytes() for n in ("FREEZE.sig.json", "release_authorization.json")}
    sign(signed, attacker)
    forged = {n: (signed / n).read_bytes() for n in good}
    # The attacker signs both records, or only one of them.
    for bad in good:
        for other in (good, forged):
            (signed / bad).write_bytes(forged[bad])
            rest = next(n for n in good if n != bad)
            (signed / rest).write_bytes(other[rest])
            with pytest.raises(ValueError, match="Invalid signature"):
                ev.verify_freeze_manifest(signed, pem)
    for name in good:
        for n, raw in good.items():
            (signed / n).write_bytes(raw)
        for value, message in [("", "Ed25519"), ("!!", "base64"), (None, "base64"),
                               (base64.b64encode(bytes(64)).decode(), "Invalid signature")]:
            edit(signed, name, lambda o: o.update(signature=value))
            with pytest.raises(ValueError, match=message):
                ev.verify_freeze_manifest(signed, pem)
        edit(signed, name, lambda o: o.pop("signature"))
        with pytest.raises(ValueError, match="exactly"):
            ev.verify_freeze_manifest(signed, pem)


def test_authorization_fields_are_signed(signed, keys):
    private, pem = keys[0]
    sign(signed, private, auth=dict(authorized_release=False))
    edit(signed, "release_authorization.json", lambda o: o.update(authorized_release=True))
    with pytest.raises(ValueError, match="Invalid signature in release_authorization"):
        ev.verify_freeze_manifest(signed, pem)
    sign(signed, private)
    edit(signed, "release_authorization.json", lambda o: o.update(utc_ts="2026-12-25T14:00:00Z"))
    with pytest.raises(ValueError, match="Invalid signature in release_authorization"):
        ev.verify_freeze_manifest(signed, pem)


def test_unsigned_or_unauthorized_release_fails(signed, keys):
    private, pem = keys[0]
    future = (datetime.now(timezone.utc) + timedelta(days=2)).isoformat()
    for sig, auth, message in [
        ({}, dict(authorized_release=False), "not authorized"),
        ({}, dict(authorized_release="true"), "not authorized"),
        ({}, dict(authorized_release=1), "not authorized"),
        ({}, dict(freeze_sha256="0" * 64), "different freeze"),
        (dict(freeze_sha256="0" * 64), {}, "different freeze"),
        (dict(signer=" "), {}, "no signer"),
        ({}, dict(signer="other"), "different signers"),
        (dict(utc_ts=None), {}, "utc_ts"),
        (dict(utc_ts="2026-12-25T12:00:00"), {}, "not UTC"),
        ({}, dict(utc_ts="2026-12-25T12:00:00-05:00"), "not UTC"),
        ({}, dict(utc_ts=future), "future"),
        ({}, dict(utc_ts="2026-12-25T11:00:00Z"), "before the freeze"),
        ({}, dict(note="x"), "exactly"),
    ]:
        sign(signed, private, sig, auth)
        with pytest.raises(ValueError, match=message):
            ev.verify_freeze_manifest(signed, pem)
    sign(signed, private)
    (signed / "release_authorization.json").unlink()
    with pytest.raises(ValueError, match="no authorization"):
        ev.verify_freeze_manifest(signed, pem)
    sign(signed, private)
    (signed / "FREEZE.sig.json").unlink()
    with pytest.raises(ValueError, match="unsigned"):
        ev.verify_freeze_manifest(signed, pem)


@pytest.mark.parametrize("answer", [True, False])
def test_broken_openssl_is_detected(signed, keys, monkeypatch, answer):
    monkeypatch.setattr(ev, "_openssl_verifies", lambda *args: answer)
    with pytest.raises(ValueError, match="known-answer"):
        ev.verify_freeze_manifest(signed, keys[0][1])


def test_openssl_is_never_taken_from_the_current_folder(tmp_path, monkeypatch):
    for name in ("openssl", "openssl.exe"):
        (tmp_path / name).write_bytes(b"planted")
        (tmp_path / name).chmod(0o755)
    monkeypatch.chdir(tmp_path)
    assert os.path.dirname(ev._openssl()) != str(tmp_path)
    monkeypatch.setenv("PATH", os.pathsep.join([".", ""]))
    with pytest.raises(ValueError, match="OpenSSL is required"):
        ev._openssl()


# ---- files


@pytest.mark.parametrize("name", ["data/shared.pth", "environment.lock", "units_F2.json", "phase4_eval.py"])
def test_tampered_byte_fails(signed, keys, name):
    raw = bytearray((signed / name).read_bytes())
    raw[-1] ^= 1
    (signed / name).write_bytes(raw)
    with pytest.raises(ValueError):
        ev.verify_freeze_manifest(signed, keys[0][1])


@pytest.mark.parametrize("name", ["execution.json", "hest_oof.json", "data/predictions_F2.npz"])
def test_missing_file_fails(signed, keys, name):
    (signed / name).unlink()
    rejects(signed, keys[0][1], "Missing")


def test_unexpected_file_fails(signed, keys):
    (signed / "data/late.txt").write_bytes(b"x")
    rejects(signed, keys[0][1], "Unexpected", "late.txt")


def test_bad_inventory_members_fail(root):
    name = "external_models.json"
    original = (root / name).read_bytes()
    changes = [
        (lambda m: m.append(m[0]), "Duplicate member"),
        (lambda m: m[0].update(sha256="0" * 64), "Digest mismatch"),
        (lambda m: m[1].update(sha256="0" * 64), "disagree"),
        (lambda m: m[1].pop("shared"), "without shared"),
        (lambda m: m[1].update(shared=False), "without shared"),
        (lambda m: m[1].update(shared=1), "shared flag"),
        (lambda m: m[0].update(note=1), "Bad member"),
        (lambda m: m[0].update(sha256=m[0]["sha256"].upper()), "Bad digest"),
        (lambda m: m.clear(), "no members"),
        (lambda m: m[0].update(path="DATA/external_models.npz"), "Missing"),
        (lambda m: m[0].update(path="FREEZE.sig.json"), "lists"),
    ]
    for path in ("../x.npz", "/x.npz", "C:/x.npz", "data\\x.npz", "data//x.npz", "./x.npz",
                 "data/x.npz.", "data/x.npz\n", ""):
        changes.append((lambda m, path=path: m[0].update(path=path), "[Pp]ath"))
    for change, message in changes:
        (root / name).write_bytes(original)
        edit(root, name, lambda o: change(o["members"]))
        with pytest.raises(ValueError, match=message):
            ev.build_freeze_manifest(root)
    assert not (root / "FREEZE.sha256").exists()


BLOCKED = [
    "x.h5", "X.H5", "x.h5.gz", "counts.h5ad", "x.h5ad", "filtered_feature_bc_matrix.hdf5", "x.hdf5",
    "x.mtx", "x.mtx.gz", "x.loom", "GSE335979_counts.npy", "Counts.csv", "GSM1_barcodes.csv.gz",
    "features.json", "matrix.parquet", "gene_expression.npz", "GSE250346_x.npz", "counts/x.json",
]
UNLISTED = ["x.npy", "x.bin", "x.rds", "x.pkl", "x.zip", "x.tsv.gz", "x.pyc", "x.npz.gz", "noextension"]


@pytest.mark.parametrize("name", BLOCKED + UNLISTED)
def test_blocked_file_is_never_opened(signed, keys, name):
    path = signed / "data/new" / name
    path.parent.mkdir(parents=True)
    path.write_bytes(b"synthetic")
    # Reject the tree before opening any file in it.
    rejects(signed, keys[0][1], "Sealed" if name in BLOCKED else "not allowed", str(signed))
    shutil.rmtree(signed / "data/new")
    # Listed in an inventory without being on disk.
    edit(signed, "code_inventory.json",
         lambda o: o["members"].append(dict(path="data/new/" + name, sha256="0" * 64)))
    with pytest.raises(ValueError, match="Sealed" if name in BLOCKED else "not allowed"):
        ev.build_freeze_manifest(signed)


def test_approved_names():
    for name in ("a/uni2h_pytorch_model.bin", "ckpt/pytorch_model.bin", "stfm.pth", "a.ome.tif.gz",
                 "GSM1_tissue_positions_list.csv.gz", "x_tissue_positions.parquet.gz",
                 "x_scalefactors_json.json.gz", "x_tissue_hires_image.png.gz", *ev.FREEZE["fixed"],
                 *ev.FREEZE["inventories"]):
        assert ev._check_path(name) == name


def test_renamed_sealed_object_is_recognized(root):
    """Its staged digest identifies a sealed object listed under an approved name."""
    files = json.loads((root / "manifests/gse335979.json").read_bytes())["files"]
    known = next(f["sha256"] for f in files if f["opaque_rna_file"])
    (root / "data/innocent.npz").write_bytes(b"synthetic")
    edit(root, "units_F1.json",
         lambda o: o["members"].append(dict(path="data/innocent.npz", sha256=known)))
    with no_reads("innocent"), pytest.raises(ValueError, match="under another name"):
        ev.build_freeze_manifest(root)


def test_hard_link_is_never_opened(signed, keys, tmp_path):
    outside = tmp_path / "counts.h5"
    outside.write_bytes((signed / "data/units_F1.npz").read_bytes())
    (signed / "data/units_F1.npz").unlink()
    os.link(outside, signed / "data/units_F1.npz")
    rejects(signed, keys[0][1], "Hard link", str(signed), "counts.h5")


def link_folder(target, link):
    try:
        os.symlink(target, link, target_is_directory=True)
    except OSError:
        # Windows without the symlink privilege: a junction needs none.
        import _winapi

        _winapi.CreateJunction(str(target), str(link))


def test_linked_folder_inside_is_never_opened(signed, keys, tmp_path):
    (tmp_path / "outside").mkdir()
    link_folder(tmp_path / "outside", signed / "data/linked")
    rejects(signed, keys[0][1], "Link", str(signed))


def test_linked_root_or_ancestor_is_never_opened(root, keys, tmp_path):
    link_folder(root, tmp_path / "alias")
    link_folder(tmp_path, tmp_path / "parent")
    for path in (tmp_path / "alias", tmp_path / "parent" / "release"):
        for call in (ev.build_freeze_manifest, lambda p: ev.verify_freeze_manifest(p, keys[0][1])):
            with no_reads(str(tmp_path)), pytest.raises(ValueError, match="Link in the release root"):
                call(path)
    with pytest.raises(ValueError, match=r"\.\."):
        ev.build_freeze_manifest(tmp_path / "alias" / ".." / "release")
    with pytest.raises(ValueError, match="No release root"):
        ev.build_freeze_manifest(tmp_path / "absent")


def test_symlink_flag_is_a_link():
    info = os.stat_result((0o120777, *[0] * 9))
    assert ev._is_link(info) and not ev._is_link(os.lstat(HERE / "phase4_eval.py"))


def test_file_swapped_after_the_scan_is_rejected(root, tmp_path, monkeypatch):
    """A hard link that appears between the scan and the read is still refused."""
    scan = ev._scan
    outside = tmp_path / "outside.npz"
    outside.write_bytes((root / "data/units_F1.npz").read_bytes())

    def late(folder):
        found = scan(folder)
        (root / "data/units_F1.npz").unlink()
        os.link(outside, root / "data/units_F1.npz")
        return found

    monkeypatch.setattr(ev, "_scan", late)
    with no_reads("units_F1.npz"), pytest.raises(ValueError, match="Hard link"):
        ev.build_freeze_manifest(root)


def test_malformed_freeze_text_fails(root, keys):
    text = ev.build_freeze_manifest(root)
    lines = text.splitlines(True)
    for bad, message in [
        (text.replace("\n", "\r\n"), "LF"),
        (text[:-1], "LF"),
        ("".join([lines[1], lines[0], *lines[2:]]), "sorted"),
        ("".join([lines[0], *lines]), "Duplicate"),
        ("".join(lines[1:]), "omits"),
        (text + "0" * 64 + "  zzz.json\n", "unexpected"),
        (text.replace("  ", " *", 1), "Malformed"),
        ("G" + text[1:], "Malformed"),
        ("0" * 64 + text[64:], "Digest mismatch"),
        ("0" * 64 + "  a.h5\n", "Sealed"),
    ]:
        (root / "FREEZE.sha256").write_bytes(bad.encode())
        sign(root, keys[0][0])
        with pytest.raises(ValueError, match=message):
            ev.verify_freeze_manifest(root, keys[0][1])


# ---- contents


def test_release_contents_are_checked(root, keys):
    def nested(*path, **values):
        def change(obj):
            for key in path:
                obj = obj[key]
            obj.update(values)
        return change

    arm = json.loads((root / "selection.json").read_bytes())["rule_A"]
    curve = json.loads((root / "hest_oof.json").read_bytes())["winners"][arm]["curve"]
    symbols = json.loads((root / "panel_F1.json").read_bytes())["symbols"]
    arms, cyclin = ev.PROTOCOL["comparators"], PROGRAMS["cyclin"]
    cases = [
        ("phase4_protocol.json", nested(winners=UNBOUND), "not bound"),
        ("phase4_protocol.json", nested("winners", rule_A_winner=None), "both winners or neither"),
        ("phase4_protocol.json", nested("inference", alpha=0.1), "locked design"),
        ("selection.json", nested(rule_B="other"), "not bound"),
        ("gates_f_results.json", nested(x=1), "protocol pin"),
        ("manifests/gse268014.json", nested(files=[]), "protocol pin"),
        ("phase3_shootout/gpu_pilot_report.json", nested(x=1), "protocol pin"),
        *[("preflight.json", nested(k, **bad), k) for k in ev.EVIDENCE
          for bad in (dict(skipped=1), dict(failed=1), dict(passed=0), dict(passed=True))],
        *[("preflight.json", lambda o, k=k: o.pop(k), k) for k in ev.EVIDENCE],
        ("preflight.json", nested(zero_rna_count_access=False), "zero RNA"),
        ("preflight.json", nested(code_sha256="0" * 64), "code_sha256"),
        ("preflight.json", nested(manifest_sha256=None), "manifest_sha256"),
        ("phase3_checkpoints.json", nested(n_checkpoints=169), "n_checkpoints"),
        ("phase3_checkpoints.json", nested(n_paired_records=39678.0), "n_paired_records"),
        ("phase3_checkpoints.json", lambda o: o.pop("n_independent_components"), "components"),
        ("hest_oof.json", lambda o: o["winners"].pop(arm), "bound winners"),
        ("hest_oof.json", lambda o: o.pop("winners"), "bound winners"),
        ("hest_oof.json", nested("winners", arm, T=1.25), "does not select"),
        ("hest_oof.json", nested("winners", arm, T=None), "does not select"),
        ("hest_oof.json", nested("winners", arm, curve=curve[:-1]), "invalid curve"),
        ("hest_oof.json", nested("winners", arm, curve=[None, *curve[1:]]), "invalid curve"),
    ]
    for c in ("F1", "F2"):
        cases += [
            (f"panel_{c}.json", nested(symbols=symbols[::-1]), "ordered subset"),
            (f"panel_{c}.json", nested(symbols=symbols[1:]), "lacks required|frozen program"),
            (f"panel_{c}.json", nested(symbols=["NOT_A_GENE", *symbols]), "Phase 3 panel"),
            (f"panel_{c}.json", nested("programs", cyclin=cyclin[::-1]), "frozen program"),
            (f"panel_{c}.json", nested("programs", cyclin=[float(i) for i in cyclin]), "frozen program"),
            (f"predictions_{c}.json", nested(arms=arms[:-1]), "seven arms"),
            (f"predictions_{c}.json", nested(arms=arms + arms[:1]), "seven arms"),
            (f"predictions_{c}.json", nested(seeds=[0, 1]), "seeds"),
            (f"predictions_{c}.json", nested(seeds=[False, True, 2]), "seeds"),
        ]
    for name, change, message in cases:
        original = (root / name).read_bytes()
        edit(root, name, change)
        with pytest.raises(ValueError, match=message):
            ev.build_freeze_manifest(root)
        (root / name).write_bytes(original)
    # Verification repeats the content checks, even for a correctly hashed and signed root.
    text = ev.build_freeze_manifest(root)
    old = sha((root / "preflight.json").read_bytes())
    edit(root, "preflight.json", nested("restart_checks", skipped=1))
    new = sha((root / "preflight.json").read_bytes())
    (root / "FREEZE.sha256").write_bytes(text.replace(old, new).encode())
    sign(root, keys[0][0])
    with pytest.raises(ValueError, match="restart_checks"):
        ev.verify_freeze_manifest(root, keys[0][1])


def test_duplicate_json_key_fails(root):
    (root / "selection.json").write_bytes(b'{"rule_A": "a", "rule_A": "b"}')
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        ev.build_freeze_manifest(root)


def test_protocol_loads_unbound_and_bound(tmp_path, monkeypatch):
    path = tmp_path / "phase4_protocol.json"
    for winners, ok in [(UNBOUND, True), (WINNERS, True), (dict(UNBOUND, rule_A_winner="raw"), False),
                        ({"rule_A_winner": "raw"}, False)]:
        dump(path, dict(ev.PROTOCOL, winners=winners))
        if ok:
            assert ev.load_protocol(path)["winners"] == winners
        else:
            with pytest.raises(ValueError):
                ev.load_protocol(path)
    # A bound protocol supplies the winners and refuses any others.
    monkeypatch.setitem(ev.PROTOCOL, "winners", dict(WINNERS))
    assert run(winners=None)["winners"] == WINNERS
    with pytest.raises(ValueError, match="binding"):
        run(winners=dict(WINNERS, rule_B_winner="mult"))


def test_protocol_on_disk():
    """Holds before and after the winners are bound."""
    protocol = ev.load_protocol()
    assert dict(protocol, winners=UNBOUND) == ev.PROTOCOL
    if protocol["winners"] != UNBOUND:
        selection = json.loads((HERE / "selection.json").read_bytes())
        arms = json.loads((P3 / "MANIFEST_V1.json").read_bytes())["arms"]
        for slot, key in protocol["selection_keys"].items():
            assert protocol["winners"][slot] == selection[key]
            assert arms[selection[key]] == "candidate"


# ---------------------------------------------------------------- production release


INPUTS = {"synthetic-hest-key": "1" * 64}
SECRET = [f"{i:x}" * 64 for i in range(2, 9)]  # Stand-ins for the seven external file digests.


def approve_amendment(private, tmp, **changes):
    """A signed amendment from a throwaway key. The real one needs the coordinator."""
    evidence = dict(expression_selected=False, reference="unit test", sha256="a" * 64)
    body = dict(
        ev.catalog_amendment_design(), status="SIGNED", signed=True, authorized=True,
        catalog_access_authorized=True, custodian="custodian", signer="coordinator",
        utc_ts="2026-12-25T10:00:00Z", text_sha256="b" * 64,
        provenance_evidence=dict(F1=evidence, F2=evidence))
    body.update(changes)
    return dict(body, signature=signature(private, ev.authorization_message(body), tmp))


def phase3_manifest():
    return json.loads((P3 / "MANIFEST_V1.json").read_bytes())


def synthetic_catalogs(kept=None):
    """{cohort: {gsm: (ids, symbols)}} with KEPT genes, one off-panel gene and one gap per cohort."""
    manifest = phase3_manifest()
    genes = [manifest["panel"][i] for i in (KEPT if kept is None else kept)]
    out = {}
    for cohort, sections in ev.catalog_allowlist().items():
        out[cohort] = {}
        for gsm in sections:
            extra = [manifest["panel"][7]] if gsm != min(sections) else []
            symbols = (genes + extra)[::-1]
            ids = [manifest["ensembl"][g] + ".3" for g in symbols]
            if cohort == "F1":
                ids = ["GRCh38_" + i for i in ids]
                symbols = ["GRCh38_" + g for g in symbols]
            out[cohort][gsm] = ids + ["ENSG99999999999"], symbols + ["OFFPANEL1"]
        if cohort == "F2":  # Sections with the same source bytes must have the same rows.
            first = {}
            for gsm, entry in sections.items():
                out[cohort][gsm] = first.setdefault(entry["sha256"], out[cohort][gsm])
    return out


def write_catalog_release(root, private, pem):
    """Write assays and panels with the real writers. No source catalog is involved."""
    import phase4_catalogs as pc

    amendment = approve_amendment(private, root.parent)
    code = sha((HERE / "phase4_catalogs.py").read_bytes())
    result = {}
    for cohort, sections in synthetic_catalogs().items():
        part = result[cohort] = dict(catalogs={}, log=[])
        for gsm, (ids, symbols) in sections.items():
            entry = ev.catalog_allowlist()[cohort][gsm]
            c = dict(cohort=cohort, source=entry, feature_type=ev.FEATURE_TYPE, n_rows=len(ids),
                     gene_ids=ids, symbols=symbols)
            part["catalogs"][gsm] = dict(c, rows_sha256=ev.catalog_rows_digest(c))
            part["log"] += [dict(
                utc_ts="2026-12-25T11:00:00Z", operator="custodian", code_sha256=code,
                amendment_sha256=ev._digest(amendment), **entry, outcome=outcome)
                for outcome in ("ATTEMPT", "ACCEPTED")]
    pc.write_assays(root, result, amendment, pem)
    vocabulary = phase3_manifest()["panel"]
    revisions = dict(zip(sorted(ev.EXTERNAL_FILES), SECRET))
    pc.write_panels(root, pem, {m: dict(vocabulary=vocabulary, vocabulary_file_sha256=revisions[m + "_vocab"])
                                for m in ev.EXTERNAL})
    return revisions


def save_npz(path, arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, **arrays)


def make_production(root, private, pem, a="cosine", b="mult"):
    """A small release with the production layout. Only the numbers are invented."""
    import phase4_extract_images as images

    rng, manifest = np.random.default_rng(11), phase3_manifest()
    p3, rows, seeds = P3_LOCK, manifest["rows"], P3_LOCK["seeds"]
    for name in ev.FREEZE["fixed"]:
        source = P3 / name.split("/")[1] if name.startswith("phase3_shootout/") else HERE / name
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        if source.is_file():
            shutil.copyfile(source, root / name)
    winners = {"rule_A_winner": a, "rule_B_winner": b}
    dump(root / "phase4_protocol.json", dict(ev.PROTOCOL, winners=winners))
    dump(root / "selection.json", {"rule_A": a, "rule_B": b})
    dump(root / "inputs.json", INPUTS)
    revisions = write_catalog_release(root, private, pem)
    seal = dict(zero_rna_count_access=True, rna_files_touched=[])

    def inventory(name, paths, **extra):
        dump(root / name, dict(extra, members=[member(root, p) for p in paths], **seal))

    # Code, test reports, environment and execution.
    for name in ev.CODE:
        if not (root / name).exists():
            shutil.copyfile(HERE / name, root / name)
    reports = {name: f"evidence/{name}.txt" for name in ev.EVIDENCE}
    (root / "evidence").mkdir()
    for report in reports.values():
        (root / report).write_bytes(b"....\n=== 9 passed, 1 warning in 61.20s (0:01:01) ===\n")
    inventory("code_inventory.json", [*ev.CODE, *reports.values()])
    dump(root / "preflight.json", dict(
        {k: dict(passed=9, failed=0, skipped=0, report=v) for k, v in reports.items()}, **seal,
        code_sha256=p3["code_sha256"], manifest_sha256=p3["manifest_sha256"],
        code_inventory_sha256=sha((root / "code_inventory.json").read_bytes())))
    (root / "environment.lock").write_bytes(b"# pinned\nnumpy==1.26.4\ntorch==2.9.1+cu126\n")
    dump(root / "execution.json", dict(
        python="3.10.11", torch="2.9.1+cu126", cuda="12.6", gpu="A100", seeds=seeds,
        image_digest="sha256:" + "c" * 64, commands=["python -B phase4_predict.py"],
        environment_lock_sha256=sha((root / "environment.lock").read_bytes()), external_sha256=revisions))
    weights = {k: {"pytorch_model.bin": d * 64} for k, d in (("uni2h", "d"), ("gigapath", "e"))}
    for key, digest in revisions.items():
        dump(root / f"external_specs/{key}.json",
             dict(key=key, sha256=digest, size_bytes=5, offline_verified=True))
    inventory("external_models.json", [f"external_specs/{k}.json" for k in revisions],
              revisions=revisions, checks=dict.fromkeys(ev.EXTERNAL_CHECKS, True),
              settings=ev.PROTOCOL["prediction"], encoder_weights_sha256=weights)
    dump(root / "data/image_inputs.json", dict(note="unit test"))
    inventory("image_inputs.json", ["data/image_inputs.json"])

    # Phase 3 checkpoints and OOF evidence of the winners.
    p_ref = rng.dirichlet(np.ones(1321)).tolist()
    arms, members, curves = sorted({a, b}), [], {}
    for arm in manifest["arms"]:
        for fold in range(5):
            held = [i for i, r in enumerate(rows) if r["fold"] == fold]
            train = [i for i, r in enumerate(rows) if r["fold"] not in (fold, 3, 4)]
            body = dict(records=[], audit=[], curve=[], manifest=p3["manifest_sha256"],
                        code=p3["code_sha256"], inputs=ev._digest(INPUTS))
            if arm in arms:
                fits = []
                for covered in ev._seed_groups(manifest, arm):
                    digest = sha(f"{arm}{fold}{covered}".encode())
                    scores = [[rows[i]["component_id"], rng.normal(size=9).tolist()] for i in held]
                    fits.append(dict(seeds=covered, prediction_sha256=digest, penalty=None, scores=scores))
                    body["audit"] += [dict(seed=s, prediction_sha256=digest, penalty=None, p_ref=p_ref)
                                      for s in covered]
                    curves.setdefault(arm, []).extend(scores * len(covered))
                dump(root / f"hest_oof/{arm}_{fold}.json",
                     dict(train=train, held=held, p_ref=p_ref, fits=fits, **seal))
            dump(root / f"done/{fold}_{arm}.json", dict(body, checksum=ev._digest(body)))
            members.append(f"done/{fold}_{arm}.json")
    inventory("phase3_checkpoints.json", members, n_checkpoints=170, n_paired_records=39678,
              n_independent_components=12, inputs_sha256=ev._digest(INPUTS))
    chosen = {}
    for arm in arms:
        t, curve = ev.metrics.select_temperature(curves[arm], p3["grid"])
        chosen[arm] = dict(T=t, curve=curve, prediction_sha256_verified=True)
    inventory("hest_oof.json", [f"hest_oof/{arm}_{f}.json" for arm in arms for f in range(5)],
              winners=chosen, grid=p3["grid"], temperature_weight="equal component",
              bank_sha256="f" * 64, synthetic=False)

    # Image grids, written with the extractor's own identity and inventory code.
    register, grids = images.load_register(), {}
    for cohort, specs in register.items():
        for spec in specs.values():
            for k in images.grids(spec):
                folder = images.grid_path(spec, k)
                keys = [f"r0000{i}_c00000" for i in range(3)] if cohort == "F1" else ["AAA-1", "CCC-1", "GGG-1"]
                tissue = np.array([0.5, 0.75, 0.96], np.float32)
                units = dict(
                    unit_keys=np.array(keys), unit_barcode_offsets=np.arange(4) * k * k,
                    unit_barcodes_flat=np.array(keys if cohort == "F2" else [f"b{i}" for i in range(3 * k * k)]),
                    centers_px=rng.random((3, 2)), in_tissue_count=np.full(3, k * k), ctr_err_px=np.zeros(3),
                    tissue_fraction=tissue, tf_ge_095=tissue >= 0.95,
                    macenko_h_od=np.array([-1, 0.2, 0.4], np.float32))
                save_npz(root / folder / "units.npz", units)
                save_npz(root / folder / "embeddings.npz",
                         {e: rng.normal(size=(3, 1536)).astype("f2") for e in images.ENCODERS})
                dump(root / folder / "meta.json", dict(
                    images._identity(spec, k, False), encoder_weights_sha256=weights,
                    n_units_eligible=3, n_units_dense=1, **seal,
                    output_sha256={n: sha((root / folder / n).read_bytes())
                                   for n in ("units.npz", "embeddings.npz")}))
                grids[folder] = keys, units
    images.reconcile_f2(root, register, weights, images.f2_reference(register))
    for cohort in register:
        images.build_inventory(root, cohort, register, weights,
                               extra=(images.RECONCILIATION,) if cohort == "F2" else ())

    # Fits, references and predictions.
    fits, refs = [], {}
    for arm in arms:
        for covered in ev._seed_groups(manifest, arm):
            fits.append(dict(path=f"hest_fits/{arm}_seed{covered[0]}.pt", arm=arm, seeds=covered,
                             alpha=None, inner=None, parity_verified=True))
    for cohort in register:
        symbols = json.loads((root / f"panel_{cohort}.json").read_bytes())["symbols"]
        ref = rng.dirichlet(np.ones(len(symbols)))
        refs[cohort] = dict(p_ref=(ref / ref.sum()).tolist(), panel_sha256=ev._digest(symbols))
        fits.append(dict(path=f"hest_fits/separable_{cohort}.pt", arm="separable", cohort=cohort,
                         alpha=100.0, seeds=seeds))
        records = []
        for folder, (keys, units) in grids.items():
            if not folder.startswith(cohort):
                continue
            shape, shared = (3, len(symbols)), {}
            for slot in ev.PROTOCOL["comparators"]:
                winner, audit = winners.get(slot), {}
                for covered in ev._seed_groups(manifest, winner) if winner else [seeds]:
                    R = np.exp(rng.normal(size=shape)) + 0.001
                    if winner:
                        R = shared.setdefault((winner, covered[0]), R)
                    elif slot == "separable":
                        R = np.array([[0.001], [2.0], [3.0]]) * refs[cohort]["p_ref"]
                    elif slot in ("hematoxylin", "tissue"):
                        value = units["macenko_h_od" if slot == "hematoxylin" else "tissue_fraction"]
                        R = np.broadcast_to(np.maximum(value.astype(float), 0.001)[:, None], shape)
                    else:
                        R[0, :2] = 0.001
                        audit = dict(floor_fraction=2 / R.size, imputed_genes=0, panel_coverage=len(symbols))
                    path = f"preds_{cohort}/{folder.split('/')[1]}/{slot}_seed{covered[0]}.npz"
                    attrs = dict(T=chosen[winner]["T"] if winner else 1.0, prediction_sha256=ev._array_hash(R),
                                 unit_keys_sha256=ev._digest(keys), panel_sha256=ev._digest(symbols))
                    save_npz(root / path, dict(rates=R, seeds=covered, **attrs))
                    records.append(dict(path=path, grid=folder, arm=slot, seeds=covered, **attrs, **audit))
        inventory(f"predictions_{cohort}.json", [r["path"] for r in records], records=records,
                  arms=ev.PROTOCOL["comparators"], seeds=seeds, synthetic=False,
                  provenance=ev.PROTOCOL["cohorts"][cohort]["provenance"])
    for f in fits:
        (root / f["path"]).parent.mkdir(exist_ok=True)
        (root / f["path"]).write_bytes(f["path"].encode())
    inventory("hest_fits.json", [f["path"] for f in fits], fits=fits, references=refs, n_sections=389,
              inputs_sha256=ev._digest(INPUTS), synthetic=False)
    return root


@pytest.fixture(scope="session")
def production_root(tmp_path_factory, keys):
    return make_production(tmp_path_factory.mktemp("production") / "release", *keys[0])


@pytest.fixture
def production(production_root, monkeypatch):
    # The real HEST input inventory is not available offline, so its pilot digest is replaced.
    monkeypatch.setattr(ev, "_pilot_inputs", lambda read: ev._digest(INPUTS))
    return production_root


class changed:
    """Edit files, refresh every digest that covers them, and restore the root on exit.

    edits is [(path, function)]. The function edits a dict in place: JSON content or npz arrays.
    A consistent digest chain shows that the content check, not a hash, rejects the release.
    """

    def __init__(self, root, *edits):
        self.root, self.edits, self.saved = root, edits, {}

    def write(self, name, raw):
        path = self.root / name
        self.saved.setdefault(name, path.read_bytes())
        path.write_bytes(raw)

    def json(self, name, change):
        obj = json.loads((self.root / name).read_bytes())
        change(obj)
        self.write(name, json.dumps(obj).encode())

    def __enter__(self):
        for name, change in self.edits:
            if name.endswith(".npz"):
                with np.load(self.root / name) as f:
                    arrays = dict(f)
                change(arrays)
                self.saved.setdefault(name, (self.root / name).read_bytes())
                save_npz(self.root / name, arrays)
                if name.endswith(("units.npz", "embeddings.npz")):
                    folder, file = name.rsplit("/", 1)
                    digest = sha((self.root / name).read_bytes())
                    self.json(folder + "/meta.json", lambda o: o["output_sha256"].update({file: digest}))
            elif isinstance(change, bytes):
                self.write(name, change)
            else:
                self.json(name, change)
        touched = {k: sha((self.root / k).read_bytes()) for k in self.saved}
        for name in ev.FREEZE["inventories"]:
            text = (self.root / name).read_text()
            if any(f'"{k}"' in text for k in touched):
                self.json(name, lambda o: [m.update(sha256=touched[m["path"]]) for m in o["members"]
                                           if m["path"] in touched])
        for name, key, target in [("preflight.json", "code_inventory_sha256", "code_inventory.json"),
                                  ("execution.json", "environment_lock_sha256", "environment.lock")]:
            if target in self.saved:
                self.json(name, lambda o: o.update({key: sha((self.root / target).read_bytes())}))

    def __exit__(self, *_):
        for name, raw in self.saved.items():
            (self.root / name).write_bytes(raw)


def rejects_production(root, pem, message, *edits):
    with changed(root, *edits), pytest.raises(ev.FreezeError, match=message):
        ev.verify_production_release(root, pem, signed=False)


def test_production_release_round_trip(production, keys):
    private, pem = keys[0]
    out = ev.verify_production_release(production, pem, signed=False)
    assert out["authorized_release"] is False
    summary = out["production"]
    assert summary["prediction_keys"] == 1029 and summary["grids"] == 49
    assert summary["prediction_files"] == 49 * (1 + 3 + 5)
    assert summary["panel_genes"] == {"F1": GENES, "F2": GENES}
    assert summary["external_pins_checked"] is False
    pins = json.loads((production / "external_models.json").read_bytes())["revisions"]
    assert ev.verify_production_release(production, pem, signed=False, external_pins=pins)[
        "production"]["external_pins_checked"] is True
    with pytest.raises(ev.FreezeError, match="independent pins"):
        ev.verify_production_release(production, pem, signed=False, external_pins=dict(pins, stpath="0" * 64))
    try:
        ev.build_freeze_manifest(production, pem)
        with pytest.raises(ev.FreezeError, match="without control files"):
            ev.verify_production_release(production, pem, signed=False)
        with pytest.raises(ev.FreezeError, match="unsigned"):
            ev.verify_production_release(production, pem)
        sign(production, private)
        out = ev.verify_production_release(production, pem)
        assert out["authorized_release"] is True and out["production"] == summary
        assert ev.verify_freeze_manifest(production, pem, production=True) == out
        assert "production" not in ev.verify_freeze_manifest(production, pem)
        with pytest.raises(ev.FreezeError, match="Invalid signature"):
            ev.verify_production_release(production, keys[1][1])
    finally:
        for name in ev.CONTROL:
            (production / name).unlink(missing_ok=True)


def test_signed_synthetic_release_is_not_production(signed, keys):
    """The gap in P0-5: a valid signature on placeholder evidence."""
    pem = keys[0][1]
    assert ev.verify_freeze_manifest(signed, pem)["authorized_release"]
    for call in (lambda: ev.verify_production_release(signed, pem),
                 lambda: ev.verify_freeze_manifest(signed, pem, production=True)):
        with pytest.raises(ev.FreezeError):
            call()
    for name in ev.CONTROL:
        (signed / name).unlink()
    with pytest.raises(ev.FreezeError):
        ev.build_freeze_manifest(signed, pem)
    assert not (signed / "FREEZE.sha256").exists()


@pytest.mark.parametrize("name", [
    "units_F1.json", "units_F2.json", "hest_oof.json", "hest_fits.json", "predictions_F1.json",
    "predictions_F2.json", "external_models.json", "preflight.json"])
def test_synthetic_markers_fail(production, keys, name):
    mock = sha(b"mock uni2h")
    for value in (dict(synthetic=True), dict(synthetic=1), dict(note=[dict(synthetic=True)]),
                  dict(note={"uni2h": {"mock": "0" * 64}}), dict(note=mock), dict(note="mock weights"),
                  dict(note="synthetic")):
        rejects_production(production, keys[0][1], "synthetic", (name, lambda o: o.update(value)))


def at(*path, **values):
    def change(obj):
        for key in path:
            obj = obj[key]
        obj.update(values)
    return change


def test_production_execution_evidence(production, keys):
    pem = keys[0][1]
    log = "evidence/restart_checks.txt"
    cases = [
        ("no real report", [("preflight.json", lambda o: o["offline_tests"].pop("report"))], "frozen report"),
        ("shared report", [("preflight.json", at("offline_tests", report=log))], "frozen report"),
        ("count", [("preflight.json", at("restart_checks", passed=10))], "pass count"),
        ("skips", [(log, b"9 passed, 1 skipped in 2.00s\n")], "pass count"),
        ("failure", [(log, b"1 failed, 9 passed in 2.00s\n")], "pass count"),
        ("empty", [(log, b"")], "pass count"),
        ("zero", [("preflight.json", at("hest_replay_tests", passed=0))], "hest_replay_tests"),
        ("skipped", [("preflight.json", at("hest_replay_tests", skipped=1))], "hest_replay_tests"),
        ("placeholder", [("environment.lock", b"synthetic\n")], "unpinned"),
        ("unpinned", [("environment.lock", b"numpy>=1\ntorch==2\n")], "unpinned"),
        ("no torch", [("environment.lock", b"numpy==1\n")], "numpy and torch"),
        ("torch", [("execution.json", at(torch="2.0"))], "differ on torch"),
        ("image", [("execution.json", at(image_digest="latest"))], "image digest"),
        ("commands", [("execution.json", at(commands=[]))], "commands"),
        ("seeds", [("execution.json", at(seeds=[0, 1]))], "seeds"),
        ("loaded", [("execution.json", at("external_sha256", stpath="0" * 64))], "other external files"),
        ("revision", [("external_models.json", at("revisions", stpath="main"))], "seven distinct"),
        ("check", [("external_models.json", at("checks", log1p=1))], "adapter check"),
        ("settings", [("external_models.json", at("settings", controls_T=2))], "other settings"),
        ("spec", [("external_specs/stpath.json", at(sha256="0" * 64))], "does not verify"),
    ]
    for _, edits, message in cases:
        rejects_production(production, pem, message, *edits)
    with changed(production, ("code_inventory.json", lambda o: o.update(note=1))):
        edit(production, "preflight.json", lambda o: o.update(code_inventory_sha256="0" * 64))
        with pytest.raises(ev.FreezeError, match="did not test"):
            ev.verify_production_release(production, pem, signed=False)


def test_production_rebuilds_panels(production, keys):
    """P0-2: assays and panels must follow from the authenticated catalogs."""
    pem, gsm, last = keys[0][1], "GSM9824666", "GSM9824681"
    catalog, column_map = f"catalogs/F1/{last}.json", "panels/F1_column_map.json"

    def rehash(change):
        def apply(o):
            change(o)
            o.update(n_rows=len(o["gene_ids"]), rows_sha256=ev.catalog_rows_digest(o))
        return apply

    def swap(o):
        for k in ("gene_ids", "symbols"):
            o[k][0], o[k][1] = o[k][1], o[k][0]

    def drop_free(o):  # Index 5 is on the panel but in no program.
        i = len(o["gene_ids"]) - 2 - KEPT.index(5) - (last != gsm)
        for k in ("gene_ids", "symbols"):
            o[k].pop(i + 1)

    cases = [
        ([("assay_F1.json", lambda o: o["sections"].pop())], "roster"),
        ([("assay_F1.json", lambda o: o["members"].pop())], "exactly its 16|Unexpected"),
        ([("assay_F2.json", at(count_matrices_opened=["x"]))], "count access"),
        ([("assay_F2.json", at(barcodes_opened=["x"]))], "count access"),
        ([("assay_F2.json", at(catalog_objects_opened=0))], "misstates"),
        ([("assay_F2.json", lambda o: o["catalog_access_log"].pop())], "access log"),
        ([("assay_F2.json", lambda o: o["catalog_access_log"][0].update(utc_ts="2026-12-25T09:00:00Z"))],
         "before its authorization"),
        ([("assay_F1.json", at(amendment_sha256="0" * 64))], "another amendment"),
        ([(ev.AMENDMENT, at(custodian="other"))], "Invalid signature"),
        ([(ev.AMENDMENT, at(signed=False))], "unsigned draft"),
        ([(catalog, at(source=ev.catalog_allowlist()["F1"][gsm]))], "source identity"),
        ([(catalog, swap)], "altered rows"),
        ([(catalog, rehash(swap))], "column_map.json differs"),
        ([(catalog, rehash(drop_free))], "reconstructed panel in symbols"),
        ([("catalogs/F2/GSM8283897.json", rehash(swap))], "same source bytes"),
        ([("panel_F1.json", lambda o: o["omissions"].pop())], "in omissions"),
        ([("panel_F1.json", lambda o: o["panel_indices"].__setitem__(0, 6))], "in panel_indices"),
        ([("panel_F1.json", at(imputed_genes=1))], "in imputed_genes"),
        ([("panel_F1.json", at(note=1))], "unexpected fields"),
        ([(column_map, lambda o: o["sections"][gsm]["columns"].reverse())], "reconstructed columns"),
        ([("panels/F1_model_coverage.json", lambda o: o["molf"]["vocabulary"].remove(
            phase3_manifest()["panel"][KEPT[0]]))], "Never prune"),
        ([("panels/F1_model_coverage.json", at("molf", vocabulary_file_sha256="0" * 64))], "vocabulary"),
    ]
    for edits, message in cases:
        rejects_production(production, pem, message, *edits)
    # Resigning by anyone except the coordinator does not help.
    forged = approve_amendment(keys[1][0], production.parent)
    rejects_production(production, pem, "Invalid signature", (ev.AMENDMENT, lambda o: o.update(forged)))


def test_production_hest_evidence(production, keys, monkeypatch):
    pem = keys[0][1]
    cases = [
        ([("hest_oof.json", lambda o: o.pop("synthetic"))], "other settings"),
        ([("hest_oof.json", at("winners", "mult", prediction_sha256_verified=False))], "does not follow"),
        ([("hest_oof.json", at("winners", "mult", T=2.0, curve=[0.0] * 8 + [1.0]))], "does not follow"),
        ([("hest_oof/mult_0.json", lambda o: o["held"].pop())], "fold members"),
        ([("hest_oof/mult_0.json", lambda o: o["fits"].pop())], "other seeds"),
        ([("hest_oof/mult_0.json", lambda o: o["fits"][0].update(prediction_sha256="0" * 64))], "audit"),
        ([("hest_oof/mult_0.json", lambda o: o["fits"][0]["scores"].pop())], "held section"),
        ([("done/0_mult.json", at(code="0" * 64))], "pinned run"),
        ([("phase3_checkpoints.json", at(inputs_sha256="0" * 64))], "other members"),
        ([("hest_fits.json", lambda o: o["fits"].pop())], "required fits"),
        ([("hest_fits.json", at(n_sections=388))], "other HEST inputs"),
        ([("hest_fits.json", lambda o: o["fits"][0].update(parity_verified=False))], "parity"),
        ([("hest_fits.json", lambda o: o["fits"][-1].update(alpha=1.0))], "penalty"),
        ([("hest_fits.json", at("references", "F1", panel_sha256="0" * 64))], "invalid F1 reference"),
    ]
    for edits, message in cases:
        rejects_production(production, pem, message, *edits)
    monkeypatch.undo()  # Without the replaced pilot digest these inputs are refused.
    rejects_production(production, pem, "pinned pilot")


def test_production_units(production, keys):
    pem, f1, f2 = keys[0][1], "F1/GSM9824666_k6", "F2/GSM8283897"
    cases = [
        ([(f1 + "/meta.json", at(synthetic=True))], "marked synthetic"),
        ([(f1 + "/meta.json", lambda o: o.pop("synthetic"))], "another synthetic"),
        ([(f1 + "/meta.json", at(transform="transpose_once"))], "another transform"),
        ([(f1 + "/meta.json", at(code_sha256="0" * 64))], "another code_sha256"),
        ([(f1 + "/meta.json", at("input_sha256", image="0" * 64))], "unknown image"),
        ([(f1 + "/meta.json", at(n_units_dense=2))], "unit counts"),
        ([("units_F1.json", at(encoder_weights_sha256={}))], "encoder weights"),
        ([("f2_reconciliation.json", at("total", eligible=0))], "in total"),
        ([("f2_reconciliation.json", at(match=True))], "in match"),
    ]
    for grid, array, change, message in [
        (f1, "unit_keys", lambda a: a[::-1], "ascending"),
        (f1, "tissue_fraction", lambda a: a - 0.1, "tissue mask"),
        (f1, "tf_ge_095", lambda a: ~a, "tissue mask"),
        (f1, "in_tissue_count", lambda a: a * 0 + 26, "unit rule"),
        (f1, "ctr_err_px", lambda a: a + 2.1, "unit rule"),
        (f1, "unit_barcode_offsets", lambda a: a + 1, "offsets"),
        (f2, "unit_barcodes_flat", lambda a: a[::-1], "not its barcodes"),
    ]:
        cases.append(([(grid + "/units.npz", lambda o, k=array, f=change: o.update({k: f(o[k])}))], message))
    cases.append(([(f2 + "/embeddings.npz", lambda o: o.update(uni2h=o["uni2h"].astype("f4")))],
                  "embeddings|oversize"))
    for edits, message in cases:
        rejects_production(production, pem, message, *edits)


def test_production_predictions(production, keys):
    pem, inventory = keys[0][1], "predictions_F2.json"
    records = json.loads((production / inventory).read_bytes())["records"]
    index = {(r["arm"], r["seeds"][0]): i for i, r in enumerate(records) if r["grid"] == "F2/GSM8283897"}

    def pair(slot, arrays=None, rehash=True, seed=0, **fields):
        """Change one npz and keep its record and digests consistent with it."""
        i = index[slot, seed]
        new = dict(fields)

        def npz(o):
            if arrays:
                o["rates"] = arrays(o["rates"])
                if rehash:
                    new["prediction_sha256"] = ev._array_hash(o["rates"])
            o.update({k: np.asarray(v) for k, v in new.items() if k in o})
        return [(records[i]["path"], npz), (inventory, lambda o: o["records"][i].update(new))]

    def put(value):
        def change(a):
            a = a.copy()
            a[1, 1] = value
            return a
        return change

    t = records[index["rule_B_winner", 0]]["T"]
    cases = [
        (pair("rule_B_winner", lambda a: a[:-1]), "every unit"),
        (pair("rule_B_winner", lambda a: a.astype("f4")), "float64"),
        (pair("rule_B_winner", put(0.0)), "positive"),
        (pair("rule_B_winner", put(np.nan)), "positive"),
        (pair("rule_B_winner", put(0.0005)), "rate floor"),
        (pair("rule_B_winner", put(9.0), rehash=False), "prediction_sha256"),
        (pair("rule_B_winner", unit_keys_sha256="0" * 64), "unit_keys_sha256"),
        (pair("rule_B_winner", panel_sha256="0" * 64), "panel_sha256"),
        (pair("rule_B_winner", T=0.125 if t != 0.125 else 0.25), "another T"),
        (pair("molf", T=1.25), "another T"),
        (pair("separable", put(9.0)), "reference"),
        (pair("separable", lambda a: a * 0.5), "reference"),
        (pair("hematoxylin", put(9.0)), "image control"),
        (pair("tissue", lambda a: a * 1.01), "image control"),
        (pair("stpath", floor_fraction=0.0), "floor record"),
        (pair("stpath", imputed_genes=1), "floor record"),
        ([(inventory, lambda o: o["records"][index["molf", 0]].pop("floor_fraction"))], "floor record"),
        ([(inventory, lambda o: o["records"].pop())], "missing or unexpected keys"),
        ([(inventory, lambda o: o["records"].append(o["records"][0]))], "repeats"),
        ([(inventory, lambda o: o["records"][0].update(seeds=[0, 1]))], "missing or unexpected"),
        ([(inventory, lambda o: o["records"][0].update(grid="F2/GSM8283916"))], "missing or unexpected"),
        ([(inventory, at(provenance="PROVEN_DISJOINT"))], "other metadata"),
        ([(inventory, lambda o: o.pop("synthetic"))], "other metadata"),
    ]
    for edits, message in cases:
        rejects_production(production, pem, message, *edits)


def test_production_same_winner_reuses_predictions(tmp_path, keys, monkeypatch):
    monkeypatch.setattr(ev, "_pilot_inputs", lambda read: ev._digest(INPUTS))
    pem = keys[0][1]
    root = make_production(tmp_path / "release", *keys[0], a="cosine", b="cosine")
    summary = ev.verify_production_release(root, pem, signed=False)["production"]
    assert (summary["prediction_keys"], summary["prediction_files"]) == (1029, 49 * 7)
    name = "predictions_F1.json"
    records = json.loads((root / name).read_bytes())["records"]
    i = next(i for i, r in enumerate(records) if r["arm"] == "rule_B_winner")
    new = {}

    def npz(o):
        o["rates"] = o["rates"] * 2
        new["prediction_sha256"] = ev._array_hash(o["rates"])
        o["prediction_sha256"] = np.asarray(new["prediction_sha256"])

    rejects_production(root, pem, "reuse the shared winner", (records[i]["path"], npz),
                       (name, lambda o: o["records"][i].update(new)))


def test_expected_keys_follow_the_register():
    keys = ev.expected_keys()
    assert len(keys) == 1029 == 49 * 7 * 3
    grids = {g for g, _, _ in keys}
    assert sum(g.startswith("F1/") for g in grids) == 26 and sum(g.startswith("F2/") for g in grids) == 23
    assert not any(gsm in g for g in grids for gsm in ev.EXCLUDED_GSM)


# ---------------------------------------------------------------- V2: section scores

A, B, C_SLOT = "rule_A_winner", "rule_B_winner", "composition_comparator"
SLOT_ARGS = dict(section="S", donor="D", slide="V", analysis="primary", panel=KEPT, panel_indices=KEPT,
                 programs=PROGRAMS)
KEYS60 = [f"u{i:02d}" for i in range(60)]


@pytest.mark.parametrize("T", [0.5, 1.0, 2.0])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_v2_spatial_scores_match_phase3_reference(section, T, seed):
    C, R, p = section
    units = np.random.default_rng(0).normal(size=(60, 3))
    units[:, 2] = C.sum(1) + 5
    cfg = dict(programs={k: v for k, v in PROGRAMS.items() if k != "near_identical"},
               pairs=PROGRAMS["near_identical"])
    ref = ev.metrics.section_scores(C, R, p, units, np.ones(60), cfg, seed, T)
    s = ev.score_section_v2(C, R, p, T, PROGRAMS, panel_indices=KEPT, unit_keys=KEYS60, seed=seed)
    base = score_section(C, R, p, T)
    assert {k: s[k] for k in base} == base  # V1 scores are untouched.
    for ours, theirs in (("Spatial", "delta_G_spatial"), ("Local", "delta_G_vs_const"), ("G_const", "G_const")):
        assert s[ours] == pytest.approx(ref[theirs], abs=1e-13)
    assert s["Local"] == s["G_s"] - s["G_const"] and s["Spatial"] == s["G_s"] - s["G_shuffled"]
    # G_const by hand: every unit gets the unweighted mean composition of the used units.
    keep = C.sum(1) > 0
    q = R[keep] ** T
    q = (q / q.sum(1, keepdims=True)).mean(0)
    assert s["G_const"] == pytest.approx((C[keep] * np.log(q / p)).sum() / C.sum(), abs=1e-13)
    assert set(s["program_moments"]) == set(ev.PROGRAM_SETS)
    for name, m in s["program_moments"].items():
        assert s["program_errors"][name] == pytest.approx(
            sum(abs(m["pred"][k] - m["obs"][k]) for k in ev.MOMENTS), abs=1e-12)


def test_v2_section_scores_ignore_row_order_and_find_constants(section):
    C, R, p = section

    def score(rows, r=R, seed=1):
        return ev.score_section_v2(C[rows], r[rows], p, 1.0, PROGRAMS, panel_indices=KEPT,
                                   unit_keys=[KEYS60[i] for i in rows], seed=seed)

    a, b = score(np.arange(60)), score(np.random.default_rng(8).permutation(60))
    assert all(a[k] == pytest.approx(b[k], abs=1e-12) for k in ev.SPATIAL)
    assert score(np.arange(60), seed=2)["G_shuffled"] != a["G_shuffled"]
    flat = score(np.arange(60), np.tile(p, (60, 1)) * np.arange(1, 61)[:, None])
    assert abs(flat["Local"]) <= 1e-12 and abs(flat["Spatial"]) <= 1e-12
    for bad in (dict(seed=3), dict(seed=True), dict(unit_keys=KEYS60[:-1]),
                dict(unit_keys=KEYS60[:-1] + KEYS60[:1])):
        with pytest.raises(ValueError):
            ev.score_section_v2(C, R, p, 1.0, PROGRAMS, panel_indices=KEPT,
                                **dict(dict(unit_keys=KEYS60, seed=0), **bad))


def test_v2_section_record(section):
    C, R, p = section
    args = dict(SLOT_ARGS, seed=0, arm=C_SLOT, unit_keys=KEYS60, barcodes=KEYS60, C=C, R=R, p_ref=p, T=0.5)
    r = ev.section_record_v2(**args)
    assert r["arm"] == C_SLOT and set(ev.SPATIAL) < set(r["scores"])
    assert ev._vector_v2(r)["Local"] == r["scores"]["Local"]
    with pytest.raises(ValueError, match="Unknown V2 slot"):
        ev.section_record_v2(**dict(args, arm="challenge_False_positive"))


# ---------------------------------------------------------------- V2: cohorts and the fixed sequence


def v2_records(cohort="F1", analysis="primary", **changes):
    """Constant arms for the eight slots. C beats A unless changes say otherwise."""
    arms = {a: dict(BASE, G_const=0.07, G_shuffled=0.06) for a in ev.SLOTS_V2}
    arms[C_SLOT].update(T=0.5, G_s=0.12, panel_r=0.21, raw_r=0.25)
    arms["separable"].update(G_s=0.0, G_T1=0.0, panel_r=0.0, raw_r=0.35, G_const=0.0, G_shuffled=0.0)
    out = []
    for section, (donor, slide) in ev.cohort_support(cohort, analysis).items():
        for arm, base in arms.items():
            s, errors = dict(base), dict.fromkeys(ev.PROGRAM_SETS, 0.5)
            for key, v in changes.get(arm, {}).items():
                (errors if key in errors else s)[key] = v(slide) if callable(v) else v
            s.update(Local=s["G_s"] - s["G_const"], Spatial=s["G_s"] - s["G_shuffled"], program_errors=errors,
                     program_moments={k: dict(pred=dict(cov=1 + e, contrast=2.0), obs=dict(cov=1.0, contrast=2.0))
                                      for k, e in errors.items()})
            for seed in (0, 1, 2):
                out.append(dict(
                    section=section, donor=donor, slide=slide, arm=arm, seed=seed, analysis=analysis,
                    T=s["T"], n_units=s["n_units"],
                    **{k: sha((k + section * (k != "panel_sha256")).encode()) for k in ev.DIGESTS},
                    prediction_sha256=sha((section + arm.replace(B, A)).encode()), scores=copy.deepcopy(s)))
    return out


def study(f1={}, f2={}, **kwargs):
    return ev.evaluate_v2_study(dict(primary=v2_records("F1", **f1)), dict(primary=v2_records("F2", **f2)),
                                **kwargs)


def test_v2_full_replication():
    r = study()
    assert [(s["stage"], s["cohort"], s["endpoint"]) for s in r["stages"]] == [
        (1, "F1", "G_s"), (2, "F1", "panel_r"), (3, "F2", "G_s"), (4, "F2", "panel_r")]
    assert [s["p"] for s in r["stages"]] == [0.03125, 0.03125, 0.015625, 0.015625]
    assert [s["adj_p"] for s in r["stages"]] == [0.03125] * 4  # The running maximum crosses cohorts.
    assert all(s["passed"] and s["confirmatory"] for s in r["stages"]) and r["stopped_at_stage"] is None
    assert all(r["claims"].values()) and r["local_claim"] is None and r["pooled"] is False
    assert [s["provenance"] for s in r["stages"]] == ["PROVEN_DISJOINT"] * 2 + ["NO_MATCHING_IDENTIFIER_FOUND"] * 2
    assert r["winners"] == {A: "ridge_centered_0.5", B: "ridge_centered_0.5", C_SLOT: "challenge_False_positive"}
    assert r["v1_outcome"]["advance"] is False
    for cohort, holm in (("F1", 6 / 32), ("F2", 6 / 64)):
        out = r["cohorts"][cohort]["primary"]
        assert list(out["secondary"]) == ["raw_A_minus_C", "raw_separable_minus_C", "molf_H1", "molf_H2",
                                          "stpath_H1", "stpath_H2"]
        assert all(s["adj_p"] == holm and s["confirmatory"] is False for s in out["secondary"].values())
        assert all(v["reversal"] and v["composition_gains_confirmed"] for v in out["raw_reversal"].values())
        assert out["practical"] == {"G_s": True, "panel_r": True}
        assert all(out["contrasts"][f"B_minus_A:{k}"]["estimate"] == 0 for k in ("G_s", "panel_r"))
        spatial = out["spatial"]
        assert spatial["A"]["Local"]["estimate"] == pytest.approx(0.03)
        assert spatial["C"]["Spatial"]["estimate"] == pytest.approx(0.06)
        assert spatial["C_minus_A"]["Local"]["estimate"] == pytest.approx(0.02)
        assert spatial["C_minus_A"]["Local"]["p"] is None  # Descriptive: signs, no test.
        assert spatial["C_minus_A"]["Local"]["slide_signs"]["positive"] == len(out["slides"])
    json.dumps(r, allow_nan=False)


ONE = {"F1": ["HD2"], "F2": ["Visium2"]}


@pytest.mark.parametrize("stage, cohort, metric", [
    (1, "F1", "G_s"), (2, "F1", "panel_r"), (3, "F2", "G_s"), (4, "F2", "panel_r")])
@pytest.mark.parametrize("kind", ["reversed slide", "harm", "tie"])
def test_v2_stops_at_the_first_failed_stage(stage, cohort, metric, kind):
    base, up = BASE[metric], {"G_s": 0.12, "panel_r": 0.21}[metric]
    value = {"reversed slide": flip(ONE[cohort], up, 2 * base - up), "harm": base - 0.05, "tie": base}[kind]
    r = study(**{cohort.lower(): {C_SLOT: {metric: value}}})
    assert r["stopped_at_stage"] == stage
    failed = r["stages"][stage - 1]
    assert failed["confirmatory"] and not failed["passed"] and failed["adj_p"] >= failed["p"]
    if kind == "harm":
        assert failed["p"] <= 0.05 and failed["estimate"] < 0
    if kind == "tie":
        assert failed["p"] == 1 and failed["estimate"] == 0
    assert all(s["passed"] for s in r["stages"][:stage - 1])
    for s in r["stages"][stage:]:  # Nominal p values stay visible, without any claim.
        assert s["p"] <= 0.05 and s["adj_p"] is None and s["label"] == "descriptive"
        assert not s["confirmatory"] and not s["passed"]
    assert r["claims"] == dict(relative_log_score_F1=stage > 1, joint_F1_superiority=stage > 2,
                               joint_replication=False)


def test_v2_running_maximum_and_a_zero_slide():
    # Two slides at zero in F2 give p = 4 / 128 there. One zero slide in F1 gives p = 2 / 32.
    r = study(f2={C_SLOT: {"G_s": flip(["Visium2"], 0.12, 0.1)}})
    assert [s["adj_p"] for s in r["stages"]] == [0.03125] * 4 and r["stages"][2]["p"] == 0.03125
    r = study(f1={C_SLOT: {"G_s": flip(["HD2"], 0.12, 0.1)}})
    assert r["stages"][0]["p"] == 0.0625 and r["stopped_at_stage"] == 1
    slides = r["cohorts"]["F1"]["primary"]["contrasts"]["C_minus_A:G_s"]["slide_signs"]
    assert slides == dict(positive=5, zero=1, negative=0)


def test_v2_absent_cohort_and_failed_assumptions():
    f1, f2 = v2_records("F1"), v2_records("F2")
    r = ev.evaluate_v2_study(dict(primary=f1), None)
    assert r["stopped_at_stage"] == 3 and [s["label"] for s in r["stages"][2:]] == ["incomplete"] * 2
    assert r["claims"]["joint_F1_superiority"] and not r["claims"]["joint_replication"]
    r = ev.evaluate_v2_study({}, dict(primary=f2))  # F2 alone confirms nothing.
    assert r["stopped_at_stage"] == 1 and not any(s["passed"] for s in r["stages"])
    assert not any(r["claims"].values()) and r["stages"][2]["label"] == "descriptive"
    r = ev.evaluate_v2_study(dict(primary=f1), dict(primary=f2), assumptions_met=dict(F1=False, F2=True))
    assert r["stopped_at_stage"] == 1 and not any(r["claims"].values()) and r["stages"][0]["p"] is None
    r = ev.evaluate_v2_study(dict(primary=f1), dict(primary=f2), assumptions_met=dict(F1=True, F2=False))
    assert r["stopped_at_stage"] == 3 and r["claims"]["joint_F1_superiority"]
    out = r["cohorts"]["F2"]["primary"]
    assert out["descriptive_only"] and all(s["adj_p"] is None for s in out["secondary"].values())
    for bad in (1, dict(F1=True), dict(F1=True, F2=None)):
        with pytest.raises(ValueError, match="assumptions_met"):
            ev.evaluate_v2_study(None, None, assumptions_met=bad)


def test_v2_records_fail_closed():
    good = v2_records()
    row = {arm: next(i for i, r in enumerate(good) if r["arm"] == arm) for arm in ev.SLOTS_V2}

    def edited(arm, change):
        rows = copy.deepcopy(good)
        change(rows[row[arm]])
        return rows

    def retuned(arm, t):
        rows = copy.deepcopy(good)
        for r in rows:
            if r["arm"] == arm:
                r["T"] = r["scores"]["T"] = t
        return rows

    a_sha = good[row[A]]["prediction_sha256"]
    cases = [
        (good[:-1], None), (good + good[:1], None), ([r for r in good if r["arm"] != C_SLOT], None),
        ([r for r in good if r["arm"] != B], None), (cohort_records(), None), (v2_records("F2"), None),
        (edited(B, lambda r: r.update(prediction_sha256="1" * 64)), "reuse one prediction"),
        (edited(B, lambda r: r["scores"].update(raw_r=0.31)), "reuse one prediction"),
        (edited(C_SLOT, lambda r: r.update(prediction_sha256=a_sha)), "repeats the Rule A"),
        (retuned(C_SLOT, 0.3), "frozen T"), (retuned("molf", 2.0), "frozen T"),
        (retuned(B, 0.5), "reuse one prediction"),
        (edited(C_SLOT, lambda r: (r.update(T=2.0), r["scores"].update(T=2.0))), "frozen T"),
        (edited("separable", lambda r: r["scores"].update(G_s=1e-9, Local=1e-9, Spatial=1e-9)), "not zero"),
        (edited(C_SLOT, lambda r: r["scores"].update(Local=0.9)), "decomposition"),
        (edited(C_SLOT, lambda r: r["scores"].update(Spatial=0.9)), "decomposition"),
        (edited(C_SLOT, lambda r: r["scores"].pop("G_const")), "lacks the V2 scores"),
        (edited(C_SLOT, lambda r: r["scores"].update(G_const=float("nan"))), "Nonfinite"),
        (edited(C_SLOT, lambda r: r["scores"]["program_moments"].pop("cyclin")), "lacks the V2 scores"),
        (edited(C_SLOT, lambda r: r["scores"]["program_errors"].update(cyclin=0.4)), "inconsistent cyclin"),
    ]
    for rows, message in cases:
        with pytest.raises(ValueError, match=message):
            ev.evaluate_v2_study(dict(primary=rows), None)
    fixed = ev.WINNERS_V2
    for winners in (dict(fixed, **{C_SLOT: "ridge_cp_0.5"}), dict(fixed, **{B: "challenge_False_positive"}),
                    {k: fixed[k] for k in (A, B)}):
        with pytest.raises(ValueError, match="Recipes"):
            ev.evaluate_v2_study(dict(primary=good), None, winners)
    assert ev.evaluate_v2_study(dict(primary=good), None, fixed)["claims"]["joint_F1_superiority"]
    with pytest.raises(ValueError, match="keyed by"):
        ev.evaluate_v2_study(dict(primary=good, dense_v1=good), None)
    with pytest.raises(ValueError, match="different temperatures"):
        study(f2={C_SLOT: {"T": 2.0}})


def test_v2_programs_are_descriptive():
    r = study(f1={C_SLOT: {"cyclin": 0.5 + 1e-6, "near_identical": 0.4}})
    programs = r["cohorts"]["F1"]["primary"]["programs"]
    assert len(programs["sets"]) == 10 and programs["is_veto"] is False
    assert programs["counterfactual_vetoes"] == ["cyclin"]
    assert programs["counterfactual_zero_tolerance_passed"] is False
    row = programs["sets"]["near_identical"]
    assert row["error_C_minus_A"] == pytest.approx(-0.1) and row["observed"] == dict(cov=1.0, contrast=2.0)
    assert row["C"]["cov"] == pytest.approx(1.4)
    assert all(r["claims"].values())  # The V1 guard would have vetoed this.
    assert r["cohorts"]["F2"]["primary"]["programs"]["counterfactual_zero_tolerance_passed"] is True


def test_v2_sensitivities_swaps_and_f2_repeat():
    pairs = [tuple(p) for p in ev.PROTOCOL_V2["swap_pairs"]]

    def swaps(cohort, chosen=pairs):
        return [dict(section=s, donor=d, slide=v, seed=k, pair=p,
                     swap=dict(own_raw_diff=0.1, swapped_raw_diff=-0.2 if p[1] == "molf" else 0.0))
                for s, (d, v) in ev.cohort_support(cohort).items() for k in (0, 1, 2) for p in chosen]

    f1 = {n: v2_records("F1", n) for n in ev.STUDY_ANALYSES["F1"]}
    f2 = {n: v2_records("F2", n, **{C_SLOT: {"panel_r": 0.19}} if n == "without_GSM8283912" else {})
          for n in ev.STUDY_ANALYSES["F2"]}
    r = ev.evaluate_v2_study(dict(f1, swaps=swaps("F1")), dict(f2, swaps=swaps("F2")))
    assert all(r["claims"].values())  # A failed sensitivity does not change the sequence.
    for cohort, out in r["cohorts"].items():
        assert out["incomplete"] == [] and set(out["sensitivities"]) == set(ev.STUDY_ANALYSES[cohort][1:])
        assert all(s["descriptive_only"] and all(x["adj_p"] is None for x in s["secondary"].values())
                   for s in out["sensitivities"].values())
        assert list(out["swaps"]["pairs"]) == [f"{a}__vs__{b}" for a, b in pairs]
        assert out["swaps"]["pairs"][f"{A}__vs__molf"]["rank_flip"] is True
        assert not any(B in k for k in out["swaps"]["pairs"])
    repeat = r["cohorts"]["F2"]["repeat_without_GSM8283912"]
    row = repeat["thresholds"]["0.50"]["C_minus_A:panel_r"]
    assert row["sign_change"] is True and row["difference"] == pytest.approx(-0.02)
    assert repeat["thresholds"]["0.95"]["C_minus_A:panel_r"]["sign_change"] is False
    json.dumps(r, allow_nan=False)
    partial = ev.evaluate_v2_study(dict(primary=f1["primary"]), dict(primary=f2["primary"]))["cohorts"]["F2"]
    assert partial["repeat_without_GSM8283912"] is None and "swaps" in partial["incomplete"]
    v1_pairs = [tuple(p) for p in ev.PROTOCOL["hypotheses"]["H-F3"]["swap_pairs"]]
    with pytest.raises(ValueError):
        ev.evaluate_v2_study(dict(f1, swaps=swaps("F1", v1_pairs)), None)


# ---------------------------------------------------------------- V2: production release



def archived_run():
    """The archived Phase 3 run: in a bound release, beside code/ on the VM, or in the workspace."""
    found = [HERE, HERE.parent.parent / "source", *(p / "work/phase3_shootout_run" for p in HERE.parents)]
    return next(f for f in found if (f / "selection.json").is_file())


RUN = archived_run()
RIDGE, CHALLENGE = "ridge_centered_0.5", "challenge_False_positive"
VIRAL = [("HPV16_E6", "E6"), ("HPV18_E7", "E7"), ("HPV35_E7", "E7")]


def approve_amendment_v2(private, tmp, **changes):
    """A signed V2 amendment from a throwaway key. The real one needs the coordinator."""
    geo = ev.PROTOCOL_V2["catalog_amendment"]["geo_provenance"]
    body = dict(
        ev.catalog_amendment_design_v2(), status="SIGNED", signed=True, authorized=True,
        catalog_access_authorized=True, custodian="custodian", signer="coordinator",
        utc_ts="2026-12-25T10:00:00Z", text_sha256="b" * 64,
        provenance_evidence={c: dict(expression_selected=False, reference=g["accession"], sha256=g["sha256"])
                             for c, g in geo.items()},
        prior_access_record=dict(zero_catalog_access=True, zero_count_access=True, reference="unit test",
                                 sha256="c" * 64))
    body.update(changes)
    return dict(body, signature=signature(private, ev.authorization_message(body), tmp))


def write_catalog_release_v2(root, private, pem):
    """write_catalog_release with the V2 amendment, viral rows and a shared off-panel symbol."""
    import phase4_catalogs as pc

    amendment, result = approve_amendment_v2(private, root.parent), {}
    code = sha((HERE / "phase4_catalogs.py").read_bytes())
    shared = [("ENSG00000284770", "TBCE"), ("ENSG00000285053", "TBCE")]
    for cohort, sections in synthetic_catalogs().items():
        part = result[cohort] = dict(catalogs={}, log=[])
        for gsm, (ids, symbols) in sections.items():
            extra = shared + VIRAL * (cohort == "F2")
            ids, symbols = ids + [i for i, _ in extra], symbols + [s for _, s in extra]
            entry = ev.catalog_allowlist()[cohort][gsm]
            c = dict(cohort=cohort, source=entry, feature_type=ev.FEATURE_TYPE, n_rows=len(ids),
                     gene_ids=ids, symbols=symbols)
            part["catalogs"][gsm] = dict(c, rows_sha256=ev.catalog_rows_digest(c),
                                         reference_rows=ev.check_catalog_rows_v2(ids, symbols, cohort))
            part["log"] += [dict(
                utc_ts="2026-12-25T11:00:00Z", operator="custodian", code_sha256=code,
                amendment_sha256=ev._digest(amendment), **entry, outcome=outcome)
                for outcome in ("ATTEMPT", "ACCEPTED")]
    pc.write_assays(root, result, amendment, pem)
    vocabulary = phase3_manifest()["panel"]
    revisions = dict(zip(sorted(ev.EXTERNAL_FILES), SECRET))
    pc.write_panels(root, pem, {m: dict(vocabulary=vocabulary, vocabulary_file_sha256=revisions[m + "_vocab"])
                                for m in ev.EXTERNAL})
    return revisions


def make_production_v2(root, private, pem):
    """The V1 fixture for A and C, then the V2 slots, source, calibration and fits."""
    with pytest.MonkeyPatch.context() as m:
        m.setitem(globals(), "INPUTS", json.loads((RUN / "inputs.json").read_bytes()))
        m.setitem(globals(), "write_catalog_release", write_catalog_release_v2)
        make_production(root, private, pem, a=RIDGE, b=CHALLENGE)
        inputs = INPUTS
    rng, seeds, seal = np.random.default_rng(12), P3_LOCK["seeds"], dict(zero_rna_count_access=True, rna_files_touched=[])
    for name in ev._freeze_lists(2)["fixed"]:
        if not (root / name).exists() and (HERE / name).exists():
            shutil.copyfile(HERE / name, root / name)
    dump(root / "phase4_protocol.json", dict(ev.PROTOCOL, winners={A: RIDGE, B: RIDGE}))
    shutil.copyfile(RUN / "selection.json", root / "selection.json")
    shutil.rmtree(root / "data")  # V2 fixes the content of the image input inventory.
    dump(root / "image_inputs.json", dict(
        seal, members=[member(root, p) for p in ev.IMAGE_SOURCES],
        sections=ev.image_input_sections(lambda name: json.loads((root / name).read_bytes()))))
    corrected, subset, correction = ev.corrected_source(phase3_manifest(), inputs)
    for name, obj in (("MANIFEST_V2.json", corrected), ("inputs_v2.json", subset),
                      ("source_correction.json", correction)):
        dump(root / name, obj)

    # The new calibration on 381 sections.
    rows, chosen, paths = corrected["rows"], {}, []
    for arm in (CHALLENGE, RIDGE):
        curves, ridge = [], arm == RIDGE
        for fold in range(5):
            held = [i for i, r in enumerate(rows) if r["fold"] == fold]
            train = [i for i, r in enumerate(rows) if r["fold"] not in (fold, 3, 4)]
            n = len({rows[i]["component_id"] for i in train})
            ref, fits = rng.dirichlet(np.ones(1321)), []
            for covered in ev._seed_groups(corrected, arm):
                scores = [[rows[i]["component_id"], rng.normal(size=9).tolist()] for i in held]
                fits.append(dict(seeds=covered, prediction_sha256=sha(f"v2{arm}{fold}{covered}".encode()),
                                 penalty=P3_LOCK["ridge_grid"][0] if ridge else None, scores=scores,
                                 inner=[g.tolist() for g in np.array_split(np.arange(n), 3)] if ridge else []))
                curves += scores * len(covered)
            paths.append(f"hest_oof_v2/{arm}_{fold}.json")
            dump(root / paths[-1], dict(train=train, held=held, p_ref=(ref / ref.sum()).tolist(), fits=fits, **seal))
        t, curve = ev.metrics.select_temperature(curves, P3_LOCK["grid"])
        chosen[arm] = dict(T=t, curve=curve, prediction_sha256_verified=True)
    dump(root / "hest_oof_v2.json", dict(
        members=[member(root, p) for p in paths], winners=chosen, grid=P3_LOCK["grid"],
        temperature_weight="equal component", bank_sha256="e" * 64, synthetic=False, **seal))

    # The refit replaces the 389-section fits.
    fits = json.loads((root / "hest_fits.json").read_bytes())
    (root / "hest_fits.json").unlink()
    (root / "hest_fits").rename(root / "hest_fits_v2")
    for f in fits["fits"]:
        f["path"] = f["path"].replace("hest_fits/", "hest_fits_v2/")
        if f["arm"] == RIDGE:
            f["alpha"] = P3_LOCK["ridge_grid"][0]
    dump(root / "hest_fits_v2.json", dict(
        fits, members=[member(root, f["path"]) for f in fits["fits"]], n_sections=381,
        inputs_sha256=ev._digest(subset)))

    # The fixture's Rule B files hold C. Move them to the C slot and give Rule B the Rule A files.
    for cohort in ("F1", "F2"):
        name = f"predictions_{cohort}.json"
        inventory, records = json.loads((root / name).read_bytes()), []
        rates = {}
        for r in inventory["records"]:
            if r["arm"] in (A, B):
                with np.load(root / r["path"]) as f:
                    rates[r["path"]] = dict(f)
                (root / r["path"]).unlink()
        for r in inventory["records"]:
            if r["arm"] not in (A, B):
                records.append(r)
                continue
            arm = RIDGE if r["arm"] == A else CHALLENGE
            arrays = dict(rates[r["path"]], T=chosen[arm]["T"])
            for slot in ((A, B) if arm == RIDGE else (C_SLOT,)):
                path = r["path"].replace(r["arm"], slot)
                save_npz(root / path, arrays)
                records.append(dict(r, path=path, arm=slot, T=chosen[arm]["T"]))
        dump(root / name, dict(inventory, records=records, arms=list(ev.SLOTS_V2),
                               members=[member(root, r["path"]) for r in records]))
    return root


@pytest.fixture(scope="session")
def production_v2(tmp_path_factory, keys):
    return make_production_v2(tmp_path_factory.mktemp("production_v2") / "release", *keys[0])


class changed_v2(changed):
    """changed, with the V2 inventories."""

    def __enter__(self):
        with pytest.MonkeyPatch.context() as m:
            m.setitem(ev.FREEZE, "inventories", ev._freeze_lists(2)["inventories"])
            super().__enter__()


def rejects_v2(root, pem, message, *edits):
    with changed_v2(root, *edits), pytest.raises(ValueError, match=message):
        ev.verify_production_release(root, pem, signed=False, version=2)


def test_v2_production_round_trip(production_v2, production_root, keys):
    (private, pem), root = keys[0], production_v2
    out = ev.verify_production_release(root, pem, signed=False, version=2)
    summary = out["production"]
    assert out["authorized_release"] is False and summary["protocol_version"] == 2
    assert summary["prediction_keys"] == 1176 == len(ev.expected_keys(ev.SLOTS_V2))
    assert summary["prediction_files"] == 49 * (1 + 1 + 3 + 5) and summary["grids"] == 49
    assert summary["recipes"] == {A: RIDGE, B: RIDGE, C_SLOT: CHALLENGE} and summary["source_sections"] == 381
    assert summary["panel_genes"] == {"F1": GENES, "F2": GENES}
    try:
        ev.build_freeze_manifest(root, pem)
        with pytest.raises(ev.FreezeError, match="unsigned"):
            ev.verify_production_release(root, pem, version=2)
        sign(root, private)
        assert ev.verify_production_release(root, pem, version=2)["production"] == summary
        with pytest.raises(ev.FreezeError, match="Invalid signature"):
            ev.verify_production_release(root, keys[1][1], version=2)
    finally:
        for name in ev.CONTROL:
            (root / name).unlink(missing_ok=True)
    for release, version, message in ((root, 1, "V2 release, not V1"), (production_root, 2, "V1 release, not V2"),
                                      (root, 3, "Unknown protocol version")):
        with pytest.raises(ev.FreezeError, match=message):
            ev.verify_production_release(release, pem, signed=False, version=version)


def test_v2_release_needs_every_file(production_v2, keys):
    pem, root = keys[0][1], production_v2
    for name in sorted(ev.V2_ONLY) + ["hest_oof.json", "phase4_protocol_v2.json", ev.AMENDMENT_V2]:
        path, away = root / name, root.parent / "away"
        path.rename(away)
        try:
            with pytest.raises(ev.FreezeError):
                ev.verify_production_release(root, pem, signed=False, version=2)
        finally:
            away.rename(path)
    try:  # The 389-section fits must not travel with V2.
        shutil.copyfile(root / "hest_fits_v2.json", root / "hest_fits.json")
        with pytest.raises(ev.FreezeError, match="Unexpected"):
            ev.verify_production_release(root, pem, signed=False)
    finally:
        (root / "hest_fits.json").unlink()


def test_v2_production_registration_and_source(production_v2, keys):
    pem = keys[0][1]
    old_inputs = (RUN / "inputs.json").read_bytes()
    old_manifest = (P3 / "MANIFEST_V1.json").read_bytes()
    lock = "phase4_protocol_v2.json"
    cases = [
        ([(lock, at(composition_comparator="ridge_cp_0.5"))], "V2 design"),
        ([(lock, at("winners", rule_B_winner=CHALLENGE))], "V2 design"),
        ([(lock, lambda o: o["drop_ids"].pop())], "V2 design"),
        ([("PHASE4_PROTOCOL_V2.md", b"other\n")], "PHASE4_PROTOCOL_V2.md differs"),
        ([("test_phase4_protocol.py", b"other\n")], "differs from its V2 pin"),
        ([("phase4_protocol.json", at("winners", rule_B_winner=CHALLENGE)),
          ("selection.json", at(rule_B=CHALLENGE))], "archived V1 winner"),
        ([("selection.json", lambda o: o["selection_only"][CHALLENGE].__setitem__(1, 0.0))], "comparator rule"),
        ([("selection.json", lambda o: o["selection_only"]["ridge_cp_0.5"].__setitem__(1, 9.0))], "comparator rule"),
        ([("selection.json", at(advance=True))], "another V1 outcome"),
        ([("selection.json", at(note=1))], "archived Phase 3 selection"),
        ([("inputs.json", lambda o: o.popitem())], "archived Phase 3 inventory"),
        ([("MANIFEST_V2.json", old_manifest)], "MANIFEST_V2.json is not the registered"),
        ([("MANIFEST_V2.json", lambda o: o["rows"].pop())], "MANIFEST_V2.json is not the registered"),
        ([("inputs_v2.json", old_inputs)], "inputs_v2.json is not the registered"),
        ([("inputs_v2.json", lambda o: o.popitem())], "inputs_v2.json is not the registered"),
        ([("source_correction.json", lambda o: o["pairs"].pop())], "source_correction.json is not the registered"),
        ([(ev.AMENDMENT_V2, at(custodian="other"))], "Invalid signature"),
        ([(ev.AMENDMENT_V2, at(signed=False))], "unsigned draft"),
        ([("catalogs/F2/GSM8283897.json", lambda o: o["reference_rows"]["non_human_viral_rows"].pop())],
         "does not disclose"),
        ([("catalogs/F1/GSM9824666.json", lambda o: o.pop("reference_rows"))], "missing or unexpected fields"),
    ]
    for edits, message in cases:
        rejects_v2(production_v2, pem, message, *edits)


def test_v2_production_image_inputs(production_v2, keys):
    pem, root, name = keys[0][1], production_v2, "image_inputs.json"
    sections = json.loads((root / name).read_bytes())["sections"]
    assert len(sections) == 39 and sum(len(s["grids"]) for s in sections.values()) == 49
    names = [f["filename"].lower() for s in sections.values() for f in s["inputs"].values()]
    assert len(names) == 78 and not any(w in n for n in names for w in ("matrix", "barcodes", "features", ".h5"))
    gsm = "GSM9824666"
    for edits, message in [
        ([(name, lambda o: o["members"].pop())], "must list exactly"),
        ([(name, lambda o: o.pop("sections"))], "image_inputs.json differs"),
        ([(name, lambda o: o["sections"].pop(gsm))], "image_inputs.json differs"),
        ([(name, at("sections", gsm, transform="transpose_once"))], "image_inputs.json differs"),
        ([(name, at("sections", gsm, "inputs", "image", sha256="0" * 64))], "image_inputs.json differs"),
        # Both grids of a section must come from the same files, even if each file is staged.
        ([(f"F1/{gsm}_k3/meta.json", lambda o: o["input_sha256"].update(image=o["input_sha256"]["positions"]))],
         "different image inputs"),
    ]:
        rejects_v2(root, pem, message, *edits)


def test_v2_production_calibration_and_fits(production_v2, keys):
    pem, root = keys[0][1], production_v2
    c0, a0 = f"hest_oof_v2/{CHALLENGE}_0.json", f"hest_oof_v2/{RIDGE}_0.json"
    archived = json.loads((root / f"hest_oof/{CHALLENGE}_0.json").read_bytes())
    replay = json.loads((root / "hest_oof.json").read_bytes())
    v1_inputs = ev._digest(json.loads((RUN / "inputs.json").read_bytes()))

    def reuse(o):
        for new, old in zip(o["fits"], archived["fits"]):
            new["prediction_sha256"] = old["prediction_sha256"]

    cases = [
        ([(c0, lambda o: o.update(train=archived["train"], held=archived["held"]))], "fold members"),
        ([(c0, lambda o: o["held"].pop())], "fold members"),
        ([(c0, lambda o: o["fits"].pop())], "other seeds"),
        ([(c0, lambda o: o["fits"][0]["scores"].pop())], "every held section"),
        ([(c0, lambda o: o["fits"][0]["scores"][0][1].__setitem__(0, 99.0))], "does not follow"),
        ([(c0, lambda o: o["fits"][0].update(penalty=1.0))], "penalty or inner"),
        ([(c0, lambda o: o["p_ref"].__setitem__(0, 0.0))], "invalid reference"),
        ([(c0, reuse)], "reuses the uncorrected source"),
        ([(a0, lambda o: o["fits"][0].update(penalty=0.123))], "penalty or inner"),
        ([(a0, lambda o: o["fits"][0]["inner"].pop())], "penalty or inner"),
        ([("hest_oof_v2.json", at(bank_sha256=replay["bank_sha256"]))], "reuses the uncorrected source"),
        ([("hest_oof_v2.json", at(winners=replay["winners"]))], "does not follow"),
        ([("hest_oof_v2.json", at(synthetic=True))], "synthetic"),
        ([("hest_oof_v2.json", lambda o: o["members"].pop())], "Unexpected"),
        # The archived replay on 389 sections stays required, for both recipes.
        ([(f"hest_oof/{CHALLENGE}_0.json", lambda o: o["fits"][0].update(prediction_sha256="0" * 64))], "audit"),
        ([(f"done/0_{RIDGE}.json", at(code="0" * 64))], "pinned run"),
        ([("hest_fits_v2.json", at(n_sections=389))], "other HEST inputs"),
        ([("hest_fits_v2.json", at(inputs_sha256=v1_inputs))], "other HEST inputs"),
        ([("hest_fits_v2.json", lambda o: o["fits"].pop())], "required fits"),
        ([("hest_fits_v2.json", lambda o: o["fits"][0].update(parity_verified=False))], "parity"),
        ([("hest_fits_v2.json", at(synthetic=True))], "synthetic"),
    ]
    for edits, message in cases:
        rejects_v2(root, pem, message, *edits)


def test_v2_production_predictions(production_v2, keys):
    pem, root, name = keys[0][1], production_v2, "predictions_F1.json"
    records = json.loads((root / name).read_bytes())["records"]
    grid = records[0]["grid"]
    index = {(r["arm"], r["seeds"][0]): i for i, r in enumerate(records) if r["grid"] == grid}
    i, a, b = index[C_SLOT, 0], index[A, 0], index[B, 0]
    with np.load(root / records[a]["path"]) as f:
        rates = f["rates"]

    def pair(i, rates=None, **new):
        def npz(o):
            if rates is not None:
                o["rates"] = rates
                new["prediction_sha256"] = ev._array_hash(rates)
            o.update({k: np.asarray(v) for k, v in new.items() if k in o})
        return [(records[i]["path"], npz), (name, lambda o: o["records"][i].update(new))]

    t = records[i]["T"]
    cases = [
        (pair(i, rates), "reuses Rule A as composition_comparator"),
        (pair(b, rates * 2), "reuse the shared winner"),
        (pair(i, T=0.125 if t != 0.125 else 0.25), "another T"),
        (pair(i, panel_sha256="0" * 64), "panel_sha256"),
        ([(name, lambda o: o["records"][i].update(seeds=[0, 1, 2]))], "repeats"),
        ([(name, lambda o: o["records"].pop(i))], "missing or unexpected"),  # One seed of C.
        ([(name, lambda o: o.update(records=[r for r in o["records"] if r["arm"] != C_SLOT]))],
         "missing or unexpected"),
        ([(name, lambda o: o.update(records=[r for r in o["records"] if r["grid"] != grid]))],
         "missing or unexpected"),
        ([(name, lambda o: o["records"][i].update(arm=CHALLENGE))], "missing or unexpected"),
        ([(name, at(arms=ev.PROTOCOL["comparators"]))], "arms|comparators|slots"),
        ([(name, at(synthetic=True))], "synthetic"),
        ([(name, lambda o: o["records"][i].update(note="mock weights"))], "synthetic"),
    ]
    for edits, message in cases:
        rejects_v2(root, pem, message, *edits)


def test_v1_and_v2_keys_differ_only_by_the_comparator():
    v1, v2 = ev.expected_keys(), ev.expected_keys(ev.SLOTS_V2)
    assert (len(v1), len(v2)) == (1029, 1176) and v1 < v2
    assert {slot for _, slot, _ in v2 - v1} == {C_SLOT} and len(v2 - v1) == 49 * 3
