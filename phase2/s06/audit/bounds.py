"""Exact sampling bounds for the reduced s06 human audit. Pure arithmetic; reads no data.

    python -B -m phase2.s06.audit.bounds            # writes phase2/s06/audit/results/bounds.json

All bounds are one-sided at confidence 1 - ALPHA and exact. The headline bounds assume the
reviewer flags every true failure; ``imperfect_reviewer_exact`` recomputes them exactly (no
division by sensitivity) when each sampled failure is flagged independently with probability Se.
Independence of reviewer misses is itself an assumption.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

ALPHA = Fraction(1, 20)
N_SAMPLES, PER_SAMPLE = 30, 12          # 24 original + 6 TMA5 samples, 12 overlays each
N_FRAME = N_SAMPLES * PER_SAMPLE         # 360
GATE_FAIL = 3                            # a sample fails the original gate with >= 3 of 12 failing
SIZES = (30, 45, 60, 90, 120, 360)
SENSITIVITIES = (1.0, 0.9, 0.8, 0.7, 0.5)   # P(reviewer flags a true > 5 um failure); unknown, see design
OUT = Path(__file__).with_name("results") / "bounds.json"


def p_none(n_frame: int, bad: int, n: int) -> Fraction:
    """P(no failing item in a without-replacement sample of n from n_frame with `bad` failing)."""
    if n > n_frame - bad:
        return Fraction(0)
    return Fraction(math.comb(n_frame - bad, n), math.comb(n_frame, n))


def p_no_flag(n_frame: int, bad: int, n: int, sensitivity: float = 1.0) -> float:
    """Exact P(zero flagged failures) when each sampled failure is flagged with prob `sensitivity`
    independently: sum_j Hypergeom(j; n_frame, bad, n) * (1 - sensitivity)^j."""
    total = math.comb(n_frame, n)
    return sum(math.comb(bad, j) * math.comb(n_frame - bad, n - j) / total * (1 - sensitivity) ** j
               for j in range(min(bad, n) + 1))


def p_at_most(n_frame: int, bad: int, n: int, x: int) -> Fraction:
    total = math.comb(n_frame, n)
    return sum((Fraction(math.comb(bad, k) * math.comb(n_frame - bad, n - k), total)
                for k in range(x + 1)), Fraction(0))


def srs_upper(n: int, n_frame: int = N_FRAME, x: int = 0, alpha: Fraction = ALPHA) -> int:
    """Largest number of failing items still compatible (P >= alpha) with <= x observed failures."""
    best = 0
    for bad in range(n_frame + 1):
        if p_at_most(n_frame, bad, n, x) >= alpha:
            best = bad
        else:
            break
    return best


def binomial_upper(n: int, alpha: float = float(ALPHA)) -> float:
    """Infinite-population (Clopper-Pearson) zero-failure bound, for contrast only."""
    return 1 - alpha ** (1 / n)


def allocation(n: int) -> list[int]:
    """Equal allocation over samples; remainder spread one each (which samples is randomised)."""
    base, extra = divmod(n, N_SAMPLES)
    return [base + (i < extra) for i in range(N_SAMPLES)]


def srs_upper_se(n: int, sensitivity: float, n_frame: int = N_FRAME, alpha: float = float(ALPHA)) -> int:
    """Exact zero-flag bound for simple random sampling with an imperfect reviewer."""
    best = 0
    for bad in range(n_frame + 1):
        if p_no_flag(n_frame, bad, n, sensitivity) >= alpha:
            best = bad
        else:
            break
    return best


def stratified_worst_se(alloc: list[int], sensitivity: float, alpha: float = float(ALPHA)) -> int:
    """Exact worst-case placement bound (as stratified_worst) with an imperfect reviewer."""
    best = {0: 1.0}
    for n_s in alloc:
        nxt: dict[int, float] = {}
        for d0, p0 in best.items():
            for d in range(PER_SAMPLE + 1):
                p = p0 * p_no_flag(PER_SAMPLE, d, n_s, sensitivity)
                if p >= alpha and p > nxt.get(d0 + d, -1.0):
                    nxt[d0 + d] = p
        best = nxt
    return max(best)


def stratified_worst(alloc: list[int], alpha: Fraction = ALPHA) -> dict:
    """Largest total failure count D over the frame such that SOME placement of D failures
    across samples still yields zero observed failures with probability >= alpha.

    Exact dynamic programme over samples: best[d] = max P(no failure seen) using d failures.
    Samples with n_s = 0 can hold up to 12 failures at no cost (reported separately).
    """
    best = {0: Fraction(1)}
    for n_s in alloc:
        nxt: dict[int, Fraction] = {}
        for d0, p0 in best.items():
            for d in range(PER_SAMPLE + 1):
                p = p0 * p_none(PER_SAMPLE, d, n_s)
                if p >= alpha and p > nxt.get(d0 + d, Fraction(-1)):
                    nxt[d0 + d] = p
        best = nxt
    worst = max(best)
    return dict(max_failures=worst, fraction=worst / N_FRAME, p_unseen=float(best[worst]))


def gate_failing_samples(n_s: int, alpha: Fraction = ALPHA) -> dict:
    """How many samples could each fail the original 10-of-12 gate (worst case: exactly 3 of 12
    failing) while all of them still show zero failures with probability >= alpha."""
    miss = p_none(PER_SAMPLE, GATE_FAIL, n_s)
    if miss == 0:
        return dict(per_sample_miss=0.0, max_undetected_samples=0)
    k = 0
    while k < N_SAMPLES and miss ** (k + 1) >= alpha:
        k += 1
    return dict(per_sample_miss=float(miss), max_undetected_samples=k)


def detection_table(n_s: int) -> dict:
    """P(at least one failure observed in a sample) for d failing landmarks of 12."""
    return {d: float(1 - p_none(PER_SAMPLE, d, n_s)) for d in range(PER_SAMPLE + 1)}


def min_d_detected(n_s: int, alpha: Fraction = ALPHA) -> int | None:
    for d in range(PER_SAMPLE + 1):
        if p_none(PER_SAMPLE, d, n_s) <= alpha:
            return d
    return None


def cohort_bounds(n_frame: int, n: int) -> dict:
    d = srs_upper(n, n_frame)
    return dict(frame=n_frame, n=n, max_failures=d, fraction=d / n_frame)


def summary() -> dict:
    sizes = {}
    for n in SIZES:
        alloc = allocation(n)
        srs = srs_upper(n)
        strat = stratified_worst(alloc)
        min_s = min(alloc)
        sizes[n] = dict(
            per_sample=sorted(set(alloc)),
            srs_zero_fail=dict(max_failures=srs, fraction=srs / N_FRAME),
            srs_one_fail=dict(max_failures=srs_upper(n, x=1), fraction=srs_upper(n, x=1) / N_FRAME),
            binomial_zero_fail=binomial_upper(n),
            stratified_zero_fail_worst=strat,
            gate_failing_samples_min_alloc=gate_failing_samples(min_s),
            min_failing_landmarks_detected_95=min_d_detected(min_s),
            imperfect_reviewer_exact={
                str(se): dict(srs=srs_upper_se(n, se), stratified_worst=stratified_worst_se(alloc, se),
                              miss_one_gate_failing_sample=p_no_flag(PER_SAMPLE, GATE_FAIL, min_s, se))
                for se in SENSITIVITIES},
        )
    return dict(
        schema="s06.audit_bounds.v1",
        alpha=float(ALPHA),
        frame=dict(samples=N_SAMPLES, per_sample=PER_SAMPLE, overlays=N_FRAME,
                   original=dict(samples=24, overlays=288), tma5=dict(samples=6, overlays=72)),
        definition="failure = |H&E click - transcript click| > 5 um, or no usable correspondence",
        sizes=sizes,
        per_sample_detection={n_s: detection_table(n_s) for n_s in (1, 2, 3, 4, 12)},
        cohort_reduced_design=dict(original=cohort_bounds(288, 48), tma5=cohort_bounds(72, 12)),
        sample_level_census=dict(
            note="with >= 1 item per sample every sample is examined; a sample with all 12 "
                 "landmarks failing (global misregistration) is detected with certainty "
                 "if the reviewer is correct",
            samples_examined=N_SAMPLES),
        donor_level=dict(
            donors_in_frame=None,
            note="filled by build.py from the private frame; donor clusters span 1-2 samples"),
    )


def main() -> None:
    OUT.parent.mkdir(exist_ok=True)
    data = summary()
    OUT.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    print(f"{'n':>4} {'SRS D/360':>10} {'SRS %':>6} {'binom %':>7} {'strat D':>7} {'strat %':>7}"
          f" {'gate-fail samples undetected':>28} {'min d det':>9}")
    for n, r in data["sizes"].items():
        print(f"{n:>4} {r['srs_zero_fail']['max_failures']:>10} {100*r['srs_zero_fail']['fraction']:>6.2f}"
              f" {100*r['binomial_zero_fail']:>7.2f} {r['stratified_zero_fail_worst']['max_failures']:>7}"
              f" {100*r['stratified_zero_fail_worst']['fraction']:>7.2f}"
              f" {r['gate_failing_samples_min_alloc']['max_undetected_samples']:>28}"
              f" {str(r['min_failing_landmarks_detected_95']):>9}")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
