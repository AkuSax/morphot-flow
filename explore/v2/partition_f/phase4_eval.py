"""Phase 4 offline scoring, slide-level inference and release freeze.

Every constant comes from phase4_protocol.json, whose design digest is checked on load. The score
primitives are the pinned Phase 3 metrics.py. Nothing here opens Partition F data: callers pass
arrays, and the freeze code rejects sealed count files by name before it reads any byte.
Run it from a release root with ``python -B``, because the freeze rejects stray bytecode.

V2 is a separate registration in phase4_protocol_v2.json. It adds the comparator C and one fixed
sequence across both cohorts (section 8). The V1 design, rules and functions stay in force.
"""

import base64
import fnmatch
import hashlib
import io
import json
import os
import re
import stat
import subprocess
import tempfile
import types
import zipfile
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Digests of the machine protocol with empty winners and of its text (see test_phase4_protocol.py).
DESIGN = "38f7696f0ca7e44a97c8c62c5d20ce5d89a100c648acbf48db2e8182568e8231"
TEXT = "5c5732f8ce6e8b9cf8b2cd4e61926c36324183cb7c85dea8c60e7c5d22734a9f"
RULE_A, RULE_B = "rule_A_winner", "rule_B_winner"
EXTERNAL = ("molf", "stpath")


def _digest(obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def _parse(raw, name):
    """Strict JSON: no duplicate keys and no NaN."""

    def unique(pairs):
        out = dict(pairs)
        if len(out) != len(pairs):
            raise ValueError(f"Duplicate JSON key in {name}")
        return out

    def constant(value):
        raise ValueError(f"Nonfinite JSON value in {name}")

    try:
        return json.loads(raw.decode("utf-8"), object_pairs_hook=unique, parse_constant=constant)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"Invalid JSON in {name}: {error}") from error


def _check_design(protocol):
    winners = protocol.get("winners") if isinstance(protocol, dict) else None
    if not isinstance(winners, dict) or set(winners) != {RULE_A, RULE_B}:
        raise ValueError("Protocol needs exactly the two winner slots")
    if len({v is None for v in winners.values()}) != 1:
        raise ValueError("Bind both winners or neither")
    if _digest(dict(protocol, winners={RULE_A: None, RULE_B: None})) != DESIGN:
        raise ValueError("phase4_protocol.json differs from the locked design")
    return protocol


def load_protocol(path=HERE / "phase4_protocol.json"):
    return _check_design(_parse(Path(path).read_bytes(), "phase4_protocol.json"))


PROTOCOL = load_protocol()

# Digests of the complete V2 machine protocol and of its text.
DESIGN_V2 = "72c9ce574c1f89441b52caeec8d09323deb7e95eb63a6962219936bb85bee2fc"
TEXT_V2 = "9fc03977024a98ac0c20f2aa0123b8064e217a352d564960b610a454053cdb2d"
RULE_C = "composition_comparator"


def _check_design_v2(protocol):
    """Every V2 field is locked, so no field can be bound or changed later."""
    if not isinstance(protocol, dict) or _digest(protocol) != DESIGN_V2:
        raise ValueError("phase4_protocol_v2.json differs from the locked V2 design")
    if protocol["pins"]["v1_design"] != DESIGN or protocol["pins"]["v1"]["PHASE4_PROTOCOL.md"] != TEXT:
        raise ValueError("V2 pins another V1 protocol")
    return protocol


def load_protocol_v2(path=HERE / "phase4_protocol_v2.json"):
    return _check_design_v2(_parse(Path(path).read_bytes(), "phase4_protocol_v2.json"))


class _Absent(dict):
    """V1 work does not need the V2 file. Any V2 lookup without it stops."""

    def __missing__(self, key):
        raise ValueError("phase4_protocol_v2.json is missing")


PROTOCOL_V2 = load_protocol_v2() if (HERE / "phase4_protocol_v2.json").exists() else _Absent()
SCORES = PROTOCOL["scores"]
INFERENCE = PROTOCOL["inference"]
FREEZE = PROTOCOL["freeze"]
ATOL = SCORES["invariance_atol"]
PROGRAM_SETS = (*PROTOCOL["phase3"]["programs"], "near_identical")


def _load_metrics():
    """Execute the pinned bytes directly, so no bytecode is written beside the live run."""
    folder = HERE / "phase3_shootout"
    if not folder.is_dir():
        folder = HERE.parent / "phase3_shootout"
    path = folder / "metrics.py"
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PROTOCOL["phase3_static_sha256"]["metrics.py"]:
        raise ValueError("metrics.py differs from the pinned Phase 3 source")
    module = types.ModuleType("phase4_pinned_metrics")
    module.__file__ = str(path)
    exec(compile(raw, str(path), "exec"), module.__dict__)
    return module


metrics = _load_metrics()


# ---------------------------------------------------------------- 1. section scores


def _indices(values, size):
    """Require distinct true integers in range. Booleans and floats would index silently."""
    values = list(values)
    if (
        not all(isinstance(i, (int, np.integer)) and not isinstance(i, bool) for i in values)
        or not all(0 <= i < size for i in values)
        or len(set(values)) != len(values)
    ):
        raise ValueError("Indices must be distinct integers in range")
    return [int(i) for i in values]


def remap_programs(kept):
    """Map the nine programs and three pairs onto cohort columns.

    kept holds the original Phase 3 panel index of each cohort column, in column order.
    """
    p3 = PROTOCOL["phase3"]
    kept = _indices(kept, p3["panel_size"])
    if len(kept) < PROTOCOL["panel"]["min_genes"] or kept != sorted(kept):
        raise ValueError("Cohort panel must be an ordered subset of the Phase 3 panel")
    column = {gene: i for i, gene in enumerate(kept)}
    try:
        out = {name: [column[g] for g in genes] for name, genes in p3["programs"].items()}
        out["near_identical"] = [[column[g] for g in p] for p in p3["pairs"]]
    except KeyError as error:
        raise ValueError(f"Cohort panel lacks required gene index {error}") from error
    return out


def _check_programs(programs, panel_indices, genes):
    """Require the exact frozen map for this cohort panel."""
    frozen = remap_programs(panel_indices)
    if len(panel_indices) != genes:
        raise ValueError("Panel indices do not match the count columns")
    if not isinstance(programs, dict) or set(programs) != set(PROGRAM_SETS):
        raise ValueError("Need the nine programs and near_identical")
    groups = {k: _indices(programs[k], genes) for k in PROGRAM_SETS[:-1]}
    pairs = [_indices(p, genes) for p in programs["near_identical"]]
    if dict(groups, near_identical=pairs) != frozen:
        raise ValueError("Programs differ from the frozen protocol map")
    return groups, pairs


def _section_inputs(C, p_ref, *arms):
    """Validate one section and keep the rows with panel molecules."""
    C, p_ref = np.asarray(C, float), np.asarray(p_ref, float)
    if C.ndim != 2 or C.shape[1] < PROTOCOL["panel"]["min_genes"]:
        raise ValueError("Counts must be units by genes with at least two genes")
    if not np.isfinite(C).all() or (C < 0).any() or (C != np.floor(C)).any():
        raise ValueError("Counts must be finite nonnegative integers")
    if (
        p_ref.shape != C.shape[1:]
        or not np.isfinite(p_ref).all()
        or (p_ref <= 0).any()
        or not np.isclose(p_ref.sum(), 1)
    ):
        raise ValueError("Reference must be positive and sum to one")
    keep = C.sum(1) > 0
    if keep.sum() < SCORES["min_units_per_section"]:
        raise ValueError("Too few units with a positive panel total")
    rates = []
    for R, T in arms:
        R = np.asarray(R, float)
        if R.shape != C.shape or not np.isfinite(R).all() or (R <= 0).any():
            raise ValueError("Rates must be finite, positive and match the counts")
        if not np.isfinite(T) or T < 0:
            raise ValueError("Invalid calibration exponent")
        rates.append(R[keep])
    return C[keep], p_ref, keep, rates


def _composition(R, T):
    q = metrics.fractions(metrics.temper(R, T))
    # metrics.gain would silently floor an underflowed zero.
    if not np.isfinite(q).all() or (q <= 0).any():
        raise ValueError("Tempered composition underflowed or overflowed")
    return q


def _panel_maps(C, q):
    return np.log1p(1e4 * q), np.log1p(1e4 * metrics.fractions(C))


def _composition_scores(C, R, T, p_ref):
    q = _composition(R, T)
    return float(metrics.gain(C, q, p_ref)[0]), float(metrics.pearson(*_panel_maps(C, q)))


def _raw_r(C, R):
    return float(metrics.pearson(np.log1p(R), np.log1p(C)))


def _assert_invariant(original, exchanged):
    for name, a, b in zip(("G_s", "panel_r"), original, exchanged):
        if not abs(b - a) <= ATOL:
            raise ValueError(f"{name} changed by {b - a:.3g} under a change of unit totals")


def offdiag_pearson(x, y):
    """Mean Pearson r over all ordered unequal gene pairs."""
    u, v = metrics.standard(x), metrics.standard(y)
    genes = u.shape[1]
    return float((u.sum(1) @ v.sum(1) - (u * v).sum()) / (genes * (genes - 1)))


def score_section(
    C, R, p_ref, T, programs, *, panel_indices, separable=False, invariance_check=True
):
    """Score one arm and seed on one section.

    panel_indices holds the original Phase 3 index of each column. programs must equal
    remap_programs(panel_indices). H2 always uses panel r at T = 1.
    invariance_check rescales every unit total to one and requires G_s and panel_r to stay
    within the protocol tolerance. separable also requires abs(G_s) within that tolerance.
    """
    C, p_ref, keep, (R,) = _section_inputs(C, p_ref, (R, T))
    groups, pairs = _check_programs(programs, panel_indices, C.shape[1])
    q = _composition(R, T)
    x, y = _panel_maps(C, q)
    g, panel = float(metrics.gain(C, q, p_ref)[0]), float(metrics.pearson(x, y))
    if invariance_check:
        _assert_invariant((g, panel), _composition_scores(C, metrics.fractions(R), T, p_ref))
    if separable and not abs(g - SCORES["separable_G_s"]) <= ATOL:
        raise ValueError(f"Separable G_s is {g:.3g}, not zero")
    raw = _raw_r(C, R)
    wrong = offdiag_pearson(np.log1p(R), np.log1p(C))
    panel_1 = float(metrics.pearson(*_panel_maps(C, _composition(R, 1.0))))
    errors = {
        name: float(sum(abs(s["pred"][k] - s["obs"][k]) for k in ("cov", "contrast")))
        for name, s in metrics.covariance(x, y, groups, pairs).items()
    }
    out = dict(
        T=float(T),
        n_units=int(keep.sum()),
        zero_total_units=int((~keep).sum()),
        G_s=g,
        G_T1=float(metrics.gain(C, R, p_ref)[0]),
        panel_r=panel,
        panel_r_T1=panel_1,
        raw_r=raw,
        offdiag_raw_r=wrong,
        H1=wrong - 0.5 * raw,
        wrong_minus_correct=wrong - raw,
        H2=raw - panel_1,
        program_errors=errors,
    )
    if not np.isfinite([*(v for k, v in out.items() if k != "program_errors"), *errors.values()]).all():
        raise ValueError("Nonfinite section score")
    return out


def _array_hash(x):
    x = np.ascontiguousarray(x, dtype="<f8")
    return hashlib.sha256(repr(x.shape).encode() + x.tobytes()).hexdigest()


def section_record(
    *, section, donor, slide, seed, arm, analysis, unit_keys, barcodes, panel, panel_indices,
    C, R, p_ref, T, programs,
):
    """Score one arm and attach the digests that evaluate_cohort uses to check pairing.

    unit_keys, barcodes, C and R cover all image-eligible units in the same row order.
    """
    C, R = np.asarray(C, float), np.asarray(R, float)
    unit_keys, barcodes, panel = list(unit_keys), list(barcodes), list(panel)
    if len(set(unit_keys)) != len(unit_keys) or not len(unit_keys) == len(barcodes) == len(C):
        raise ValueError("Need one unique key and one barcode entry per unit")
    if len(set(panel)) != len(panel) or len(panel) != C.shape[1]:
        raise ValueError("Need one unique symbol per count column")
    scores = score_section(
        C, R, p_ref, T, programs, panel_indices=panel_indices, separable=arm == "separable"
    )
    return dict(
        section=section,
        donor=donor,
        slide=slide,
        seed=seed,
        arm=arm,
        analysis=analysis,
        T=scores["T"],
        n_units=scores["n_units"],
        unit_keys_sha256=_digest(unit_keys),
        barcodes_sha256=_digest(barcodes),
        totals_sha256=_array_hash(C.sum(1)),
        panel_sha256=_digest(panel),
        prediction_sha256=_array_hash(R),
        scores=scores,
    )


# ---------------------------------------------------------------- 2. yield swap


def _exchange(Q, M):
    return Q * M


def yield_swap_pair(C, R_a, T_a, R_b, T_b, p_ref):
    """Exchange the predicted unit totals of two arms and compare their raw ranking."""
    C, p_ref, _, (R_a, R_b) = _section_inputs(C, p_ref, (R_a, T_a), (R_b, T_b))
    M_a, M_b = R_a.sum(1, keepdims=True), R_b.sum(1, keepdims=True)
    a_with_b = _exchange(R_a / M_a, M_b)
    b_with_a = _exchange(R_b / M_b, M_a)
    for own, swapped, T in ((R_a, a_with_b, T_a), (R_b, b_with_a, T_b)):
        _assert_invariant(
            _composition_scores(C, own, T, p_ref), _composition_scores(C, swapped, T, p_ref)
        )
    own = _raw_r(C, R_a) - _raw_r(C, R_b)
    swapped = _raw_r(C, a_with_b) - _raw_r(C, b_with_a)
    return dict(own_raw_diff=own, swapped_raw_diff=swapped, rank_flip=bool(own * swapped < 0))


# ---------------------------------------------------------------- 3. slide-level inference


def _donor_means(rows):
    """Average seeds within section, then sections within donor."""
    sections, homes, slides = {}, {}, {}
    for slide, donor, section, seed, value in rows:
        value = np.asarray(value, float)
        if not np.isfinite(value).all():
            raise ValueError("Nonfinite paired difference")
        if homes.setdefault(section, donor) != donor or slides.setdefault(donor, slide) != slide:
            raise ValueError("Each section needs one donor and each donor one slide")
        if seed in sections.setdefault(section, {}):
            raise ValueError(f"Duplicate seed {seed} for section {section}")
        sections[section][seed] = value
    if not sections:
        raise ValueError("No paired differences")
    if len({frozenset(v) for v in sections.values()}) != 1:
        raise ValueError("Sections have different seeds")
    donors = {}
    for section in sorted(sections):
        values = [sections[section][s] for s in sorted(sections[section])]
        donors.setdefault(homes[section], []).append(np.mean(values, axis=0))
    return {d: np.mean(donors[d], axis=0) for d in sorted(donors)}, slides


def aggregate_slides(rows):
    """Equal weights: seeds, sections, donors. Returns {slide: mean} sorted by slide ID.

    Each row is (slide, donor, section, seed, paired difference). A difference can be a vector.
    """
    donors, slides = _donor_means(rows)
    out = {}
    for donor, value in donors.items():
        out.setdefault(slides[donor], []).append(value)
    return {s: np.mean(out[s], axis=0) for s in sorted(out)}


def equal_donor_sensitivity(rows):
    """Cohort mean with equal donor weights, ignoring slides."""
    return np.mean(list(_donor_means(rows)[0].values()), axis=0)


def leave_one_slide_out(slide_values):
    """Mean of the remaining slides after removing each slide."""
    if len(slide_values) < 2:
        raise ValueError("Need at least two slides")
    return {
        s: np.mean([slide_values[k] for k in sorted(slide_values) if k != s], axis=0)
        for s in sorted(slide_values)
    }


def _signed_sums(values):
    z = np.zeros(1)
    for v in values:
        z = np.concatenate([z + v, z - v])
    return z


def exact_sign_flip(slide_deltas, rel_slack=INFERENCE["relative_slack"]):
    """Exact two-sided slide sign-flip p value with inclusive ties."""
    d = np.asarray(slide_deltas, float)
    if d.ndim != 1 or not 0 < len(d) <= 40 or not np.isfinite(d).all():
        raise ValueError("Need 1 to 40 finite slide differences")
    if not 0 <= rel_slack < 1:
        raise ValueError("Invalid relative slack")
    cutoff = abs(d.sum()) - rel_slack * np.abs(d).sum()
    if not np.isfinite(cutoff):
        raise ValueError("Slide differences overflow")
    if cutoff <= 0:
        return 1.0
    if len(d) <= 24:
        count = np.count_nonzero(np.abs(_signed_sums(d)) >= cutoff)
    else:
        # Meet in the middle. The cutoff is positive, so the tails are disjoint.
        a, b = map(_signed_sums, np.array_split(d, 2))
        b.sort()
        count = (len(b) - np.searchsorted(b, cutoff - a, "left")).sum()
        count += np.searchsorted(b, -cutoff - a, "right").sum()
    return float(int(count) / 2 ** len(d))


def slide_bootstrap(
    slide_ids,
    matrix_by_slide,
    draws=INFERENCE["bootstrap"]["draws"],
    seed=INFERENCE["bootstrap"]["seed"],
):
    """95% percentile limits of slide means, shape (2,) or (2, contrasts).

    Rows of matrix_by_slide follow slide_ids. All contrasts share the same slide draws.
    """
    ids, x = list(slide_ids), np.asarray(matrix_by_slide, float)
    if not ids or len(set(ids)) != len(ids) or x.ndim not in (1, 2) or len(x) != len(ids):
        raise ValueError("Need one row per unique slide")
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite slide value")
    n = len(ids)
    x = x[sorted(range(n), key=ids.__getitem__)]
    index = np.random.Generator(np.random.PCG64(seed)).integers(0, n, size=(draws, n))

    def limits(column):
        # One column at a time, so a limit never depends on the other contrasts.
        return np.quantile(
            column[index].mean(1), INFERENCE["bootstrap"]["quantiles"], method="linear"
        )

    return limits(x) if x.ndim == 1 else np.stack([limits(c) for c in x.T], axis=1)


# ---------------------------------------------------------------- 4. cohort evaluation


def holm_bonferroni(p_values):
    """Holm adjusted p values. Ties keep the input order."""
    p = {k: float(v) for k, v in p_values.items()}
    if not all(0 <= v <= 1 for v in p.values()):
        raise ValueError("Invalid p value")
    running, out = 0.0, {}
    for rank, name in enumerate(sorted(p, key=p.get), 1):
        running = max(running, (len(p) + 1 - rank) * p[name])
        out[name] = min(1.0, running)
    return {k: out[k] for k in p}


def cohort_support(cohort, analysis="primary"):
    """Return the locked {section: (donor, slide)} roster of an analysis."""
    spec = PROTOCOL["cohorts"][cohort]
    arms = dict(spec["sensitivity"], primary=spec["primary"])
    if spec.get("repeat_dense_without_GSM8283912"):
        arms["dense_without_GSM8283912"] = dict(
            arms["without_GSM8283912"], tf_min=arms["dense"]["tf_min"]
        )
    if analysis not in arms:
        raise ValueError(f"Unknown analysis {analysis} for {cohort}")
    arm = arms[analysis]
    name = "eligibility_amendment_v2.json"
    raw = (HERE / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PROTOCOL["source_sha256"][name]:
        raise ValueError("The eligibility register differs from the locked version")
    roster = {}
    for section, row in _parse(raw, name)["cohorts"][cohort]["sections"].items():
        if row["status"] == "excluded" or section in arm["exclude"]:
            continue
        if row["status"] == "sensitivity_only" and analysis != "all_16":
            continue
        roster[section] = row["donor"], row["slide"]
    donors, slides = map(set, zip(*roster.values()))
    if (len(roster), len(donors), sorted(slides)) != (arm["sections"], arm["donors"], arm["slides"]):
        raise ValueError("The register and the protocol disagree")
    return roster


def _collect(records, roster, slots, slot_key):
    """Index records by (slot, section, seed). Any gap, extra or relabelled record stops here."""
    table = {}
    for r in records:
        key = slot_key(r), r["section"], r["seed"]
        if key in table:
            raise ValueError(f"Duplicate record {key}")
        if roster.get(r["section"]) != (r["donor"], r["slide"]):
            raise ValueError(f"Record {key} does not match the locked register")
        table[key] = r
    seeds = PROTOCOL["phase3"]["seeds"]
    expected = {(a, s, k) for a in slots for s in roster for k in seeds}
    missing, extra = expected - set(table), set(table) - expected
    if missing or extra:
        raise ValueError(
            f"Incomplete support: {len(missing)} missing, {len(extra)} unexpected records, "
            f"for example {sorted(missing or extra, key=str)[0]}"
        )
    return table


SCALARS = ("G_s", "G_T1", "panel_r", "panel_r_T1", "raw_r", "offdiag_raw_r")
DIGESTS = ("unit_keys_sha256", "barcodes_sha256", "totals_sha256", "panel_sha256")
HEX = re.compile(r"[0-9a-f]{64}")


def _is_digest(x):
    return isinstance(x, str) and HEX.fullmatch(x) is not None


def _check_alignment(table, analysis):
    """Every arm and seed of a section must score the same units, and all sections one panel."""
    first = {}
    for key, r in table.items():
        s, n = r["scores"], r.get("n_units")
        if type(n) is not int or n < SCORES["min_units_per_section"] or n != s.get("n_units"):
            raise ValueError(f"Record {key} has an invalid n_units")
        if not all(_is_digest(r.get(k)) for k in (*DIGESTS, "prediction_sha256")):
            raise ValueError(f"Record {key} lacks a digest")
        if r.get("analysis") != analysis or "T" not in r or r["T"] != s["T"]:
            raise ValueError(f"Record {key} has a different analysis or T")
        units = [n, *(r[k] for k in DIGESTS)]
        if first.setdefault(key[1], units) != units:
            raise ValueError(f"Record {key} is not aligned with its section")
    if len({u[-1] for u in first.values()}) != 1:
        raise ValueError("Sections use different panels")


def _vector(record):
    s = record["scores"]
    if set(s["program_errors"]) != set(PROGRAM_SETS):
        raise ValueError("A record lacks a program error")
    values = {k: float(s[k]) for k in SCALARS}
    values.update({f"error:{k}": float(s["program_errors"][k]) for k in PROGRAM_SETS})
    if not np.isfinite(list(values.values())).all():
        raise ValueError("Nonfinite score")
    return values


def _bound_winners(winners):
    bound = PROTOCOL["winners"]
    winners = dict(bound if winners is None else winners)
    if set(winners) != {RULE_A, RULE_B} or not all(
        isinstance(v, str) and v for v in winners.values()
    ):
        raise ValueError("Both winner IDs must be bound")
    if any(bound[k] is not None and bound[k] != winners[k] for k in bound):
        raise ValueError("Winner IDs differ from the protocol binding")
    return winners


def _paired(arms):
    """All paired contrasts for one section and seed."""
    a, b, sep = arms[RULE_A], arms[RULE_B], arms["separable"]
    out = {f"B_minus_A:{k}": b[k] - a[k] for k in b if k != "offdiag_raw_r"}
    out["raw_A_minus_B"] = a["raw_r"] - b["raw_r"]
    out["raw_separable_minus_B"] = sep["raw_r"] - b["raw_r"]
    for k in ("G_s", "panel_r"):
        out[f"B_minus_separable:{k}"] = b[k] - sep[k]
    for name in EXTERNAL:
        s = arms[name]
        out[f"{name}_H1"] = s["offdiag_raw_r"] - 0.5 * s["raw_r"]
        out[f"{name}_wrong_minus_correct"] = s["offdiag_raw_r"] - s["raw_r"]
        out[f"{name}_H2"] = s["raw_r"] - s["panel_r_T1"]
    return out


def evaluate_cohort(cohort, records, winners=None, analysis="primary", assumptions_met=True):
    """Run the locked per-cohort hierarchy on records from section_record.

    All seven arms need every rostered section and every seed. Repeat a deterministic arm's
    record for each seed. Sensitivity analyses return descriptive results only. Set
    assumptions_met=False if slides are not independent or their differences not symmetric
    under the null: the result is then descriptive and carries no p values.
    """
    if not isinstance(assumptions_met, bool):
        raise ValueError("assumptions_met must be a bool")
    primary = analysis == "primary" and assumptions_met
    winners = _bound_winners(winners)
    roster = cohort_support(cohort, analysis)
    arms, seeds = PROTOCOL["comparators"], PROTOCOL["phase3"]["seeds"]
    table = _collect(records, roster, arms, lambda r: r["arm"])
    scores = {k: _vector(r) for k, r in table.items()}
    _check_alignment(table, analysis)

    for arm in arms:
        ts = {float(r["scores"]["T"]) for (a, _, _), r in table.items() if a == arm}
        allowed = PROTOCOL["phase3"]["grid"] if arm in winners else [1.0]
        if len(ts) != 1 or not ts <= set(allowed):
            raise ValueError(f"Arm {arm} needs one frozen T from {allowed}")
    if any(abs(v["G_s"]) > ATOL for (a, _, _), v in scores.items() if a == "separable"):
        raise ValueError("Separable G_s is not zero")
    same = winners[RULE_A] == winners[RULE_B]
    if same and any(
        table[RULE_A, s, k][f] != table[RULE_B, s, k][f]
        for s in roster for k in seeds for f in ("T", "prediction_sha256", "scores")
    ):
        raise ValueError("Identical winners must reuse one prediction")

    names, rows = None, []
    for section, (donor, slide) in roster.items():
        for seed in seeds:
            here = {a: scores[a, section, seed] for a in arms}
            values = _paired(here)
            values.update({f"{a}|{k}": v for a in arms for k, v in here[a].items()})
            names = names or list(values)
            rows.append((slide, donor, section, seed, [values[k] for k in names]))
    by_slide = aggregate_slides(rows)
    slides = list(by_slide)
    matrix = np.stack([by_slide[s] for s in slides])
    limits = slide_bootstrap(slides, matrix)
    by_donor, without = equal_donor_sensitivity(rows), leave_one_slide_out(by_slide)
    family = INFERENCE["secondary"]["family"]
    tested = {"B_minus_A:G_s", "B_minus_A:panel_r", *family}
    contrasts, arm_means = {}, {a: {} for a in arms}
    for j, name in enumerate(names):
        if "|" in name:
            arm, metric = name.split("|")
            arm_means[arm][metric] = float(matrix[:, j].mean())
            continue
        contrasts[name] = dict(
            estimate=float(matrix[:, j].mean()),
            p=exact_sign_flip(matrix[:, j]) if assumptions_met and name in tested else None,
            ci95=limits[:, j].tolist(),
            slides={s: float(by_slide[s][j]) for s in slides},
            equal_donor=float(by_donor[j]),
            leave_one_slide_out={s: float(without[s][j]) for s in slides},
        )

    # H-F1: a fixed sequence of two singleton families, then the observed program guard.
    alpha, rule = INFERENCE["alpha"], PROTOCOL["hypotheses"]["H-F1"]
    stages, reached, running = [], primary, 0.0
    for endpoint in rule["order"]:
        c = contrasts[f"B_minus_A:{endpoint}"]
        if reached:
            running = max(running, c["p"])
        passed = bool(reached and c["estimate"] > 0 and running <= alpha)
        stages.append(dict(
            endpoint=endpoint,
            estimate=c["estimate"],
            p=c["p"],
            adj_p=running if reached else None,
            confirmatory=reached,
            passed=passed,
        ))
        reached = passed
    errors = {k: contrasts[f"B_minus_A:error:{k}"]["estimate"] for k in PROGRAM_SETS}
    vetoes = [k for k, v in errors.items() if not v <= rule["max_error_increase"]]
    gains = {s["endpoint"]: s["estimate"] for s in stages}
    success = bool(all(s["passed"] for s in stages) and not vetoes and not same)
    h_f1 = dict(
        stages=stages,
        program_error_B_minus_A=errors,
        program_guard_passed=not vetoes,
        program_vetoes=vetoes,
        practical={k: gains[k] >= v for k, v in rule["practical_gains"].items()},
        H_F1_success=success if primary else None,
    )

    composition_gain = all(v > 0 for v in gains.values())
    h_f2 = {
        name: dict(
            estimate=contrasts[name]["estimate"],
            reversal=bool(contrasts[name]["estimate"] > 0 and composition_gain and not same),
            between_selected_winners=name == "raw_A_minus_B",
            B_minus_A=gains,
            B_minus_separable={
                k: contrasts[f"B_minus_separable:{k}"]["estimate"] for k in ("G_s", "panel_r")
            },
            H_F1_success=h_f1["H_F1_success"],
        )
        for name in ("raw_A_minus_B", "raw_separable_minus_B")
    }

    h_f3 = {}
    for name in EXTERNAL:
        correct, wrong = arm_means[name]["raw_r"], arm_means[name]["offdiag_raw_r"]
        report = correct > PROTOCOL["hypotheses"]["H-F3"]["retention_min_raw_exclusive"]
        h_f3[name] = dict(
            mean_correct=correct,
            mean_wrong=wrong,
            H1=contrasts[f"{name}_H1"]["estimate"],
            wrong_minus_correct=contrasts[f"{name}_wrong_minus_correct"]["estimate"],
            H2=contrasts[f"{name}_H2"]["estimate"],
            retention_percent=100 * wrong / correct if report else None,
        )

    # Holm covers the primary set only.
    adjusted = holm_bonferroni({k: contrasts[k]["p"] for k in family}) if primary else {}
    secondary = {
        k: dict(
            estimate=contrasts[k]["estimate"],
            p=contrasts[k]["p"],
            adj_p=adjusted.get(k),
            confirmatory=False,
        )
        for k in family
    }
    return dict(
        cohort=cohort,
        provenance=PROTOCOL["cohorts"][cohort]["provenance"],
        analysis=analysis,
        assumptions_met=assumptions_met,
        descriptive_only=not primary,
        winners=winners,
        same_winner=same,
        sections=len(roster),
        slides=slides,
        p_floor=2 / 2 ** len(slides) if assumptions_met else None,
        H_F1=h_f1,
        H_F1_success=h_f1["H_F1_success"],
        H_F2=h_f2,
        H_F3=h_f3,
        secondary=secondary,
        contrasts=contrasts,
        arm_means=arm_means,
    )


def evaluate_swaps(cohort, records, analysis="primary", swap_pairs=None):
    """Aggregate yield swaps with the slide nesting. Descriptive only.

    Each record is {section, donor, slide, seed, pair, swap} with swap from yield_swap_pair,
    for each of the six locked arm pairs in protocol order. swap_pairs defaults to the V1 pairs.
    """
    roster = cohort_support(cohort, analysis)
    pairs = [tuple(p) for p in swap_pairs or PROTOCOL["hypotheses"]["H-F3"]["swap_pairs"]]
    table = _collect(records, roster, pairs, lambda r: tuple(r["pair"]))
    out = {}
    for pair in pairs:
        rows = [
            (r["slide"], r["donor"], s, k, [r["swap"]["own_raw_diff"], r["swap"]["swapped_raw_diff"]])
            for (p, s, k), r in table.items()
            if p == pair
        ]
        own, swapped = np.mean(list(aggregate_slides(rows).values()), axis=0).tolist()
        out["__vs__".join(pair)] = dict(
            own_raw_diff=own, swapped_raw_diff=swapped, rank_flip=own * swapped < 0
        )
    return dict(
        cohort=cohort,
        provenance=PROTOCOL["cohorts"][cohort]["provenance"],
        analysis=analysis,
        descriptive_only=True,
        pairs=out,
    )


def compare_f2_repeat(primary, repeat, dense, dense_repeat):
    """Compare each F2 analysis with its repeat without GSM8283912, at both tissue thresholds.

    Takes four evaluate_cohort results. difference is repeat minus primary. sign_change
    also counts a move to or from exactly zero.
    """
    names = ("primary", "without_GSM8283912", "dense", "dense_without_GSM8283912")
    results = (primary, repeat, dense, dense_repeat)
    if [(r["cohort"], r["analysis"]) for r in results] != [("F2", n) for n in names]:
        raise ValueError(f"Need the F2 results {names} in order")
    if any(r["winners"] != primary["winners"] for r in results):
        raise ValueError("The analyses use different winners")
    spec, out = PROTOCOL["cohorts"]["F2"], {}
    for tf, a, b in (
        (spec["primary"]["tf_min"], primary, repeat),
        (spec["sensitivity"]["dense"]["tf_min"], dense, dense_repeat),
    ):
        rows = {}
        for name, x in a["contrasts"].items():
            y = b["contrasts"][name]
            rows[name] = dict(
                primary=x["estimate"],
                repeat=y["estimate"],
                difference=y["estimate"] - x["estimate"],
                primary_p=x["p"],
                repeat_p=y["p"],
                sign_change=bool(np.sign(x["estimate"]) != np.sign(y["estimate"])),
            )
        out[f"{tf:.2f}"] = rows
    return dict(
        cohort="F2",
        provenance=spec["provenance"],
        excluded_section="GSM8283912",
        descriptive_only=True,
        thresholds=out,
    )


# ---------------------------------------------------------------- 5. release freeze


SIGNATURE = "FREEZE.sig.json"
AUTHORIZATION = "release_authorization.json"
CONTROL = (FREEZE["file"], SIGNATURE, AUTHORIZATION)
# Matched against the lowercase relative path, so a blocked folder name also counts.
SEALED = (
    "*.h5*", "*.hdf5*", "*.mtx*", "*.loom*", "*barcodes*", "*features*", "*counts*", "*matrix*",
    "*expression*", "*gse250346*",
)
# Names approved for freezing: records, code, tables, images and model weights.
ALLOWED = re.compile(
    r".*(\.(json|md|py|sh|ps1|lock|txt|toml|yaml|yml|npz|pt|pth|safetensors)"
    r"|\.(json|csv|parquet|png|jpg|jpeg|tif|tiff)(\.gz)?"
    r"|(^|/|_)pytorch_model\.bin)"
)
EVIDENCE = ("offline_tests", "synthetic_tests", "hest_replay_tests", "restart_checks")
# Files that only a V2 release holds. phase4_protocol_v2.json is not one: phase4_eval.py loads it.
V2_ONLY = {"MANIFEST_V2.json", "inputs_v2.json", "source_correction.json", "hest_oof_v2.json",
           "hest_fits_v2.json"}
COMPONENTS = 12  # Independent comparison components, PHASE4_PROTOCOL.md section 5.


class FreezeError(ValueError):
    """The release root is not a valid frozen release."""


def _require(ok, message):
    if not ok:
        raise FreezeError(message)


def _check_path(path):
    """Accept one plain relative spelling per approved file and never a sealed count file."""
    _require(isinstance(path, str) and path, "Empty or non-text path")
    parts = path.split("/")
    # Windows drops trailing dots and spaces, and a colon names a drive or stream.
    _require(
        path.isprintable()
        and not re.search(r'[\\:*?"<>|]', path)
        and all(p and p == p.strip() and not p.endswith(".") for p in parts),
        f"Path is not a plain forward-slash relative path: {path!r}",
    )
    low = path.lower()
    _require(not any(fnmatch.fnmatchcase(low, s) for s in SEALED), f"Sealed data file: {path}")
    _require(path in CONTROL or ALLOWED.fullmatch(low), f"File type is not allowed: {path}")
    return path


def _is_link(info):
    # 0x400 marks a Windows reparse point, which includes junctions.
    return stat.S_ISLNK(info.st_mode) or bool(getattr(info, "st_file_attributes", 0) & 0x400)


def _release_root(root):
    """Return the absolute root without resolving links. Reject a link anywhere above it."""
    root = Path(root)
    _require(".." not in root.parts, "Release root must not contain ..")
    root = Path(os.path.abspath(root))
    for folder in (root, *root.parents):
        try:
            info = os.lstat(folder)
        except OSError as error:
            raise FreezeError(f"No release root at {root}") from error
        _require(not _is_link(info), f"Link in the release root path: {folder}")
    _require(root.is_dir(), f"No release root at {root}")
    return root


def _check_file(info, path):
    _require(stat.S_ISREG(info.st_mode), f"Not a regular file: {path}")
    _require(info.st_nlink == 1, f"Hard link in release root: {path}")


def _scan(root):
    """Check every name and link below root without opening any file."""
    found = set()

    def visit(folder, prefix):
        for name in sorted(os.listdir(folder)):
            path, full = prefix + name, os.path.join(folder, name)
            info = os.lstat(full)
            _require(not _is_link(info), f"Link in release root: {path}")
            if stat.S_ISDIR(info.st_mode):
                visit(full, path + "/")
            else:
                _check_path(path)
                _check_file(info, path)
                found.add(path)

    visit(root, "")
    return found


def _blocks(root, path):
    """Yield the bytes of one scanned file, after checking that it is still the same plain file."""
    full = root / _check_path(path)
    before = os.lstat(full)
    _require(not _is_link(before), f"Link in release root: {path}")
    _check_file(before, path)
    with open(full, "rb") as f:
        info = os.fstat(f.fileno())
        _check_file(info, path)
        _require(os.path.samestat(before, info), f"{path} was replaced during the check")
        yield from iter(lambda: f.read(1 << 20), b"")


def _read(root, path):
    return b"".join(_blocks(root, path))


def _file_hash(root, path):
    h = hashlib.sha256()
    for block in _blocks(root, path):
        h.update(block)
    return h.hexdigest()


def _object(raw, name):
    obj = _parse(raw, name)
    _require(isinstance(obj, dict), f"{name} is not a JSON object")
    return obj


def _members(obj, name):
    """Read an inventory's "members": [{"path", "sha256", optional "shared": true}, ...]."""
    members = obj.get("members")
    _require(isinstance(members, list) and members, f"Inventory {name} lists no members")
    out = {}
    for item in members:
        _require(
            isinstance(item, dict) and {"path", "sha256"} <= set(item) <= {"path", "sha256", "shared"},
            f"Bad member in {name}",
        )
        path, sha, shared = _check_path(item["path"]), item["sha256"], item.get("shared", False)
        _require(_is_digest(sha), f"Bad digest for {path} in {name}")
        _require(isinstance(shared, bool), f"Bad shared flag for {path} in {name}")
        _require(path not in CONTROL, f"{name} lists {path}")
        _require(path not in out, f"Duplicate member {path} in {name}")
        out[path] = sha, shared
    return out


def _count(x):
    return type(x) is int and x >= 0


def _release_version(paths):
    """A release with any V2-only file is a V2 release and then needs all of them."""
    return 2 if set(paths) & V2_ONLY else 1


def _freeze_lists(version):
    return PROTOCOL_V2["freeze"] if version == 2 else FREEZE


def _check_contents(root, hashes, inventories):
    """Check pinned sources, winner binding, preflight evidence and inventory metadata."""
    version = _release_version(hashes)
    comparators = PROTOCOL_V2["comparators"] if version == 2 else PROTOCOL["comparators"]

    def read(name):
        raw = _read(root, name)
        _require(hashlib.sha256(raw).hexdigest() == hashes[name], f"{name} changed while reading")
        return _object(raw, name)

    protocol = _check_design(read("phase4_protocol.json"))
    pins = {"PHASE4_PROTOCOL.md": TEXT, **protocol["source_sha256"]}
    pins.update({f"phase3_shootout/{k}": v for k, v in protocol["phase3_static_sha256"].items()})
    for path, sha in pins.items():
        _require(hashes[path] == sha, f"{path} differs from its protocol pin")
    p3 = protocol["phase3"]
    manifest = read("phase3_shootout/MANIFEST_V1.json")

    selection, winners = read("selection.json"), protocol["winners"]
    for slot, key in protocol["selection_keys"].items():
        winner = winners[slot]
        _require(
            isinstance(winner, str)
            and winner == selection.get(key)
            and manifest["arms"].get(winner) == "candidate",
            f"{slot} is not bound to the {key} candidate in selection.json",
        )
    recipes, calibrations = set(winners.values()), ["hest_oof.json"]
    if version == 2:
        _check_v2_sources(read, hashes, winners, selection, manifest)
        recipes, calibrations = set(WINNERS_V2.values()), ["hest_oof.json", "hest_oof_v2.json"]

    flight = read("preflight.json")
    for name in EVIDENCE:
        e = flight.get(name)
        _require(
            isinstance(e, dict)
            and all(_count(e.get(k)) for k in ("passed", "failed", "skipped"))
            and e["passed"] > 0
            and e["failed"] == e["skipped"] == 0,
            f"preflight.json lacks passing {name} with zero skips",
        )
    _require(flight.get("zero_rna_count_access") is True, "preflight.json does not record zero RNA access")
    for key in ("code_sha256", "manifest_sha256"):
        _require(flight.get(key) == p3[key], f"preflight.json has a different {key}")

    name = "phase3_checkpoints.json"
    folds = len(manifest["arms"]) * manifest["folds"]
    expected = dict(
        n_checkpoints=folds,
        n_paired_records=len(manifest["arms"]) * len(manifest["rows"]) * len(manifest["seeds"]),
        n_independent_components=COMPONENTS,
    )
    for key, value in expected.items():
        found = inventories[name].get(key)
        _require(_count(found) and found == value, f"{name} needs {key} = {value}")
    _require(len(inventories[name]["members"]) >= folds, f"{name} lists fewer than {folds} members")

    for name in calibrations:
        fits = inventories[name].get("winners")
        _require(
            isinstance(fits, dict) and set(fits) == recipes,
            f"{name} needs T and a curve for exactly the bound winners",
        )
        for arm, fit in fits.items():
            curve = fit.get("curve") if isinstance(fit, dict) else None
            _require(
                isinstance(curve, list)
                and len(curve) == len(p3["grid"])
                and all(type(v) in (int, float) and np.isfinite(v) for v in curve),
                f"{name} has an invalid curve for {arm}",
            )
            t = fit.get("T")
            _require(
                type(t) in (int, float) and t == metrics.pick_temperature(curve, p3["grid"]),
                f"{name} has a T for {arm} that its curve does not select",
            )

    column = {gene: i for i, gene in enumerate(manifest["panel"])}
    for cohort in protocol["cohort_order"]:
        name = f"panel_{cohort}.json"
        symbols = inventories[name].get("symbols")
        _require(
            isinstance(symbols, list) and all(isinstance(g, str) and g in column for g in symbols),
            f"{name} needs symbols from the Phase 3 panel",
        )
        programs = remap_programs([column[g] for g in symbols])  # Checks order and coverage.
        # Compare JSON text, because Python equates 1, 1.0 and true.
        found = inventories[name].get("programs")
        _require(_digest(found) == _digest(programs), f"{name} differs from the frozen program map")
        name = f"predictions_{cohort}.json"
        arms, seeds = inventories[name].get("arms"), inventories[name].get("seeds")
        _require(
            isinstance(arms, list)
            and all(isinstance(a, str) for a in arms)
            and sorted(arms) == sorted(comparators),
            f"{name} needs exactly the {'eight' if version == 2 else 'seven'} arms",
        )
        _require(_digest(seeds) == _digest(p3["seeds"]), f"{name} needs seeds {p3['seeds']}")


def _release_hashes(root, present):
    """Check a scanned release root and return {path: digest} for every frozen file."""
    lists = _freeze_lists(_release_version(present))
    required = [*lists["fixed"], *lists["inventories"]]
    missing = sorted(set(required) - present)
    _require(not missing, f"Missing files: {missing}")
    # Staging recorded the digests of the sealed objects, so a renamed copy is recognizable.
    sealed = set()
    for name in ("manifests/gse335979.json", "manifests/gse268014.json"):
        raw = _read(root, name)
        pin = PROTOCOL["source_sha256"][name]
        _require(hashlib.sha256(raw).hexdigest() == pin, f"{name} differs from its protocol pin")
        sealed |= {x["sha256"] for x in _object(raw, name)["files"] if x["opaque_rna_file"]}
    hashes, claimed, inventories = {}, {}, {}
    for name in lists["inventories"]:
        raw = _read(root, name)
        hashes[name] = hashlib.sha256(raw).hexdigest()
        inventories[name] = _object(raw, name)
        for path, (sha, shared) in _members(inventories[name], name).items():
            _require(sha not in sealed, f"Sealed data file under another name: {path}")
            if path in claimed:
                _require(shared and claimed[path][1], f"Two inventories list {path} without shared")
                _require(claimed[path][0] == sha, f"Inventories disagree on {path}")
            claimed[path] = sha, shared
    expected = {*required, *claimed}
    missing = sorted(expected - present)
    _require(not missing, f"Missing files: {missing}")
    extra = sorted(present - expected - set(CONTROL))
    _require(not extra, f"Unexpected files: {extra}")
    for path in sorted(expected - set(hashes)):
        hashes[path] = _file_hash(root, path)
    for path, (sha, _) in claimed.items():
        _require(hashes[path] == sha, f"Digest mismatch: {path}")
    _check_contents(root, hashes, inventories)
    return hashes


def build_freeze_manifest(root, production_public_key_pem=None):
    """Check a complete release root, write FREEZE.sha256 and return its text.

    Never replaces an existing freeze. The coordinator signs the exact bytes afterwards.
    A real release must pass production_public_key_pem, the coordinator's key. The production
    checks then run before anything is written. Without it, synthetic releases are accepted.
    """
    root = _release_root(root)
    present = _scan(root)
    for name in CONTROL:
        _require(name not in present, f"{name} already exists")
    hashes = _release_hashes(root, present)
    if production_public_key_pem is not None:
        _check_production(root, hashes, production_public_key_pem)
    text = "".join(f"{hashes[p]}  {p}\n" for p in sorted(hashes))
    with open(root / FREEZE["file"], "xb") as f:
        f.write(text.encode("utf-8"))
    return text


def _parse_freeze(raw):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise FreezeError("FREEZE.sha256 is not UTF-8") from error
    _require(text.endswith("\n") and "\r" not in text, "FREEZE.sha256 needs LF line endings")
    entries = []
    for line in text[:-1].split("\n"):
        _require(HEX.fullmatch(line[:64]) and line[64:66] == "  ", f"Malformed line: {line!r}")
        entries.append((_check_path(line[66:]), line[:64]))
    paths = [p for p, _ in entries]
    _require(len(set(paths)) == len(paths), "Duplicate path in FREEZE.sha256")
    _require(paths == sorted(paths), "FREEZE.sha256 is not sorted")
    return dict(entries)


# ---- Ed25519 through the OpenSSL command line. No Python signing library is installed.

ED25519_DER = bytes.fromhex("302a300506032b6570032100")  # SubjectPublicKeyInfo header.
# RFC 8032 section 7.1, test 2: public key, message, signature.
KNOWN_ANSWER = (
    "3d4017c3e843895a92b70aa74d1b7ebc9c982ccf2ec4968cc0cd55f12af4660c",
    "72",
    "92a009a9f0d4cab8720e820b5f642540a2b27b5416503f8fb3762223ebdb69da"
    "085ac1e43e15996e458f3613d0f11d8c387b2eaeb4302aeeb00d291612bb0c00",
)


def _public_key(pem):
    """Return the raw 32-byte key of one Ed25519 public key in PEM form."""
    text = pem.decode("ascii", "replace") if isinstance(pem, bytes) else pem
    match = isinstance(text, str) and re.fullmatch(
        r"\s*-----BEGIN PUBLIC KEY-----\s+([A-Za-z0-9+/=\s]+?)\s+-----END PUBLIC KEY-----\s*", text
    )
    _require(match, "trusted_public_key_pem is not one PEM public key")
    try:
        der = base64.b64decode("".join(match[1].split()), validate=True)
    except ValueError as error:
        raise FreezeError("trusted_public_key_pem has invalid base64") from error
    _require(len(der) == 44 and der.startswith(ED25519_DER), "The trusted key is not Ed25519")
    return der[len(ED25519_DER):]


def _openssl():
    """Find OpenSSL on absolute PATH entries only. shutil.which tries the current folder first."""
    name = "openssl.exe" if os.name == "nt" else "openssl"
    for folder in os.environ.get("PATH", "").split(os.pathsep):
        found = os.path.join(folder, name)
        if os.path.isabs(folder) and os.path.isfile(found) and os.access(found, os.X_OK):
            return found
    raise FreezeError("OpenSSL is required to verify signatures")


def _openssl_verifies(program, key, message, signature):
    pem = "-----BEGIN PUBLIC KEY-----\n{}\n-----END PUBLIC KEY-----\n".format(
        base64.b64encode(ED25519_DER + key).decode()
    )
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("OPENSSL_")}
    with tempfile.TemporaryDirectory() as folder:
        for name, raw in (("key", pem.encode()), ("message", message), ("signature", signature)):
            (Path(folder) / name).write_bytes(raw)
        done = subprocess.run(
            [program, "pkeyutl", "-verify", "-pubin", "-inkey", "key", "-rawin", "-in", "message",
             "-sigfile", "signature"],
            cwd=folder, env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=60,
        )
    return done.returncode == 0


def _verify_signature(key, message, encoded, name):
    """Require a valid detached Ed25519 signature. OpenSSL must first pass a known answer."""
    try:
        signature = base64.b64decode(encoded, validate=True)
    except (TypeError, ValueError) as error:
        raise FreezeError(f"{name} has no base64 signature") from error
    _require(len(signature) == 64, f"{name} has no Ed25519 signature")
    program = _openssl()
    good_key, good, tag = map(bytes.fromhex, KNOWN_ANSWER)
    _require(
        _openssl_verifies(program, good_key, good, tag)
        and not _openssl_verifies(program, good_key, good + b"x", tag),
        f"{program} fails the Ed25519 known-answer test",
    )
    _require(_openssl_verifies(program, key, message, signature), f"Invalid signature in {name}")


def authorization_message(authorization):
    """Exact bytes to sign for release_authorization.json: canonical JSON without its signature."""
    body = {k: v for k, v in authorization.items() if k != "signature"}
    return json.dumps(body, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _utc(ts, name):
    try:
        when = datetime.fromisoformat(re.sub(r"Z$", "+00:00", ts))
    except (TypeError, ValueError) as error:
        raise FreezeError(f"{name} has no valid utc_ts") from error
    _require(when.utcoffset() == timedelta(0), f"{name} time is not UTC")
    _require(when <= datetime.now(timezone.utc) + timedelta(minutes=5), f"{name} is in the future")
    return when


def _check_release(raw, sig_raw, auth_raw, trusted_public_key_pem):
    key, sha = _public_key(trusted_public_key_pem), hashlib.sha256(raw).hexdigest()
    sig, auth = _object(sig_raw, SIGNATURE), _object(auth_raw, AUTHORIZATION)
    fields = {"freeze_sha256", "utc_ts", "signer", "signature"}
    _require(set(sig) == fields, f"{SIGNATURE} needs exactly {sorted(fields)}")
    fields = fields | {"authorized_release"}
    _require(set(auth) == fields, f"{AUTHORIZATION} needs exactly {sorted(fields)}")
    for name, obj in ((SIGNATURE, sig), (AUTHORIZATION, auth)):
        _require(obj["freeze_sha256"] == sha, f"{name} covers different freeze bytes")
        _require(isinstance(obj["signer"], str) and obj["signer"].strip(), f"{name} has no signer")
    _require(sig["signer"] == auth["signer"], "The two records name different signers")
    _require(
        _utc(sig["utc_ts"], SIGNATURE) <= _utc(auth["utc_ts"], AUTHORIZATION),
        "The release was authorized before the freeze was signed",
    )
    _require(auth["authorized_release"] is True, "Release is not authorized")
    _verify_signature(key, raw, sig["signature"], SIGNATURE)
    _verify_signature(key, authorization_message(auth), auth["signature"], AUTHORIZATION)
    return sha, auth


def verify_freeze_manifest(root, trusted_public_key_pem, production=False):
    """Verify the signed freeze and its release authorization. Raises ValueError on any failure.

    trusted_public_key_pem is the coordinator's Ed25519 public key. Obtain it outside the
    release root. FREEZE.sig.json signs the exact bytes of FREEZE.sha256, and
    release_authorization.json signs authorization_message() of itself. The returned signer and
    time come from the signed authorization. The time in FREEZE.sig.json is not itself signed.

    A valid signature does not show that a release is real: the default accepts a signed synthetic
    release. Before any unseal use production=True or verify_production_release.
    """
    out, hashes = _verify_freeze(root, trusted_public_key_pem)
    if production:
        out["production"] = _check_production(_release_root(root), hashes, trusted_public_key_pem)
    return out


def _verify_freeze(root, trusted_public_key_pem):
    _public_key(trusted_public_key_pem)
    root = _release_root(root)
    present = _scan(root)
    _require(FREEZE["file"] in present, "FREEZE.sha256 is missing")
    _require(SIGNATURE in present, "The freeze is unsigned")
    _require(AUTHORIZATION in present, "The release has no authorization")
    raw = _read(root, FREEZE["file"])
    freeze_sha256, auth = _check_release(
        raw, _read(root, SIGNATURE), _read(root, AUTHORIZATION), trusted_public_key_pem
    )
    listed, actual = _parse_freeze(raw), _release_hashes(root, present)
    missing, extra = sorted(set(actual) - set(listed)), sorted(set(listed) - set(actual))
    _require(not missing, f"FREEZE.sha256 omits {missing}")
    _require(not extra, f"FREEZE.sha256 lists unexpected files {extra}")
    changed = sorted(p for p in actual if actual[p] != listed[p])
    _require(not changed, f"Digest mismatch: {changed}")
    out = dict(
        freeze_sha256=freeze_sha256,
        files=len(actual),
        signer=auth["signer"],
        utc_ts=auth["utc_ts"],
        authorized_release=True,
    )
    return out, actual


# ---------------------------------------------------------------- 6. catalogs and cohort panels
#
# phase4_catalogs.py reads the catalogs and uses these same functions, so the builder and the
# freeze verifier cannot drift apart. Nothing here opens a source catalog.

AMENDMENT = "catalogs/amendment_v1_1.json"  # Signed copy inside a release.
UNBOUND_PROTOCOL = "af22a65951c6face7fe951ebf88426771665bef91f6eaf0f441927d16da25fd9"
MANIFESTS = {"F1": "manifests/gse335979.json", "F2": "manifests/gse268014.json"}
EXCLUDED_GSM = (
    "GSM8283916", "GSM8283918", "GSM8348695", "GSM9701483", "GSM9701484",
    *(f"GSM{i}" for i in range(8693473, 8693484)),  # scRNA-seq libraries.
)
SOURCE_FIELDS = ("accession", "gsm", "filename", "source_url", "size_bytes", "sha256")
LOG_FIELDS = ("utc_ts", "operator", "code_sha256", "amendment_sha256", *SOURCE_FIELDS, "outcome")
FEATURE_TYPE = "Gene Expression"
# Fields that the coordinator fills in on adoption. Everything else in the amendment is locked.
AMENDMENT_OPEN = {
    "status", "signed", "authorized", "catalog_access_authorized", "custodian", "signer", "utc_ts",
    "text_sha256", "provenance_evidence", "signature",
}
GENE_ID = re.compile(r"(GRCh38_+)?ENSG[0-9]{11}(\.[0-9]+)?")
GENE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")
GENE_NAME_V2 = re.compile(r"[A-Za-z0-9][A-Za-z0-9._/-]{0,63}")
NOT_A_GENE = {
    "numeric value": re.compile(r"[0-9.]+(e[-+]?[0-9]+)?", re.I),
    "barcode": re.compile(r"[ACGTN]{12,}(-[0-9]+)?|s_[0-9]{3}um_[0-9]+_[0-9]+(-[0-9]+)?", re.I),
    "control or spike-in": re.compile(
        r"(ERCC[-_.]?[0-9]{5}|(SIRV|NegControl|NegPrb|Negative|Blank|Unassigned|Deprecated"
        r"|Intergenic|Antisense|Spike).*)", re.I),
}


def _pinned(name):
    raw = (HERE / name).read_bytes()
    _require(hashlib.sha256(raw).hexdigest() == PROTOCOL["source_sha256"][name],
             f"{name} differs from its protocol pin")
    return _object(raw, name)


def catalog_rosters():
    """The 16 F1 and 23 F2 sections, sensitivities included."""
    return {"F1": cohort_support("F1", "all_16"), "F2": cohort_support("F2")}


def catalog_allowlist():
    """{cohort: {gsm: source identity}} for the 39 included sections, from metadata only."""
    out = {}
    for cohort, roster in catalog_rosters().items():
        manifest = _pinned(MANIFESTS[cohort])
        accession = PROTOCOL["cohorts"][cohort]["accession"]
        _require(manifest["accession"] == accession, f"{cohort} manifest has another accession")
        out[cohort] = {}
        for gsm in sorted(roster):
            found = [f for f in manifest["files"]
                     if f["gsm"] == gsm and f["filename"].endswith("_features.tsv.gz")]
            _require(gsm not in EXCLUDED_GSM and len(found) == 1, f"Need one catalog for {gsm}")
            entry = {k: dict(found[0], accession=accession)[k] for k in SOURCE_FIELDS}
            url = (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/"
                   + entry["filename"])
            _require(found[0]["opaque_rna_file"] is True and entry["source_url"] == url
                     and entry["filename"].startswith(gsm + "_") and _is_digest(entry["sha256"])
                     and _count(entry["size_bytes"]), f"Bad catalog identity for {gsm}")
            out[cohort][gsm] = entry
    return out


def catalog_amendment_design():
    """The locked part of amendment V1.1. Only the AMENDMENT_OPEN fields may differ."""
    return dict(
        title="Phase 4 catalog-read amendment (Option B)",
        version="1.1",
        amends={"PHASE4_PROTOCOL.md": TEXT, "phase4_protocol.json": UNBOUND_PROTOCOL,
                "phase4_protocol_design": DESIGN},
        v1_files_modified=False,
        metadata_sources={k: PROTOCOL["source_sha256"][k]
                          for k in (*MANIFESTS.values(), "eligibility_amendment_v2.json")},
        count_release_authorized=False,
        unseal_authorized=False,
        allowlist=[dict(cohort=c, **e) for c, v in catalog_allowlist().items() for e in v.values()],
        excluded_gsm=list(EXCLUDED_GSM),
        denied_name_patterns=["matrix", "barcodes", ".h5", ".h5ad", ".hdf5", ".mtx", ".loom",
                              "GSE250346"],
        source_policy=dict(
            object="independent read-only copy from the exact source_url",
            staged_tree_access=False, redirects_outside_allowlist=False),
        parser=dict(
            verify_before_decompression=["size_bytes", "sha256"], gzip_members=1,
            trailing_bytes=False, encoding="strict UTF-8", header=False,
            columns=["id", "symbol", "feature_type"], feature_type=FEATURE_TYPE,
            id_pattern=GENE_ID.pattern, symbol_pattern=GENE_NAME.pattern,
            reject=[*NOT_A_GENE, "duplicate id", "duplicate symbol", "ambiguous identity"],
            on_anomaly="stop, quarantine the object and review exposure"),
        provenance_requirement=(
            "Independent evidence, per cohort, that the exporter did not select genes by observed "
            "expression. File syntax cannot establish this."),
        access_log=dict(fields=list(LOG_FIELDS), separate_from_count_access=True,
                        new_log_per_attempt=True),
        historical_records=dict(
            zero_rna_count_access="preserved unchanged",
            statement="Catalog access is not count access. Never claim that the custodian opened "
                      "zero opaque objects."),
        output=dict(raw_catalogs_in_release=False, paths="catalogs/<cohort>/<GSM>.json"),
    )


AMENDMENT_V2 = "catalogs/amendment_v2.json"
AMENDMENT_OPEN_V2 = AMENDMENT_OPEN | {"prior_access_record"}


def catalog_amendment_design_v2():
    """The locked part of the V2 amendment. It also pins the V2 protocol that contains its draft."""
    draft = PROTOCOL_V2["catalog_amendment"]
    design = {k: v for k, v in draft.items() if k not in AMENDMENT_OPEN_V2}
    design["amends"] = dict(draft["amends"], **{"PHASE4_PROTOCOL_V2.md": TEXT_V2,
                                                "phase4_protocol_v2_design": DESIGN_V2})
    design["allowlist"] = [
        dict(cohort=c, **e) for c, v in catalog_allowlist().items() for e in v.values()]
    return design


def amendment_version(amendment):
    """"2.0" selects the V2 catalog rules. Everything else is held to V1.1."""
    return "2.0" if isinstance(amendment, dict) and amendment.get("version") == "2.0" else "1.1"


def check_catalog_amendment(amendment, trusted_public_key_pem):
    """Require the signed, authorized amendment and return its digest. A draft always fails."""
    key = _public_key(trusted_public_key_pem)
    v2 = amendment_version(amendment) == "2.0"
    design = catalog_amendment_design_v2() if v2 else catalog_amendment_design()
    fields = set(design) | (AMENDMENT_OPEN_V2 if v2 else AMENDMENT_OPEN)
    _require(isinstance(amendment, dict) and set(amendment) == fields,
             "The catalog amendment has missing or unexpected fields")
    _require(_digest({k: amendment[k] for k in design}) == _digest(design),
             "The catalog amendment differs from the locked design")
    _require(amendment["status"] == "SIGNED" and all(
        amendment[k] is True for k in ("signed", "authorized", "catalog_access_authorized")),
        "The catalog amendment is an unsigned draft and grants no read access")
    _require(all(isinstance(amendment[k], str) and amendment[k].strip()
                 for k in ("custodian", "signer")), "The catalog amendment names no custodian or signer")
    _require(_is_digest(amendment["text_sha256"]), "The catalog amendment lacks its text digest")
    evidence = amendment["provenance_evidence"]
    _require(isinstance(evidence, dict) and set(evidence) == set(MANIFESTS) and all(
        isinstance(e, dict) and set(e) == {"expression_selected", "reference", "sha256"}
        and e["expression_selected"] is False and _is_digest(e["sha256"])
        and isinstance(e["reference"], str) and e["reference"].strip() for e in evidence.values()),
        "The catalog amendment lacks provenance evidence for both cohorts")
    if v2:
        _require(all(evidence[c]["sha256"] == g["sha256"] and g["accession"] in evidence[c]["reference"]
                     for c, g in design["geo_provenance"].items()),
                 "The provenance evidence does not cite the pinned GEO records")
        prior = amendment["prior_access_record"]
        _require(isinstance(prior, dict)
                 and set(prior) == {"zero_catalog_access", "zero_count_access", "reference", "sha256"}
                 and prior["zero_catalog_access"] is True and prior["zero_count_access"] is True
                 and isinstance(prior["reference"], str) and prior["reference"].strip()
                 and _is_digest(prior["sha256"]),
                 "The catalog amendment lacks the record of zero prior access")
    _utc(amendment["utc_ts"], "The catalog amendment")
    _verify_signature(key, authorization_message(amendment), amendment["signature"],
                      "the catalog amendment")
    return _digest(amendment)


def _strip(name):
    return re.sub(r"^GRCh38_+", "", name)


def _stable(name):
    return _strip(name).split(".")[0]


def check_catalog_rows(gene_ids, symbols):
    """Reject anything but unique genes. Messages name the rule and row, never the content."""
    _require(isinstance(gene_ids, list) and isinstance(symbols, list)
             and len(gene_ids) == len(symbols) >= PROTOCOL["panel"]["min_genes"],
             "A catalog needs equally long gene_ids and symbols")
    seen_ids, seen_names = set(), set()
    for row, (gene, name) in enumerate(zip(gene_ids, symbols), 1):
        _require(isinstance(gene, str) and isinstance(name, str), f"Catalog row {row}: not text")
        gene_key, name_key = _stable(gene), _strip(name)
        for rule, pattern in NOT_A_GENE.items():
            _require(not pattern.fullmatch(gene) and not pattern.fullmatch(name_key),
                     f"Catalog row {row}: {rule}")
        _require(GENE_ID.fullmatch(gene), f"Catalog row {row}: gene ID is not approved")
        _require(GENE_NAME.fullmatch(name_key), f"Catalog row {row}: invalid symbol")
        if name_key.startswith("ENSG"):
            name_key = _stable(name)
            _require(name_key == gene_key, f"Catalog row {row}: ambiguous identity")
        _require(gene_key not in seen_ids, f"Catalog row {row}: duplicate gene ID")
        _require(name_key not in seen_names, f"Catalog row {row}: duplicate symbol")
        seen_ids.add(gene_key)
        seen_names.add(name_key)


VIRAL_ID = re.compile(r"HPV(16|18|31|33|35)(?![0-9])[A-Za-z0-9_.-]*", re.I)
VIRAL_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._^-]{0,63}")  # Spliced products, as in E1^E4.


def _phase3_manifest():
    folder = HERE / "phase3_shootout"
    raw = ((folder if folder.is_dir() else HERE.parent / "phase3_shootout") / "MANIFEST_V1.json").read_bytes()
    _require(hashlib.sha256(raw).hexdigest() == PROTOCOL["phase3_static_sha256"]["MANIFEST_V1.json"],
             "MANIFEST_V1.json differs from its protocol pin")
    return _object(raw, "MANIFEST_V1.json")


def check_catalog_rows_v2(gene_ids, symbols, cohort, manifest=None):
    """Apply the V2 whole-transcriptome rules and return the rows that need disclosure.

    Gene IDs are unique without exception. Distinct genes may share a symbol only when neither
    the symbol nor any of the genes is on the Phase 3 panel. F2 may hold viral rows of the five HPV
    genotypes in its declared reference. Messages name the rule and row, never the content.
    """
    _require(cohort in MANIFESTS, "Unknown cohort")
    _require(isinstance(gene_ids, list) and isinstance(symbols, list)
             and len(gene_ids) == len(symbols) >= PROTOCOL["panel"]["min_genes"],
             "A catalog needs equally long gene_ids and symbols")
    ensembl = (manifest or _phase3_manifest())["ensembl"]
    panel_names, panel_ids = {g.upper() for g in ensembl}, set(ensembl.values())
    seen, by_name, viral = set(), {}, []
    for row, (gene, name) in enumerate(zip(gene_ids, symbols), 1):
        _require(isinstance(gene, str) and isinstance(name, str), f"Catalog row {row}: not text")
        name_key = _strip(name)
        for rule, pattern in NOT_A_GENE.items():
            _require(not any(pattern.fullmatch(x) for x in (gene, _strip(gene), name_key)),
                     f"Catalog row {row}: {rule}")
        human = GENE_ID.fullmatch(gene)
        _require(human or (cohort == "F2" and VIRAL_ID.fullmatch(gene)),
                 f"Catalog row {row}: gene ID is not approved")
        gene_key = _stable(gene) if human else gene.upper()
        _require(gene_key not in seen, f"Catalog row {row}: duplicate gene ID")
        seen.add(gene_key)
        if human:
            _require(GENE_NAME_V2.fullmatch(name_key), f"Catalog row {row}: invalid symbol")
            _require(not VIRAL_ID.fullmatch(name_key), f"Catalog row {row}: ambiguous identity")
            if name_key.startswith("ENSG"):
                name_key = _stable(name)
                _require(name_key == gene_key, f"Catalog row {row}: ambiguous identity")
        else:
            _require(VIRAL_NAME.fullmatch(name_key), f"Catalog row {row}: invalid symbol")
            _require(not name_key.upper().startswith("ENSG"), f"Catalog row {row}: ambiguous identity")
            _require(name_key.upper() not in panel_names, f"Catalog row {row}: viral row with a panel symbol")
            viral.append(dict(row=row, gene_id=gene, symbol=name))
        by_name.setdefault(name_key, []).append((row, gene_key))
    shared = []
    for name, rows in by_name.items():
        if len(rows) > 1:
            _require(name.upper() not in panel_names and not any(g in panel_ids for _, g in rows),
                     f"Catalog row {rows[1][0]}: duplicate symbol affects a panel gene")
            shared.append(dict(symbol=name, rows=[r for r, _ in rows],
                               gene_ids=[gene_ids[r - 1] for r, _ in rows]))
    return dict(non_human_viral_rows=viral, non_panel_duplicate_symbols=shared)


def match_panel_v2(gene_ids, symbols, panel, ensembl, notes):
    """match_panel without the disclosed rows. A viral or shared symbol can never name a panel gene."""
    viral = {v["row"] - 1 for v in notes["non_human_viral_rows"]}
    shared = {r - 1 for d in notes["non_panel_duplicate_symbols"] for r in d["rows"]}
    kept = [i for i in range(len(gene_ids)) if i not in viral]
    found = match_panel([gene_ids[i] for i in kept],
                        [_stable(gene_ids[i]) if i in shared else symbols[i] for i in kept], panel, ensembl)
    return {symbol: (kept[column], rule) for symbol, (column, rule) in found.items()}


def match_panel(gene_ids, symbols, panel, ensembl):
    """Return {symbol: (column, rule)} by the Phase 3 run.py priority, stopping on any ambiguity.

    Phase 3 silently prefers the first match. Here two rules that name different columns stop.
    """
    ids, names, name_ids = {}, {}, {}
    for i, (gene, name) in enumerate(zip(gene_ids, symbols)):
        for table, key, keep in ((ids, _stable(gene), _stable(gene).startswith("ENSG")),
                                 (names, _strip(name), True),
                                 (name_ids, _stable(name), _stable(name).startswith("ENSG"))):
            _require(not keep or table.setdefault(key, i) == i, "Duplicate name in a catalog")
    out, used = {}, {}
    for symbol in panel:
        ens = ensembl[symbol]
        hits = [(table[key], rule) for table, key, rule in (
            (ids, ens, "gene_ids"), (names, symbol, "symbol"), (name_ids, ens, "var_names"))
            if key in table]
        if not hits:
            continue
        column, rule = hits[0]
        found = _stable(gene_ids[column])
        _require(not found.startswith("ENSG") or found == ens, f"Conflicting Ensembl ID for {symbol}")
        _require(len({c for c, _ in hits}) == 1, f"Ambiguous match for {symbol}")
        _require(column not in used, f"{symbol} and {used.get(column)} reuse one column")
        used[column] = symbol
        out[symbol] = column, rule
    return out


def reconstruct_cohort_panel(cohort, catalogs, manifest):
    """Intersect the ordered Phase 3 panel with every section of a cohort.

    catalogs is {gsm: {"gene_ids", "symbols"}} for the exact roster. manifest is the pinned
    MANIFEST_V1.json. Returns (panel, column_map). Missing probes are logged, never imputed.
    Catalogs read under the V2 amendment carry "reference_rows" and follow the V2 rules.
    """
    _require(set(catalogs) == set(catalog_rosters()[cohort]),
             f"{cohort} needs catalogs for exactly its included sections")
    order, matches = manifest["panel"], {}
    v2 = {"reference_rows" in c for c in catalogs.values()}
    _require(len(v2) == 1, f"{cohort} mixes catalogs of two amendments")
    for gsm in sorted(catalogs):
        rows = catalogs[gsm]["gene_ids"], catalogs[gsm]["symbols"]
        if v2 == {True}:
            notes = check_catalog_rows_v2(*rows, cohort, manifest)
            _require(_digest(catalogs[gsm]["reference_rows"]) == _digest(notes),
                     f"{gsm} does not disclose its viral or duplicate rows")
            matches[gsm] = match_panel_v2(*rows, order, manifest["ensembl"], notes)
        else:
            check_catalog_rows(*rows)
            matches[gsm] = match_panel(*rows, order, manifest["ensembl"])
    kept = [i for i, g in enumerate(order) if all(g in m for m in matches.values())]
    symbols = [order[i] for i in kept]
    omissions = [
        dict(symbol=g, phase3_index=i, ensembl=manifest["ensembl"][g],
             missing_sections=[s for s, m in matches.items() if g not in m])
        for i, g in enumerate(order) if any(g not in m for m in matches.values())
    ]
    panel = dict(cohort=cohort, symbols=symbols, panel_indices=kept, programs=remap_programs(kept),
                 omissions=omissions, imputed_genes=0, sections=sorted(catalogs))
    column_map = dict(cohort=cohort, symbols=symbols, sections={
        gsm: dict(rows_sha256=catalog_rows_digest(catalogs[gsm]),
                  columns=[m[g][0] for g in symbols], matched_by=[m[g][1] for g in symbols])
        for gsm, m in matches.items()})
    return panel, column_map


def catalog_rows_digest(catalog):
    return _digest([catalog["gene_ids"], catalog["symbols"]])


def catalog_path(cohort, gsm):
    return f"catalogs/{cohort}/{gsm}.json"


def panel_paths(cohort):
    return f"panels/{cohort}_column_map.json", f"panels/{cohort}_model_coverage.json"


def check_model_coverage(symbols, coverage):
    """Both external models must cover the whole panel. The panel is never pruned to fit one."""
    _require(isinstance(coverage, dict) and set(coverage) == set(EXTERNAL),
             f"Need the vocabularies of exactly {EXTERNAL}")
    for model, item in coverage.items():
        _require(isinstance(item, dict) and set(item) == {"vocabulary", "vocabulary_file_sha256"}
                 and _is_digest(item["vocabulary_file_sha256"]), f"Bad vocabulary record for {model}")
        words = item["vocabulary"]
        _require(isinstance(words, list) and all(isinstance(g, str) and g for g in words)
                 and len(set(words)) == len(words), f"Bad vocabulary for {model}")
        missing = sorted(set(symbols) - set(words))
        _require(not missing, f"{model} lacks panel genes {missing[:5]}. Never prune the panel")


def check_assay(read, cohort, trusted_public_key_pem):
    """Authenticate assay_<cohort>.json and return (assay, {gsm: catalog}).

    read(name) returns a parsed JSON file whose digest the caller has already matched.
    """
    name = f"assay_{cohort}.json"
    assay = read(name)
    fields = {"members", "cohort", "accession", "sections", "amendment_sha256", "catalog_access_log",
              "catalog_objects_opened", "count_matrices_opened", "barcodes_opened",
              "zero_rna_count_access", "reader_sha256"}
    _require(set(assay) == fields, f"{name} needs exactly {sorted(fields)}")
    allowed = catalog_allowlist()[cohort]
    paths = {catalog_path(cohort, gsm) for gsm in allowed}
    listed = set(_members(assay, name))
    amendment_path = AMENDMENT_V2 if AMENDMENT_V2 in listed else AMENDMENT
    _require(listed == paths | {amendment_path},
             f"{name} must list exactly its {len(paths)} catalogs and the amendment")
    _require(assay["cohort"] == cohort and assay["sections"] == sorted(allowed)
             and assay["accession"] == PROTOCOL["cohorts"][cohort]["accession"],
             f"{name} has another roster")
    _require(assay["count_matrices_opened"] == [] and assay["barcodes_opened"] == []
             and assay["zero_rna_count_access"] is True, f"{name} records count access")
    _require(type(assay["catalog_objects_opened"]) is int
             and assay["catalog_objects_opened"] == len(allowed),
             f"{name} misstates how many catalogs were opened")
    amendment = read(amendment_path)
    v2 = amendment_version(amendment) == "2.0"
    _require(v2 == (amendment_path == AMENDMENT_V2), f"{amendment_path} holds another amendment version")
    sha = check_catalog_amendment(amendment, trusted_public_key_pem)
    _require(assay["amendment_sha256"] == sha, f"{name} cites another amendment")
    _require(_is_digest(assay["reader_sha256"]), f"{name} lacks the reader digest")
    log = assay["catalog_access_log"]
    expected = [(gsm, outcome) for gsm in sorted(allowed) for outcome in ("ATTEMPT", "ACCEPTED")]
    _require(isinstance(log, list) and all(isinstance(e, dict) and set(e) == set(LOG_FIELDS)
                                           for e in log)
             and [(e["gsm"], e["outcome"]) for e in log] == expected,
             f"{name} has an incomplete catalog access log")
    previous = _utc(amendment["utc_ts"], "The catalog amendment")
    for e in log:
        _require({k: e[k] for k in SOURCE_FIELDS} == allowed[e["gsm"]]
                 and e["operator"] == amendment["custodian"] and e["amendment_sha256"] == sha
                 and e["code_sha256"] == assay["reader_sha256"], f"{name} has a bad log entry")
        now = _utc(e["utc_ts"], "The catalog access log")
        _require(now >= previous, f"{name} logs an access before its authorization")
        previous = now
    catalogs, by_source, manifest = {}, {}, _phase3_manifest() if v2 else None
    for gsm, entry in allowed.items():
        path = catalog_path(cohort, gsm)
        c = read(path)
        _require(set(c) == {"cohort", "source", "feature_type", "n_rows", "rows_sha256", "gene_ids",
                            "symbols"} | ({"reference_rows"} if v2 else set()),
                 f"{path} has missing or unexpected fields")
        _require(c["cohort"] == cohort and c["source"] == entry and c["feature_type"] == FEATURE_TYPE,
                 f"{path} has another source identity")
        if v2:
            notes = check_catalog_rows_v2(c["gene_ids"], c["symbols"], cohort, manifest)
            _require(_digest(c["reference_rows"]) == _digest(notes),
                     f"{path} does not disclose its viral or duplicate rows")
        else:
            check_catalog_rows(c["gene_ids"], c["symbols"])
        rows = catalog_rows_digest(c)
        _require(type(c["n_rows"]) is int and c["n_rows"] == len(c["gene_ids"])
                 and c["rows_sha256"] == rows, f"{path} has altered rows")
        _require(by_source.setdefault(entry["sha256"], rows) == rows,
                 f"{path} differs from another section with the same source bytes")
        catalogs[gsm] = c
    return assay, catalogs


def check_panel(read, cohort, catalogs, manifest):
    """Rebuild a cohort panel from authenticated catalogs and require an exact match."""
    name = f"panel_{cohort}.json"
    panel, (map_path, coverage_path) = read(name), panel_paths(cohort)
    _require(set(_members(panel, name)) == {map_path, coverage_path},
             f"{name} must list exactly its column map and model coverage")
    expected, column_map = reconstruct_cohort_panel(cohort, catalogs, manifest)
    # Compare JSON text, because Python equates 1, 1.0 and true.
    for key, value in expected.items():
        _require(_digest(panel.get(key)) == _digest(value),
                 f"{name} differs from the reconstructed panel in {key}")
    extra = set(panel) - set(expected) - {"members", "zero_rna_count_access"}
    _require(not extra, f"{name} has unexpected fields {sorted(extra)}")
    _require(_digest(read(map_path)) == _digest(column_map),
             f"{map_path} differs from the reconstructed columns")
    check_model_coverage(panel["symbols"], read(coverage_path))
    return panel


# ---------------------------------------------------------------- 7. production release
#
# phase4_release.py writes these five run-time files in this form.
#   preflight.json      each EVIDENCE entry also has "report", the path of a saved pytest log that
#                       code_inventory.json lists, plus a top-level "code_inventory_sha256".
#   code_inventory.json members: CODE, the reports, and any launcher or dependency source.
#   environment.lock    UTF-8 "name==version" lines ("#" comments allowed) with numpy and torch.
#   execution.json      python, torch, cuda, gpu, image_digest, commands, seeds,
#                       environment_lock_sha256, external_sha256 (the seven runtime file digests).
#   image_inputs.json   members: IMAGE_SOURCES. V2 also needs "sections" = image_input_sections().

CODE = (
    "CATALOG_AMENDMENT_V1_1_DRAFT.md", "catalog_amendment_v1_1_draft.json",  # Read by the tests.
    "PHASE4_PROTOCOL_V2.md", "phase4_protocol_v2.json",  # Loaded by phase4_eval.py.
) + tuple(
    prefix + name for prefix in ("", "test_") for name in (
        "phase4_catalogs.py", "phase4_eval.py", "phase4_external_models.py",
        "phase4_extract_images.py", "phase4_predict.py")
)
ENCODERS = {"uni2h", "gigapath"}
EXTERNAL_FILES = {"molf_flow_0", "molf_flow_1", "molf_vae_0", "molf_vae_1", "stpath",
                  "molf_vocab", "stpath_vocab"}
EXTERNAL_CHECKS = {"token_roundtrip", "coordinates", "preprocessing", "log1p", "zero_rna_context"}
MOCK_DIGESTS = {hashlib.sha256(f"mock {n}".encode()).hexdigest() for n in ENCODERS}
MOCK = re.compile(r"(?<![a-z])mock(?![a-z])", re.I)
RECONCILIATION = "f2_reconciliation.json"
IMAGE_SOURCES = (*MANIFESTS.values(), "eligibility_amendment_v2.json")
PASSED = re.compile(r"=*\s*([0-9]+) passed(, [0-9]+ warnings?)? in [0-9.]+s( \([0-9:]+\))?\s*=*")
DIM = 1536
FLOOR = PROTOCOL["phase3"]["floor"]


def _reject_synthetic(obj, name):
    """Refuse any synthetic marker, mock name or mock weight digest at any depth."""
    stack = [obj]
    while stack:
        x = stack.pop()
        if isinstance(x, dict):
            _require(x.get("synthetic", False) is False, f"{name} is marked synthetic")
            _require(not any(map(MOCK.search, x)), f"{name} contains mock or synthetic evidence")
            stack += x.values()
        elif isinstance(x, list):
            stack += x
        elif isinstance(x, str):
            _require(x not in MOCK_DIGESTS and not MOCK.search(x) and x.lower() != "synthetic",
                     f"{name} contains mock or synthetic evidence")


class _Frozen:
    """Read files of a checked release and match every byte to its digest again."""

    def __init__(self, root, hashes):
        self.root, self.hashes = root, hashes

    def raw(self, name):
        _require(name in self.hashes, f"{name} is not a frozen file")
        raw = _read(self.root, name)
        _require(hashlib.sha256(raw).hexdigest() == self.hashes[name], f"{name} changed while reading")
        return raw

    def json(self, name):
        return _object(self.raw(name), name)

    def real(self, name):
        obj = self.json(name)
        _reject_synthetic(obj, name)
        return obj

    def npz(self, name, limit, exact=None):
        """Arrays of an .npz with a bounded total size, unique members and no pickles."""
        raw = self.raw(name)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            infos = z.infolist()
            names = [i.filename for i in infos]
            _require(len(set(names)) == len(names) and sum(i.file_size for i in infos) <= limit,
                     f"{name} has duplicate or oversize arrays")
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            _require(exact is None or set(f.files) == exact, f"{name} has other arrays")
            return {k: f[k] for k in f.files}


def expected_grids():
    """{cohort: {grid folder: (gsm, K)}} from the register: 26 F1 and 23 F2 grids."""
    primary, rosters = cohort_support("F1"), catalog_rosters()
    f1 = {f"F1/{s}_k{k}": (s, k) for s in sorted(rosters["F1"])
          for k in ((6, 3) if s in primary else (6,))}
    return {"F1": f1, "F2": {f"F2/{s}": (s, 1) for s in sorted(rosters["F2"])}}


def expected_keys(slots=None):
    """All 1,029 logical (grid, slot, seed) keys of V1. The eight V2 slots give 1,176."""
    return {(g, slot, seed) for grids in expected_grids().values() for g in grids
            for slot in slots or PROTOCOL["comparators"] for seed in PROTOCOL["phase3"]["seeds"]}


def _check_execution(read, pins):
    flight = read.real("preflight.json")
    code = _members(read.real("code_inventory.json"), "code_inventory.json")
    missing = sorted(set(CODE) - set(code))
    _require(not missing, f"code_inventory.json lacks {missing}")
    _require(flight.get("code_inventory_sha256") == read.hashes["code_inventory.json"],
             "preflight.json did not test this code inventory")
    reports = [flight[name].get("report") for name in EVIDENCE]
    _require(all(isinstance(r, str) and r in code for r in reports) and len(set(reports)) == len(reports),
             "preflight.json needs one frozen report per check")
    for name, report in zip(EVIDENCE, reports):
        lines = read.raw(report).decode("utf-8").strip().splitlines()
        match = PASSED.fullmatch(lines[-1].strip()) if lines else None
        _require(match and int(match[1]) == flight[name]["passed"],
                 f"{report} does not show the {name} pass count without failures or skips")

    lock = read.raw("environment.lock").decode("utf-8")
    versions = {}
    for line in lock.splitlines():
        if line.strip() and not line.startswith("#"):
            match = re.fullmatch(r"([A-Za-z0-9._-]+)==([A-Za-z0-9.+!_-]+)", line.strip())
            _require(match and match[1].lower() not in versions, "environment.lock has an unpinned line")
            versions[match[1].lower()] = match[2]
    _require({"numpy", "torch"} <= set(versions), "environment.lock must pin numpy and torch")

    run = read.real("execution.json")
    for key in ("python", "torch", "cuda", "gpu"):
        _require(isinstance(run.get(key), str) and run[key].strip(), f"execution.json lacks {key}")
    _require(run["torch"] == versions["torch"], "execution.json and environment.lock differ on torch")
    _require(isinstance(run.get("image_digest"), str)
             and re.fullmatch(r"sha256:[0-9a-f]{64}", run["image_digest"]),
             "execution.json lacks an image digest")
    commands = run.get("commands")
    _require(isinstance(commands, list) and commands
             and all(isinstance(c, str) and c.strip() for c in commands),
             "execution.json lacks the exact commands")
    _require(_digest(run.get("seeds")) == _digest(PROTOCOL["phase3"]["seeds"]),
             "execution.json has other seeds")
    _require(run.get("environment_lock_sha256") == read.hashes["environment.lock"],
             "execution.json used another environment.lock")

    models = read.real("external_models.json")
    revisions = models.get("revisions")
    _require(isinstance(revisions, dict) and set(revisions) == EXTERNAL_FILES
             and all(map(_is_digest, revisions.values()))
             and len(set(revisions.values())) == len(EXTERNAL_FILES),
             "external_models.json needs seven distinct file digests")
    _require(run.get("external_sha256") == revisions, "execution.json loaded other external files")
    _require(pins is None or pins == revisions, "External files differ from the independent pins")
    _require(models.get("checks") == dict.fromkeys(EXTERNAL_CHECKS, True)
             and all(v is True for v in models["checks"].values()),
             "external_models.json lacks a passed adapter check")
    _require(_digest(models.get("settings")) == _digest(PROTOCOL["prediction"]),
             "external_models.json has other settings")
    specs = {}
    for path in _members(models, "external_models.json"):
        spec = read.real(path)
        key = spec.get("key")
        _require(key in EXTERNAL_FILES and key not in specs and spec.get("offline_verified") is True
                 and spec.get("sha256") == revisions[key] and _count(spec.get("size_bytes"))
                 and spec["size_bytes"] > 0, f"{path} does not verify an external file")
        specs[key] = spec
    _require(set(specs) == EXTERNAL_FILES, "external_models.json lacks a file specification")
    weights = models.get("encoder_weights_sha256")
    _require(isinstance(weights, dict) and set(weights) == ENCODERS and all(
        isinstance(w, dict) and w and all(map(_is_digest, w.values())) for w in weights.values()),
        "external_models.json lacks the encoder weights")
    return weights, specs


def _check_grid(read, cohort, grid, gsm, K, row, staged, weights, extractor):
    """Check one image grid. Returns its keys, the two control maps and its counts."""
    meta = read.real(grid + "/meta.json")
    spec = PROTOCOL["cohorts"][cohort]
    least = spec["sensitivity"]["small"] if K == 3 else spec["primary"]
    for key, value in dict(
        section=gsm, cohort=cohort, K=K, transform=row["transform"], mpp_pitch=row["mpp_pitch"],
        synthetic=False, code_sha256=extractor, encoder_weights_sha256=weights,
        zero_rna_count_access=True, rna_files_touched=[],
        output_sha256={n: read.hashes[f"{grid}/{n}"] for n in ("units.npz", "embeddings.npz")},
    ).items():
        _require(_digest(meta.get(key)) == _digest(value), f"{grid}/meta.json has another {key}")
    inputs = meta.get("input_sha256")
    _require(isinstance(inputs, dict) and set(inputs) == {"image", "positions"}
             and set(inputs.values()) <= staged[gsm], f"{grid} used unknown image inputs")

    u = read.npz(grid + "/units.npz", 1 << 32)
    keys, n = u["unit_keys"], len(u["unit_keys"])
    _require(keys.ndim == 1 and keys.dtype.kind == "U" and n >= SCORES["min_units_per_section"]
             and all(keys) and (keys[1:] > keys[:-1]).all(), f"{grid} needs ascending unique unit keys")
    _require(cohort == "F2" or all(re.fullmatch(r"r[0-9]{5}_c[0-9]{5}", k) for k in keys),
             f"{grid} has malformed unit keys")
    tissue, dense = u["tissue_fraction"], u["tf_ge_095"]
    controls = dict(hematoxylin=u["macenko_h_od"], tissue=tissue)
    _require(u["centers_px"].shape == (n, 2) and np.isfinite(u["centers_px"]).all()
             and all(v.shape == (n,) and np.isfinite(v).all() for v in controls.values()),
             f"{grid} has misaligned units")
    _require((tissue >= least["tf_min"]).all() and (tissue <= 1).all()
             and dense.dtype == bool and np.array_equal(dense, tissue >= 0.95),
             f"{grid} breaks the tissue mask rule")
    _require(u["in_tissue_count"].shape == (n,) and (u["in_tissue_count"] >= least["min_in_tissue"]).all()
             and u["ctr_err_px"].shape == (n,)
             and (np.abs(u["ctr_err_px"]) <= PROTOCOL["cohorts"]["F1"]["ctr_max_px"]).all(),
             f"{grid} breaks the unit rule")
    offsets, flat = u["unit_barcode_offsets"], u["unit_barcodes_flat"]
    _require(offsets.dtype.kind == "i"
             and np.array_equal(offsets, np.arange(n + 1) * K * K) and len(flat) == offsets[-1]
             and len(np.unique(flat)) == len(flat) and all(flat), f"{grid} has invalid barcode offsets")
    _require(cohort == "F1" or np.array_equal(flat, keys), f"{grid} keys are not its barcodes")
    counts = n, int(dense.sum())
    _require(_digest([meta.get("n_units_eligible"), meta.get("n_units_dense")]) == _digest(list(counts)),
             f"{grid}/meta.json has other unit counts")
    enc = read.npz(grid + "/embeddings.npz", 2 * n * DIM * 2 + 4096, ENCODERS)
    _require(all(a.shape == (n, DIM) and a.dtype == np.float16 and np.isfinite(a).all()
                 for a in enc.values()), f"{grid} has invalid embeddings")
    return keys.tolist(), controls, counts


def _check_reconciliation(read, register, counts):
    """Rebuild f2_reconciliation.json. Differences are reported there and are not fatal."""
    gates = read.json("gates_f_results.json")["cohorts"]["F2"]["sections"]
    sections = {}
    for gsm in sorted(catalog_rosters()["F2"]):
        g3 = gates[gsm]["image_gates"]["variants"]["min"]["G3"]
        found, ref = counts["F2/" + gsm], [g3["tissue_fraction_ge_0.50"], g3["tissue_fraction_ge_0.95"]]
        diff = [a - b for a, b in zip(found, ref)]
        sections[gsm] = dict(
            transform=register[gsm]["transform"], eligible=found[0], dense=found[1],
            eligible_reference=ref[0], dense_reference=ref[1], eligible_diff=diff[0],
            dense_diff=diff[1], match=diff == [0, 0])
    keys = ("eligible", "dense", "eligible_reference", "dense_reference", "eligible_diff", "dense_diff")
    differ = [g for g, s in sections.items() if not s["match"]]
    report = read.real(RECONCILIATION)
    for key, value in dict(
        sections=sections, total={k: sum(s[k] for s in sections.values()) for k in keys},
        match=not differ, sections_that_differ=differ, synthetic=False, zero_rna_count_access=True,
        rna_files_touched=[],
        transposed_sections={g: sections[g] for g in PROTOCOL["cohorts"]["F2"]["transpose_once"]},
    ).items():
        _require(_digest(report.get(key)) == _digest(value),
                 f"{RECONCILIATION} differs from the unit files in {key}")
    return differ


def _check_units(read, weights):
    """Check all 49 grids. Returns {grid: (keys, controls)} and the F2 sections that differ."""
    register = read.json("eligibility_amendment_v2.json")["cohorts"]
    extractor, out, counts = read.hashes["phase4_extract_images.py"], {}, {}
    for cohort, grids in expected_grids().items():
        name = f"units_{cohort}.json"
        inventory = read.real(name)
        files = {f"{g}/{n}" for g in grids for n in ("units.npz", "embeddings.npz", "meta.json")}
        files |= {RECONCILIATION} if cohort == "F2" else set()
        _require(set(_members(inventory, name)) == files, f"{name} must list exactly its {len(grids)} grids")
        _require(inventory.get("encoder_weights_sha256") == weights, f"{name} used other encoder weights")
        staged = {}
        for f in read.json(MANIFESTS[cohort])["files"]:
            if not f["opaque_rna_file"]:
                staged.setdefault(f["gsm"], set()).add(f["sha256"])
        for grid, (gsm, K) in grids.items():
            keys, controls, counts[grid] = _check_grid(
                read, cohort, grid, gsm, K, register[cohort]["sections"][gsm], staged, weights, extractor)
            out[grid] = keys, controls
    return out, _check_reconciliation(read, register["F2"]["sections"], counts)


def image_input_sections(read):
    """{gsm: staging identity of its image and positions files, and its grids}, from metadata only.

    phase4_release.py writes this record, so the writer and this verifier cannot drift apart.
    """
    register, out = read("eligibility_amendment_v2.json")["cohorts"], {}
    for cohort, grids in expected_grids().items():
        staged = {(f["gsm"], f["sha256"]): f for f in read(MANIFESTS[cohort])["files"]
                  if not f["opaque_rna_file"]}
        for grid, (gsm, _) in grids.items():
            used, row = read(grid + "/meta.json")["input_sha256"], register[cohort]["sections"][gsm]
            _require(set(used) == {"image", "positions"} and all((gsm, sha) in staged for sha in used.values()),
                     f"{grid} used unknown image inputs")
            section = dict(
                cohort=cohort, transform=row["transform"], mpp_pitch=row["mpp_pitch"],
                inputs={role: {k: staged[gsm, used[role]][k] for k in ("filename", "size_bytes", "sha256")}
                        for role in ("image", "positions")})
            found = out.setdefault(gsm, dict(section, grids=[]))
            _require({k: found[k] for k in section} == section, f"The grids of {gsm} used different image inputs")
            found["grids"].append(grid)
    return out


def _check_image_inputs(read):
    inventory = read.real("image_inputs.json")
    _require(set(_members(inventory, "image_inputs.json")) == set(IMAGE_SOURCES),
             f"image_inputs.json must list exactly {IMAGE_SOURCES}")
    _require(_digest(inventory.get("sections")) == _digest(image_input_sections(read.json)),
             "image_inputs.json differs from the staging manifests and the extracted grids")


def _deterministic(manifest, arm):
    # Same rule as Phase 3 run.deterministic.
    return manifest["arms"][arm] == "control" or arm.startswith("ridge_") or arm == "cosine"


def _seed_groups(manifest, arm):
    seeds = PROTOCOL["phase3"]["seeds"]
    return [seeds] if _deterministic(manifest, arm) else [[s] for s in seeds]


def _pilot_inputs(read):
    return read.json("phase3_shootout/gpu_pilot_report.json")["inputs_sha256"]


def _check_checkpoints(read, manifest):
    """Check the archived Phase 3 inventory and return the digest of its HEST inputs."""
    inputs = _digest(read.json("inputs.json"))
    _require(inputs == _pilot_inputs(read), "inputs.json differs from the pinned pilot")
    checkpoints = read.json("phase3_checkpoints.json")
    done = {f"done/{f}_{a}.json" for f in range(manifest["folds"]) for a in manifest["arms"]}
    _require(set(_members(checkpoints, "phase3_checkpoints.json")) == done
             and checkpoints.get("inputs_sha256") == inputs, "phase3_checkpoints.json has other members")
    return inputs


def _check_oof(read, manifest, arms, inputs, name="hest_oof", archived=True):
    """Rebuild each T from its OOF members. Returns (inventory, {(arm, fold, seed): prediction digest}).

    archived=True also matches every member to the Phase 3 checkpoints. The corrected V2 source has
    other training rows, so its members are checked against their own manifest instead.
    """
    p3, rows, predictions = PROTOCOL["phase3"], manifest["rows"], {}
    oof = read.real(name + ".json")
    paths = {(a, f): f"{name}/{a}_{f}.json" for a in arms for f in range(manifest["folds"])}
    _require(set(_members(oof, name + ".json")) == set(paths.values()), f"{name}.json has other members")
    _require(oof.get("synthetic") is False and _is_digest(oof.get("bank_sha256"))
             and _digest(oof.get("grid")) == _digest(p3["grid"])
             and oof.get("temperature_weight") == p3["temperature_weight"], f"{name}.json has other settings")
    for arm in arms:
        curves = []
        for fold in range(manifest["folds"]):
            path = paths[arm, fold]
            if archived:
                saved = read.json(f"done/{fold}_{arm}.json")
                checksum = saved.pop("checksum", None)
                _require(checksum == _digest(saved) and saved["code"] == p3["code_sha256"]
                         and saved["manifest"] == p3["manifest_sha256"] and saved["inputs"] == inputs,
                         f"done/{fold}_{arm}.json is not a checkpoint of the pinned run")
                audit = {a["seed"]: a for a in saved["audit"][-len(p3["seeds"]):]}
            member = read.real(path)
            held = [i for i, r in enumerate(rows) if r["fold"] == fold]
            train = [i for i, r in enumerate(rows)
                     if r["fold"] != fold and r["fold"] not in manifest["holdout"]]
            _require(_digest([member["train"], member["held"]]) == _digest([train, held]),
                     f"{path} has other fold members")
            fits = member["fits"]
            _require([f["seeds"] for f in fits] == _seed_groups(manifest, arm), f"{path} has other seeds")
            if not archived:
                _check_corrected_member(member, path, arm, len({rows[i]["component_id"] for i in train}))
            for fit in fits:
                for seed in fit["seeds"]:
                    predictions[arm, fold, seed] = fit["prediction_sha256"]
                    _require(not archived or (
                             audit[seed]["prediction_sha256"] == fit["prediction_sha256"]
                             and audit[seed]["penalty"] == fit["penalty"]
                             and audit[seed]["p_ref"] == member["p_ref"]),
                             f"{path} differs from the Phase 3 audit")
                _require([s[0] for s in fit["scores"]] == [rows[i]["component_id"] for i in held]
                         and all(len(s[1]) == len(p3["grid"]) for s in fit["scores"]),
                         f"{path} does not score every held section once")
                curves += [tuple(s) for s in fit["scores"]] * len(fit["seeds"])
        fit = oof["winners"][arm]
        t, curve = metrics.select_temperature(curves, p3["grid"])
        _require(fit.get("prediction_sha256_verified") is True and fit["T"] == t
                 and np.allclose(fit["curve"], curve, rtol=0, atol=1e-12),
                 f"{name}.json does not follow from its members for {arm}")
    return oof, predictions


def _check_corrected_member(member, path, arm, components):
    """Check the reference, penalties and inner groups that no archived audit covers."""
    p3 = PROTOCOL["phase3"]
    p = np.asarray(member["p_ref"], float)
    _require(p.shape == (p3["panel_size"],) and np.isfinite(p).all() and (p > 0).all()
             and abs(p.sum() - 1) <= 1e-12, f"{path} has an invalid reference")
    ridge = arm.startswith("ridge_")
    # Phase 3 records component positions within the training split, not names.
    inner = [g.tolist() for g in np.array_split(np.arange(components), min(3, components))] if ridge else []
    for fit in member["fits"]:
        _require(_is_digest(fit["prediction_sha256"])
                 and (fit["penalty"] in p3["ridge_grid"] if ridge else fit["penalty"] is None)
                 and fit.get("inner") == inner, f"{path} has another penalty or inner split")


def _check_fits(read, manifest, arms, symbols, inputs, name="hest_fits", sections=None):
    """Check the final fits and return {cohort: p_ref}."""
    p3 = PROTOCOL["phase3"]
    fits = read.real(name + ".json")
    expected = {f"{name}/{a}_seed{s[0]}.pt": (a, s) for a in arms for s in _seed_groups(manifest, a)}
    expected |= {f"{name}/separable_{c}.pt": ("separable", p3["seeds"]) for c in symbols}
    info = {f["path"]: f for f in fits["fits"]}
    _require(set(_members(fits, name + ".json")) == set(info) == set(expected)
             and len(fits["fits"]) == len(info)
             and all((info[p]["arm"], info[p]["seeds"]) == v for p, v in expected.items()),
             f"{name}.json does not list exactly the required fits")
    _require(fits.get("synthetic") is False and fits.get("n_sections") == (sections or p3["sections"])
             and fits.get("inputs_sha256") == inputs, f"{name}.json used other HEST inputs")
    for path, f in info.items():
        if f["arm"] == "separable":
            _require(f["alpha"] == 100 and path == f"{name}/separable_{f['cohort']}.pt",
                     f"{path} has another penalty or cohort")
        else:
            _require(f.get("parity_verified") is True, f"{path} has no parity check")
            _require(not f["arm"].startswith("ridge_") or f["alpha"] in p3["ridge_grid"],
                     f"{path} has another penalty")
    refs = {}
    _require(set(fits["references"]) == set(symbols), f"{name}.json needs both references")
    for cohort, ref in fits["references"].items():
        p = np.asarray(ref["p_ref"], float)
        _require(ref["panel_sha256"] == _digest(symbols[cohort]) and p.shape == (len(symbols[cohort]),)
                 and np.isfinite(p).all() and (p > 0).all() and abs(p.sum() - 1) <= 1e-12,
                 f"{name}.json has an invalid {cohort} reference")
        refs[cohort] = p
    return refs


def _check_hest(read, manifest, winners, symbols):
    """Rebuild each winner's T from its OOF members. Match them to the Phase 3 checkpoints."""
    arms, inputs = sorted(set(winners.values())), _check_checkpoints(read, manifest)
    oof, _ = _check_oof(read, manifest, arms, inputs)
    refs = _check_fits(read, manifest, arms, symbols, inputs)
    return {a: oof["winners"][a]["T"] for a in arms}, refs


def _check_predictions(read, manifest, winners, temperatures, refs, symbols, units, slots=None):
    """Reconcile every logical key with its file. Returns the reconciled keys and file count."""
    slots = slots or PROTOCOL["comparators"]
    seen, files, seeds = set(), 0, PROTOCOL["phase3"]["seeds"]
    for cohort, grids in expected_grids().items():
        name, genes = f"predictions_{cohort}.json", len(symbols[cohort])
        inventory = read.real(name)
        records = inventory.get("records")
        _require(inventory.get("synthetic") is False
                 and inventory.get("provenance") == PROTOCOL["cohorts"][cohort]["provenance"]
                 and isinstance(records, list), f"{name} has other metadata")
        table = {}
        for r in records:
            for seed in r["seeds"]:
                key = r["grid"], r["arm"], seed
                _require(type(seed) is int and key not in table, f"{name} repeats {key}")
                table[key] = r
        expected = {(g, slot, s) for g in grids for slot in slots for s in seeds}
        gaps = sorted(expected ^ set(table), key=str)
        _require(not gaps, f"{name} has {len(gaps)} missing or unexpected keys, for example {gaps[:1]}")
        _require({r["path"] for r in records} == set(_members(inventory, name))
                 and len({r["path"] for r in records}) == len(records),
                 f"{name} records and members differ")
        panel_sha = _digest(symbols[cohort])
        for r in records:
            grid, slot, path = r["grid"], r["arm"], r["path"]
            keys, controls = units[grid]
            winner = winners.get(slot)
            groups = [seeds] if winner is None else _seed_groups(manifest, winner)
            _require(r["seeds"] in groups and path ==
                     f"preds_{cohort}/{grid.split('/')[1]}/{slot}_seed{r['seeds'][0]}.npz",
                     f"{path} has another name or seed group")
            f = read.npz(path, len(keys) * genes * 8 + 65536,
                         {"rates", "seeds", "T", "prediction_sha256", "unit_keys_sha256", "panel_sha256"})
            R = f["rates"]
            _require(R.dtype == np.float64 and R.shape == (len(keys), genes),
                     f"{path} needs float64 rates for every unit and gene")
            _require(np.isfinite(R).all() and (R > 0).all(), f"{path} needs finite positive rates")
            attrs = dict(prediction_sha256=_array_hash(R), unit_keys_sha256=_digest(keys),
                         panel_sha256=panel_sha)
            for key, value in attrs.items():
                _require(r.get(key) == value and f[key].shape == () and f[key].item() == value,
                         f"{path} has another {key}")
            t = 1.0 if winner is None else temperatures[winner]
            _require(type(r["T"]) in (int, float) and r["T"] == t and f["T"].shape == ()
                     and f["T"].item() == t, f"{path} has another T")
            _require(f["seeds"].dtype.kind == "i" and f["seeds"].tolist() == r["seeds"],
                     f"{path} has other seeds")
            if slot == "separable":
                total = R.sum(1, keepdims=True)
                _require(np.allclose(R / total, refs[cohort], rtol=1e-12, atol=0)
                         and (total >= FLOOR * (1 - 1e-12)).all(),
                         f"{path} does not follow the {cohort} reference")
            else:
                _require((R >= FLOOR).all(), f"{path} is below the rate floor")
            if slot in controls:
                value = np.maximum(controls[slot].astype(float), FLOOR)[:, None]
                _require((R == value).all(), f"{path} does not repeat the image control")
            if slot in EXTERNAL:
                share = r.get("floor_fraction")
                _require(type(share) is float and abs(share - (R == FLOOR).mean()) <= 1e-12
                         and _digest([r.get("imputed_genes"), r.get("panel_coverage")]) == _digest([0, genes]),
                         f"{path} has a wrong floor record or coverage")
        if winners[RULE_A] == winners[RULE_B]:
            for grid in grids:
                for seed in seeds:
                    a, b = (table[grid, slot, seed] for slot in (RULE_A, RULE_B))
                    _require(a["prediction_sha256"] == b["prediction_sha256"] and a["seeds"] == b["seeds"],
                             f"{grid} does not reuse the shared winner")
        seen |= set(table)
        files += len(records)
    _require(seen == expected_keys(slots), "The predictions do not cover the register")
    return len(seen), files


def _check_production(root, hashes, trusted_public_key_pem, external_pins=None):
    """Reject synthetic, incomplete or inconsistent evidence in a release with checked digests."""
    read, version = _Frozen(root, hashes), _release_version(hashes)
    try:
        # Every inventory, so a marker cannot hide in one that has no deeper check.
        for name in _freeze_lists(version)["inventories"]:
            read.real(name)
        _require((AMENDMENT_V2 if version == 2 else AMENDMENT) in hashes,
                 f"A V{version} release needs its own signed catalog amendment")
        manifest = read.json("phase3_shootout/MANIFEST_V1.json")
        winners = _check_design(read.json("phase4_protocol.json"))["winners"]
        weights, specs = _check_execution(read, external_pins)
        symbols, omitted = {}, {}
        for cohort in PROTOCOL["cohort_order"]:
            assay, catalogs = check_assay(read.json, cohort, trusted_public_key_pem)
            _require(assay["reader_sha256"] == hashes["phase4_catalogs.py"],
                     f"assay_{cohort}.json came from another catalog reader")
            panel = check_panel(read.json, cohort, catalogs, manifest)
            symbols[cohort], omitted[cohort] = panel["symbols"], len(panel["omissions"])
            coverage = read.json(panel_paths(cohort)[1])
            for model in EXTERNAL:
                spec = specs[model + "_vocab"]
                _require(coverage[model]["vocabulary_file_sha256"] == spec["sha256"]
                         and spec.get("genes", coverage[model]["vocabulary"]) == coverage[model]["vocabulary"],
                         f"panel_{cohort}.json used another {model} vocabulary")
        slots = None
        if version == 2:
            winners, slots = dict(WINNERS_V2), PROTOCOL_V2["comparators"]
            temperatures, refs = _check_hest_v2(read, manifest, symbols)
        else:
            temperatures, refs = _check_hest(read, manifest, winners, symbols)
        units, differ = _check_units(read, weights)
        keys, files = _check_predictions(read, manifest, winners, temperatures, refs, symbols, units, slots)
        if version == 2:
            _check_image_inputs(read)
            _check_distinct_comparator(read)
    except FreezeError:
        raise
    except Exception as error:  # Any malformed record must refuse the release.
        raise FreezeError(f"Malformed production evidence: {type(error).__name__}: {error}") from error
    out = dict(prediction_keys=keys, prediction_files=files, grids=len(units),
               panel_genes={c: len(s) for c, s in symbols.items()}, omitted_genes=omitted,
               f2_sections_that_differ=differ, external_pins_checked=external_pins is not None)
    if version == 2:
        out.update(protocol_version=2, recipes=winners, source_sections=len(_kept_ids(manifest)))
    return out


def verify_production_release(release_root, trusted_public_key_pem, *, external_pins=None, signed=True,
                              version=None):
    """Require real, complete and mutually consistent evidence. Raises ValueError on any failure.

    signed=True also verifies the signed freeze and the release authorization. Use signed=False
    once before signature, on a root without control files: the result then authorizes nothing.
    The trusted key must also have signed the catalog amendment. external_pins optionally gives
    the seven expected external file digests from a source outside the release.
    A V2 release is recognized by its files. Pass version=2 to refuse a V1 release.
    """
    _require(version in (None, 1, 2), "Unknown protocol version")
    if version is not None:
        found = _release_version(_scan(_release_root(release_root)))
        _require(found == version, f"This is a V{found} release, not V{version}")
    if signed:
        out, hashes = _verify_freeze(release_root, trusted_public_key_pem)
        root = _release_root(release_root)
    else:
        _public_key(trusted_public_key_pem)
        root = _release_root(release_root)
        present = _scan(root)
        _require(not present & set(CONTROL), "signed=False needs a root without control files")
        hashes = _release_hashes(root, present)
        out = dict(files=len(hashes), authorized_release=False)
    out["production"] = _check_production(root, hashes, trusted_public_key_pem, external_pins)
    return out


# ---------------------------------------------------------------- 8. V2: comparator C and one family
#
# A and B are the unchanged V1 winners and share one prediction. C is a registered comparator, not a
# Rule B winner. Everything below reads phase4_protocol_v2.json. V1 results stay separate.

WINNERS_V2 = dict(PROTOCOL_V2["winners"], **{RULE_C: PROTOCOL_V2[RULE_C]}) if PROTOCOL_V2 else {}
SLOTS_V2 = tuple(PROTOCOL_V2["comparators"]) if PROTOCOL_V2 else ()
SPATIAL = ("G_const", "G_shuffled", "Local", "Spatial")
MOMENTS = ("cov", "contrast")


def resolve_composition_comparator(selection):
    """Apply the registered rule to the archived development vectors and require the registered ID."""
    rule = PROTOCOL_V2["comparator_rule"]
    _require(selection.get("rule_A") == selection.get("rule_B") == rule["baseline"]
             and selection.get("advance") is False, "selection.json has another V1 outcome")
    width = 3 + len(PROGRAM_SETS)
    vectors = selection["selection_only"]
    _require(all(len(v) == width and np.isfinite(v).all() for v in vectors.values()),
             "selection.json has invalid development vectors")
    base = vectors[rule["baseline"]]
    kept = [k for k, v in vectors.items()
            if v[1] >= base[1] + rule["retain"]["G"] and v[2] >= base[2] + rule["retain"]["panel_r"]]
    _require(kept, "No arm meets the comparator rule")
    found = min(kept, key=lambda k: (-vectors[k][1], k))
    _require(found == rule["expected"] == WINNERS_V2[RULE_C],
             "The comparator rule does not give the registered composition_comparator")
    _require(_digest(selection) == PROTOCOL_V2["pins"]["phase3"]["selection.json"]["canonical"],
             "selection.json differs from the archived Phase 3 selection")
    return found


def _kept_ids(manifest):
    return [r["id"] for r in manifest["rows"] if r["id"] not in PROTOCOL_V2["drop_ids"]]


def corrected_source(manifest, inputs):
    """Rebuild (MANIFEST_V2, inputs_v2, source_correction) from the archived 389-section records."""
    plan, rows = PROTOCOL_V2["source_correction"], manifest["rows"]

    def files(section):
        folder = f"{manifest['cache']}sections/{section}/"
        return [folder + n for n in ("meta.json", "features.npz", "units.npz", section + ".h5ad")]

    rna = {r["id"]: inputs[files(r["id"])[-1]] for r in rows}
    for p in plan["pairs"]:
        _require(rna[p["dropped"]] == rna[p["retained"]] == p["h5ad_sha256"],
                 f"{p['dropped']} does not duplicate {p['retained']}")
    ids = _kept_ids(manifest)
    kept = [r for r in rows if r["id"] in set(ids)]
    components = {r["component_id"] for r in kept}
    _require(len(kept) == len({rna[i] for i in ids}) == plan["sections"]
             and len(components) == len({(r["component_id"], r["fold"]) for r in kept}) == plan["components"],
             "The corrected source has another size or a duplicate")
    subset = {k: inputs[k] for i in ids for k in files(i)}
    corrected = dict(manifest, rows=kept, inputs=_digest(subset), source_version=2)
    corrected.pop("sha256")
    corrected["sha256"] = _digest(corrected)
    _require((corrected["sha256"], corrected["inputs"]) ==
             (plan["MANIFEST_V2_sha256"], plan["inputs_v2_sha256"]), "The corrected source differs from its pin")
    correction = dict(
        pairs=[{k: p[k] for k in ("dropped", "retained", "h5ad_sha256")} for p in plan["pairs"]],
        retained_ids=ids, n_components=len(components), original_manifest_sha256=manifest["sha256"],
        original_inputs_sha256=_digest(inputs), manifest_sha256=corrected["sha256"],
        inputs_sha256=corrected["inputs"])
    return corrected, subset, correction


def _check_v2_sources(read, hashes, winners, selection, manifest):
    """Check the V2 registration, the comparator and the source correction of a release."""
    pins = PROTOCOL_V2["pins"]
    _check_design_v2(read("phase4_protocol_v2.json"))
    _require(hashes["PHASE4_PROTOCOL_V2.md"] == TEXT_V2, "PHASE4_PROTOCOL_V2.md differs from its pin")
    name = "test_phase4_protocol.py"
    _require(hashes[name] == pins["v1"][name], f"{name} differs from its V2 pin")
    _require(winners == PROTOCOL_V2["winners"], "V2 needs the archived V1 winner for A and B")
    resolve_composition_comparator(selection)
    inputs = read("inputs.json")
    _require(_digest(inputs) == pins["phase3"]["inputs.json"]["canonical"],
             "inputs.json differs from the archived Phase 3 inventory")
    names = "MANIFEST_V2.json", "inputs_v2.json", "source_correction.json"
    for name, expected in zip(names, corrected_source(manifest, inputs)):
        _require(_digest(read(name)) == _digest(expected), f"{name} is not the registered source correction")


def _check_hest_v2(read, manifest, symbols):
    """Check the archived replay on 389 sections, then the separate calibration and refit on 381."""
    arms, inputs = sorted(set(WINNERS_V2.values())), _check_checkpoints(read, manifest)
    old, archived = _check_oof(read, manifest, arms, inputs)
    corrected, inputs = read.json("MANIFEST_V2.json"), _digest(read.json("inputs_v2.json"))
    new, predictions = _check_oof(read, corrected, arms, inputs, "hest_oof_v2", archived=False)
    # Every training split lost a duplicate, so an unchanged digest shows a fit on the old source.
    _require(new["bank_sha256"] != old["bank_sha256"]
             and not any(archived[k] == v for k, v in predictions.items()),
             "hest_oof_v2.json reuses the uncorrected source")
    refs = _check_fits(read, corrected, arms, symbols, inputs, "hest_fits_v2", len(corrected["rows"]))
    return {a: new["winners"][a]["T"] for a in arms}, refs


def _check_distinct_comparator(read):
    for cohort in PROTOCOL["cohort_order"]:
        used = {}
        for r in read.json(f"predictions_{cohort}.json")["records"]:
            used.setdefault((r["grid"], r["arm"]), set()).add(r["prediction_sha256"])
        _require(not any(used[g, RULE_A] & v for (g, arm), v in used.items() if arm == RULE_C),
                 f"predictions_{cohort}.json reuses Rule A as composition_comparator")


# ---- V2 section scores


def _spatial_scores(C, R, p_ref, T, unit_keys, seed):
    """G_s against the own section mean and against one row shuffle, as in Phase 3 section_scores."""
    C, p_ref, keep, (R,) = _section_inputs(C, p_ref, (R, T))
    keys = list(unit_keys)
    if len(keys) != len(keep) or len(set(keys)) != len(keys):
        raise ValueError("Need one unique key per unit")
    if type(seed) is not int or seed not in PROTOCOL["phase3"]["seeds"]:
        raise ValueError(f"Seed must be one of {PROTOCOL['phase3']['seeds']}")
    kept = [k for k, used in zip(keys, keep) if used]
    order = sorted(range(len(kept)), key=kept.__getitem__)
    C, q = C[order], _composition(R[order], T)
    g = float(metrics.gain(C, q, p_ref)[0])
    const = float(metrics.gain(C, np.broadcast_to(q.mean(0), q.shape), p_ref)[0])
    shuffled = float(metrics.gain(C, np.random.default_rng(seed).permutation(q), p_ref)[0])
    return g, dict(G_const=const, G_shuffled=shuffled)


def _v2_scores(base, C, R, p_ref, T, programs, unit_keys, seed):
    g, out = _spatial_scores(C, R, p_ref, T, unit_keys, seed)
    if not abs(g - base["G_s"]) <= ATOL:
        raise ValueError("G_s depends on the unit order")
    out.update(Local=base["G_s"] - out["G_const"], Spatial=base["G_s"] - out["G_shuffled"])
    C, _, _, (R,) = _section_inputs(C, p_ref, (R, T))
    groups = {k: list(programs[k]) for k in PROGRAM_SETS[:-1]}
    stats = metrics.covariance(*_panel_maps(C, _composition(R, T)), groups,
                               [list(p) for p in programs["near_identical"]])
    out["program_moments"] = {
        name: {side: {k: float(s[side][k]) for k in MOMENTS} for side in ("pred", "obs")}
        for name, s in stats.items()}
    if not np.isfinite([out[k] for k in SPATIAL]).all():
        raise ValueError("Nonfinite spatial score")
    return dict(base, **out)


def score_section_v2(C, R, p_ref, T, programs, *, panel_indices, unit_keys, seed, **kwargs):
    """score_section plus G_const, Local, G_shuffled, Spatial and the ten program moment pairs.

    Local = G_s - G_const. Spatial = G_s - G_shuffled. The shuffle uses the paired seed on the
    positive-panel rows in ascending unit key order, so the row order of the inputs is irrelevant.
    """
    base = score_section(C, R, p_ref, T, programs, panel_indices=panel_indices, **kwargs)
    return _v2_scores(base, C, R, p_ref, T, programs, unit_keys, seed)


def section_record_v2(**kwargs):
    """section_record with the V2 scores. Takes the same arguments."""
    if kwargs["arm"] not in SLOTS_V2:
        raise ValueError(f"Unknown V2 slot {kwargs['arm']}")
    record = section_record(**kwargs)
    record["scores"] = _v2_scores(record["scores"], *(kwargs[k] for k in (
        "C", "R", "p_ref", "T", "programs", "unit_keys", "seed")))
    return record


# ---- V2 cohort scores and the cross-cohort sequence


def _vector_v2(record):
    """Flatten one record and require its derived values to follow from their parts."""
    values, s = _vector(record), record["scores"]
    if not set(SPATIAL) <= set(s) or set(s.get("program_moments", ())) != set(PROGRAM_SETS):
        raise ValueError("A record lacks the V2 scores")
    values.update({k: float(s[k]) for k in SPATIAL})
    for name, m in s["program_moments"].items():
        values.update({f"{side}:{k}:{name}": float(m[side][k]) for side in ("pred", "obs") for k in MOMENTS})
        error = sum(abs(m["pred"][k] - m["obs"][k]) for k in MOMENTS)
        if not abs(error - values[f"error:{name}"]) <= ATOL:
            raise ValueError(f"A record has inconsistent {name} moments")
    if not np.isfinite(list(values.values())).all():
        raise ValueError("Nonfinite score")
    if not (abs(values["G_s"] - values["G_const"] - values["Local"]) <= ATOL
            and abs(values["G_s"] - values["G_shuffled"] - values["Spatial"]) <= ATOL):
        raise ValueError("A record has an inconsistent spatial decomposition")
    return values


def _paired_v2(arms):
    a, c, sep = arms[RULE_A], arms[RULE_C], arms["separable"]
    out = {f"C_minus_A:{k}": c[k] - a[k] for k in c
           if k != "offdiag_raw_r" and not k.startswith(("pred:", "obs:"))}
    out["raw_A_minus_C"] = a["raw_r"] - c["raw_r"]
    out["raw_separable_minus_C"] = sep["raw_r"] - c["raw_r"]
    for k in ("G_s", "panel_r"):
        out[f"C_minus_separable:{k}"] = c[k] - sep[k]
        out[f"B_minus_A:{k}"] = arms[RULE_B][k] - a[k]
    for name in EXTERNAL:
        s = arms[name]
        out[f"{name}_H1"] = s["offdiag_raw_r"] - 0.5 * s["raw_r"]
        out[f"{name}_wrong_minus_correct"] = s["offdiag_raw_r"] - s["raw_r"]
        out[f"{name}_H2"] = s["raw_r"] - s["panel_r_T1"]
    for label, arm in (("A", a), ("C", c)):
        out.update({f"{label}:{k}": arm[k] for k in ("G_s", "G_T1", "G_const", "Local", "Spatial")})
    return out


def _check_v2_arms(table, scores, roster):
    """Check T, the separable zero, the shared A and B prediction, and that C is another prediction."""
    seeds, frozen = PROTOCOL["phase3"]["seeds"], {}
    for arm in SLOTS_V2:
        ts = {float(r["T"]) for (a, _, _), r in table.items() if a == arm}
        allowed = PROTOCOL["phase3"]["grid"] if arm in WINNERS_V2 else [1.0]
        if len(ts) != 1 or not ts <= set(allowed):
            raise ValueError(f"Arm {arm} needs one frozen T from {allowed}")
        frozen[arm], = ts
    if any(abs(v["G_s"] - SCORES["separable_G_s"]) > ATOL for (a, _, _), v in scores.items()
           if a == "separable"):
        raise ValueError("Separable G_s is not zero")
    for section in roster:
        for seed in seeds:
            a, b, c = (table[slot, section, seed] for slot in (RULE_A, RULE_B, RULE_C))
            if any(a[f] != b[f] for f in ("T", "prediction_sha256", "scores")):
                raise ValueError("Rules A and B must reuse one prediction")
            if a["prediction_sha256"] == c["prediction_sha256"]:
                raise ValueError("composition_comparator repeats the Rule A prediction")
    return {k: frozen[k] for k in WINNERS_V2}


def evaluate_cohort_v2(cohort, records, winners=None, analysis="primary", assumptions_met=True):
    """Score one cohort for V2. It decides nothing: evaluate_v2_study applies the fixed sequence.

    records come from section_record_v2 for all eight slots, every rostered section and every seed.
    Nominal p values cover C minus A in both endpoints and the six secondary diagnostics.
    """
    if not isinstance(assumptions_met, bool):
        raise ValueError("assumptions_met must be a bool")
    if winners is not None and dict(winners) != WINNERS_V2:
        raise ValueError("Recipes differ from the V2 registration")
    primary = analysis == "primary" and assumptions_met
    roster = cohort_support(cohort, analysis)
    table = _collect(records, roster, SLOTS_V2, lambda r: r["arm"])
    scores = {k: _vector_v2(r) for k, r in table.items()}
    _check_alignment(table, analysis)
    temperatures = _check_v2_arms(table, scores, roster)

    names, rows = None, []
    for section, (donor, slide) in roster.items():
        for seed in PROTOCOL["phase3"]["seeds"]:
            here = {a: scores[a, section, seed] for a in SLOTS_V2}
            values = _paired_v2(here)
            values.update({f"{a}|{k}": v for a in SLOTS_V2 for k, v in here[a].items()})
            names = names or list(values)
            rows.append((slide, donor, section, seed, [values[k] for k in names]))
    by_slide = aggregate_slides(rows)
    slides = list(by_slide)
    matrix = np.stack([by_slide[s] for s in slides])
    paired = [j for j, k in enumerate(names) if "|" not in k]
    limits = dict(zip(paired, slide_bootstrap(slides, matrix[:, paired]).T.tolist()))
    by_donor, without = equal_donor_sensitivity(rows), leave_one_slide_out(by_slide)
    family = PROTOCOL_V2["inference"]["secondary"]["family"]
    tested = {"C_minus_A:G_s", "C_minus_A:panel_r", *family}
    contrasts, arm_means = {}, {a: {} for a in SLOTS_V2}
    for j, name in enumerate(names):
        column = matrix[:, j]
        if "|" in name:
            arm, metric = name.split("|")
            arm_means[arm][metric] = float(column.mean())
            continue
        contrasts[name] = dict(
            estimate=float(column.mean()),
            p=exact_sign_flip(column) if assumptions_met and name in tested else None,
            ci95=limits[j],
            slides={s: float(v) for s, v in zip(slides, column)},
            slide_signs=dict(positive=int((column > 0).sum()), zero=int((column == 0).sum()),
                             negative=int((column < 0).sum())),
            equal_donor=float(by_donor[j]),
            leave_one_slide_out={s: float(without[s][j]) for s in slides},
        )

    gains = {k: contrasts[f"C_minus_A:{k}"]["estimate"] for k in ("G_s", "panel_r")}
    raw = {
        name: dict(estimate=contrasts[name]["estimate"], C_minus_A=gains,
                   reversal=bool(contrasts[name]["estimate"] > 0 and all(v > 0 for v in gains.values())))
        for name in ("raw_A_minus_C", "raw_separable_minus_C")}
    external = {}
    for name in EXTERNAL:
        correct, wrong = arm_means[name]["raw_r"], arm_means[name]["offdiag_raw_r"]
        report = correct > PROTOCOL["hypotheses"]["H-F3"]["retention_min_raw_exclusive"]
        external[name] = dict(
            mean_correct=correct, mean_wrong=wrong, H1=contrasts[f"{name}_H1"]["estimate"],
            wrong_minus_correct=contrasts[f"{name}_wrong_minus_correct"]["estimate"],
            H2=contrasts[f"{name}_H2"]["estimate"],
            retention_percent=100 * wrong / correct if report else None)
    adjusted = holm_bonferroni({k: contrasts[k]["p"] for k in family}) if primary else {}
    return dict(
        cohort=cohort,
        provenance=PROTOCOL["cohorts"][cohort]["provenance"],
        protocol_version=2,
        analysis=analysis,
        assumptions_met=assumptions_met,
        descriptive_only=not primary,
        winners=dict(WINNERS_V2),
        temperatures=temperatures,
        sections=len(roster),
        slides=slides,
        p_floor=2 / 2 ** len(slides) if assumptions_met else None,
        practical={k: gains[k] >= v
                   for k, v in PROTOCOL_V2["inference"]["practical_gains"].items()},
        raw_reversal=raw,
        external=external,
        spatial={
            **{label: {k: contrasts[f"{label}:{k}"] for k in ("G_s", "G_T1", "G_const", "Local", "Spatial")}
               for label in ("A", "C")},
            "C_minus_A": {k: contrasts[f"C_minus_A:{k}"] for k in ("G_s", "G_T1", "G_const", "Local", "Spatial")},
            "descriptive_only": True},
        programs=_program_table(arm_means, contrasts),
        secondary={k: dict(estimate=contrasts[k]["estimate"], p=contrasts[k]["p"], adj_p=adjusted.get(k),
                           confirmatory=False) for k in family},
        contrasts=contrasts,
        arm_means=arm_means,
    )


def _program_table(arm_means, contrasts):
    """All ten moment pairs and errors, plus the V1 guard as a counterfactual without effect."""
    a, c = arm_means[RULE_A], arm_means[RULE_C]
    sets = {}
    for name in PROGRAM_SETS:
        sets[name] = dict(
            observed={k: a[f"obs:{k}:{name}"] for k in MOMENTS},
            A={k: a[f"pred:{k}:{name}"] for k in MOMENTS},
            C={k: c[f"pred:{k}:{name}"] for k in MOMENTS},
            error_A=a[f"error:{name}"], error_C=c[f"error:{name}"],
            error_C_minus_A=contrasts[f"C_minus_A:error:{name}"]["estimate"])
    limit = PROTOCOL_V2["programs"]["counterfactual_max_error_increase"]
    worse = [k for k, v in sets.items() if not v["error_C_minus_A"] <= limit]
    return dict(sets=sets, counterfactual_zero_tolerance_passed=not worse,
                counterfactual_vetoes=worse, is_veto=False, descriptive_only=True)


STUDY_ANALYSES = {
    "F1": ("primary", "all_16", "small", "dense"),
    "F2": ("primary", "without_GSM8283912", "dense", "dense_without_GSM8283912"),
}


def _study_cohort(cohort, inputs, winners, assumptions_met):
    """Evaluate the supplied analyses of one cohort. Invalid records raise. Absent ones are listed."""
    if inputs is None:
        inputs = {}
    allowed = {*STUDY_ANALYSES[cohort], "swaps"}
    if not isinstance(inputs, dict) or not set(inputs) <= allowed:
        raise ValueError(f"{cohort} inputs must be keyed by {sorted(allowed)}")
    done = {name: evaluate_cohort_v2(cohort, inputs[name], winners, name, assumptions_met)
            for name in STUDY_ANALYSES[cohort] if name in inputs}
    if len({_digest(r["temperatures"]) for r in done.values()}) > 1:
        raise ValueError(f"{cohort} analyses use different temperatures")
    primary = done.pop("primary", None)
    out = dict(
        cohort=cohort, provenance=PROTOCOL["cohorts"][cohort]["provenance"], primary=primary,
        sensitivities=done,
        swaps=evaluate_swaps(cohort, inputs["swaps"], swap_pairs=PROTOCOL_V2["swap_pairs"])
        if "swaps" in inputs else None,
        incomplete=[k for k in (*STUDY_ANALYSES[cohort], "swaps") if k not in inputs])
    if cohort == "F2":
        names = STUDY_ANALYSES["F2"]
        full = primary is not None and set(done) == set(names[1:])
        out["repeat_without_GSM8283912"] = (
            compare_f2_repeat(primary, *(done[k] for k in names[1:])) if full else None)
    return out


def evaluate_v2_study(f1_inputs, f2_inputs, winners=None, *, assumptions_met=True):
    """Apply the locked four-stage sequence: F1 G_s, F1 panel r, F2 G_s, F2 panel r, for C minus A.

    Each input is {analysis: records from section_record_v2}, with the analyses in STUDY_ANALYSES and
    optional "swaps" records for the six V2 pairs. An absent primary analysis stops confirmation at
    its first stage and is reported as incomplete. Any invalid record raises. assumptions_met is one
    bool or {"F1": bool, "F2": bool}. A stage passes with a positive mean and an adjusted p, the
    running maximum of the reached p values, of at most alpha. Nothing after the first failure is
    confirmatory, whatever its p value.
    """
    met = assumptions_met if isinstance(assumptions_met, dict) else dict.fromkeys(("F1", "F2"), assumptions_met)
    if set(met) != {"F1", "F2"} or not all(isinstance(v, bool) for v in met.values()):
        raise ValueError("assumptions_met must be a bool or one bool per cohort")
    cohorts = {c: _study_cohort(c, x, winners, met[c]) for c, x in (("F1", f1_inputs), ("F2", f2_inputs))}
    results = {c: v["primary"] for c, v in cohorts.items()}
    fitted = [r["temperatures"] for v in cohorts.values()
              for r in (v["primary"], *v["sensitivities"].values()) if r]
    if any(t != fitted[0] for t in fitted):
        raise ValueError("The cohorts use different temperatures")

    plan = PROTOCOL_V2["inference"]
    stages, reached, running, stopped = [], True, 0.0, None
    for spec in plan["stages"]:
        r = results[spec["cohort"]]
        c = r["contrasts"][f"C_minus_A:{spec['endpoint']}"] if r else None
        testable = c is not None and c["p"] is not None
        confirmatory = reached and testable
        if confirmatory:
            running = max(running, c["p"])
        passed = bool(confirmatory and c["estimate"] > 0 and running <= plan["alpha"])
        stages.append(dict(
            stage=spec["stage"], cohort=spec["cohort"], accession=spec["accession"],
            provenance=spec["provenance"], contrast=spec["contrast"], endpoint=spec["endpoint"],
            estimate=c["estimate"] if c else None, p=c["p"] if c else None,
            adj_p=running if confirmatory else None, confirmatory=confirmatory, passed=passed,
            label="incomplete" if c is None else "confirmatory" if confirmatory else "descriptive"))
        if reached and not passed:
            stopped = spec["stage"]
        reached = passed
    ok = {s["stage"] for s in stages if s["passed"]}
    claims = {k: set(v) <= ok for k, v in plan["claims"].items()}
    for cohort, r in results.items():
        if r:
            status = [s for s in stages if s["cohort"] == cohort]
            for item in r["raw_reversal"].values():
                item["composition_gains_confirmed"] = all(s["passed"] for s in status)
    return dict(
        protocol_version=2,
        design_sha256=DESIGN_V2,
        alpha=plan["alpha"],
        winners=dict(WINNERS_V2),
        v1_outcome=dict(PROTOCOL_V2["v1_outcome"]),
        stages=stages,
        stopped_at_stage=stopped,
        claims=claims,
        local_claim=None,
        cohorts=cohorts,
        pooled=False,
    )
