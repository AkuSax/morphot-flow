"""Deterministic matched-draw generator and split manifest builder (s03).

Pure functions; no real data access, no private donor identifiers, and no RNA outcomes.
Reuses ``phase2.b1.splits`` for canonical balanced-set enumeration, cyclic outer folds,
and inverse-frequency donor test weights.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from phase2.b1.splits import balanced_sets, donor_weights, nested_pairs, outer_folds
from phase2.production.types import (
    PAIRING_MODES,
    PROTOCOL_RULES,
    SPLIT_SCHEMES,
    sha256_json,
    validate_nonempty_token,
)

__all__ = [
    "MatchedDrawPair",
    "OuterFoldPlan",
    "SplitManifest",
    "generate_matched_draws_for_pool",
    "build_split_manifest",
]


def _validate_seed(value: int, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or not (0 <= value < 2**32):
        raise ValueError(f"{name} must be an integer in [0, 2**32)")
    return value


def _canonicalize_pool(values: Sequence[str], name: str) -> tuple[str, ...]:
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        raise ValueError(f"{name} must be a sequence of donor ID strings")
    cleaned = [validate_nonempty_token(v, name) for v in values]
    if len(set(cleaned)) != len(cleaned):
        raise ValueError(f"{name} contains duplicate donor IDs")
    return tuple(sorted(cleaned))


def _derive_seed(base_seed: int, *indices: int) -> int:
    acc = int(base_seed)
    for idx in indices:
        acc = (acc * 1_000_003 + int(idx) * 9_973 + 17) % (2**32)
    return int(acc)


def _inclusion_stats(counts: Mapping[str, int]) -> dict[str, float | int]:
    vals = list(counts.values())
    if not vals:
        return {"min": 0, "max": 0, "range": 0, "mean": 0.0, "var": 0.0}
    arr = np.asarray(vals, dtype=np.float64)
    return {
        "min": int(arr.min()),
        "max": int(arr.max()),
        "range": int(arr.max() - arr.min()),
        "mean": float(arr.mean()),
        "var": float(arr.var(ddof=0)),
    }


def _kish_effective_n(weights: Sequence[float]) -> float:
    arr = np.asarray(weights, dtype=np.float64)
    if arr.size == 0 or np.all(arr == 0):
        return 0.0
    s1 = float(np.sum(arr))
    s2 = float(np.sum(arr * arr))
    return (s1 * s1) / s2 if s2 > 0 else 0.0


@dataclass(frozen=True)
class MatchedDrawPair:
    """A single matched ``(set4, set8)`` draw pair with ``set(donors_4) < set(donors_8)``."""

    draw_index: int
    donors_4: tuple[str, ...]
    donors_8: tuple[str, ...]
    draw_seed_used: int

    def __post_init__(self) -> None:
        if not set(self.donors_4) < set(self.donors_8):
            raise ValueError("donors_4 must be a strict subset of donors_8")

    def to_dict(self) -> dict[str, Any]:
        return {
            "draw_index": int(self.draw_index),
            "donors_4": list(self.donors_4),
            "donors_8": list(self.donors_8),
            "draw_seed_used": int(self.draw_seed_used),
        }


@dataclass(frozen=True)
class OuterFoldPlan:
    """Deterministic outer leave-one-pair-out fold plan and its matched draws."""

    fold_index: int
    test_donors: tuple[str, str]
    test_donor_weights: dict[str, float]
    pool_ipf: tuple[str, ...]
    pool_ctrl: tuple[str, ...]
    n_eligible_set4: int
    n_eligible_set8: int
    n_eligible_nested_pairs: int
    matched_draws: tuple[MatchedDrawPair, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "fold_index": int(self.fold_index),
            "test_donors": list(self.test_donors),
            "test_donor_weights": {k: float(v) for k, v in sorted(self.test_donor_weights.items())},
            "pool_ipf": list(self.pool_ipf),
            "pool_ctrl": list(self.pool_ctrl),
            "n_eligible_set4": int(self.n_eligible_set4),
            "n_eligible_set8": int(self.n_eligible_set8),
            "n_eligible_nested_pairs": int(self.n_eligible_nested_pairs),
            "matched_draws": [d.to_dict() for d in self.matched_draws],
        }


@dataclass(frozen=True)
class SplitManifest:
    """Immutable, hash-bound split manifest covering all outer folds and matched draws."""

    split_scheme: str
    pairing_mode: str
    protocol_rule: str
    draw_seed: int
    model_seed: int
    sealed_donors: tuple[str, str] | None
    folds: tuple[OuterFoldPlan, ...]
    donor_inclusion_counts_4: dict[str, int]
    donor_inclusion_counts_8: dict[str, int]
    test_weight_sums: dict[str, float]
    imbalance_metrics: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "split_scheme": self.split_scheme,
            "pairing_mode": self.pairing_mode,
            "protocol_rule": self.protocol_rule,
            "draw_seed": int(self.draw_seed),
            "model_seed": int(self.model_seed),
            "sealed_donors": list(self.sealed_donors) if self.sealed_donors is not None else None,
            "folds": [f.to_dict() for f in self.folds],
            "donor_inclusion_counts_4": {k: int(v) for k, v in sorted(self.donor_inclusion_counts_4.items())},
            "donor_inclusion_counts_8": {k: int(v) for k, v in sorted(self.donor_inclusion_counts_8.items())},
            "test_weight_sums": {k: float(v) for k, v in sorted(self.test_weight_sums.items())},
            "imbalance_metrics": self.imbalance_metrics,
        }

    def digest(self) -> str:
        return sha256_json(self.to_dict())


def _incremental_cost(counts: Mapping[str, int], subset: tuple[str, ...]) -> int:
    """Change in sum-of-squared inclusion counts when adding ``subset``."""
    return sum(2 * counts.get(d, 0) + 1 for d in subset)


def generate_matched_draws_for_pool(
    pool_ipf: Sequence[str],
    pool_ctrl: Sequence[str],
    *,
    n_draws: int = 5,
    draw_seed: int = 0,
    allow_fewer: bool = False,
    prior_counts_4: Mapping[str, int] | None = None,
    prior_counts_8: Mapping[str, int] | None = None,
) -> tuple[MatchedDrawPair, ...]:
    """Generate distinct, balanced, strictly nested ``(set4, set8)`` matched draw pairs.

    Input order is canonicalized (sorted) so outputs are strictly invariant to irrelevant
    donor list permutations. Under Option A (``5/4`` pool), all 5 distinct 8-donor sets
    are used with 5 distinct nested 4-donor sets minimizing donor inclusion variance.
    Under Option B (``6/5`` pool), 5 distinct 8-donor sets and 5 distinct nested 4-donor
    sets are chosen greedily to minimize donor inclusion variance with seeded tie-breaking.
    """
    _validate_seed(draw_seed, "draw_seed")
    if isinstance(n_draws, bool) or not isinstance(n_draws, int) or n_draws < 1:
        raise ValueError("n_draws must be a positive integer")

    ipf_sorted = _canonicalize_pool(pool_ipf, "pool_ipf")
    ctrl_sorted = _canonicalize_pool(pool_ctrl, "pool_ctrl")
    overlap = set(ipf_sorted) & set(ctrl_sorted)
    if overlap:
        raise ValueError(f"pool_ipf and pool_ctrl overlap: {sorted(overlap)!r}")

    if len(ipf_sorted) < 2 or len(ctrl_sorted) < 2:
        raise ValueError("infeasible pool for k=4: need at least 2 IPF and 2 Control donors")
    if len(ipf_sorted) < 4 or len(ctrl_sorted) < 4:
        raise ValueError("infeasible pool for k=8: need at least 4 IPF and 4 Control donors")

    sets4 = balanced_sets(ipf_sorted, ctrl_sorted, 4)
    sets8 = balanced_sets(ipf_sorted, ctrl_sorted, 8)
    max_possible = min(len(sets4), len(sets8))
    if max_possible < n_draws and not allow_fewer:
        raise ValueError(
            f"pool provides at most {max_possible} distinct matched pairs "
            f"(sets4={len(sets4)}, sets8={len(sets8)}), fewer than requested n_draws={n_draws}"
        )
    target = min(n_draws, max_possible)

    rng = np.random.default_rng(draw_seed)
    prio8 = rng.permutation(len(sets8)).tolist()
    prio4 = rng.permutation(len(sets4)).tolist()

    all_donors = ipf_sorted + ctrl_sorted
    counts8: dict[str, int] = {d: int(prior_counts_8.get(d, 0)) if prior_counts_8 else 0 for d in all_donors}
    counts4: dict[str, int] = {d: int(prior_counts_4.get(d, 0)) if prior_counts_4 else 0 for d in all_donors}

    # Step 1: Select ``target`` distinct 8-donor sets minimizing inclusion sum-of-squares.
    if len(sets8) == target:
        chosen8_idx = sorted(range(len(sets8)), key=lambda i: prio8[i])
    else:
        remaining8 = set(range(len(sets8)))
        chosen8_idx = []
        for _ in range(target):
            best_i = min(
                remaining8,
                key=lambda i: (_incremental_cost(counts8, sets8[i]), prio8[i]),
            )
            remaining8.remove(best_i)
            chosen8_idx.append(best_i)
            for d in sets8[best_i]:
                counts8[d] += 1

    # Step 2: Map each chosen set8 to its eligible nested set4 indices.
    nested_map: list[list[int]] = []
    for idx8 in chosen8_idx:
        s8_set = set(sets8[idx8])
        nested_map.append([idx4 for idx4, s4 in enumerate(sets4) if set(s4) < s8_set])

    # Step 3: Greedily pick distinct nested set4 minimizing inclusion sum-of-squares,
    # ordering constrained set8 entries first if any have tight candidate counts.
    order = sorted(range(target), key=lambda pos: (len(nested_map[pos]), prio8[chosen8_idx[pos]]))
    used4: set[int] = set()
    assigned4: dict[int, int] = {}
    for pos in order:
        candidates = [i for i in nested_map[pos] if i not in used4]
        if not candidates:
            raise ValueError("unable to assign distinct nested set4 for each chosen set8")
        best4 = min(candidates, key=lambda i: (_incremental_cost(counts4, sets4[i]), prio4[i]))
        used4.add(best4)
        assigned4[pos] = best4
        for d in sets4[best4]:
            counts4[d] += 1

    pairs: list[MatchedDrawPair] = []
    for draw_idx in range(target):
        s4 = sets4[assigned4[draw_idx]]
        s8 = sets8[chosen8_idx[draw_idx]]
        pairs.append(
            MatchedDrawPair(
                draw_index=draw_idx,
                donors_4=s4,
                donors_8=s8,
                draw_seed_used=_derive_seed(draw_seed, draw_idx),
            )
        )
    return tuple(pairs)


def _compute_tma_imbalance(
    outer_pairs: Sequence[tuple[str, str]],
    dev_ipf: tuple[str, ...],
    dev_ctrl: tuple[str, ...],
    donor_to_tma: Mapping[str, str],
) -> dict[str, Any]:
    all_dev = dev_ipf + dev_ctrl
    missing = [d for d in all_dev if d not in donor_to_tma]
    if missing:
        raise ValueError(f"donor_to_tma missing entries for donors: {sorted(missing)!r}")

    tma_labels = sorted({str(donor_to_tma[d]) for d in all_dev})
    donor_counts_by_tma = Counter(str(donor_to_tma[d]) for d in all_dev)
    same_tma = sum(1 for a, b in outer_pairs if str(donor_to_tma[a]) == str(donor_to_tma[b]))
    tma_test_appearances: Counter[str] = Counter()
    tma_train_appearances: Counter[str] = Counter()

    all_dev_set = set(all_dev)
    for a, b in outer_pairs:
        tma_test_appearances[str(donor_to_tma[a])] += 1
        tma_test_appearances[str(donor_to_tma[b])] += 1
        for d in all_dev_set - {a, b}:
            tma_train_appearances[str(donor_to_tma[d])] += 1

    total_test_slots = max(1, 2 * len(outer_pairs))
    total_train_slots = max(1, (len(all_dev) - 2) * len(outer_pairs))
    test_shares = {t: tma_test_appearances[t] / total_test_slots for t in tma_labels}
    train_shares = {t: tma_train_appearances[t] / total_train_slots for t in tma_labels}
    max_abs_share_gap = max(abs(test_shares[t] - train_shares[t]) for t in tma_labels) if tma_labels else 0.0

    return {
        "n_tmas": len(tma_labels),
        "tma_donor_counts": {t: int(donor_counts_by_tma[t]) for t in tma_labels},
        "same_tma_test_pairs": int(same_tma),
        "total_test_pairs": int(len(outer_pairs)),
        "same_tma_test_fraction": float(same_tma / len(outer_pairs)) if outer_pairs else 0.0,
        "tma_test_appearances": {t: int(tma_test_appearances[t]) for t in tma_labels},
        "tma_train_appearances": {t: int(tma_train_appearances[t]) for t in tma_labels},
        "tma_test_shares": {t: float(test_shares[t]) for t in tma_labels},
        "tma_train_shares": {t: float(train_shares[t]) for t in tma_labels},
        "max_abs_train_test_share_gap": float(max_abs_share_gap),
    }


def build_split_manifest(
    ipf_donors: Sequence[str],
    ctrl_donors: Sequence[str],
    *,
    split_scheme: str = "option_b",
    pairing_mode: str = "cyclic",
    sealed_pair: tuple[str, str] | None = None,
    draw_seed: int = 0,
    model_seed: int = 17,
    donor_to_tma: Mapping[str, str] | None = None,
    protocol_rule: str = "v2_retain_b19",
    n_draws: int = 5,
) -> SplitManifest:
    """Build a deterministic, hash-bound ``SplitManifest`` across all eligible outer folds.

    ``draw_seed`` and ``model_seed`` are strictly separated: changing ``model_seed`` leaves
    every fold, test weight, matched draw, inclusion count, and imbalance metric bit-identical.
    """
    if split_scheme not in SPLIT_SCHEMES:
        raise ValueError(f"split_scheme must be one of {SPLIT_SCHEMES}")
    if pairing_mode not in PAIRING_MODES:
        raise ValueError(f"pairing_mode must be one of {PAIRING_MODES}")
    if protocol_rule not in PROTOCOL_RULES:
        raise ValueError(f"protocol_rule must be one of {PROTOCOL_RULES}")
    _validate_seed(draw_seed, "draw_seed")
    _validate_seed(model_seed, "model_seed")
    if isinstance(n_draws, bool) or not isinstance(n_draws, int) or n_draws < 1:
        raise ValueError("n_draws must be a positive integer")

    ipf_sorted = _canonicalize_pool(ipf_donors, "ipf_donors")
    ctrl_sorted = _canonicalize_pool(ctrl_donors, "ctrl_donors")
    overlap = set(ipf_sorted) & set(ctrl_sorted)
    if overlap:
        raise ValueError(f"ipf_donors and ctrl_donors overlap: {sorted(overlap)!r}")

    if split_scheme == "option_a":
        if sealed_pair is None:
            if len(ipf_sorted) < 1 or len(ctrl_sorted) < 1:
                raise ValueError("option_a requires at least 1 IPF and 1 Control donor to reserve")
            # Placeholder only for synthetic/mathematical split analysis.
            resolved_sealed: tuple[str, str] | None = (ipf_sorted[0], ctrl_sorted[0])
        else:
            if len(sealed_pair) != 2:
                raise ValueError("sealed_pair must contain exactly 2 donor IDs (1 IPF, 1 Control)")
            a, b = validate_nonempty_token(sealed_pair[0], "sealed_pair[0]"), validate_nonempty_token(
                sealed_pair[1], "sealed_pair[1]"
            )
            if a in ipf_sorted and b in ctrl_sorted:
                resolved_sealed = (a, b)
            elif b in ipf_sorted and a in ctrl_sorted:
                resolved_sealed = (b, a)
            else:
                raise ValueError("sealed_pair must contain exactly 1 donor from ipf_donors and 1 from ctrl_donors")
        dev_ipf = tuple(d for d in ipf_sorted if d != resolved_sealed[0])
        dev_ctrl = tuple(d for d in ctrl_sorted if d != resolved_sealed[1])
    else:
        if sealed_pair is not None:
            raise ValueError("option_b must not declare sealed_pair")
        resolved_sealed = None
        dev_ipf = ipf_sorted
        dev_ctrl = ctrl_sorted

    if pairing_mode == "cyclic":
        raw_pairs = outer_folds(list(dev_ipf), list(dev_ctrl))
    else:
        raw_pairs = [(i, c) for i in dev_ipf for c in dev_ctrl]
    outer_pairs = [(str(a), str(b)) for a, b in raw_pairs]

    fold_weights = donor_weights(outer_pairs)
    weight_sums: dict[str, float] = {}
    for d in dev_ipf + dev_ctrl:
        weight_sums[d] = 0.0
    for w_map in fold_weights:
        for d, w in w_map.items():
            weight_sums[d] += float(w)
    equal_weight_ok = all(abs(v - 1.0) < 1e-12 for v in weight_sums.values())

    cum4: Counter[str] = Counter({d: 0 for d in dev_ipf + dev_ctrl})
    cum8: Counter[str] = Counter({d: 0 for d in dev_ipf + dev_ctrl})

    folds: list[OuterFoldPlan] = []
    unique4_counts: list[int] = []
    unique8_counts: list[int] = []
    all_nested_ok = True

    for fold_idx, ((t_ipf, t_ctrl), w_map) in enumerate(zip(outer_pairs, fold_weights)):
        pool_ipf = tuple(d for d in dev_ipf if d != t_ipf)
        pool_ctrl = tuple(d for d in dev_ctrl if d != t_ctrl)
        s4 = balanced_sets(pool_ipf, pool_ctrl, 4)
        s8 = balanced_sets(pool_ipf, pool_ctrl, 8)
        n_nested = len(nested_pairs(s4, s8))

        fold_seed = _derive_seed(draw_seed, fold_idx)
        draws = generate_matched_draws_for_pool(
            pool_ipf,
            pool_ctrl,
            n_draws=n_draws,
            draw_seed=fold_seed,
            prior_counts_4=cum4,
            prior_counts_8=cum8,
        )
        for draw in draws:
            if not set(draw.donors_4) < set(draw.donors_8):
                all_nested_ok = False
            for d in draw.donors_4:
                cum4[d] += 1
            for d in draw.donors_8:
                cum8[d] += 1

        unique4_counts.append(len({d.donors_4 for d in draws}))
        unique8_counts.append(len({d.donors_8 for d in draws}))

        folds.append(
            OuterFoldPlan(
                fold_index=fold_idx,
                test_donors=(t_ipf, t_ctrl),
                test_donor_weights={str(k): float(v) for k, v in sorted(w_map.items())},
                pool_ipf=pool_ipf,
                pool_ctrl=pool_ctrl,
                n_eligible_set4=len(s4),
                n_eligible_set8=len(s8),
                n_eligible_nested_pairs=n_nested,
                matched_draws=draws,
            )
        )

    appearance_counts = Counter(d for pair in outer_pairs for d in pair)
    all_dev = dev_ipf + dev_ctrl
    raw_appearances = [appearance_counts[d] for d in all_dev]
    weighted_totals = [weight_sums[d] for d in all_dev]

    imbalance: dict[str, Any] = {
        "n_folds": len(folds),
        "n_dev_ipf": len(dev_ipf),
        "n_dev_ctrl": len(dev_ctrl),
        "n_tested_donors": len(all_dev),
        "repeated_test_donors": sum(1 for c in raw_appearances if c > 1),
        "test_appearance_counts": {d: int(appearance_counts[d]) for d in all_dev},
        "kish_n_eff_raw_appearances": float(_kish_effective_n(raw_appearances)),
        "kish_n_eff_weighted": float(_kish_effective_n(weighted_totals)),
        "equal_test_weight_verified": bool(equal_weight_ok),
        "set4_inclusion_stats": _inclusion_stats(cum4),
        "set8_inclusion_stats": _inclusion_stats(cum8),
        "set4_inclusion_stats_ipf": _inclusion_stats({d: cum4[d] for d in dev_ipf}),
        "set4_inclusion_stats_ctrl": _inclusion_stats({d: cum4[d] for d in dev_ctrl}),
        "set8_inclusion_stats_ipf": _inclusion_stats({d: cum8[d] for d in dev_ipf}),
        "set8_inclusion_stats_ctrl": _inclusion_stats({d: cum8[d] for d in dev_ctrl}),
        "unique_set4_per_fold_min": int(min(unique4_counts)) if unique4_counts else 0,
        "unique_set4_per_fold_max": int(max(unique4_counts)) if unique4_counts else 0,
        "unique_set8_per_fold_min": int(min(unique8_counts)) if unique8_counts else 0,
        "unique_set8_per_fold_max": int(max(unique8_counts)) if unique8_counts else 0,
        "all_nested_4_in_8": bool(all_nested_ok),
    }
    if donor_to_tma is not None:
        imbalance["tma_analysis"] = _compute_tma_imbalance(outer_pairs, dev_ipf, dev_ctrl, donor_to_tma)

    return SplitManifest(
        split_scheme=split_scheme,
        pairing_mode=pairing_mode,
        protocol_rule=protocol_rule,
        draw_seed=int(draw_seed),
        model_seed=int(model_seed),
        sealed_donors=resolved_sealed,
        folds=tuple(folds),
        donor_inclusion_counts_4={d: int(cum4[d]) for d in all_dev},
        donor_inclusion_counts_8={d: int(cum8[d]) for d in all_dev},
        test_weight_sums={d: float(weight_sums[d]) for d in all_dev},
        imbalance_metrics=imbalance,
    )
