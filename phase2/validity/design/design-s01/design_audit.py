"""Executable donor manifests, split comparisons, leakage checks, and weighting analysis.

Pure standard-library implementation; never trains an image-to-RNA model, never inspects
outcomes, and never writes real donor or sample identifiers to committed outputs.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
import random
from typing import Iterable, Mapping, Sequence

PRIMARY_GROUPS = ("IPF", "Control")
EXCLUDED_GROUPS = ("Other ILD",)


def build_anonymized_manifest(
    evidence_path: Path,
    evidence_codes_path: Path,
    pseudonym_donor_path: Path,
    primary_only: bool = True,
) -> list[dict]:
    """Join B1 coded evidence with private maps in memory, returning pseudonymized rows only.

    Real identifiers are never returned or persisted by this function.
    """
    evidence = json.loads(evidence_path.read_text(encoding="utf-8"))
    if evidence.get("cohort", {}).get("link_status") != "documented":
        raise ValueError("manifest requires documented link_status")
    ev_codes = json.loads(evidence_codes_path.read_text(encoding="utf-8"))
    donor_map = json.loads(pseudonym_donor_path.read_text(encoding="utf-8"))
    if set(ev_codes) != set(donor_map):
        raise ValueError("evidence_codes and pseudonym_donor_map sample keys differ")

    sample_meta = {row["code"]: row for row in evidence["samples"]}
    rows = []
    for real_sid, bcode in sorted(ev_codes.items(), key=lambda kv: kv[1]):
        meta = sample_meta[bcode]
        tma = int(meta["tma"])
        if tma == 5:
            raise ValueError("TMA5 sample must not enter documented B1 manifest")
        group = str(meta["group"])
        if primary_only and group not in PRIMARY_GROUPS:
            continue
        rows.append(
            {
                "sample": bcode,
                "donor": str(donor_map[real_sid]),
                "tma": tma,
                "group": group,
                "tiles_kept": int(meta["tiles_kept"]),
                "zero_total_tiles": int(meta["zero_total_tiles"]),
                "n_genes": int(meta["panel"]["n_genes"]),
                "panel_passed": bool(meta["panel"]["passed"]),
                "link_status": "documented",
            }
        )
    _validate_manifest_rows(rows)
    return rows


def _validate_manifest_rows(rows: Sequence[dict]) -> None:
    if not rows:
        raise ValueError("empty manifest")
    seen_samples = set()
    donor_groups: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        s = row["sample"]
        if s in seen_samples:
            raise ValueError(f"duplicate sample {s}")
        seen_samples.add(s)
        if row["tma"] not in (1, 2, 3, 4):
            raise ValueError(f"disallowed TMA {row['tma']}")
        if row["tiles_kept"] <= 0:
            raise ValueError(f"non-positive tiles_kept for {s}")
        donor_groups[row["donor"]].add(row["group"])
    mixed = {d: sorted(g) for d, g in donor_groups.items() if len(g) > 1}
    if mixed:
        raise ValueError(f"donor spans multiple diagnosis groups: {mixed}")


def summarize_manifest(rows: Sequence[dict]) -> dict:
    """Summarize donors, samples, tile totals, and TMA span for a manifest."""
    _validate_manifest_rows(rows)
    by_group: dict[str, dict] = {}
    donor_tmas: dict[str, set[int]] = defaultdict(set)
    for row in rows:
        donor_tmas[row["donor"]].add(row["tma"])
    for group in sorted({r["group"] for r in rows}):
        sub = [r for r in rows if r["group"] == group]
        donors = sorted({r["donor"] for r in sub})
        donor_tiles = {d: sum(r["tiles_kept"] for r in sub if r["donor"] == d) for d in donors}
        by_group[group] = {
            "donors": len(donors),
            "samples": len(sub),
            "tiles_kept": sum(r["tiles_kept"] for r in sub),
            "zero_total_tiles": sum(r["zero_total_tiles"] for r in sub),
            "max_sample_tiles": max(r["tiles_kept"] for r in sub),
            "min_sample_tiles": min(r["tiles_kept"] for r in sub),
            "donor_tiles": donor_tiles,
        }
    return {
        "total_donors": len(donor_tmas),
        "total_samples": len(rows),
        "total_tiles_kept": sum(r["tiles_kept"] for r in rows),
        "multi_tma_donors": sorted(d for d, t in donor_tmas.items() if len(t) > 1),
        "groups": by_group,
    }


def balanced_sets(ipf: Sequence[str], ctrl: Sequence[str], k: int) -> list[tuple[str, ...]]:
    """All k-donor sets with k/2 donors from each group, sorted lexicographically."""
    if k <= 0 or k % 2:
        raise ValueError("balanced sets require a positive even k")
    h = k // 2
    ipf_s, ctrl_s = sorted(ipf), sorted(ctrl)
    if h > len(ipf_s) or h > len(ctrl_s):
        return []
    return sorted(
        tuple(sorted(a + b))
        for a in combinations(ipf_s, h)
        for b in combinations(ctrl_s, h)
    )


def nested_pairs(small: Sequence[tuple[str, ...]], large: Sequence[tuple[str, ...]]) -> list[tuple[int, int]]:
    """All (i, j) pairs such that small[i] is a subset of large[j]."""
    large_sets = [set(x) for x in large]
    return [
        (i, j)
        for i, s in enumerate(small)
        for j, lset in enumerate(large_sets)
        if set(s) <= lset
    ]


def cyclic_outer_folds(ipf: Sequence[str], ctrl: Sequence[str]) -> list[tuple[str, str]]:
    """Leave-one-pair-out folds covering every donor; smaller group cycles."""
    ipf_s, ctrl_s = sorted(ipf), sorted(ctrl)
    if not ipf_s or not ctrl_s:
        raise ValueError("both groups must be non-empty")
    n = max(len(ipf_s), len(ctrl_s))
    return [(ipf_s[i % len(ipf_s)], ctrl_s[i % len(ctrl_s)]) for i in range(n)]


def all_pairs_outer_folds(ipf: Sequence[str], ctrl: Sequence[str]) -> list[tuple[str, str]]:
    """Cartesian product of all IPF and control donors as outer test pairs."""
    ipf_s, ctrl_s = sorted(ipf), sorted(ctrl)
    if not ipf_s or not ctrl_s:
        raise ValueError("both groups must be non-empty")
    return [(i, c) for i in ipf_s for c in ctrl_s]


def donor_appearance_weights(folds: Sequence[tuple[str, str]]) -> dict:
    """Inverse-frequency fold weights so every tested donor sums to 1."""
    if not folds:
        raise ValueError("folds must be non-empty")
    counts = Counter(d for pair in folds for d in pair)
    per_fold = [{d: 1.0 / counts[d] for d in pair} for pair in folds]
    totals = Counter()
    for mapping in per_fold:
        for d, w in mapping.items():
            totals[d] += w
    return {
        "appearances": dict(sorted(counts.items())),
        "repeated_donors": sum(1 for c in counts.values() if c > 1),
        "max_appearances": max(counts.values()),
        "total_fold_donor_evals": sum(counts.values()),
        "per_fold_weights": per_fold,
        "equal_donor_sums": all(abs(v - 1.0) < 1e-12 for v in totals.values()),
    }


def _pool_stats(pool_ipf: Sequence[str], pool_ctrl: Sequence[str]) -> dict:
    s4 = balanced_sets(pool_ipf, pool_ctrl, 4)
    s8 = balanced_sets(pool_ipf, pool_ctrl, 8)
    pairs = nested_pairs(s4, s8)
    return {
        "pool": [len(pool_ipf), len(pool_ctrl)],
        "sets4": len(s4),
        "sets8": len(s8),
        "matched_pairs": len(pairs),
        "sets4_nested_in_some_8": len({i for i, _ in pairs}),
        "five_distinct_4": len(s4) >= 5,
        "four_vs_eight": len(s8) >= 1,
    }


def compare_schemes(n_ipf: int = 7, n_ctrl: int = 6) -> dict:
    """Compare original, SPLITS.md, Option A, and Option B schemes (cyclic & all-pairs)."""
    if n_ipf < 1 or n_ctrl < 1:
        raise ValueError("group counts must be positive")
    ipf = [f"I{i:02d}" for i in range(n_ipf)]
    ctrl = [f"C{i:02d}" for i in range(n_ctrl)]

    def eval_reserve(n_final: int, n_dev: int, amends_experiment: str) -> dict:
        r = n_final + n_dev
        if r > len(ipf) or r > len(ctrl):
            return {"feasible": False}
        out = _pool_stats(ipf[r:], ctrl[r:])
        out.update(
            {
                "feasible": True,
                "sealed_final": [n_final, n_final],
                "dev_eval": [n_dev, n_dev],
                "folds": 1,
                "eval_donors": 2 * r,
                "tuning_rule": "development donors only",
                "amends_experiment": amends_experiment,
            }
        )
        return out

    def eval_cv(
        cv_ipf: Sequence[str],
        cv_ctrl: Sequence[str],
        inner_dev: bool,
        pairing: str,
        sealed_final: list[int],
        amends_experiment: str,
    ) -> dict:
        folds = (
            cyclic_outer_folds(cv_ipf, cv_ctrl)
            if pairing == "cyclic"
            else all_pairs_outer_folds(cv_ipf, cv_ctrl)
        )
        w = donor_appearance_weights(folds)
        per_fold = []
        for t_i, t_c in folds:
            rest_i = [d for d in cv_ipf if d != t_i]
            rest_c = [d for d in cv_ctrl if d != t_c]
            if inner_dev:
                rest_i, rest_c = rest_i[1:], rest_c[1:]
            per_fold.append(_pool_stats(rest_i, rest_c))
        if not all(p == per_fold[0] for p in per_fold):
            raise ValueError("non-uniform fold pool counts")
        out = dict(per_fold[0])
        out.update(
            {
                "feasible": True,
                "sealed_final": sealed_final,
                "inner_dev": inner_dev,
                "pairing": pairing,
                "folds": len(folds),
                "cv_eval_donors": len(cv_ipf) + len(cv_ctrl),
                "eval_donors": len(cv_ipf) + len(cv_ctrl) + sum(sealed_final),
                "repeated_donors": w["repeated_donors"],
                "max_appearances": w["max_appearances"],
                "total_fold_donor_evals": w["total_fold_donor_evals"],
                "equal_donor_sums": w["equal_donor_sums"],
                "tuning_rule": (
                    "inner dev pair from fold training pool only"
                    if inner_dev
                    else "fixed settings or inner tuning strictly inside selected training set"
                ),
                "amends_experiment": amends_experiment,
            }
        )
        return out

    return {
        "cohort": [n_ipf, n_ctrl],
        "reserve22": eval_reserve(2, 2, "none (original EXPERIMENT.md)"),
        "reserve11": eval_reserve(1, 1, "reduces final and dev reservation from 2+2 to 1+1 per group"),
        "reserve11_final_only_then_cv_inner_dev": eval_cv(
            ipf[1:], ctrl[1:], True, "cyclic", [1, 1],
            "reduces final reservation to 1+1; replaces fixed dev set with outer CV + inner dev pair",
        ),
        "nested_cv_inner_dev": eval_cv(
            ipf, ctrl, True, "cyclic", [0, 0],
            "removes sealed final cohort; uses outer CV + inner dev pair on all 13 donors",
        ),
        "option_a_cyclic": eval_cv(
            ipf[1:], ctrl[1:], False, "cyclic", [1, 1],
            "reduces final reservation to 1+1; replaces fixed dev set with outer CV; no inner dev pair",
        ),
        "option_a_all_pairs": eval_cv(
            ipf[1:], ctrl[1:], False, "all_pairs", [1, 1],
            "same as option_a_cyclic but evaluates all 30 IPF-control test pairs",
        ),
        "option_b_cyclic": eval_cv(
            ipf, ctrl, False, "cyclic", [0, 0],
            "removes sealed final cohort; outer cyclic CV on all 13 donors; no inner dev pair",
        ),
        "option_b_all_pairs": eval_cv(
            ipf, ctrl, False, "all_pairs", [0, 0],
            "same as option_b_cyclic but evaluates all 42 IPF-control test pairs",
        ),
    }


def matched_draws(
    pool_ipf: Sequence[str],
    pool_ctrl: Sequence[str],
    n_draws: int = 5,
    seeds: Sequence[int] | None = None,
) -> list[dict]:
    """Generate distinct balanced nested 4-subset-of-8 draws deterministically from seeds.

    Each seed alternates between shuffled IPF and control lists, yielding a nested
    4-donor subset inside an 8-donor set. Duplicate 4-donor sets are skipped so
    returned draws are distinct where possible.
    """
    if n_draws <= 0:
        raise ValueError("n_draws must be positive")
    ipf_s, ctrl_s = sorted(pool_ipf), sorted(pool_ctrl)
    if len(ipf_s) < 4 or len(ctrl_s) < 4:
        raise ValueError("matched 4-vs-8 draws require at least 4 donors per group")
    if seeds is None:
        seed_iter: Iterable[int] = range(0, 10_000)
    else:
        seed_iter = seeds

    seen4: set[tuple[str, ...]] = set()
    draws = []
    for seed in seed_iter:
        rng = random.Random(int(seed))
        pi = list(ipf_s)
        pc = list(ctrl_s)
        rng.shuffle(pi)
        rng.shuffle(pc)
        set4 = tuple(sorted(pi[:2] + pc[:2]))
        set8 = tuple(sorted(pi[:4] + pc[:4]))
        if set4 in seen4:
            continue
        seen4.add(set4)
        draws.append({"seed": int(seed), "set4": set4, "set8": set8})
        if len(draws) == n_draws:
            break
    return draws


class ExposureTracker:
    """Tracks paired donors whose RNA informs fitting, preprocessing, selection, or tuning."""

    ALLOWED_ROLES = ("fit", "preprocess", "select", "early_stop", "tune")

    def __init__(self, eval_donors: Iterable[str], budget: int, sealed_donors: Iterable[str] = ()):
        if budget < 0:
            raise ValueError("budget must be non-negative")
        self.eval_donors = frozenset(eval_donors)
        self.sealed_donors = frozenset(sealed_donors)
        self.budget = int(budget)
        self._events: dict[str, set[str]] = defaultdict(set)

    def record(self, donor: str, role: str) -> None:
        if role not in self.ALLOWED_ROLES:
            raise ValueError(f"unknown exposure role {role}")
        if donor in self.sealed_donors:
            raise ValueError(f"sealed donor {donor} RNA accessed for {role}")
        if donor in self.eval_donors:
            raise ValueError(f"evaluation donor {donor} RNA leaked into {role}")
        projected = set(self._events.keys()) | {donor}
        if len(projected) > self.budget:
            raise ValueError(f"paired donor budget exceeded ({len(projected)} > {self.budget})")
        self._events[donor].add(role)

    def summary(self) -> dict:
        return {
            "budget": self.budget,
            "paired_donors_used": len(self._events),
            "by_donor": {d: sorted(roles) for d, roles in sorted(self._events.items())},
        }


def assemble_split(
    train_donors: Iterable[str],
    eval_donors: Iterable[str],
    donor_of_row: Sequence[str],
    sealed_donors: Iterable[str] = (),
    atlas_donors: Iterable[str] = (),
    atlas_independence: str = "unknown",
) -> dict:
    """Split row indices strictly separating evaluation RNA from model inputs.

    Also checks donor overlap against atlas_donors when provided.
    """
    train = set(train_donors)
    ev = set(eval_donors)
    sealed = set(sealed_donors)
    atlas = set(atlas_donors)
    if train & ev:
        raise ValueError("training and evaluation donors overlap")
    if train & sealed:
        raise ValueError("training and sealed donors overlap")
    if ev & sealed:
        raise ValueError("evaluation and sealed donors overlap")
    if atlas & (ev | sealed):
        raise ValueError("atlas donors overlap with evaluation or sealed donors")
    unknown = (train | ev | sealed) - set(donor_of_row)
    if unknown:
        raise ValueError(f"unknown donor(s): {sorted(unknown)}")
    if atlas_independence not in (
        "overlap_observed",
        "no_observed_overlap",
        "independence_documented",
        "unknown",
    ):
        raise ValueError(f"bad atlas_independence value: {atlas_independence}")
    rows_train = [i for i, d in enumerate(donor_of_row) if d in train]
    rows_eval = [i for i, d in enumerate(donor_of_row) if d in ev]
    return {
        "model_inputs": {"X_train": rows_train, "Y_train": rows_train, "X_query": rows_eval},
        "scoring_only": {"Y_eval": rows_eval},
        "atlas_independence": atlas_independence,
    }


def compute_sample_weights(rows: Sequence[dict], scheme: str) -> dict[str, float]:
    """Return total weight assigned to each sample (summing to 1.0 across rows).

    Schemes:
      - ``equal_tile``: each tile gets 1 / N_tiles.
      - ``equal_group_donor``: equal group, equal donor in group, equal tile in donor.
      - ``equal_group_donor_sample``: equal group, equal donor in group, equal sample in donor,
        equal tile in sample.
      - ``equal_sample_tile``: equal sample across cohort, equal tile in sample.
    """
    _validate_manifest_rows(rows)
    total_tiles = sum(r["tiles_kept"] for r in rows)
    groups = sorted({r["group"] for r in rows})
    n_groups = len(groups)
    donors_in_group: dict[str, list[str]] = {
        g: sorted({r["donor"] for r in rows if r["group"] == g}) for g in groups
    }
    tiles_in_donor: dict[str, int] = defaultdict(int)
    samples_in_donor: dict[str, int] = defaultdict(int)
    for r in rows:
        tiles_in_donor[r["donor"]] += r["tiles_kept"]
        samples_in_donor[r["donor"]] += 1

    weights: dict[str, float] = {}
    for r in rows:
        s, d, g, t = r["sample"], r["donor"], r["group"], r["tiles_kept"]
        if scheme == "equal_tile":
            weights[s] = t / total_tiles
        elif scheme == "equal_group_donor":
            weights[s] = (1.0 / n_groups) * (1.0 / len(donors_in_group[g])) * (t / tiles_in_donor[d])
        elif scheme == "equal_group_donor_sample":
            weights[s] = (1.0 / n_groups) * (1.0 / len(donors_in_group[g])) * (1.0 / samples_in_donor[d])
        elif scheme == "equal_sample_tile":
            weights[s] = 1.0 / len(rows)
        else:
            raise ValueError(f"unknown weighting scheme: {scheme}")
    return weights


def aggregate_donor_shares(rows: Sequence[dict], sample_weights: Mapping[str, float]) -> dict[str, float]:
    """Sum sample weights by donor."""
    totals: dict[str, float] = defaultdict(float)
    for r in rows:
        totals[r["donor"]] += sample_weights[r["sample"]]
    return dict(sorted(totals.items()))


def paired_donor_bootstrap(
    diffs: Sequence[float],
    n_boot: int = 10_000,
    seed: int = 0,
) -> dict:
    """Paired patient bootstrap (mean, 2.5th and 97.5th percentile). Omit CI if n < 2."""
    vals = [float(x) for x in diffs]
    n = len(vals)
    if n == 0:
        return {"n": 0, "mean": None, "ci_low": None, "ci_high": None, "seed": seed, "n_boot": n_boot}
    mean_obs = sum(vals) / n
    if n < 2:
        return {"n": n, "mean": mean_obs, "ci_low": None, "ci_high": None, "seed": seed, "n_boot": n_boot}
    rng = random.Random(int(seed))
    means = []
    for _ in range(int(n_boot)):
        means.append(sum(vals[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    lo_idx = int(0.025 * (n_boot - 1))
    hi_idx = int(0.975 * (n_boot - 1))
    return {
        "n": n,
        "mean": mean_obs,
        "ci_low": means[lo_idx],
        "ci_high": means[hi_idx],
        "seed": int(seed),
        "n_boot": int(n_boot),
    }


def main() -> None:
    root = Path(__file__).resolve().parents[4]
    ev_path = root / "phase2" / "runs" / "b1-s01" / "evidence.json"
    codes_path = root / "local" / "phase2" / "b1-s01" / "evidence_codes_private.json"
    donor_path = root / "local" / "phase2" / "b1-s01" / "pseudonym_donor_map.json"
    rows = build_anonymized_manifest(ev_path, codes_path, donor_path, primary_only=True)
    summary = summarize_manifest(rows)
    schemes = compare_schemes(7, 6)
    weights = {
        name: {
            "sample": compute_sample_weights(rows, name),
            "donor": aggregate_donor_shares(rows, compute_sample_weights(rows, name)),
        }
        for name in ("equal_tile", "equal_group_donor", "equal_group_donor_sample", "equal_sample_tile")
    }
    print(json.dumps({"manifest_summary": summary, "schemes": schemes, "weights": weights}, indent=2))


if __name__ == "__main__":
    main()
