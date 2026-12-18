"""Six-stage Option A -> Option B evaluation schedule and independent design verification.

Pure standard-library module. Offline, deterministic, never trains an image-to-RNA model,
never designates actual sealed donors, and never writes real donor or sample IDs.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import random
from typing import Any, Iterable, Mapping, Sequence

PRIMARY_GROUPS = ("IPF", "Control")

STAGES = (
    "stage_0_uninitialized",
    "stage_1_sealed_pair_selected",
    "stage_2_option_a_development",
    "stage_3_spec_frozen",
    "stage_4_sealed_evaluated_once",
    "stage_5_option_b_sensitivity",
    "stage_6_confirmatory_locked",
)

REQUIRED_FROZEN_FIELDS = (
    "preprocessing",
    "encoder",
    "model_architecture",
    "hyperparameters",
    "weighting",
    "panel_rule",
    "draw_seeds",
    "analysis_rules",
)


class StageGateError(ValueError):
    """Raised when an operation violates the 6-stage evaluation schedule."""


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


class EvaluationSchedule:
    """Enforces the 6-stage Option A -> Option B candidate evaluation schedule.

    Stage 1: Select and seal 1 IPF + 1 Control donor after explicit user approval.
    Stage 2: Conduct Option A development using only the remaining 11 donors.
    Stage 3: Freeze preprocessing, encoder, architecture, hyperparameters, weighting,
             panel rules, draw seeds, and analysis rules.
    Stage 4: Evaluate the sealed pair once.
    Stage 5: Permit Option B (all-13-donor sensitivity) only after Stage 4 completes.
    Stage 6: Prohibit subsequent pipeline selection using Option B if the sealed
             result is retained as confirmatory evidence.
    """

    def __init__(self, ipf_donors: Sequence[str], ctrl_donors: Sequence[str]) -> None:
        self.ipf_donors = tuple(sorted(ipf_donors))
        self.ctrl_donors = tuple(sorted(ctrl_donors))
        if len(set(self.ipf_donors)) != len(self.ipf_donors):
            raise ValueError("duplicate IPF donors")
        if len(set(self.ctrl_donors)) != len(self.ctrl_donors):
            raise ValueError("duplicate Control donors")
        overlap = set(self.ipf_donors) & set(self.ctrl_donors)
        if overlap:
            raise ValueError(f"donors appear in both groups: {sorted(overlap)}")
        if len(self.ipf_donors) < 5 or len(self.ctrl_donors) < 5:
            raise ValueError("Option A schedule requires at least 5 IPF and 5 Control donors")

        self._stage_index = 0
        self._sealed_ipf: str | None = None
        self._sealed_ctrl: str | None = None
        self._dev_donors_used: set[str] = set()
        self._frozen_spec: dict[str, Any] | None = None
        self._freeze_digest: str | None = None
        self._sealed_evaluated_count = 0
        self._sealed_result: dict[str, Any] | None = None
        self._sealed_retained_as_confirmatory = True
        self._option_b_runs: list[dict[str, Any]] = []
        self._pipeline_selections: list[dict[str, Any]] = []
        self._audit_log: list[dict[str, Any]] = []

    @property
    def stage_index(self) -> int:
        return self._stage_index

    @property
    def stage_name(self) -> str:
        return STAGES[self._stage_index]

    @property
    def sealed_pair(self) -> tuple[str, str] | None:
        if self._sealed_ipf is None or self._sealed_ctrl is None:
            return None
        return (self._sealed_ipf, self._sealed_ctrl)

    @property
    def dev_pool(self) -> tuple[tuple[str, ...], tuple[str, ...]]:
        if self.sealed_pair is None:
            raise StageGateError("Stage 1 must seal 1 IPF + 1 Control donor first")
        dev_i = tuple(d for d in self.ipf_donors if d != self._sealed_ipf)
        dev_c = tuple(d for d in self.ctrl_donors if d != self._sealed_ctrl)
        return dev_i, dev_c

    @property
    def freeze_digest(self) -> str | None:
        return self._freeze_digest

    @property
    def sealed_retained_as_confirmatory(self) -> bool:
        return self._sealed_retained_as_confirmatory

    def _log(self, event: str, **meta: Any) -> None:
        self._audit_log.append({"stage": self.stage_name, "event": event, **meta})

    def _check_not_sealed(self, donors: Iterable[str], context: str) -> None:
        if self.sealed_pair is None:
            return
        sealed = set(self.sealed_pair)
        hit = sorted(set(donors) & sealed)
        if hit:
            raise StageGateError(
                f"premature access to sealed donor(s) {hit} during {context}"
            )

    # Stage 1
    def select_and_seal_pair(
        self,
        ipf_donor: str,
        ctrl_donor: str,
        *,
        user_approved: bool,
    ) -> tuple[str, str]:
        if self._stage_index != 0:
            raise StageGateError("Stage 1 can only run once from uninitialized state")
        if not user_approved:
            raise StageGateError("Stage 1 requires explicit user_approved=True")
        if ipf_donor not in self.ipf_donors:
            raise StageGateError("selected IPF donor not in primary IPF cohort")
        if ctrl_donor not in self.ctrl_donors:
            raise StageGateError("selected Control donor not in primary Control cohort")
        self._sealed_ipf = ipf_donor
        self._sealed_ctrl = ctrl_donor
        self._stage_index = 1
        self._log("seal_pair", n_dev_ipf=len(self.ipf_donors) - 1, n_dev_ctrl=len(self.ctrl_donors) - 1)
        return (ipf_donor, ctrl_donor)

    # Stage 2
    def record_option_a_development(
        self,
        donors_accessed: Iterable[str],
        *,
        note: str = "",
    ) -> dict[str, Any]:
        if self._stage_index not in (1, 2):
            raise StageGateError(
                f"Stage 2 Option A development not permitted in {self.stage_name}"
            )
        accessed = set(donors_accessed)
        if not accessed:
            raise StageGateError("donors_accessed must be non-empty")
        self._check_not_sealed(accessed, "Stage 2 Option A development")
        all_primary = set(self.ipf_donors) | set(self.ctrl_donors)
        unknown = sorted(accessed - all_primary)
        if unknown:
            raise StageGateError(f"unknown donor(s) in development access: {unknown}")
        self._dev_donors_used.update(accessed)
        self._stage_index = 2
        self._log("option_a_dev", count=len(accessed), cumulative=len(self._dev_donors_used), note=note)
        return {
            "stage": self.stage_name,
            "donors_used_total": len(self._dev_donors_used),
            "dev_pool_size": len(all_primary) - 2,
        }

    # Stage 3
    def freeze_specification(self, spec: Mapping[str, Any]) -> str:
        if self._stage_index != 2:
            raise StageGateError(
                f"Stage 3 freeze requires completed Stage 2 development (at {self.stage_name})"
            )
        missing = [k for k in REQUIRED_FROZEN_FIELDS if k not in spec or spec[k] in (None, "", [], {})]
        if missing:
            raise StageGateError(f"frozen specification missing required fields: {missing}")
        self._frozen_spec = json.loads(_canonical_json(dict(spec)))
        self._freeze_digest = hashlib.sha256(_canonical_json(self._frozen_spec).encode("utf-8")).hexdigest()
        self._stage_index = 3
        self._log("freeze_spec", digest=self._freeze_digest)
        return self._freeze_digest

    def read_sealed_outcomes(self) -> dict[str, Any]:
        """Guarded reader: blocked prior to Stage 4 and after Stage 4 single read if not yet read."""
        if self._stage_index < 4 or self._sealed_result is None:
            raise StageGateError(
                f"sealed donor outcomes cannot be read at {self.stage_name}"
            )
        return dict(self._sealed_result)

    # Stage 4
    def evaluate_sealed_pair_once(
        self,
        *,
        spec_digest: str,
        outcomes: Mapping[str, Any],
        retain_as_confirmatory: bool = True,
    ) -> dict[str, Any]:
        if self._stage_index < 3:
            raise StageGateError("Stage 4 requires frozen specification (Stage 3)")
        if self._sealed_evaluated_count >= 1:
            raise StageGateError("Stage 4 sealed pair may only be evaluated once")
        if spec_digest != self._freeze_digest:
            raise StageGateError("spec_digest does not match Stage 3 frozen specification")
        sealed = self.sealed_pair
        assert sealed is not None
        if set(outcomes.keys()) != set(sealed):
            raise StageGateError("Stage 4 outcomes must contain exactly the two sealed donors")
        self._sealed_evaluated_count += 1
        self._sealed_result = json.loads(_canonical_json(dict(outcomes)))
        self._sealed_retained_as_confirmatory = bool(retain_as_confirmatory)
        self._stage_index = 4
        self._log(
            "evaluate_sealed_once",
            spec_digest=spec_digest,
            retain_as_confirmatory=self._sealed_retained_as_confirmatory,
        )
        return {
            "stage": self.stage_name,
            "sealed_evaluated_count": self._sealed_evaluated_count,
            "retain_as_confirmatory": self._sealed_retained_as_confirmatory,
            "n_sealed_donors": 2,
            "ci_available": False,
            "note": "n=2 (1 IPF + 1 Control) is descriptive only; paired bootstrap CI omitted.",
        }

    # Stage 5
    def run_option_b_sensitivity(self, *, description: str = "all-13 cyclic CV sensitivity") -> dict[str, Any]:
        if self._stage_index < 4 or self._sealed_evaluated_count != 1:
            raise StageGateError(
                "Stage 5 Option B sensitivity is forbidden until Stage 4 sealed evaluation is complete"
            )
        self._stage_index = max(self._stage_index, 5)
        entry = {
            "run_index": len(self._option_b_runs) + 1,
            "n_donors": len(self.ipf_donors) + len(self.ctrl_donors),
            "role": "sensitivity_only",
            "description": description,
        }
        self._option_b_runs.append(entry)
        self._log("option_b_sensitivity", run_index=entry["run_index"], description=description)
        return dict(entry)

    # Stage 6
    def attempt_pipeline_selection(self, *, source: str, rationale: str = "") -> dict[str, Any]:
        if self._stage_index < 4:
            raise StageGateError("Stage 6 selection check requires Stage 4 completion")
        if source not in ("option_a", "option_b", "external"):
            raise StageGateError(f"unknown selection source: {source}")
        if source == "option_b" and self._sealed_retained_as_confirmatory:
            raise StageGateError(
                "Stage 6 violation: cannot perform pipeline selection using Option B "
                "while retaining the sealed pair result as confirmatory evidence"
            )
        self._stage_index = 6
        rec = {
            "source": source,
            "sealed_retained_as_confirmatory": self._sealed_retained_as_confirmatory,
            "rationale": rationale,
        }
        self._pipeline_selections.append(rec)
        self._log("pipeline_selection", source=source, confirmatory=self._sealed_retained_as_confirmatory)
        return rec

    def downgrade_sealed_to_exploratory(self, *, user_approved: bool, reason: str) -> None:
        if not user_approved:
            raise StageGateError("downgrading sealed confirmatory status requires user_approved=True")
        if self._stage_index < 4:
            raise StageGateError("cannot downgrade sealed result before Stage 4 evaluation")
        if not reason.strip():
            raise StageGateError("reason is required to downgrade sealed result")
        self._sealed_retained_as_confirmatory = False
        self._log("downgrade_sealed_to_exploratory", reason=reason)

    def export_audit_log(self) -> list[dict[str, Any]]:
        return [dict(e) for e in self._audit_log]


# ---------------------------------------------------------------------------
# Independent verification helpers
# ---------------------------------------------------------------------------

def balanced_sets(ipf: Sequence[str], ctrl: Sequence[str], k: int) -> list[tuple[str, ...]]:
    if k <= 0 or k % 2:
        raise ValueError("balanced sets require positive even k")
    h = k // 2
    if h > len(ipf) or h > len(ctrl):
        return []
    return sorted(
        tuple(sorted(a + b))
        for a in combinations(sorted(ipf), h)
        for b in combinations(sorted(ctrl), h)
    )


def verify_combinatorics(n_ipf: int = 7, n_ctrl: int = 6) -> dict[str, Any]:
    """Verify closed-form binomial counts against brute-force enumeration."""
    def check_pool(pi: int, pc: int) -> dict[str, Any]:
        ipf = [f"I{i:02d}" for i in range(pi)]
        ctrl = [f"C{i:02d}" for i in range(pc)]
        s4 = balanced_sets(ipf, ctrl, 4)
        s8 = balanced_sets(ipf, ctrl, 8)
        s8_sets = [set(x) for x in s8]
        matched_enum = sum(1 for a in s4 for b in s8_sets if set(a) <= b)
        unique_nested = sum(1 for a in s4 if any(set(a) <= b for b in s8_sets))

        f_s4 = math.comb(pi, 2) * math.comb(pc, 2)
        f_s8 = math.comb(pi, 4) * math.comb(pc, 4) if (pi >= 4 and pc >= 4) else 0
        f_matched = f_s8 * math.comb(4, 2) * math.comb(4, 2)
        f_nested_per_4 = (
            math.comb(pi - 2, 2) * math.comb(pc - 2, 2) if (pi >= 4 and pc >= 4) else 0
        )
        assert len(s4) == f_s4, f"sets4 mismatch: {len(s4)} != {f_s4}"
        assert len(s8) == f_s8, f"sets8 mismatch: {len(s8)} != {f_s8}"
        assert matched_enum == f_matched, f"matched mismatch: {matched_enum} != {f_matched}"
        return {
            "pool": [pi, pc],
            "sets4": len(s4),
            "sets8": len(s8),
            "matched_pairs": matched_enum,
            "unique_set4_nested_in_some_8": unique_nested,
            "sets8_per_set4": f_nested_per_4,
            "formulas_match_enumeration": True,
        }

    return {
        "cohort": [n_ipf, n_ctrl],
        "reserve22": check_pool(n_ipf - 4, n_ctrl - 4),
        "reserve11": check_pool(n_ipf - 2, n_ctrl - 2),
        "reserve11_final_then_cv_inner_dev": check_pool(n_ipf - 3, n_ctrl - 3),
        "nested_cv_inner_dev": check_pool(n_ipf - 2, n_ctrl - 2),
        "option_a": check_pool(n_ipf - 2, n_ctrl - 2),
        "option_b": check_pool(n_ipf - 1, n_ctrl - 1),
    }


def raw_seed_draws(
    pool_ipf: Sequence[str],
    pool_ctrl: Sequence[str],
    seeds: Sequence[int] = (0, 1, 2, 3, 4),
) -> list[dict[str, Any]]:
    """Generate raw alternating shuffled-group draws for exact seeds (no skipping)."""
    ipf_s, ctrl_s = sorted(pool_ipf), sorted(pool_ctrl)
    if len(ipf_s) < 4 or len(ctrl_s) < 4:
        raise ValueError("need >= 4 donors per group for 4-vs-8 draws")
    out = []
    for seed in seeds:
        rng = random.Random(int(seed))
        pi = list(ipf_s)
        pc = list(ctrl_s)
        rng.shuffle(pi)
        rng.shuffle(pc)
        set4 = tuple(sorted(pi[:2] + pc[:2]))
        set8 = tuple(sorted(pi[:4] + pc[:4]))
        out.append(
            {
                "seed": int(seed),
                "set4": set4,
                "set8": set8,
                "nested": set(set4) <= set(set8),
            }
        )
    return out


def analyze_seed_draws(
    pool_ipf: Sequence[str],
    pool_ctrl: Sequence[str],
    seeds: Sequence[int] = (0, 1, 2, 3, 4),
) -> dict[str, Any]:
    """Inspect uniqueness, repeated 8-donor sets, and donor inclusion frequencies."""
    draws = raw_seed_draws(pool_ipf, pool_ctrl, seeds)
    c4 = Counter(d["set4"] for d in draws)
    c8 = Counter(d["set8"] for d in draws)
    freq4 = Counter(donor for d in draws for donor in d["set4"])
    freq8 = Counter(donor for d in draws for donor in d["set8"])
    all_donors = sorted(list(pool_ipf) + list(pool_ctrl))
    return {
        "seeds": list(seeds),
        "n_draws": len(draws),
        "all_nested": all(d["nested"] for d in draws),
        "n_unique_set4": len(c4),
        "repeated_set4_count": len(draws) - len(c4),
        "n_unique_set8": len(c8),
        "repeated_set8_count": len(draws) - len(c8),
        "max_set4_repeats": max(c4.values()),
        "max_set8_repeats": max(c8.values()),
        "donor_inclusion_k4": {d: freq4.get(d, 0) for d in all_donors},
        "donor_inclusion_k8": {d: freq8.get(d, 0) for d in all_donors},
        "draws": [
            {"seed": d["seed"], "set4": list(d["set4"]), "set8": list(d["set8"])}
            for d in draws
        ],
    }


def analyze_all_folds_seed_draws(
    ipf_donors: Sequence[str],
    ctrl_donors: Sequence[str],
    pairing: str = "cyclic",
    seeds: Sequence[int] = (0, 1, 2, 3, 4),
) -> dict[str, Any]:
    """Check uniqueness and repeated set8 across all outer folds."""
    folds = cyclic_outer_folds(ipf_donors, ctrl_donors) if pairing == "cyclic" else all_pairs_outer_folds(ipf_donors, ctrl_donors)
    fold_reports = []
    for idx, (ti, tc) in enumerate(folds):
        pi = [d for d in sorted(ipf_donors) if d != ti]
        pc = [d for d in sorted(ctrl_donors) if d != tc]
        rep = analyze_seed_draws(pi, pc, seeds)
        fold_reports.append(
            {
                "fold": idx,
                "test_pair": [ti, tc],
                "n_unique_set4": rep["n_unique_set4"],
                "n_unique_set8": rep["n_unique_set8"],
                "repeated_set4_count": rep["repeated_set4_count"],
                "repeated_set8_count": rep["repeated_set8_count"],
            }
        )
    return {
        "pairing": pairing,
        "n_folds": len(folds),
        "folds_with_duplicate_set4": sum(1 for r in fold_reports if r["repeated_set4_count"] > 0),
        "folds_with_duplicate_set8": sum(1 for r in fold_reports if r["repeated_set8_count"] > 0),
        "min_unique_set4": min(r["n_unique_set4"] for r in fold_reports),
        "min_unique_set8": min(r["n_unique_set8"] for r in fold_reports),
        "per_fold": fold_reports,
    }


def cyclic_outer_folds(ipf: Sequence[str], ctrl: Sequence[str]) -> list[tuple[str, str]]:
    ipf_s, ctrl_s = sorted(ipf), sorted(ctrl)
    if not ipf_s or not ctrl_s:
        raise ValueError("both groups must be non-empty")
    n = max(len(ipf_s), len(ctrl_s))
    return [(ipf_s[i % len(ipf_s)], ctrl_s[i % len(ctrl_s)]) for i in range(n)]


def all_pairs_outer_folds(ipf: Sequence[str], ctrl: Sequence[str]) -> list[tuple[str, str]]:
    ipf_s, ctrl_s = sorted(ipf), sorted(ctrl)
    if not ipf_s or not ctrl_s:
        raise ValueError("both groups must be non-empty")
    return [(i, c) for i in ipf_s for c in ctrl_s]


def donor_appearance_weights(folds: Sequence[tuple[str, str]]) -> dict[str, Any]:
    counts = Counter(d for pair in folds for d in pair)
    per_fold = [{d: 1.0 / counts[d] for d in pair} for pair in folds]
    totals: dict[str, float] = defaultdict(float)
    for mapping in per_fold:
        for d, w in mapping.items():
            totals[d] += w
    return {
        "appearances": dict(sorted(counts.items())),
        "repeated_donors": sum(1 for c in counts.values() if c > 1),
        "min_appearances": min(counts.values()),
        "max_appearances": max(counts.values()),
        "total_fold_donor_evals": sum(counts.values()),
        "equal_donor_sums": all(abs(v - 1.0) < 1e-12 for v in totals.values()),
    }


def analyze_pairing_imbalance(
    donor_to_tma: Mapping[str, int],
    ipf_donors: Sequence[str],
    ctrl_donors: Sequence[str],
    pairing: str = "cyclic",
) -> dict[str, Any]:
    """Check donor repetition and same-TMA test-pair co-occurrence under pairing scheme."""
    folds = (
        cyclic_outer_folds(ipf_donors, ctrl_donors)
        if pairing == "cyclic"
        else all_pairs_outer_folds(ipf_donors, ctrl_donors)
    )
    weights = donor_appearance_weights(folds)
    same_tma_pairs = []
    tma_counts = Counter()
    for ti, tc in folds:
        t_i = donor_to_tma[ti]
        t_c = donor_to_tma[tc]
        tma_counts[t_i] += 1
        tma_counts[t_c] += 1
        if t_i == t_c:
            same_tma_pairs.append({"ipf": ti, "ctrl": tc, "tma": t_i})
    return {
        "pairing": pairing,
        "n_folds": len(folds),
        "same_tma_test_pairs": len(same_tma_pairs),
        "same_tma_fraction": len(same_tma_pairs) / len(folds),
        "same_tma_details": same_tma_pairs,
        "tma_test_appearances": dict(sorted(tma_counts.items())),
        **weights,
    }


def compute_sample_weights(rows: Sequence[dict[str, Any]], scheme: str) -> dict[str, float]:
    total_tiles = sum(r["tiles_kept"] for r in rows)
    groups = sorted({r["group"] for r in rows})
    n_groups = len(groups)
    donors_in_group = {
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


def aggregate_donor_shares(rows: Sequence[dict[str, Any]], sample_weights: Mapping[str, float]) -> dict[str, float]:
    totals: dict[str, float] = defaultdict(float)
    for r in rows:
        totals[r["donor"]] += sample_weights[r["sample"]]
    return dict(sorted(totals.items()))


def evaluate_b19_impact(rows: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Compare cohort counts and weights with B19 retained (protocol v2) vs excluded."""
    def summarize(subset: Sequence[dict[str, Any]]) -> dict[str, Any]:
        ipf_d = sorted({r["donor"] for r in subset if r["group"] == "IPF"})
        ctrl_d = sorted({r["donor"] for r in subset if r["group"] == "Control"})
        out: dict[str, Any] = {
            "n_donors_ipf": len(ipf_d),
            "n_donors_ctrl": len(ctrl_d),
            "n_samples": len(subset),
            "total_tiles_kept": sum(r["tiles_kept"] for r in subset),
            "total_zero_total_tiles": sum(r["zero_total_tiles"] for r in subset),
            "weights": {},
        }
        for scheme in ("equal_tile", "equal_group_donor", "equal_group_donor_sample", "equal_sample_tile"):
            sw = compute_sample_weights(subset, scheme)
            dw = aggregate_donor_shares(subset, sw)
            out["weights"][scheme] = {
                "B14": sw.get("B14"),
                "B19": sw.get("B19"),
                "B20": sw.get("B20"),
                "D17_donor": dw.get("D17"),
                "sample_max_min_ratio": max(sw.values()) / min(sw.values()),
                "donor_max_min_ratio": max(dw.values()) / min(dw.values()),
            }
        return out

    retained = [r for r in rows]
    excluded = [r for r in rows if r["sample"] != "B19"]
    return {
        "retain_b19_protocol_v2": summarize(retained),
        "exclude_b19": summarize(excluded),
        "split_counts_unchanged": (
            len({r["donor"] for r in retained if r["group"] == "IPF"})
            == len({r["donor"] for r in excluded if r["group"] == "IPF"})
        ),
    }


def _pearson(x: Sequence[float], y: Sequence[float]) -> float | None:
    n = len(x)
    if n < 2:
        return None
    mx = sum(x) / n
    my = sum(y) / n
    dx = [a - mx for a in x]
    dy = [b - my for b in y]
    vx = sum(a * a for a in dx)
    vy = sum(b * b for b in dy)
    if vx == 0.0:
        return None  # constant truth excluded per PLAN.md
    if vy == 0.0:
        return 0.0  # constant prediction for variable truth -> 0.0 per PLAN.md
    return sum(a * b for a, b in zip(dx, dy)) / math.sqrt(vx * vy)


def patient_level_pcc_endpoint(
    y_true_by_sample: Mapping[str, Sequence[Sequence[float]]],
    y_pred_by_sample: Mapping[str, Sequence[Sequence[float]]],
    sample_to_donor: Mapping[str, str],
) -> dict[str, Any]:
    """Compute original PLAN.md patient-level gene PCC endpoint with degeneracy counts."""
    if set(y_true_by_sample) != set(y_pred_by_sample):
        raise ValueError("sample keys differ between y_true and y_pred")
    donor_sample_scores: dict[str, list[float]] = defaultdict(list)
    sample_results: dict[str, dict[str, Any]] = {}
    total_const_truth = 0
    total_const_pred = 0
    total_zero_total_tiles = 0

    for sid in sorted(y_true_by_sample):
        yt = y_true_by_sample[sid]
        yp = y_pred_by_sample[sid]
        if len(yt) != len(yp):
            raise ValueError(f"row count mismatch for sample {sid}")
        n_rows = len(yt)
        n_genes = len(yt[0]) if n_rows else 0
        zero_tiles = sum(1 for row in yt if all(v == 0.0 for v in row))
        total_zero_total_tiles += zero_tiles
        gene_pccs = []
        c_truth = 0
        c_pred = 0
        for g in range(n_genes):
            col_t = [row[g] for row in yt]
            col_p = [row[g] for row in yp]
            mt = sum(col_t) / n_rows if n_rows else 0.0
            mp = sum(col_p) / n_rows if n_rows else 0.0
            vt = sum((a - mt) ** 2 for a in col_t)
            vp = sum((b - mp) ** 2 for b in col_p)
            if vt == 0.0:
                c_truth += 1
                continue
            if vp == 0.0:
                c_pred += 1
                gene_pccs.append(0.0)
                continue
            val = _pearson(col_t, col_p)
            assert val is not None
            gene_pccs.append(val)
        total_const_truth += c_truth
        total_const_pred += c_pred
        s_pcc = (sum(gene_pccs) / len(gene_pccs)) if gene_pccs else None
        sample_results[sid] = {
            "pcc": s_pcc,
            "defined_genes": len(gene_pccs),
            "const_truth_excluded": c_truth,
            "const_pred_zeroed": c_pred,
            "zero_total_tiles": zero_tiles,
        }
        if s_pcc is not None:
            donor_sample_scores[sample_to_donor[sid]].append(s_pcc)

    donor_scores = {
        d: (sum(donor_sample_scores[d]) / len(donor_sample_scores[d]))
        if donor_sample_scores[d]
        else None
        for d in sorted(set(sample_to_donor[s] for s in y_true_by_sample))
    }
    defined_donors = [v for v in donor_scores.values() if v is not None]
    mean_pcc = (sum(defined_donors) / len(defined_donors)) if defined_donors else None
    return {
        "mean_patient_pcc": mean_pcc,
        "eligible_donors": len(defined_donors),
        "excluded_donors": len(donor_scores) - len(defined_donors),
        "donor_scores": donor_scores,
        "sample_results": sample_results,
        "degeneracy": {
            "const_truth_excluded": total_const_truth,
            "const_pred_zeroed": total_const_pred,
            "zero_total_tiles": total_zero_total_tiles,
        },
    }


def kish_effective_n(weights: Sequence[float]) -> float:
    s1 = sum(weights)
    s2 = sum(w * w for w in weights)
    if s2 == 0.0:
        return 0.0
    return (s1 * s1) / s2


def analyze_sealed_pair_limitations() -> dict[str, Any]:
    """Quantify statistical limits of a 2-donor (1 IPF + 1 Control) sealed test."""
    n = 2
    min_two_sided_sign_test_p = 2.0 * (0.5 ** n)
    return {
        "n_sealed_donors": n,
        "n_per_group": [1, 1],
        "distinct_bootstrap_means": 3,
        "ci_available": False,
        "min_two_sided_sign_test_p": min_two_sided_sign_test_p,
        "assessment": "descriptive_only_not_powered_for_significance",
    }


def load_anonymized_primary_manifest(root: Path) -> list[dict[str, Any]]:
    """Join coded B1 evidence with private maps strictly in memory; returns coded rows only."""
    ev_path = root / "phase2" / "runs" / "b1-s01" / "evidence.json"
    codes_path = root / "local" / "phase2" / "b1-s01" / "evidence_codes_private.json"
    donor_path = root / "local" / "phase2" / "b1-s01" / "pseudonym_donor_map.json"
    evidence = json.loads(ev_path.read_text(encoding="utf-8"))
    ev_codes = json.loads(codes_path.read_text(encoding="utf-8"))
    donor_map = json.loads(donor_path.read_text(encoding="utf-8"))
    sample_meta = {row["code"]: row for row in evidence["samples"]}
    rows = []
    for real_sid, bcode in sorted(ev_codes.items(), key=lambda kv: kv[1]):
        meta = sample_meta[bcode]
        group = str(meta["group"])
        if group not in PRIMARY_GROUPS:
            continue
        rows.append(
            {
                "sample": bcode,
                "donor": str(donor_map[real_sid]),
                "tma": int(meta["tma"]),
                "group": group,
                "tiles_kept": int(meta["tiles_kept"]),
                "zero_total_tiles": int(meta["zero_total_tiles"]),
                "n_genes": int(meta["panel"]["n_genes"]),
                "panel_passed": bool(meta["panel"]["passed"]),
            }
        )
    return rows


def run_local_verification(root: Path) -> dict[str, Any]:
    rows = load_anonymized_primary_manifest(root)
    ipf_donors = sorted({r["donor"] for r in rows if r["group"] == "IPF"})
    ctrl_donors = sorted({r["donor"] for r in rows if r["group"] == "Control"})
    donor_to_tma = {r["donor"]: r["tma"] for r in rows}

    # Verify combinatorics
    combos = verify_combinatorics(len(ipf_donors), len(ctrl_donors))

    # Option A representative dev pool (exclude first IPF + first Control purely as placeholder math;
    # NEVER designates actual sealed donors).
    opt_a_ipf = ipf_donors[1:]
    opt_a_ctrl = ctrl_donors[1:]
    opt_a_cyclic_draws = analyze_all_folds_seed_draws(opt_a_ipf, opt_a_ctrl, pairing="cyclic", seeds=(0, 1, 2, 3, 4))
    opt_b_cyclic_draws = analyze_all_folds_seed_draws(ipf_donors, ctrl_donors, pairing="cyclic", seeds=(0, 1, 2, 3, 4))

    # Pairing imbalance
    opt_a_cyclic_imb = analyze_pairing_imbalance(donor_to_tma, opt_a_ipf, opt_a_ctrl, pairing="cyclic")
    opt_a_all_imb = analyze_pairing_imbalance(donor_to_tma, opt_a_ipf, opt_a_ctrl, pairing="all_pairs")
    opt_b_cyclic_imb = analyze_pairing_imbalance(donor_to_tma, ipf_donors, ctrl_donors, pairing="cyclic")
    opt_b_all_imb = analyze_pairing_imbalance(donor_to_tma, ipf_donors, ctrl_donors, pairing="all_pairs")

    # Kish effective n for donor-appearance weights (unnormalized appearance counts vs equal-donor weights)
    eff_n = {
        "option_a_cyclic_raw_appearances": kish_effective_n(list(opt_a_cyclic_imb["appearances"].values())),
        "option_a_cyclic_weighted_donors": kish_effective_n([1.0] * len(opt_a_cyclic_imb["appearances"])),
        "option_b_cyclic_raw_appearances": kish_effective_n(list(opt_b_cyclic_imb["appearances"].values())),
        "option_b_cyclic_weighted_donors": kish_effective_n([1.0] * len(opt_b_cyclic_imb["appearances"])),
        "note": "Kish n_eff assumes independent observations; overlapping CV folds reduce true independent n below donor count.",
    }

    b19 = evaluate_b19_impact(rows)
    sealed_limits = analyze_sealed_pair_limitations()
    zero_total_summary = {
        "total_zero_total_tiles": sum(r["zero_total_tiles"] for r in rows),
        "ipf_zero_total_tiles": sum(r["zero_total_tiles"] for r in rows if r["group"] == "IPF"),
        "ctrl_zero_total_tiles": sum(r["zero_total_tiles"] for r in rows if r["group"] == "Control"),
        "per_sample": {r["sample"]: r["zero_total_tiles"] for r in rows if r["zero_total_tiles"] > 0},
    }

    return {
        "note": "Placeholder Option A exclusions use sorted index 0 solely for combinatorial math; actual sealed donors are NOT designated.",
        "cohort": {"n_ipf": len(ipf_donors), "n_ctrl": len(ctrl_donors), "n_samples": len(rows)},
        "combinatorics": combos,
        "seed_draws": {
            "option_a_cyclic": opt_a_cyclic_draws,
            "option_b_cyclic": opt_b_cyclic_draws,
        },
        "pairing_imbalance": {
            "option_a_cyclic": opt_a_cyclic_imb,
            "option_a_all_pairs": opt_a_all_imb,
            "option_b_cyclic": opt_b_cyclic_imb,
            "option_b_all_pairs": opt_b_all_imb,
        },
        "effective_n": eff_n,
        "b19_impact": b19,
        "zero_total_summary": zero_total_summary,
        "sealed_pair_limitations": sealed_limits,
    }


def main() -> None:
    root = Path(__file__).resolve().parents[4]
    out_dir = root / "local" / "phase2" / "design-s02"
    out_dir.mkdir(parents=True, exist_ok=True)
    result = run_local_verification(root)
    out_path = out_dir / "analysis.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(out_path.relative_to(root)).replace("\\", "/")}))


if __name__ == "__main__":
    main()
