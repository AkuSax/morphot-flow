"""Coded-metadata and synthetic Option A vs Option B design comparison (s03).

Reads ONLY coded aggregate metadata (``phase2/runs/b1-s01/evidence.json``) and deterministic
synthetic cohorts. Never reads private donor/sample mappings or real outcomes.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import json
from math import comb
from pathlib import Path
from typing import Any

import numpy as np

from phase2.design import draw as raw_alternating_draw
from phase2.production.draws.generator import build_split_manifest
from phase2.production.draws.weighting import compute_tile_weights
from phase2.production.types import (
    ROOT,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)

__all__ = [
    "analyze_coded_b1_evidence",
    "compare_option_a_vs_option_b",
]


def analyze_coded_b1_evidence(
    evidence_path: Path | None = None,
    *,
    include_b19: bool = True,
) -> dict[str, Any]:
    """Summarize primary (IPF/Control) TMA, tile, and weighting structure from coded evidence."""
    path = evidence_path or (ROOT / "phase2" / "runs" / "b1-s01" / "evidence.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    primary = [s for s in data["samples"] if s["group"] in ("IPF", "Control")]
    if not include_b19:
        primary = [s for s in primary if s["code"] != "B19"]

    total_tiles = sum(int(s["tiles_kept"]) for s in primary)
    total_zero = sum(int(s["zero_total_tiles"]) for s in primary)
    group_samples = Counter(s["group"] for s in primary)
    group_tiles: Counter[str] = Counter()
    tma_samples: Counter[str] = Counter()
    tma_tiles: Counter[str] = Counter()
    tma_group_samples: dict[str, Counter[str]] = defaultdict(Counter)

    per_sample: list[dict[str, Any]] = []
    n_samples = len(primary)
    for s in primary:
        tma = f"TMA{int(s['tma'])}"
        grp = str(s["group"])
        tiles = int(s["tiles_kept"])
        group_tiles[grp] += tiles
        tma_samples[tma] += 1
        tma_tiles[tma] += tiles
        tma_group_samples[tma][grp] += 1
        per_sample.append(
            {
                "code": str(s["code"]),
                "tma": tma,
                "group": grp,
                "tiles_kept": tiles,
                "zero_total_tiles": int(s["zero_total_tiles"]),
                "equal_tile_share": float(tiles / total_tiles) if total_tiles else 0.0,
                "equal_sample_share": float(1.0 / n_samples) if n_samples else 0.0,
            }
        )

    tmas = sorted(tma_samples.keys())
    return {
        "source": "phase2/runs/b1-s01/evidence.json (coded metadata only; no private donor map)",
        "include_b19": bool(include_b19),
        "n_samples": n_samples,
        "total_tiles_kept": int(total_tiles),
        "total_zero_total_tiles": int(total_zero),
        "group_samples": dict(sorted(group_samples.items())),
        "group_tiles": {k: int(v) for k, v in sorted(group_tiles.items())},
        "tma_samples": {t: int(tma_samples[t]) for t in tmas},
        "tma_tiles": {t: int(tma_tiles[t]) for t in tmas},
        "tma_group_samples": {t: dict(sorted(tma_group_samples[t].items())) for t in tmas},
        "per_sample": per_sample,
        "max_sample_equal_tile_share": max((r["equal_tile_share"] for r in per_sample), default=0.0),
        "min_sample_equal_tile_share": min((r["equal_tile_share"] for r in per_sample), default=0.0),
    }


def _raw_seed_collision_audit(manifest_folds: tuple[Any, ...], seeds: tuple[int, ...] = (0, 1, 2, 3, 4)) -> dict[str, Any]:
    """Compare legacy raw alternating ``phase2.design.draw`` seeds ``0..4`` on the same outer folds."""
    unique4: list[int] = []
    unique8: list[int] = []
    for fold in manifest_folds:
        pool = list(fold.pool_ipf) + list(fold.pool_ctrl)
        strata = {d: "IPF" for d in fold.pool_ipf}
        strata.update({d: "Control" for d in fold.pool_ctrl})
        s4 = {raw_alternating_draw(pool, strata, (), 4, seed) for seed in seeds}
        s8 = {raw_alternating_draw(pool, strata, (), 8, seed) for seed in seeds}
        unique4.append(len(s4))
        unique8.append(len(s8))
    return {
        "seeds": list(seeds),
        "unique_set4_per_fold_min": int(min(unique4)) if unique4 else 0,
        "unique_set4_per_fold_max": int(max(unique4)) if unique4 else 0,
        "unique_set8_per_fold_min": int(min(unique8)) if unique8 else 0,
        "unique_set8_per_fold_max": int(max(unique8)) if unique8 else 0,
    }


def _sealed_pair_statistical_limits(n_sealed: int = 2) -> dict[str, Any]:
    """Exact small-sample limits for a 1-IPF + 1-Control descriptive final check."""
    # For n=2 paired differences, exact two-sided sign test p-value is 2 * (1/2)^2 = 0.50.
    min_two_sided_sign_p = float(2.0 * (0.5**n_sealed)) if n_sealed > 0 else 1.0
    # Number of distinct unordered bootstrap resamples with replacement from n items: C(2n-1, n).
    n_distinct_bootstrap_means = comb(2 * n_sealed - 1, n_sealed) if n_sealed > 0 else 0
    return {
        "n_sealed_donors": int(n_sealed),
        "n_distinct_bootstrap_means": int(n_distinct_bootstrap_means),
        "min_two_sided_sign_test_p": min_two_sided_sign_p,
        "ci_valid_for_group_inference": False,
        "classification": "descriptive_final_check",
    }


def _synthetic_b19_weight_comparison() -> dict[str, Any]:
    """Compare donor and sample weights with vs without synthetic B19-like duplicate sample."""
    paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec())
    keep_all = np.ones(len(paired.row_id), dtype=bool)
    drop_b19 = paired.sample != "syn_sB19"

    out: dict[str, Any] = {}
    for scheme in ("equal_group_donor_sample_tile", "equal_tile"):
        w_ret = compute_tile_weights(
            paired.donor, paired.sample, paired.disease_group, scheme=scheme, active_mask=keep_all
        )
        w_exc = compute_tile_weights(
            paired.donor, paired.sample, paired.disease_group, scheme=scheme, active_mask=drop_b19
        )
        d_target = str(paired.donor[paired.sample == "syn_sB19"][0])
        other_samples = sorted(set(paired.sample[paired.donor == d_target].tolist()) - {"syn_sB19"})
        s_partner = other_samples[0]
        out[scheme] = {
            "target_donor_weight_retained": float(w_ret[paired.donor == d_target].sum()),
            "target_donor_weight_excluded": float(w_exc[paired.donor == d_target].sum()),
            "b19_like_sample_weight_retained": float(w_ret[paired.sample == "syn_sB19"].sum()),
            "partner_sample_weight_retained": float(w_ret[paired.sample == s_partner].sum()),
            "partner_sample_weight_excluded": float(w_exc[paired.sample == s_partner].sum()),
        }
    return out


def compare_option_a_vs_option_b(
    *,
    draw_seed: int = 0,
    model_seed: int = 17,
    n_draws: int = 5,
    evidence_path: Path | None = None,
) -> dict[str, Any]:
    """Run actual ``build_split_manifest`` evaluations for Option A vs Option B.

    Uses a deterministic synthetic ``7 IPF + 6 Control`` cohort with coded TMA labels
    (never real private donor IDs) and joins coded ``b1-s01`` aggregate metadata for
    ``v2_retain_b19`` vs ``v1_exclude_b19`` comparison.
    """
    ipf_donors = tuple(f"syn_ipf_d{i:02d}" for i in range(7))
    ctrl_donors = tuple(f"syn_ctrl_d{i:02d}" for i in range(6))

    # Deterministic coded TMA assignment spanning TMA1..TMA4 with realistic uneven density.
    tma_pattern = ("TMA1", "TMA2", "TMA3", "TMA4")
    donor_to_tma: dict[str, str] = {}
    for idx, d in enumerate(ipf_donors + ctrl_donors):
        donor_to_tma[d] = tma_pattern[idx % len(tma_pattern)]

    manifests: dict[str, dict[str, Any]] = {}
    for split_scheme in ("option_a", "option_b"):
        for pairing_mode in ("cyclic", "all_pairs"):
            key = f"{split_scheme}_{pairing_mode}"
            m = build_split_manifest(
                ipf_donors,
                ctrl_donors,
                split_scheme=split_scheme,
                pairing_mode=pairing_mode,
                sealed_pair=(ipf_donors[0], ctrl_donors[0]) if split_scheme == "option_a" else None,
                draw_seed=draw_seed,
                model_seed=model_seed,
                donor_to_tma=donor_to_tma,
                protocol_rule="v2_retain_b19",
                n_draws=n_draws,
            )
            legacy_audit = _raw_seed_collision_audit(m.folds)
            sample_fold = m.folds[0]
            manifests[key] = {
                "split_scheme": split_scheme,
                "pairing_mode": pairing_mode,
                "digest": m.digest(),
                "n_folds": len(m.folds),
                "n_tested_donors": m.imbalance_metrics["n_tested_donors"],
                "pool_size_per_fold": [len(sample_fold.pool_ipf), len(sample_fold.pool_ctrl)],
                "eligible_set4_per_fold": sample_fold.n_eligible_set4,
                "eligible_set8_per_fold": sample_fold.n_eligible_set8,
                "eligible_nested_pairs_per_fold": sample_fold.n_eligible_nested_pairs,
                "imbalance_metrics": m.imbalance_metrics,
                "legacy_raw_seeds_0_4": legacy_audit,
            }

    return {
        "draw_seed": int(draw_seed),
        "model_seed": int(model_seed),
        "n_draws": int(n_draws),
        "synthetic_cohort": {"ipf": len(ipf_donors), "control": len(ctrl_donors), "donor_to_tma": donor_to_tma},
        "manifests": manifests,
        "coded_b1_b19_retained": analyze_coded_b1_evidence(evidence_path, include_b19=True),
        "coded_b1_b19_excluded": analyze_coded_b1_evidence(evidence_path, include_b19=False),
        "synthetic_b19_weight_comparison": _synthetic_b19_weight_comparison(),
        "sealed_pair_limits": _sealed_pair_statistical_limits(2),
    }
