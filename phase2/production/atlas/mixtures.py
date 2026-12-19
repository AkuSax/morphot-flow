"""Deterministic single-cell atlas mixture sampling for Phase 2 s03.

Preserves documented GSE136831 reference status and enforces single-donor-per-mixture
default sampling, disease/donor balance, lineage stratification, prohibited-donor
blocking, and ExposureTrackerProtocol integration. Synthetic mixtures do NOT represent
measured spatial neighborhoods, and biological donor independence defaults to 'unknown'.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
import re
from typing import Any
import unicodedata

import numpy as np

from phase2.production.types import (
    ATLAS_INDEPENDENCE_STATES,
    PRIMARY_DISEASE_GROUPS,
    AtlasReferenceData,
    ExposureTrackerProtocol,
    validate_1d_id_array,
    validate_count_matrix,
    validate_gene_sequence,
    validate_nonempty_token,
)


@dataclass(frozen=True)
class AtlasReferenceStatus:
    """Immutable documented status of the GSE136831 single-cell lung reference."""

    dataset_id: str = "GSE136831"
    exact_shared_genes: int = 336
    potential_aliases: Mapping[str, str] = field(
        default_factory=lambda: MappingProxyType({"CTGF": "CCN2"})
    )
    missing_genes: int = 6
    low_detection_genes_below_1pct: int = 54
    eligible_ipf_cells: int = 144_404
    eligible_ipf_donors: int = 32
    eligible_control_cells: int = 95_303
    eligible_control_donors: int = 28
    excluded_groups: tuple[str, ...] = ("COPD",)
    excluded_multiplet_cells: int = 5_278
    biological_donor_independence: str = "unknown"
    random_myeloid_fraction_range: tuple[float, float] = (0.685, 0.773)
    source_summary: str = "phase2/feasibility/reference/s02_aggregate.json"

    def to_dict(self) -> dict[str, Any]:
        return {
            "dataset_id": self.dataset_id,
            "exact_shared_genes": self.exact_shared_genes,
            "potential_aliases": dict(self.potential_aliases),
            "missing_genes": self.missing_genes,
            "low_detection_genes_below_1pct": self.low_detection_genes_below_1pct,
            "eligible_ipf_cells": self.eligible_ipf_cells,
            "eligible_ipf_donors": self.eligible_ipf_donors,
            "eligible_control_cells": self.eligible_control_cells,
            "eligible_control_donors": self.eligible_control_donors,
            "excluded_groups": list(self.excluded_groups),
            "excluded_multiplet_cells": self.excluded_multiplet_cells,
            "biological_donor_independence": self.biological_donor_independence,
            "random_myeloid_fraction_range": list(self.random_myeloid_fraction_range),
            "source_summary": self.source_summary,
        }


GSE136831_STATUS = AtlasReferenceStatus()

MIN_DONOR_CELLS_POLICIES = ("error", "skip_small_donors")


_SEP_RE = re.compile(r"[-_./\s]+")


def _normalize_donor_key(value: str) -> str:
    """Normalize a donor identifier for collision-safe blocking (collapsing punctuation/case)."""
    cleaned = validate_nonempty_token(value, "donor")
    folded = unicodedata.normalize("NFKC", cleaned).strip().casefold()
    if "::" in folded:
        src_part, don_part = folded.split("::", 1)
        return f"{_SEP_RE.sub('', src_part)}::{_SEP_RE.sub('', don_part)}"
    if ":" in folded:
        src_part, don_part = folded.split(":", 1)
        return f"{_SEP_RE.sub('', src_part)}:{_SEP_RE.sub('', don_part)}"
    return _SEP_RE.sub("", folded)


def allocate_lineage_quota(fractions: Mapping[str, float], size: int) -> dict[str, int]:
    """Allocate integer cell counts summing to ``size`` using largest remainder.

    Ties are broken deterministically by lineage name. Mirrors
    ``phase2.feasibility.reference.panel_detection.allocate_quota``.
    """
    if isinstance(size, bool) or not isinstance(size, int) or size <= 0:
        raise ValueError("size must be a positive integer")
    if not fractions:
        raise ValueError("lineage_weights must not be empty")

    clean: dict[str, float] = {}
    for k, v in fractions.items():
        name = validate_nonempty_token(k, "lineage")
        fv = float(v)
        if not np.isfinite(fv) or fv < 0.0:
            raise ValueError(f"lineage weight for {name!r} must be finite and nonnegative")
        clean[name] = fv

    total_w = sum(clean.values())
    if total_w <= 0.0 or not np.isfinite(total_w):
        raise ValueError("lineage_weights must sum to a positive finite number")

    exact = {k: (v / total_w) * size for k, v in clean.items()}
    floored = {k: int(np.floor(val)) for k, val in exact.items()}
    remainder = size - sum(floored.values())
    if remainder > 0:
        order = sorted(
            exact.keys(),
            key=lambda k: (-(exact[k] - floored[k]), k),
        )
        for k in order[:remainder]:
            floored[k] += 1
    return floored


def _validate_independence(status: str, evidence: str | None) -> tuple[str, str | None]:
    if status not in ATLAS_INDEPENDENCE_STATES:
        raise ValueError(f"invalid independence_status: {status!r}")
    if status != "unknown":
        if evidence is None or not isinstance(evidence, str) or not evidence.strip():
            raise ValueError(
                f"independence_status={status!r} requires a non-empty documented independence_evidence string"
            )
        return status, evidence.strip()
    return "unknown", (evidence.strip() if isinstance(evidence, str) and evidence.strip() else None)


@dataclass(frozen=True)
class MixtureBatch:
    """Validated batch of synthetic single-cell atlas mixtures with exact membership ledger."""

    mixture_id: np.ndarray
    donor: np.ndarray
    disease_group: np.ndarray
    genes: np.ndarray
    raw_sum_counts: np.ndarray
    membership_cell_indices: np.ndarray
    membership_cell_ids: np.ndarray
    lineage_fractions: dict[str, np.ndarray]
    sampling_seed: int
    cells_per_mixture: int
    with_replacement: bool
    sampling_mode: str
    independence_status: str = "unknown"
    independence_evidence: str | None = None
    donor_balanced: bool = True
    single_donor_per_mixture: bool = True
    lineage_weights: dict[str, float] | None = None
    min_donor_cells_policy: str = "error"
    skipped_donors: tuple[str, ...] = ()
    replaced_mixture_count: int = 0
    prohibited_donors: tuple[str, ...] = ()
    short_strata_events: tuple[tuple[str, str, int, int], ...] = ()

    def __post_init__(self) -> None:
        mids = validate_1d_id_array(self.mixture_id, "mixture_id", unique=True)
        n_mix = len(mids)
        donors = validate_1d_id_array(self.donor, "donor", n_rows=n_mix)
        groups = validate_1d_id_array(self.disease_group, "disease_group", n_rows=n_mix)
        genes = np.asarray(
            validate_gene_sequence(
                self.genes.tolist() if isinstance(self.genes, np.ndarray) else self.genes
            ),
            dtype=str,
        )
        raw_sums = validate_count_matrix(
            self.raw_sum_counts,
            "raw_sum_counts",
            n_rows=n_mix,
            n_cols=len(genes),
            dtype=np.float64,
        )

        if isinstance(self.cells_per_mixture, bool) or not isinstance(self.cells_per_mixture, int) or self.cells_per_mixture <= 0:
            raise ValueError("cells_per_mixture must be a positive integer")
        if isinstance(self.sampling_seed, bool) or not isinstance(self.sampling_seed, int) or not (0 <= self.sampling_seed < 2**32):
            raise ValueError("sampling_seed must be an integer in [0, 2**32)")

        idx = np.asarray(self.membership_cell_indices)
        if idx.ndim != 2 or idx.shape != (n_mix, self.cells_per_mixture) or idx.dtype.kind not in "iu":
            raise ValueError(
                f"membership_cell_indices must be integer array of shape ({n_mix}, {self.cells_per_mixture})"
            )
        if np.any(idx < 0):
            raise ValueError("membership_cell_indices must be nonnegative")
        idx = idx.astype(np.int64, copy=False)

        cids = np.asarray(self.membership_cell_ids)
        if cids.ndim != 2 or cids.shape != (n_mix, self.cells_per_mixture):
            raise ValueError(
                f"membership_cell_ids must be 2D array of shape ({n_mix}, {self.cells_per_mixture})"
            )
        cids = cids.astype(str, copy=False)
        for row in cids:
            for val in row.tolist():
                validate_nonempty_token(val, "membership_cell_id")

        if not isinstance(self.lineage_fractions, Mapping) or not self.lineage_fractions:
            raise ValueError("lineage_fractions must be a non-empty mapping")
        validated_lin: dict[str, np.ndarray] = {}
        for lin_name, arr_like in self.lineage_fractions.items():
            name = validate_nonempty_token(lin_name, "lineage")
            arr = np.asarray(arr_like, dtype=np.float64)
            if arr.ndim != 1 or arr.shape[0] != n_mix or not np.isfinite(arr).all():
                raise ValueError(f"lineage_fractions[{name!r}] must be finite 1D array of length {n_mix}")
            if np.any(arr < 0.0) or np.any(arr > 1.0 + 1e-9):
                raise ValueError(f"lineage_fractions[{name!r}] must lie in [0, 1]")
            validated_lin[name] = arr

        status, evidence = _validate_independence(self.independence_status, self.independence_evidence)
        validate_nonempty_token(self.sampling_mode, "sampling_mode")
        if self.min_donor_cells_policy not in MIN_DONOR_CELLS_POLICIES:
            raise ValueError(f"min_donor_cells_policy must be one of {MIN_DONOR_CELLS_POLICIES}")

        object.__setattr__(self, "mixture_id", mids)
        object.__setattr__(self, "donor", donors)
        object.__setattr__(self, "disease_group", groups)
        object.__setattr__(self, "genes", genes)
        object.__setattr__(self, "raw_sum_counts", raw_sums)
        object.__setattr__(self, "membership_cell_indices", idx)
        object.__setattr__(self, "membership_cell_ids", cids)
        object.__setattr__(self, "lineage_fractions", validated_lin)
        object.__setattr__(self, "independence_status", status)
        object.__setattr__(self, "independence_evidence", evidence)
        if self.lineage_weights is not None:
            object.__setattr__(self, "lineage_weights", dict(self.lineage_weights))

    @property
    def n_mixtures(self) -> int:
        return int(self.raw_sum_counts.shape[0])

    @property
    def n_genes(self) -> int:
        return int(self.raw_sum_counts.shape[1])

    def summary(self) -> dict[str, Any]:
        """Return compact descriptive summary without raw cell arrays."""
        totals = self.raw_sum_counts.sum(axis=1)
        zero_genes = (self.raw_sum_counts == 0).sum(axis=1)
        group_counts: dict[str, int] = {}
        for g in self.disease_group.tolist():
            group_counts[g] = group_counts.get(g, 0) + 1
        lin_means = {k: float(np.mean(v)) for k, v in sorted(self.lineage_fractions.items())}
        return {
            "n_mixtures": self.n_mixtures,
            "n_genes": self.n_genes,
            "cells_per_mixture": self.cells_per_mixture,
            "sampling_seed": self.sampling_seed,
            "with_replacement": self.with_replacement,
            "donor_balanced": self.donor_balanced,
            "single_donor_per_mixture": self.single_donor_per_mixture,
            "sampling_mode": self.sampling_mode,
            "independence_status": self.independence_status,
            "group_mixture_counts": group_counts,
            "unique_donors": len(set(self.donor.tolist())),
            "skipped_donors": list(self.skipped_donors),
            "replaced_mixture_count": self.replaced_mixture_count,
            "total_umi_min": float(np.min(totals)),
            "total_umi_median": float(np.median(totals)),
            "total_umi_max": float(np.max(totals)),
            "zero_total_mixtures": int(np.sum(totals == 0)),
            "zero_genes_median": float(np.median(zero_genes)),
            "lineage_fraction_means": lin_means,
        }


def _is_donor_prohibited(
    donor: str,
    source: str,
    blocked_keys: frozenset[str],
) -> bool:
    if not blocked_keys:
        return False
    d_key = _normalize_donor_key(donor)
    s_key = _normalize_donor_key(source)
    return (
        d_key in blocked_keys
        or f"{s_key}:{d_key}" in blocked_keys
        or f"{s_key}::{d_key}" in blocked_keys
    )


def sample_atlas_mixtures(
    atlas: AtlasReferenceData,
    *,
    mixtures_per_group: int = 40,
    cells_per_mixture: int = 100,
    seed: int = 29,
    with_replacement: bool = False,
    donor_balanced: bool = True,
    lineage_weights: Mapping[str, float] | None = None,
    prohibited_donors: Sequence[str] = (),
    exposure_tracker: ExposureTrackerProtocol | None = None,
    min_donor_cells_policy: str = "error",
    single_donor_per_mixture: bool = True,
    disease_groups: Sequence[str] = PRIMARY_DISEASE_GROUPS,
    independence_evidence: str | None = None,
    run_key: str = "atlas_mixtures",
) -> MixtureBatch:
    """Sample deterministic single-cell atlas mixtures with full membership provenance.

    Parameters
    ----------
    atlas:
        Validated ``AtlasReferenceData`` containing integer single-cell counts.
    mixtures_per_group:
        Number of mixtures to generate per disease group (disease-balanced).
    cells_per_mixture:
        Cells summed per mixture (default 100; configurable for prespecified sensitivity
        such as 25, 50, 100, 200 without selecting on real outcomes).
    seed:
        Deterministic RNG seed recorded in the output ``MixtureBatch``.
    with_replacement:
        Whether cells may be drawn with replacement within a mixture / short stratum.
    donor_balanced:
        If True (default), cycle equally across eligible donors in sorted order so
        large-cell-count donors do not dominate.
    lineage_weights:
        Optional mapping of lineage name -> positive target weight for lineage-stratified
        mixtures (largest-remainder integer quotas).
    prohibited_donors:
        Donor IDs (or ``source:donor`` / ``source::donor``) blocked from entering mixtures,
        checked after NFKC + strip + case-fold normalization.
    exposure_tracker:
        Optional ``ExposureTrackerProtocol`` to record which atlas donors were consumed.
    min_donor_cells_policy:
        ``"error"`` (default) raises ``ValueError`` when a donor cannot satisfy
        ``cells_per_mixture`` (or a lineage quota) without replacement;
        ``"skip_small_donors"`` skips and logs those donors.
    single_donor_per_mixture:
        Default True per ``phase2/EXPERIMENT.md`` line 40 (every mixture is drawn within
        one atlas donor). Set False only for explicit pooled-group experiments.
    """
    if isinstance(mixtures_per_group, bool) or not isinstance(mixtures_per_group, int) or mixtures_per_group <= 0:
        raise ValueError("mixtures_per_group must be a positive integer")
    if isinstance(cells_per_mixture, bool) or not isinstance(cells_per_mixture, int) or cells_per_mixture <= 0:
        raise ValueError("cells_per_mixture must be a positive integer")
    if isinstance(seed, bool) or not isinstance(seed, int) or not (0 <= seed < 2**32):
        raise ValueError("seed must be an integer in [0, 2**32)")
    if min_donor_cells_policy not in MIN_DONOR_CELLS_POLICIES:
        raise ValueError(f"min_donor_cells_policy must be one of {MIN_DONOR_CELLS_POLICIES}")
    if isinstance(prohibited_donors, (str, bytes)):
        raise ValueError("prohibited_donors must be a sequence of donor ID strings")
    if isinstance(disease_groups, (str, bytes)) or not disease_groups:
        raise ValueError("disease_groups must be a non-empty sequence of group strings")

    validated_groups = tuple(validate_nonempty_token(g, "disease_group") for g in disease_groups)
    if len(set(validated_groups)) != len(validated_groups):
        raise ValueError("disease_groups contains duplicates")

    ind_status, ind_evidence = _validate_independence(atlas.independence_status, independence_evidence)

    blocked_keys = frozenset(_normalize_donor_key(d) for d in prohibited_donors)
    blocked_raw = tuple(sorted(set(validate_nonempty_token(d, "prohibited_donor") for d in prohibited_donors)))

    quota: dict[str, int] | None = None
    if lineage_weights is not None:
        quota = allocate_lineage_quota(lineage_weights, cells_per_mixture)

    all_lineages = tuple(sorted(set(atlas.lineage.tolist())))
    rng = np.random.default_rng(seed)

    # Partition cell indices by disease_group -> donor, excluding prohibited donors.
    group_donor_cells: dict[str, dict[str, list[int]]] = {g: {} for g in validated_groups}
    for idx in range(len(atlas.cell_id)):
        grp = str(atlas.disease_group[idx])
        if grp not in group_donor_cells:
            continue
        donor = str(atlas.donor[idx])
        source = str(atlas.source[idx])
        if _is_donor_prohibited(donor, source, blocked_keys):
            continue
        group_donor_cells[grp].setdefault(donor, []).append(idx)

    # Determine sampling mode label.
    if lineage_weights is not None:
        mode = "lineage_stratified_donor_balanced" if donor_balanced else "lineage_stratified"
    elif not single_donor_per_mixture:
        mode = "multi_donor_pooled"
    elif donor_balanced:
        mode = "random_donor_balanced"
    else:
        mode = "random_cell_proportional"

    out_ids: list[str] = []
    out_donors: list[str] = []
    out_groups: list[str] = []
    out_indices: list[np.ndarray] = []
    out_cell_ids: list[np.ndarray] = []
    out_sums: list[np.ndarray] = []
    out_lin_fracs: dict[str, list[float]] = {lin: [] for lin in all_lineages}
    skipped_donors: list[str] = []
    replaced_mixture_count = 0
    short_strata_events: list[tuple[str, str, int, int]] = []
    used_donors_set: set[str] = set()

    counts_f64 = atlas.counts.astype(np.float64, copy=False)

    for grp in validated_groups:
        raw_donors = group_donor_cells[grp]
        if not raw_donors:
            raise ValueError(f"disease group {grp!r} has zero eligible donors after prohibited-donor filtering")

        if single_donor_per_mixture:
            eligible_donors: list[str] = []
            donor_lin_idx: dict[str, dict[str, np.ndarray]] = {}
            donor_all_idx: dict[str, np.ndarray] = {}

            for donor in sorted(raw_donors.keys()):
                c_idx = np.asarray(raw_donors[donor], dtype=np.int64)
                lin_map: dict[str, np.ndarray] = {}
                for lin in all_lineages:
                    mask = atlas.lineage[c_idx] == lin
                    if np.any(mask):
                        lin_map[lin] = c_idx[mask]

                can_use = True
                if quota is None:
                    if not with_replacement and len(c_idx) < cells_per_mixture:
                        if min_donor_cells_policy == "skip_small_donors":
                            skipped_donors.append(donor)
                            can_use = False
                        else:
                            raise ValueError(
                                f"donor {donor!r} in group {grp!r} has {len(c_idx)} cells < "
                                f"cells_per_mixture={cells_per_mixture} with with_replacement=False"
                            )
                else:
                    for lin, need in quota.items():
                        if need <= 0:
                            continue
                        avail = len(lin_map.get(lin, ()))
                        if avail == 0:
                            if min_donor_cells_policy == "skip_small_donors":
                                skipped_donors.append(donor)
                                can_use = False
                                break
                            raise ValueError(
                                f"donor {donor!r} in group {grp!r} lacks required lineage {lin!r} (need {need}, have 0)"
                            )
                        if avail < need and not with_replacement:
                            if min_donor_cells_policy == "skip_small_donors":
                                skipped_donors.append(donor)
                                can_use = False
                                break
                            raise ValueError(
                                f"donor {donor!r} in group {grp!r} has {avail} cells in lineage {lin!r} < "
                                f"quota {need} with with_replacement=False"
                            )

                if can_use:
                    eligible_donors.append(donor)
                    donor_all_idx[donor] = c_idx
                    donor_lin_idx[donor] = lin_map

            if not eligible_donors:
                raise ValueError(
                    f"disease group {grp!r} has zero eligible donors satisfying cells_per_mixture={cells_per_mixture}"
                )

            if donor_balanced:
                schedule = [eligible_donors[i % len(eligible_donors)] for i in range(mixtures_per_group)]
            else:
                weights = np.asarray([len(donor_all_idx[d]) for d in eligible_donors], dtype=np.float64)
                probs = weights / weights.sum()
                picks = rng.choice(len(eligible_donors), size=mixtures_per_group, replace=True, p=probs)
                schedule = [eligible_donors[int(p)] for p in picks]

            for m_local, donor in enumerate(schedule):
                used_donors_set.add(donor)
                if quota is None:
                    pool = donor_all_idx[donor]
                    chosen = rng.choice(pool, size=cells_per_mixture, replace=with_replacement)
                else:
                    parts: list[np.ndarray] = []
                    used_rep = False
                    for lin in sorted(quota.keys()):
                        need = quota[lin]
                        if need <= 0:
                            continue
                        pool = donor_lin_idx[donor][lin]
                        need_rep = len(pool) < need
                        if need_rep:
                            used_rep = True
                            short_strata_events.append((donor, lin, int(len(pool)), int(need)))
                        part = rng.choice(pool, size=need, replace=need_rep or with_replacement)
                        parts.append(part)
                    if used_rep:
                        replaced_mixture_count += 1
                    chosen = np.concatenate(parts)

                chosen = chosen.astype(np.int64, copy=False)
                out_ids.append(f"mix_{grp}_{m_local:04d}")
                out_donors.append(donor)
                out_groups.append(grp)
                out_indices.append(chosen)
                out_cell_ids.append(atlas.cell_id[chosen])
                out_sums.append(counts_f64[chosen].sum(axis=0))

                chosen_lins = atlas.lineage[chosen]
                for lin in all_lineages:
                    out_lin_fracs[lin].append(float(np.mean(chosen_lins == lin)))
        else:
            # Explicit multi-donor pooled mode (NOT the default per EXPERIMENT.md line 40)
            pool_list: list[int] = []
            for donor in sorted(raw_donors.keys()):
                pool_list.extend(raw_donors[donor])
                used_donors_set.add(donor)
            pool = np.asarray(pool_list, dtype=np.int64)
            if not with_replacement and len(pool) < cells_per_mixture:
                raise ValueError(
                    f"group {grp!r} has {len(pool)} eligible cells < cells_per_mixture={cells_per_mixture}"
                )
            for m_local in range(mixtures_per_group):
                chosen = rng.choice(pool, size=cells_per_mixture, replace=with_replacement).astype(np.int64, copy=False)
                out_ids.append(f"mix_{grp}_{m_local:04d}")
                out_donors.append("multi_donor")
                out_groups.append(grp)
                out_indices.append(chosen)
                out_cell_ids.append(atlas.cell_id[chosen])
                out_sums.append(counts_f64[chosen].sum(axis=0))
                chosen_lins = atlas.lineage[chosen]
                for lin in all_lineages:
                    out_lin_fracs[lin].append(float(np.mean(chosen_lins == lin)))

    # Final hard assertion against prohibited-donor leakage into output.
    for d in used_donors_set:
        if _normalize_donor_key(d) in blocked_keys:
            raise ValueError(f"prohibited donor {d!r} unexpectedly entered sampled mixtures")

    if exposure_tracker is not None:
        exposure_tracker.record_exposure(
            operation="preprocessing",
            paired_donors=(),
            budget=None,
            atlas_donors=tuple(sorted(used_donors_set)),
            run_key=run_key,
        )

    return MixtureBatch(
        mixture_id=np.asarray(out_ids, dtype=str),
        donor=np.asarray(out_donors, dtype=str),
        disease_group=np.asarray(out_groups, dtype=str),
        genes=atlas.genes.copy(),
        raw_sum_counts=np.vstack(out_sums),
        membership_cell_indices=np.vstack(out_indices),
        membership_cell_ids=np.vstack(out_cell_ids),
        lineage_fractions={k: np.asarray(v, dtype=np.float64) for k, v in out_lin_fracs.items()},
        sampling_seed=seed,
        cells_per_mixture=cells_per_mixture,
        with_replacement=with_replacement,
        sampling_mode=mode,
        independence_status=ind_status,
        independence_evidence=ind_evidence,
        donor_balanced=donor_balanced,
        single_donor_per_mixture=single_donor_per_mixture,
        lineage_weights=dict(lineage_weights) if lineage_weights is not None else None,
        min_donor_cells_policy=min_donor_cells_policy,
        skipped_donors=tuple(sorted(set(skipped_donors))),
        replaced_mixture_count=replaced_mixture_count,
        prohibited_donors=blocked_raw,
        short_strata_events=tuple(short_strata_events),
    )
