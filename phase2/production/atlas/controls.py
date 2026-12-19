"""Matched gene-identity shuffle negative controls for atlas mixtures (Phase 2 s03).

Provides two prespecified negative controls preserving identical cell memberships,
row totals, and marginal gene distributions while destroying biological gene-to-gene
alignment via strictly deranged permutations:
1. Global deranged gene-identity shuffle (``make_global_gene_shuffle_control``).
2. Abundance/detection-stratified deranged gene-shuffle control
   (``make_abundance_stratified_gene_shuffle_control``), addressing expression-tier
   and low-detection sparsity structure (e.g. the 54 <1% low-detection genes).
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from phase2.production.atlas.mixtures import MixtureBatch
from phase2.production.types import validate_nonempty_token

LOW_DETECTION_MODES = ("own_stratum", "held_fixed")


def _make_derangement(rng: np.random.Generator, size: int) -> np.ndarray:
    """Return a deterministic uniformly-sampled derangement (zero fixed points) of ``0..size-1``."""
    if size < 2:
        raise ValueError(f"cannot construct a derangement for size={size} < 2")
    identity = np.arange(size, dtype=np.int64)
    # Rejection sampling is uniform over all derangements (acceptance ~ 1/e ≈ 0.368).
    for _ in range(128):
        perm = rng.permutation(size).astype(np.int64)
        if not np.any(perm == identity):
            return perm
    # Guaranteed O(n) fallback: Sattolo's single-cycle algorithm has zero fixed points.
    perm = identity.copy()
    for i in range(size - 1, 0, -1):
        j = int(rng.integers(0, i))
        perm[i], perm[j] = perm[j], perm[i]
    return perm


@dataclass(frozen=True)
class ShuffledAtlasControl:
    """Negative-control atlas mixture batch paired with exact permutation provenance."""

    control_type: str
    mixtures: MixtureBatch
    gene_permutation: np.ndarray
    control_seed: int
    fixed_point_count: int
    fixed_gene_fraction: float
    gene_strata: np.ndarray | None = None
    n_strata: int | None = None
    fixed_low_detection_genes: tuple[str, ...] = ()
    low_detection_mode: str = "none"


def make_global_gene_shuffle_control(
    mixtures: MixtureBatch,
    *,
    seed: int,
) -> ShuffledAtlasControl:
    """Create a global strictly-deranged gene-identity shuffle preserving exact cell memberships."""
    if isinstance(seed, bool) or not isinstance(seed, int) or not (0 <= seed < 2**32):
        raise ValueError("seed must be an integer in [0, 2**32)")
    n_genes = mixtures.n_genes
    if n_genes < 2:
        raise ValueError("global gene shuffle requires at least 2 genes")

    rng = np.random.default_rng(seed)
    perm = _make_derangement(rng, n_genes)
    shuffled_counts = mixtures.raw_sum_counts[:, perm].copy()

    ctrl_batch = MixtureBatch(
        mixture_id=mixtures.mixture_id.copy(),
        donor=mixtures.donor.copy(),
        disease_group=mixtures.disease_group.copy(),
        genes=mixtures.genes.copy(),
        raw_sum_counts=shuffled_counts,
        membership_cell_indices=mixtures.membership_cell_indices.copy(),
        membership_cell_ids=mixtures.membership_cell_ids.copy(),
        lineage_fractions={k: v.copy() for k, v in mixtures.lineage_fractions.items()},
        sampling_seed=mixtures.sampling_seed,
        cells_per_mixture=mixtures.cells_per_mixture,
        with_replacement=mixtures.with_replacement,
        sampling_mode=mixtures.sampling_mode,
        independence_status=mixtures.independence_status,
        independence_evidence=mixtures.independence_evidence,
        donor_balanced=mixtures.donor_balanced,
        single_donor_per_mixture=mixtures.single_donor_per_mixture,
        lineage_weights=dict(mixtures.lineage_weights) if mixtures.lineage_weights is not None else None,
        min_donor_cells_policy=mixtures.min_donor_cells_policy,
        skipped_donors=mixtures.skipped_donors,
        replaced_mixture_count=mixtures.replaced_mixture_count,
        prohibited_donors=mixtures.prohibited_donors,
        short_strata_events=mixtures.short_strata_events,
    )

    fixed_count = int(np.sum(perm == np.arange(n_genes, dtype=np.int64)))
    return ShuffledAtlasControl(
        control_type="global_gene_shuffle",
        mixtures=ctrl_batch,
        gene_permutation=perm,
        control_seed=seed,
        fixed_point_count=fixed_count,
        fixed_gene_fraction=float(fixed_count / n_genes),
        gene_strata=None,
        n_strata=None,
        fixed_low_detection_genes=(),
        low_detection_mode="none",
    )


def _assign_abundance_strata(
    counts: np.ndarray,
    eligible_indices: np.ndarray,
    n_strata: int,
) -> np.ndarray:
    """Partition ``eligible_indices`` into quantile strata by (detection rate, mean count).

    Ensures every resulting stratum has size >= 2 so strict within-stratum derangement
    is mathematically guaranteed.
    """
    n_elig = len(eligible_indices)
    if n_elig < 2:
        raise ValueError("need at least 2 non-fixed genes to form abundance strata")

    effective_strata = min(n_strata, n_elig // 2)
    if effective_strata < 1:
        effective_strata = 1

    sub = counts[:, eligible_indices]
    det_rate = np.mean(sub > 0, axis=0)
    mean_expr = np.mean(sub, axis=0)

    # Sort deterministically by (mean_expr, det_rate, original_gene_index).
    order = np.lexsort((eligible_indices, det_rate, mean_expr))
    sorted_idx = eligible_indices[order]

    chunks = np.array_split(sorted_idx, effective_strata)
    # Merge any size-1 chunk into its neighbor to guarantee derangeability.
    merged: list[np.ndarray] = []
    for chunk in chunks:
        if len(chunk) == 0:
            continue
        if len(chunk) == 1 and merged:
            merged[-1] = np.concatenate([merged[-1], chunk])
        else:
            merged.append(chunk)
    if len(merged) >= 2 and len(merged[0]) == 1:
        merged[1] = np.concatenate([merged[0], merged[1]])
        merged.pop(0)

    strata = np.full(counts.shape[1], -1, dtype=np.int64)
    for sid, chunk in enumerate(merged):
        strata[chunk] = sid
    return strata


def make_abundance_stratified_gene_shuffle_control(
    mixtures: MixtureBatch,
    *,
    seed: int,
    n_strata: int = 4,
    fixed_low_detection_genes: Sequence[str] = (),
    low_detection_mode: str = "own_stratum",
) -> ShuffledAtlasControl:
    """Create an abundance/detection-stratified strictly-deranged gene-shuffle control.

    Preserves per-gene abundance tier, sparsity profile, mixture library totals, and exact
    cell memberships while breaking biological co-expression alignment.

    Parameters
    ----------
    fixed_low_detection_genes:
        Optional low-detection gene list (e.g. the 54 ``<1%`` detection genes from
        ``GSE136831``). Matched genes are either placed in their own dedicated deranged
        stratum (``low_detection_mode="own_stratum"``) or held fixed at their original
        positions (``low_detection_mode="held_fixed"``).
    """
    if isinstance(seed, bool) or not isinstance(seed, int) or not (0 <= seed < 2**32):
        raise ValueError("seed must be an integer in [0, 2**32)")
    if isinstance(n_strata, bool) or not isinstance(n_strata, int) or n_strata < 1:
        raise ValueError("n_strata must be a positive integer")
    if low_detection_mode not in LOW_DETECTION_MODES:
        raise ValueError(f"low_detection_mode must be one of {LOW_DETECTION_MODES}")
    if isinstance(fixed_low_detection_genes, (str, bytes)):
        raise ValueError("fixed_low_detection_genes must be a sequence of gene strings")

    n_genes = mixtures.n_genes
    genes_list = mixtures.genes.tolist()
    gene_to_idx = {g: i for i, g in enumerate(genes_list)}

    low_det_clean = tuple(sorted({validate_nonempty_token(g, "gene") for g in fixed_low_detection_genes}))
    low_det_indices = np.asarray(
        sorted(gene_to_idx[g] for g in low_det_clean if g in gene_to_idx),
        dtype=np.int64,
    )
    low_det_matched = tuple(genes_list[int(i)] for i in low_det_indices.tolist())

    low_det_set = set(low_det_indices.tolist())
    main_indices = np.asarray([i for i in range(n_genes) if i not in low_det_set], dtype=np.int64)

    strata = _assign_abundance_strata(mixtures.raw_sum_counts, main_indices, n_strata)
    actual_n_strata = int(np.max(strata) + 1) if np.any(strata >= 0) else 0

    rng = np.random.default_rng(seed)
    perm = np.arange(n_genes, dtype=np.int64)

    # Derange every main abundance stratum.
    for sid in range(actual_n_strata):
        members = np.where(strata == sid)[0]
        der = _make_derangement(rng, len(members))
        perm[members] = members[der]

    # Handle low-detection genes per requested mode.
    if len(low_det_indices) > 0:
        if low_detection_mode == "own_stratum":
            if len(low_det_indices) < 2:
                raise ValueError(
                    "low_detection_mode='own_stratum' requires at least 2 matched low-detection genes; "
                    "use low_detection_mode='held_fixed' for a single gene"
                )
            strata[low_det_indices] = actual_n_strata
            actual_n_strata += 1
            der = _make_derangement(rng, len(low_det_indices))
            perm[low_det_indices] = low_det_indices[der]
        else:
            # held_fixed: stratum remains -1 and perm[idx] == idx.
            pass

    shuffled_counts = mixtures.raw_sum_counts[:, perm].copy()
    ctrl_batch = MixtureBatch(
        mixture_id=mixtures.mixture_id.copy(),
        donor=mixtures.donor.copy(),
        disease_group=mixtures.disease_group.copy(),
        genes=mixtures.genes.copy(),
        raw_sum_counts=shuffled_counts,
        membership_cell_indices=mixtures.membership_cell_indices.copy(),
        membership_cell_ids=mixtures.membership_cell_ids.copy(),
        lineage_fractions={k: v.copy() for k, v in mixtures.lineage_fractions.items()},
        sampling_seed=mixtures.sampling_seed,
        cells_per_mixture=mixtures.cells_per_mixture,
        with_replacement=mixtures.with_replacement,
        sampling_mode=mixtures.sampling_mode,
        independence_status=mixtures.independence_status,
        independence_evidence=mixtures.independence_evidence,
        donor_balanced=mixtures.donor_balanced,
        single_donor_per_mixture=mixtures.single_donor_per_mixture,
        lineage_weights=dict(mixtures.lineage_weights) if mixtures.lineage_weights is not None else None,
        min_donor_cells_policy=mixtures.min_donor_cells_policy,
        skipped_donors=mixtures.skipped_donors,
        replaced_mixture_count=mixtures.replaced_mixture_count,
        prohibited_donors=mixtures.prohibited_donors,
        short_strata_events=mixtures.short_strata_events,
    )

    fixed_count = int(np.sum(perm == np.arange(n_genes, dtype=np.int64)))
    return ShuffledAtlasControl(
        control_type="abundance_stratified_gene_shuffle",
        mixtures=ctrl_batch,
        gene_permutation=perm,
        control_seed=seed,
        fixed_point_count=fixed_count,
        fixed_gene_fraction=float(fixed_count / n_genes),
        gene_strata=strata,
        n_strata=actual_n_strata,
        fixed_low_detection_genes=low_det_matched,
        low_detection_mode=low_detection_mode if low_det_matched else "none",
    )


def verify_control_properties(
    original: MixtureBatch,
    control: ShuffledAtlasControl,
) -> dict[str, Any]:
    """Verify mathematical invariants of a shuffled-gene negative control against ``original``."""
    n_genes = original.n_genes
    perm = control.gene_permutation
    identity = np.arange(n_genes, dtype=np.int64)

    genes_identical = bool(np.array_equal(original.genes, control.mixtures.genes))
    membership_ids_identical = bool(
        np.array_equal(original.membership_cell_ids, control.mixtures.membership_cell_ids)
    )
    membership_indices_identical = bool(
        np.array_equal(original.membership_cell_indices, control.mixtures.membership_cell_indices)
    )
    donors_identical = bool(np.array_equal(original.donor, control.mixtures.donor))
    groups_identical = bool(np.array_equal(original.disease_group, control.mixtures.disease_group))

    row_totals_orig = original.raw_sum_counts.sum(axis=1)
    row_totals_ctrl = control.mixtures.raw_sum_counts.sum(axis=1)
    row_totals_identical = bool(np.array_equal(row_totals_orig, row_totals_ctrl))

    col_totals_orig = np.sort(original.raw_sum_counts.sum(axis=0))
    col_totals_ctrl = np.sort(control.mixtures.raw_sum_counts.sum(axis=0))
    marginal_distributions_preserved = bool(np.array_equal(col_totals_orig, col_totals_ctrl))

    is_valid_permutation = bool(
        perm.ndim == 1
        and perm.shape[0] == n_genes
        and np.array_equal(np.sort(perm), identity)
    )
    counts_match_permutation = bool(
        is_valid_permutation
        and np.array_equal(control.mixtures.raw_sum_counts, original.raw_sum_counts[:, perm])
    )

    fixed_mask = perm == identity
    fixed_point_count = int(np.sum(fixed_mask))
    fixed_gene_fraction = float(fixed_point_count / n_genes)
    is_derangement = fixed_point_count == 0

    stratum_preservation_ok = True
    non_fixed_stratum_deranged = True
    if control.control_type == "abundance_stratified_gene_shuffle":
        if control.gene_strata is None or control.gene_strata.shape != (n_genes,):
            stratum_preservation_ok = False
            non_fixed_stratum_deranged = False
        else:
            strata = control.gene_strata
            stratum_preservation_ok = bool(np.all(strata[perm] == strata))
            if control.low_detection_mode == "held_fixed":
                allowed_fixed = set(control.fixed_low_detection_genes)
                unexpected_fixed = [
                    str(original.genes[i])
                    for i in np.where(fixed_mask)[0].tolist()
                    if str(original.genes[i]) not in allowed_fixed
                ]
                non_fixed_stratum_deranged = len(unexpected_fixed) == 0
            else:
                non_fixed_stratum_deranged = is_derangement
    else:
        non_fixed_stratum_deranged = is_derangement

    all_passed = bool(
        genes_identical
        and membership_ids_identical
        and membership_indices_identical
        and donors_identical
        and groups_identical
        and row_totals_identical
        and marginal_distributions_preserved
        and is_valid_permutation
        and counts_match_permutation
        and stratum_preservation_ok
        and non_fixed_stratum_deranged
        and fixed_point_count == control.fixed_point_count
    )

    return {
        "control_type": control.control_type,
        "all_passed": all_passed,
        "genes_identical": genes_identical,
        "membership_ids_identical": membership_ids_identical,
        "membership_indices_identical": membership_indices_identical,
        "donors_identical": donors_identical,
        "groups_identical": groups_identical,
        "row_totals_identical": row_totals_identical,
        "marginal_distributions_preserved": marginal_distributions_preserved,
        "is_valid_permutation": is_valid_permutation,
        "counts_match_permutation": counts_match_permutation,
        "fixed_point_count": fixed_point_count,
        "fixed_gene_fraction": fixed_gene_fraction,
        "is_derangement": is_derangement,
        "stratum_preservation_ok": stratum_preservation_ok,
        "non_fixed_stratum_deranged": non_fixed_stratum_deranged,
        "alignment_reconstructed": not non_fixed_stratum_deranged,
    }
