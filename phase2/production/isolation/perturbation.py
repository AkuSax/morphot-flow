"""Deterministic perturbation invariance and negative-case verification suite (isolation-s03)."""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import Any

import numpy as np

from phase2.production.isolation.canonical import (
    IdentityCollisionError,
    PartitionOverlapError,
    audit_canonical_identities,
    canonicalize_donor_id,
    verify_disjoint_partitions,
)
from phase2.production.types import AtlasReferenceData, PairedCohortData


def _bit_identical(a: Any, b: Any) -> bool:
    """Strictly compare scalars, containers, and NumPy arrays for bit-level equality."""
    if type(a) is not type(b):
        return False
    if isinstance(a, np.ndarray):
        return (
            a.dtype == b.dtype
            and a.shape == b.shape
            and bool(np.array_equal(a, b, equal_nan=True))
        )
    if isinstance(a, Mapping):
        if set(a.keys()) != set(b.keys()):
            return False
        return all(_bit_identical(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(_bit_identical(x, y) for x, y in zip(a, b))
    if isinstance(a, float):
        return (np.isnan(a) and np.isnan(b)) or (a == b and np.signbit(a) == np.signbit(b))
    return a == b


def _perturb_donor_outcomes(
    cohort: PairedCohortData,
    target_donors: Sequence[str],
    *,
    seed: int,
) -> PairedCohortData:
    if cohort.Y_counts is None:
        raise ValueError("cohort.Y_counts must not be None")
    rng = np.random.default_rng(seed)
    Y_mod = cohort.Y_counts.copy()
    mask = np.isin(cohort.donor, list(target_donors))
    if np.any(mask):
        idx = np.flatnonzero(mask)
        perm = rng.permutation(idx)
        noise = rng.integers(10, 50, size=Y_mod[idx].shape, dtype=np.int32).astype(Y_mod.dtype)
        Y_mod[idx] = Y_mod[perm] * np.float32(3.0) + noise
    return PairedCohortData(
        row_id=cohort.row_id.copy(),
        sample=cohort.sample.copy(),
        donor=cohort.donor.copy(),
        source=cohort.source.copy(),
        slide=cohort.slide.copy(),
        disease_group=cohort.disease_group.copy(),
        genes=cohort.genes.copy(),
        X=cohort.X.copy(),
        Y_counts=Y_mod,
        tile_coords_um=None if cohort.tile_coords_um is None else cohort.tile_coords_um.copy(),
        low_level_density=None if cohort.low_level_density is None else cohort.low_level_density.copy(),
        image_composition=None if cohort.image_composition is None else cohort.image_composition.copy(),
        zero_retained_genes=dict(cohort.zero_retained_genes),
    )


def _permute_cohort_rows(cohort: PairedCohortData, *, seed: int) -> PairedCohortData:
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(cohort.row_id))
    return PairedCohortData(
        row_id=cohort.row_id[order].copy(),
        sample=cohort.sample[order].copy(),
        donor=cohort.donor[order].copy(),
        source=cohort.source[order].copy(),
        slide=cohort.slide[order].copy(),
        disease_group=cohort.disease_group[order].copy(),
        genes=cohort.genes.copy(),
        X=cohort.X[order].copy(),
        Y_counts=None if cohort.Y_counts is None else cohort.Y_counts[order].copy(),
        tile_coords_um=None if cohort.tile_coords_um is None else cohort.tile_coords_um[order].copy(),
        low_level_density=None if cohort.low_level_density is None else cohort.low_level_density[order].copy(),
        image_composition=None if cohort.image_composition is None else cohort.image_composition[order].copy(),
        zero_retained_genes=dict(cohort.zero_retained_genes),
    )


def _permute_cohort_genes(cohort: PairedCohortData, *, seed: int) -> PairedCohortData:
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(cohort.genes))
    return PairedCohortData(
        row_id=cohort.row_id.copy(),
        sample=cohort.sample.copy(),
        donor=cohort.donor.copy(),
        source=cohort.source.copy(),
        slide=cohort.slide.copy(),
        disease_group=cohort.disease_group.copy(),
        genes=cohort.genes[order].copy(),
        X=cohort.X.copy(),
        Y_counts=None if cohort.Y_counts is None else cohort.Y_counts[:, order].copy(),
        tile_coords_um=None if cohort.tile_coords_um is None else cohort.tile_coords_um.copy(),
        low_level_density=None if cohort.low_level_density is None else cohort.low_level_density.copy(),
        image_composition=None if cohort.image_composition is None else cohort.image_composition.copy(),
        zero_retained_genes=dict(cohort.zero_retained_genes),
    )


def _cohort_to_records(cohort: PairedCohortData, limit: int = 20) -> list[dict[str, str]]:
    n = min(limit, len(cohort.row_id))
    return [
        {
            "row_id": str(cohort.row_id[i]),
            "sample": str(cohort.sample[i]),
            "donor": str(cohort.donor[i]),
            "source": str(cohort.source[i]),
            "slide": str(cohort.slide[i]),
        }
        for i in range(n)
    ]


def run_perturbation_suite(
    pipeline_fn: Callable[[PairedCohortData, AtlasReferenceData], Mapping[str, Any]],
    cohort: PairedCohortData,
    atlas: AtlasReferenceData,
    *,
    train_donors: Sequence[str],
    eval_donors: Sequence[str],
    sealed_donors: Sequence[str],
    unselected_train_donors: Sequence[str] = (),
    seed: int = 20261219,
) -> dict[str, Any]:
    """Run all 11 deterministic isolation perturbations against ``pipeline_fn`` and canonical guards."""
    baseline = pipeline_fn(cohort, atlas)
    checks: dict[str, dict[str, Any]] = {}

    # 1. Evaluation RNA perturbation -> bit-identical output
    eval_perturbed = _perturb_donor_outcomes(cohort, eval_donors, seed=seed + 1)
    eval_out = pipeline_fn(eval_perturbed, atlas)
    checks["eval_rna_perturbation"] = {
        "passed": _bit_identical(baseline, eval_out),
        "detail": "Perturbed eval donor Y_counts; expected bit-identical pipeline output.",
    }

    # 2. Sealed RNA perturbation -> bit-identical output
    sealed_perturbed = _perturb_donor_outcomes(cohort, sealed_donors, seed=seed + 2)
    sealed_out = pipeline_fn(sealed_perturbed, atlas)
    checks["sealed_rna_perturbation"] = {
        "passed": _bit_identical(baseline, sealed_out),
        "detail": "Perturbed sealed donor Y_counts; expected bit-identical pipeline output.",
    }

    # 3. Unselected training donor RNA perturbation -> bit-identical output
    if unselected_train_donors:
        unsel_perturbed = _perturb_donor_outcomes(cohort, unselected_train_donors, seed=seed + 3)
        unsel_out = pipeline_fn(unsel_perturbed, atlas)
        unsel_ok = _bit_identical(baseline, unsel_out)
        unsel_detail = "Perturbed unselected training donor Y_counts; expected bit-identical output."
    else:
        unsel_ok = False
        unsel_detail = "No unselected_train_donors provided to perturbation suite."
    checks["unselected_train_rna_perturbation"] = {
        "passed": unsel_ok,
        "detail": unsel_detail,
    }

    # 4. Duplicate donor across multiple samples (valid within same partition, rejected across partitions)
    dup_donor_records = [
        {"row_id": "t_dup_1", "sample": "s_dup_a", "donor": "syn_ipf_d01", "source": "spatial", "slide": "TMA1"},
        {"row_id": "t_dup_2", "sample": "s_dup_b", "donor": "syn_ipf_d01", "source": "spatial", "slide": "TMA1"},
    ]
    dup_audit = audit_canonical_identities(dup_donor_records)
    dup_rejected = False
    try:
        verify_disjoint_partitions({"train": ["syn_ipf_d01"], "outer_eval": ["syn_ipf_d01"]})
    except PartitionOverlapError:
        dup_rejected = True
    checks["duplicate_donor_samples"] = {
        "passed": dup_audit["n_donors"] == 1 and dup_audit["n_samples"] == 2 and dup_rejected,
        "detail": "Same donor with 2 samples accepted within partition and rejected across partitions.",
    }

    # 5. Duplicate sample / row_id conflict rejected
    dup_row_rejected = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "t_same", "sample": "s_01", "donor": "d_01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "t_same", "sample": "s_01", "donor": "d_01", "source": "spatial", "slide": "TMA1"},
            ]
        )
    except IdentityCollisionError:
        dup_row_rejected = True
    dup_sample_conflict_rejected = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "t_01", "sample": "s_shared", "donor": "d_01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "t_02", "sample": "s_shared", "donor": "d_02", "source": "spatial", "slide": "TMA1"},
            ]
        )
    except IdentityCollisionError:
        dup_sample_conflict_rejected = True
    checks["duplicate_sample_rejection"] = {
        "passed": dup_row_rejected and dup_sample_conflict_rejected,
        "detail": "Duplicate row_id and cross-donor shared sample both raise IdentityCollisionError.",
    }

    # 6. Misordered rows -> deterministic invariance
    row_perm_cohort = _permute_cohort_rows(cohort, seed=seed + 6)
    row_perm_out = pipeline_fn(row_perm_cohort, atlas)
    checks["misordered_rows"] = {
        "passed": _bit_identical(baseline, row_perm_out),
        "detail": "Permuted cohort row order; expected bit-identical canonicalized pipeline output.",
    }

    # 7. Gene permutation -> deterministic invariance
    gene_perm_cohort = _permute_cohort_genes(cohort, seed=seed + 7)
    gene_perm_out = pipeline_fn(gene_perm_cohort, atlas)
    checks["gene_permutation"] = {
        "passed": _bit_identical(baseline, gene_perm_out),
        "detail": "Permuted cohort gene columns; expected bit-identical canonicalized pipeline output.",
    }

    # 8. Missing / placeholder / whitespace-padded donor metadata rejected
    placeholder_rejected = False
    whitespace_rejected = False
    try:
        canonicalize_donor_id("unknown", source="spatial")
    except IdentityCollisionError:
        placeholder_rejected = True
    try:
        canonicalize_donor_id(" syn_ipf_d01 ", source="spatial")
    except IdentityCollisionError:
        whitespace_rejected = True
    checks["missing_donor_metadata"] = {
        "passed": placeholder_rejected and whitespace_rejected,
        "detail": "Placeholder ('unknown') and whitespace-padded donor IDs rejected.",
    }

    # 9. Atlas donor overlap detected & biological independence never claimed proven
    overlap_records = [
        {
            "row_id": f"sp_r{i:02d}",
            "sample": str(cohort.sample[i]),
            "donor": str(cohort.donor[i]),
            "source": "spatial",
            "slide": str(cohort.slide[i]),
        }
        for i in range(min(5, len(cohort.row_id)))
    ] + [
        {
            "row_id": "atl_r01",
            "sample": "atl_s01",
            "donor": str(cohort.donor[0]),
            "source": "atlas",
            "slide": "ATL1",
        }
    ]
    overlap_rejected = False
    try:
        audit_canonical_identities(overlap_records)
    except IdentityCollisionError:
        overlap_rejected = True
    cw_audit = audit_canonical_identities(
        overlap_records,
        crosswalk={
            ("spatial", str(cohort.donor[0])): "SUBJ_OVERLAP",
            ("atlas", str(cohort.donor[0])): "SUBJ_OVERLAP",
        },
        crosswalk_evidence="synthetic_manifest_v1",
    )
    checks["atlas_overlap"] = {
        "passed": (
            overlap_rejected
            and len(cw_audit["crosswalk_overlaps"]) == 1
            and cw_audit["atlas_independence_status"] == "documented_overlap_excluded"
            and cw_audit["biological_independence_proven"] is False
        ),
        "detail": "Atlas overlap rejected without crosswalk and flagged without claiming biological proof.",
    }

    # 10. Identifier collisions (case & punctuation) rejected; distinct IDs preserved
    case_rejected = False
    punct_rejected = False
    distinct_ok = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "r1", "sample": "s1", "donor": "Donor_01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "r2", "sample": "s2", "donor": "donor_01", "source": "spatial", "slide": "TMA1"},
            ]
        )
    except IdentityCollisionError:
        case_rejected = True
    try:
        audit_canonical_identities(
            [
                {"row_id": "r1", "sample": "s1", "donor": "Donor-01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "r2", "sample": "s2", "donor": "Donor_01", "source": "spatial", "slide": "TMA1"},
            ]
        )
    except IdentityCollisionError:
        punct_rejected = True
    distinct_res = audit_canonical_identities(
        [
            {"row_id": "r1", "sample": "s1", "donor": "syn_ipf_d01", "source": "spatial", "slide": "TMA1"},
            {"row_id": "r2", "sample": "s2", "donor": "syn_ipf_d10", "source": "spatial", "slide": "TMA1"},
            {"row_id": "r3", "sample": "s3", "donor": "IPF_01", "source": "spatial", "slide": "TMA1"},
            {"row_id": "r4", "sample": "s4", "donor": "CTRL_01", "source": "spatial", "slide": "TMA1"},
        ]
    )
    distinct_ok = distinct_res["n_donors"] == 4
    checks["identifier_collisions"] = {
        "passed": case_rejected and punct_rejected and distinct_ok,
        "detail": "Case and punctuation collisions rejected while distinct IDs (d01 vs d10, IPF vs CTRL) preserved.",
    }

    # 11. Cross-source alias namespace collision rejected
    cross_alias_rejected = False
    try:
        audit_canonical_identities(
            [
                {"row_id": "r1", "sample": "s1", "donor": "D01", "source": "spatial", "slide": "TMA1"},
                {"row_id": "r2", "sample": "s2", "donor": "d-01", "source": "atlas", "slide": "ATL1"},
            ]
        )
    except IdentityCollisionError:
        cross_alias_rejected = True
    checks["cross_source_aliases"] = {
        "passed": cross_alias_rejected,
        "detail": "Cross-source alias collision (spatial:D01 vs atlas:d-01) raises IdentityCollisionError.",
    }

    n_passed = sum(1 for v in checks.values() if v["passed"])
    return {
        "all_passed": n_passed == len(checks),
        "n_checks": len(checks),
        "n_passed": n_passed,
        "checks": checks,
    }
