"""Unit tests for Phase 2 s03 atlas mixtures and negative controls (atlas-s03)."""
from __future__ import annotations

from dataclasses import FrozenInstanceError
import unittest

import numpy as np

from phase2.production.atlas import (
    GSE136831_STATUS,
    MixtureBatch,
    allocate_lineage_quota,
    make_abundance_stratified_gene_shuffle_control,
    make_global_gene_shuffle_control,
    sample_atlas_mixtures,
    verify_control_properties,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExposureTrackerProtocol,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    load_reference_panels,
)


class _MockExposureTracker:
    def __init__(self) -> None:
        self.calls: list[dict[str, object]] = []

    def record_exposure(
        self,
        *,
        operation: str,
        paired_donors: object,
        budget: int | None = None,
        atlas_donors: object = (),
        run_key: str = "",
    ) -> dict[str, object]:
        entry = {
            "operation": operation,
            "paired_donors": tuple(paired_donors),  # type: ignore[arg-type]
            "budget": budget,
            "atlas_donors": tuple(atlas_donors),  # type: ignore[arg-type]
            "run_key": run_key,
        }
        self.calls.append(entry)
        return entry


class TestAtlasStatusAndValidation(unittest.TestCase):
    def test_gse136831_status_constants_and_immutability(self) -> None:
        self.assertEqual(GSE136831_STATUS.exact_shared_genes, 336)
        self.assertEqual(dict(GSE136831_STATUS.potential_aliases), {"CTGF": "CCN2"})
        self.assertEqual(GSE136831_STATUS.missing_genes, 6)
        self.assertEqual(GSE136831_STATUS.low_detection_genes_below_1pct, 54)
        self.assertEqual(GSE136831_STATUS.eligible_ipf_cells, 144_404)
        self.assertEqual(GSE136831_STATUS.eligible_ipf_donors, 32)
        self.assertEqual(GSE136831_STATUS.eligible_control_cells, 95_303)
        self.assertEqual(GSE136831_STATUS.eligible_control_donors, 28)
        self.assertEqual(GSE136831_STATUS.biological_donor_independence, "unknown")
        self.assertEqual(GSE136831_STATUS.random_myeloid_fraction_range, (0.685, 0.773))
        self.assertEqual(GSE136831_STATUS.excluded_groups, ("COPD",))
        with self.assertRaises(FrozenInstanceError):
            GSE136831_STATUS.exact_shared_genes = 337  # type: ignore[misc]
        with self.assertRaises(TypeError):
            GSE136831_STATUS.potential_aliases["NEW"] = "BAD"  # type: ignore[index]

    def test_unverified_independence_claim_rejected(self) -> None:
        _, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=101))
        claimed = AtlasReferenceData(
            cell_id=atlas.cell_id,
            donor=atlas.donor,
            source=atlas.source,
            disease_group=atlas.disease_group,
            lineage=atlas.lineage,
            genes=atlas.genes,
            counts=atlas.counts,
            independence_status="documented_disjoint",
        )
        with self.assertRaises(ValueError):
            sample_atlas_mixtures(claimed, mixtures_per_group=6, cells_per_mixture=100, seed=1)
        # With explicit documented evidence string, accepted and recorded.
        batch = sample_atlas_mixtures(
            claimed,
            mixtures_per_group=6,
            cells_per_mixture=100,
            seed=1,
            independence_evidence="synthetic test proof string",
        )
        self.assertEqual(batch.independence_status, "documented_disjoint")
        self.assertEqual(batch.independence_evidence, "synthetic test proof string")


class TestAtlasMixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        _, cls.atlas = build_base_synthetic_fixture(
            SyntheticFixtureSpec(
                seed=20261219,
                n_atlas_ipf_donors=6,
                n_atlas_ctrl_donors=6,
                cells_per_atlas_donor=220,
            )
        )

    def test_deterministic_reproducibility_and_seed_sensitivity(self) -> None:
        b1 = sample_atlas_mixtures(self.atlas, mixtures_per_group=24, cells_per_mixture=100, seed=29)
        b2 = sample_atlas_mixtures(self.atlas, mixtures_per_group=24, cells_per_mixture=100, seed=29)
        b3 = sample_atlas_mixtures(self.atlas, mixtures_per_group=24, cells_per_mixture=100, seed=30)

        self.assertTrue(np.array_equal(b1.mixture_id, b2.mixture_id))
        self.assertTrue(np.array_equal(b1.donor, b2.donor))
        self.assertTrue(np.array_equal(b1.disease_group, b2.disease_group))
        self.assertTrue(np.array_equal(b1.membership_cell_ids, b2.membership_cell_ids))
        self.assertTrue(np.array_equal(b1.membership_cell_indices, b2.membership_cell_indices))
        self.assertTrue(np.array_equal(b1.raw_sum_counts, b2.raw_sum_counts))
        self.assertFalse(np.array_equal(b1.membership_cell_ids, b3.membership_cell_ids))

    def test_disease_and_donor_balance_and_single_donor_default(self) -> None:
        batch = sample_atlas_mixtures(
            self.atlas, mixtures_per_group=24, cells_per_mixture=100, seed=29, donor_balanced=True
        )
        self.assertEqual(batch.n_mixtures, 48)
        self.assertTrue(batch.single_donor_per_mixture)
        self.assertEqual(int(np.sum(batch.disease_group == "IPF")), 24)
        self.assertEqual(int(np.sum(batch.disease_group == "Control")), 24)

        # Each of the 6 IPF and 6 Control donors should have exactly 4 mixtures.
        unique_donors, counts = np.unique(batch.donor, return_counts=True)
        self.assertEqual(len(unique_donors), 12)
        self.assertTrue(np.all(counts == 4))

        # Every mixture's member cells must belong to the single recorded donor.
        cell_to_donor = dict(zip(self.atlas.cell_id.tolist(), self.atlas.donor.tolist()))
        for i in range(batch.n_mixtures):
            member_donors = {cell_to_donor[c] for c in batch.membership_cell_ids[i].tolist()}
            self.assertEqual(member_donors, {str(batch.donor[i])})

        # Verify raw sums equal exact sum of member cell counts.
        for i in range(batch.n_mixtures):
            expected = self.atlas.counts[batch.membership_cell_indices[i]].astype(np.float64).sum(axis=0)
            self.assertTrue(np.array_equal(batch.raw_sum_counts[i], expected))

    def test_multi_donor_pooled_explicit_mode(self) -> None:
        batch = sample_atlas_mixtures(
            self.atlas,
            mixtures_per_group=6,
            cells_per_mixture=100,
            seed=29,
            single_donor_per_mixture=False,
        )
        self.assertTrue(np.all(batch.donor == "multi_donor"))
        self.assertEqual(batch.sampling_mode, "multi_donor_pooled")

    def test_prohibited_donor_blocking_with_casefold_and_source_alias(self) -> None:
        # Construct an atlas with full-length source strings (works around np.full(..., dtype=str)
        # truncation in build_base_synthetic_fixture).
        full_src = np.asarray(["synthetic_atlas_gse136831"] * len(self.atlas.cell_id), dtype=object)
        atlas_src = AtlasReferenceData(
            cell_id=self.atlas.cell_id,
            donor=self.atlas.donor,
            source=full_src,
            disease_group=self.atlas.disease_group,
            lineage=self.atlas.lineage,
            genes=self.atlas.genes,
            counts=self.atlas.counts,
            independence_status="unknown",
        )
        batch = sample_atlas_mixtures(
            atlas_src,
            mixtures_per_group=18,
            cells_per_mixture=100,
            seed=29,
            prohibited_donors=(
                "ATL_IPF_D00",
                "synthetic_atlas_gse136831:atl_ctrl_d01",
                "synthetic_atlas_gse136831::ATL_IPF_D02",
            ),
        )
        used = set(batch.donor.tolist())
        self.assertNotIn("atl_ipf_d00", used)
        self.assertNotIn("atl_ctrl_d01", used)
        self.assertNotIn("atl_ipf_d02", used)

        # Blocking all Control donors must raise ValueError.
        all_ctrl = tuple(f"atl_ctrl_d{i:02d}" for i in range(6))
        with self.assertRaises(ValueError):
            sample_atlas_mixtures(
                atlas_src,
                mixtures_per_group=10,
                cells_per_mixture=100,
                seed=29,
                prohibited_donors=all_ctrl,
            )

    def test_replacement_and_small_donor_policy(self) -> None:
        # Shrink one donor to 40 cells to test small-donor handling at cells_per_mixture=100.
        keep_mask = np.ones(len(self.atlas.cell_id), dtype=bool)
        d0_idx = np.where(self.atlas.donor == "atl_ipf_d00")[0]
        keep_mask[d0_idx[40:]] = False
        small_atlas = AtlasReferenceData(
            cell_id=self.atlas.cell_id[keep_mask],
            donor=self.atlas.donor[keep_mask],
            source=self.atlas.source[keep_mask],
            disease_group=self.atlas.disease_group[keep_mask],
            lineage=self.atlas.lineage[keep_mask],
            genes=self.atlas.genes,
            counts=self.atlas.counts[keep_mask],
            independence_status="unknown",
        )

        # Default policy raises ValueError without replacement.
        with self.assertRaises(ValueError):
            sample_atlas_mixtures(
                small_atlas,
                mixtures_per_group=10,
                cells_per_mixture=100,
                seed=7,
                with_replacement=False,
                min_donor_cells_policy="error",
            )

        # skip_small_donors skips atl_ipf_d00 and logs it.
        skipped_batch = sample_atlas_mixtures(
            small_atlas,
            mixtures_per_group=10,
            cells_per_mixture=100,
            seed=7,
            with_replacement=False,
            min_donor_cells_policy="skip_small_donors",
        )
        self.assertIn("atl_ipf_d00", skipped_batch.skipped_donors)
        self.assertNotIn("atl_ipf_d00", set(skipped_batch.donor.tolist()))

        # with_replacement=True retains atl_ipf_d00 and allows repeated cell IDs.
        rep_batch = sample_atlas_mixtures(
            small_atlas,
            mixtures_per_group=12,
            cells_per_mixture=100,
            seed=7,
            with_replacement=True,
        )
        self.assertIn("atl_ipf_d00", set(rep_batch.donor.tolist()))
        d0_mix_row = int(np.where(rep_batch.donor == "atl_ipf_d00")[0][0])
        self.assertLess(len(set(rep_batch.membership_cell_ids[d0_mix_row].tolist())), 100)

    def test_lineage_stratified_composition_shift(self) -> None:
        random_batch = sample_atlas_mixtures(
            self.atlas, mixtures_per_group=24, cells_per_mixture=100, seed=29
        )
        target_weights = {"Myeloid": 0.25, "Epithelial": 0.35, "Stromal": 0.25, "Lymphoid": 0.15}
        quota = allocate_lineage_quota(target_weights, 100)
        self.assertEqual(sum(quota.values()), 100)

        strat_batch = sample_atlas_mixtures(
            self.atlas,
            mixtures_per_group=24,
            cells_per_mixture=100,
            seed=29,
            with_replacement=True,
            lineage_weights=target_weights,
        )
        rand_myeloid = float(np.mean(random_batch.lineage_fractions["Myeloid"]))
        strat_myeloid = float(np.mean(strat_batch.lineage_fractions["Myeloid"]))
        self.assertGreater(rand_myeloid, 0.55)
        self.assertAlmostEqual(strat_myeloid, 0.25, places=6)
        self.assertAlmostEqual(float(np.mean(strat_batch.lineage_fractions["Epithelial"])), 0.35, places=6)
        self.assertAlmostEqual(float(np.mean(strat_batch.lineage_fractions["Stromal"])), 0.25, places=6)
        self.assertAlmostEqual(float(np.mean(strat_batch.lineage_fractions["Lymphoid"])), 0.15, places=6)
        # Some donors in the synthetic atlas have fewer than 35 epithelial or 25 stromal cells.
        self.assertGreaterEqual(strat_batch.replaced_mixture_count, 0)

    def test_mixture_size_sensitivity(self) -> None:
        prev_median = 0.0
        for size in (25, 50, 100, 200):
            batch = sample_atlas_mixtures(
                self.atlas,
                mixtures_per_group=12,
                cells_per_mixture=size,
                seed=29,
                with_replacement=False,
            )
            self.assertEqual(batch.membership_cell_ids.shape, (24, size))
            summary = batch.summary()
            self.assertEqual(summary["zero_total_mixtures"], 0)
            self.assertGreater(summary["total_umi_median"], prev_median)
            prev_median = summary["total_umi_median"]

    def test_exposure_tracker_integration(self) -> None:
        tracker = _MockExposureTracker()
        self.assertIsInstance(tracker, ExposureTrackerProtocol)
        batch = sample_atlas_mixtures(
            self.atlas,
            mixtures_per_group=12,
            cells_per_mixture=100,
            seed=29,
            prohibited_donors=("atl_ipf_d00",),
            exposure_tracker=tracker,
            run_key="unit_test_atlas",
        )
        self.assertEqual(len(tracker.calls), 1)
        call = tracker.calls[0]
        self.assertEqual(call["operation"], "preprocessing")
        self.assertEqual(call["run_key"], "unit_test_atlas")
        self.assertEqual(set(call["atlas_donors"]), set(batch.donor.tolist()))  # type: ignore[arg-type]
        self.assertNotIn("atl_ipf_d00", call["atlas_donors"])  # type: ignore[operator]


class TestAtlasNegativeControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        _, cls.atlas_small = build_base_synthetic_fixture(
            SyntheticFixtureSpec(seed=303, cells_per_atlas_donor=140)
        )
        cls.mix_small = sample_atlas_mixtures(
            cls.atlas_small, mixtures_per_group=12, cells_per_mixture=100, seed=29
        )

    def test_global_gene_shuffle_derangement_and_membership_preservation(self) -> None:
        c1 = make_global_gene_shuffle_control(self.mix_small, seed=43)
        c2 = make_global_gene_shuffle_control(self.mix_small, seed=43)
        self.assertTrue(np.array_equal(c1.gene_permutation, c2.gene_permutation))
        self.assertTrue(np.array_equal(c1.mixtures.raw_sum_counts, c2.mixtures.raw_sum_counts))

        report = verify_control_properties(self.mix_small, c1)
        self.assertTrue(report["all_passed"], msg=str(report))
        self.assertTrue(report["membership_ids_identical"])
        self.assertTrue(report["membership_indices_identical"])
        self.assertTrue(report["row_totals_identical"])
        self.assertTrue(report["marginal_distributions_preserved"])
        self.assertTrue(report["is_derangement"])
        self.assertEqual(report["fixed_point_count"], 0)
        self.assertEqual(report["fixed_gene_fraction"], 0.0)
        self.assertFalse(report["alignment_reconstructed"])

        # Stress test across 25 seeds: zero accidental alignment reconstruction ever.
        for seed in range(25):
            ctrl = make_global_gene_shuffle_control(self.mix_small, seed=1000 + seed)
            chk = verify_control_properties(self.mix_small, ctrl)
            self.assertTrue(chk["all_passed"])
            self.assertEqual(chk["fixed_point_count"], 0)

    def test_abundance_stratified_shuffle_with_54_low_detection_genes(self) -> None:
        panels = load_reference_panels()
        self.assertEqual(len(panels.low_detection_54), 54)

        _, atlas_336 = build_base_synthetic_fixture(
            SyntheticFixtureSpec(
                seed=404,
                use_full_343_panel=True,
                n_atlas_ipf_donors=4,
                n_atlas_ctrl_donors=4,
                cells_per_atlas_donor=120,
            )
        )
        mix_336 = sample_atlas_mixtures(atlas_336, mixtures_per_group=8, cells_per_mixture=100, seed=29)
        self.assertEqual(mix_336.n_genes, 336)

        # Mode 1: own_stratum (all 54 low-detection genes strictly deranged within their own stratum).
        ctrl_own = make_abundance_stratified_gene_shuffle_control(
            mix_336,
            seed=43,
            n_strata=4,
            fixed_low_detection_genes=panels.low_detection_54,
            low_detection_mode="own_stratum",
        )
        rep_own = verify_control_properties(mix_336, ctrl_own)
        self.assertTrue(rep_own["all_passed"], msg=str(rep_own))
        self.assertTrue(rep_own["stratum_preservation_ok"])
        self.assertTrue(rep_own["is_derangement"])
        self.assertEqual(rep_own["fixed_point_count"], 0)
        self.assertEqual(len(ctrl_own.fixed_low_detection_genes), 54)

        # Mode 2: held_fixed (exact 54 low-detection genes fixed; all remaining 282 strictly deranged).
        ctrl_fixed = make_abundance_stratified_gene_shuffle_control(
            mix_336,
            seed=43,
            n_strata=4,
            fixed_low_detection_genes=panels.low_detection_54,
            low_detection_mode="held_fixed",
        )
        rep_fixed = verify_control_properties(mix_336, ctrl_fixed)
        self.assertTrue(rep_fixed["all_passed"], msg=str(rep_fixed))
        self.assertTrue(rep_fixed["stratum_preservation_ok"])
        self.assertTrue(rep_fixed["non_fixed_stratum_deranged"])
        self.assertEqual(rep_fixed["fixed_point_count"], 54)
        self.assertAlmostEqual(rep_fixed["fixed_gene_fraction"], 54 / 336, places=12)
        self.assertFalse(rep_fixed["alignment_reconstructed"])

    def test_verify_detects_tampered_membership_and_identity_permutation(self) -> None:
        ctrl = make_global_gene_shuffle_control(self.mix_small, seed=43)
        tampered_ids = ctrl.mixtures.membership_cell_ids.copy()
        tampered_ids[0, 0] = "tampered_cell_id"
        tampered_batch = MixtureBatch(
            mixture_id=ctrl.mixtures.mixture_id,
            donor=ctrl.mixtures.donor,
            disease_group=ctrl.mixtures.disease_group,
            genes=ctrl.mixtures.genes,
            raw_sum_counts=ctrl.mixtures.raw_sum_counts,
            membership_cell_indices=ctrl.mixtures.membership_cell_indices,
            membership_cell_ids=tampered_ids,
            lineage_fractions=ctrl.mixtures.lineage_fractions,
            sampling_seed=ctrl.mixtures.sampling_seed,
            cells_per_mixture=ctrl.mixtures.cells_per_mixture,
            with_replacement=ctrl.mixtures.with_replacement,
            sampling_mode=ctrl.mixtures.sampling_mode,
        )
        tampered_ctrl = type(ctrl)(
            control_type=ctrl.control_type,
            mixtures=tampered_batch,
            gene_permutation=ctrl.gene_permutation,
            control_seed=ctrl.control_seed,
            fixed_point_count=ctrl.fixed_point_count,
            fixed_gene_fraction=ctrl.fixed_gene_fraction,
        )
        rep = verify_control_properties(self.mix_small, tampered_ctrl)
        self.assertFalse(rep["all_passed"])
        self.assertFalse(rep["membership_ids_identical"])

        # Identity permutation must fail alignment check.
        identity = np.arange(self.mix_small.n_genes, dtype=np.int64)
        id_batch = MixtureBatch(
            mixture_id=self.mix_small.mixture_id,
            donor=self.mix_small.donor,
            disease_group=self.mix_small.disease_group,
            genes=self.mix_small.genes,
            raw_sum_counts=self.mix_small.raw_sum_counts,
            membership_cell_indices=self.mix_small.membership_cell_indices,
            membership_cell_ids=self.mix_small.membership_cell_ids,
            lineage_fractions=self.mix_small.lineage_fractions,
            sampling_seed=self.mix_small.sampling_seed,
            cells_per_mixture=self.mix_small.cells_per_mixture,
            with_replacement=self.mix_small.with_replacement,
            sampling_mode=self.mix_small.sampling_mode,
        )
        id_ctrl = type(ctrl)(
            control_type="global_gene_shuffle",
            mixtures=id_batch,
            gene_permutation=identity,
            control_seed=0,
            fixed_point_count=self.mix_small.n_genes,
            fixed_gene_fraction=1.0,
        )
        rep_id = verify_control_properties(self.mix_small, id_ctrl)
        self.assertFalse(rep_id["all_passed"])
        self.assertTrue(rep_id["alignment_reconstructed"])


if __name__ == "__main__":
    unittest.main()
