"""Unit tests for shared s03 production types, panels, configuration, and fixtures."""
from __future__ import annotations

import unittest

import numpy as np

from phase2.production.types import (
    EXACT_SHARED_LEN,
    LOCKED_PANEL_LEN,
    LOCKED_PANEL_SHA256,
    ExperimentConfig,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    canonical_json,
    load_reference_panels,
    normalize_weighting_scheme,
    validate_count_matrix,
    validate_gene_sequence,
)


class TestProductionTypes(unittest.TestCase):
    def test_reference_panels_reconstruct_locked_343_and_336(self) -> None:
        panels = load_reference_panels()
        self.assertEqual(len(panels.spatial_343), LOCKED_PANEL_LEN)
        self.assertEqual(panels.spatial_343_sha256, LOCKED_PANEL_SHA256)
        self.assertEqual(len(panels.shared_336), EXACT_SHARED_LEN)
        self.assertEqual(len(panels.missing_from_atlas_7), 7)
        self.assertEqual(len(panels.missing_without_alias_6), 6)
        self.assertEqual(dict(panels.alias_candidates), {"CTGF": "CCN2"})
        self.assertEqual(len(panels.low_detection_54), 54)

    def test_experiment_config_validation_and_digest(self) -> None:
        cfg_a = ExperimentConfig(split_scheme="option_a", sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"))
        cfg_b = ExperimentConfig(split_scheme="option_b")
        self.assertEqual(len(cfg_a.digest()), 64)
        self.assertNotEqual(cfg_a.digest(), cfg_b.digest())

        with self.assertRaises(ValueError):
            ExperimentConfig(split_scheme="option_b", sealed_donors=("syn_ipf_d00", "syn_ctrl_d00"))
        with self.assertRaises(ValueError):
            ExperimentConfig(split_scheme="option_a", sealed_classification="confirmatory")
        with self.assertRaises(ValueError):
            ExperimentConfig(split_scheme="option_a", budgets=(3, 8))

    def test_canonical_json_rejects_nan(self) -> None:
        with self.assertRaises(ValueError):
            canonical_json({"bad": float("nan")})

    def test_gene_and_count_validators(self) -> None:
        self.assertEqual(validate_gene_sequence(["G1", "G2"]), ("G1", "G2"))
        with self.assertRaises(ValueError):
            validate_gene_sequence(["G1", "g1"])
        with self.assertRaises(ValueError):
            validate_count_matrix(np.array([[1.5, 0.0]]))
        with self.assertRaises(ValueError):
            validate_count_matrix(np.array([[-1.0, 0.0]]))
        self.assertEqual(
            normalize_weighting_scheme("equal_group_donor_sample"),
            "equal_group_donor_sample_tile",
        )

    def test_synthetic_fixture_determinism_and_without_outcomes(self) -> None:
        spec = SyntheticFixtureSpec(seed=101, n_genes_small=24)
        paired1, atlas1 = build_base_synthetic_fixture(spec)
        paired2, atlas2 = build_base_synthetic_fixture(spec)
        self.assertTrue(np.array_equal(paired1.X, paired2.X))
        assert paired1.Y_counts is not None and paired2.Y_counts is not None
        self.assertTrue(np.array_equal(paired1.Y_counts, paired2.Y_counts))
        self.assertTrue(np.array_equal(atlas1.counts, atlas2.counts))
        self.assertEqual(atlas1.independence_status, "unknown")
        self.assertEqual(str(paired1.source[0]), "synthetic_spatial_b1")
        self.assertEqual(str(atlas1.source[0]), "synthetic_atlas_gse136831")
        self.assertIn("syn_sB19", paired1.zero_retained_genes)
        stripped = paired1.without_outcomes()
        self.assertIsNone(stripped.Y_counts)


if __name__ == "__main__":
    unittest.main()
