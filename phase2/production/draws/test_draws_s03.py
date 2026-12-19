"""Unit tests for phase2.production.draws (draws-s03)."""
from __future__ import annotations

import unittest

import numpy as np

from phase2.production.draws import (
    MatchedDrawPair,
    OuterFoldPlan,
    SplitManifest,
    analyze_coded_b1_evidence,
    build_split_manifest,
    compare_option_a_vs_option_b,
    compute_tile_weights,
    generate_matched_draws_for_pool,
)
from phase2.production.types import SyntheticFixtureSpec, build_base_synthetic_fixture


class TestMatchedDrawGenerator(unittest.TestCase):
    def test_option_a_pool_uses_all_five_unique_set8_and_distinct_nested_set4(self) -> None:
        pool_ipf = [f"I{i}" for i in range(5)]
        pool_ctrl = [f"C{i}" for i in range(4)]
        draws = generate_matched_draws_for_pool(pool_ipf, pool_ctrl, n_draws=5, draw_seed=0)
        self.assertEqual(len(draws), 5)
        self.assertEqual(len({d.donors_4 for d in draws}), 5)
        self.assertEqual(len({d.donors_8 for d in draws}), 5)
        for d in draws:
            self.assertIsInstance(d, MatchedDrawPair)
            self.assertEqual(len(d.donors_4), 4)
            self.assertEqual(len(d.donors_8), 8)
            self.assertTrue(set(d.donors_4) < set(d.donors_8))
            self.assertEqual(sum(1 for x in d.donors_4 if x.startswith("I")), 2)
            self.assertEqual(sum(1 for x in d.donors_4 if x.startswith("C")), 2)
            self.assertEqual(sum(1 for x in d.donors_8 if x.startswith("I")), 4)
            self.assertEqual(sum(1 for x in d.donors_8 if x.startswith("C")), 4)

    def test_option_b_pool_distinct_balanced_nested_and_min_imbalance(self) -> None:
        pool_ipf = [f"I{i}" for i in range(6)]
        pool_ctrl = [f"C{i}" for i in range(5)]
        draws = generate_matched_draws_for_pool(pool_ipf, pool_ctrl, n_draws=5, draw_seed=7)
        self.assertEqual(len(draws), 5)
        self.assertEqual(len({d.donors_4 for d in draws}), 5)
        self.assertEqual(len({d.donors_8 for d in draws}), 5)
        counts_ipf_8 = {d: 0 for d in pool_ipf}
        counts_ctrl_8 = {d: 0 for d in pool_ctrl}
        for pair in draws:
            self.assertTrue(set(pair.donors_4) < set(pair.donors_8))
            for d in pair.donors_8:
                if d in counts_ipf_8:
                    counts_ipf_8[d] += 1
                else:
                    counts_ctrl_8[d] += 1
        # Optimal balance for 5 draws of 4 from 6 IPF is [3,3,3,3,4,4] (range 1).
        self.assertLessEqual(max(counts_ipf_8.values()) - min(counts_ipf_8.values()), 1)
        # Optimal balance for 5 draws of 4 from 5 Control is [4,4,4,4,4] (range 0).
        self.assertEqual(max(counts_ctrl_8.values()) - min(counts_ctrl_8.values()), 0)

    def test_input_ordering_invariance(self) -> None:
        ipf_a = ["I0", "I1", "I2", "I3", "I4", "I5"]
        ctrl_a = ["C0", "C1", "C2", "C3", "C4"]
        ipf_b = ["I5", "I2", "I0", "I4", "I1", "I3"]
        ctrl_b = ["C3", "C0", "C4", "C1", "C2"]
        d1 = generate_matched_draws_for_pool(ipf_a, ctrl_a, n_draws=5, draw_seed=42)
        d2 = generate_matched_draws_for_pool(ipf_b, ctrl_b, n_draws=5, draw_seed=42)
        self.assertEqual(d1, d2)

    def test_infeasible_pool_rejections_and_allow_fewer(self) -> None:
        with self.assertRaises(ValueError):
            generate_matched_draws_for_pool(["I0"], ["C0", "C1", "C2", "C3"])
        with self.assertRaises(ValueError):
            generate_matched_draws_for_pool(["I0", "I1", "I2"], ["C0", "C1", "C2", "C3"])
        with self.assertRaises(ValueError):
            generate_matched_draws_for_pool(["I0", "I0", "I1", "I2", "I3"], ["C0", "C1", "C2", "C3"])
        with self.assertRaises(ValueError):
            generate_matched_draws_for_pool(["I0", "I1", "I2", "I3", "X"], ["C0", "C1", "C2", "X"])
        # 4x4 pool has only 1 distinct set8.
        with self.assertRaises(ValueError):
            generate_matched_draws_for_pool(["I0", "I1", "I2", "I3"], ["C0", "C1", "C2", "C3"], n_draws=5)
        fewer = generate_matched_draws_for_pool(
            ["I0", "I1", "I2", "I3"], ["C0", "C1", "C2", "C3"], n_draws=5, allow_fewer=True
        )
        self.assertEqual(len(fewer), 1)
        self.assertTrue(set(fewer[0].donors_4) < set(fewer[0].donors_8))


class TestSplitManifest(unittest.TestCase):
    def setUp(self) -> None:
        self.ipf = [f"syn_ipf_d{i:02d}" for i in range(7)]
        self.ctrl = [f"syn_ctrl_d{i:02d}" for i in range(6)]
        self.tma = {d: f"TMA{(i % 4) + 1}" for i, d in enumerate(self.ipf + self.ctrl)}

    def test_option_a_and_b_combinatorics_and_equal_test_weights(self) -> None:
        expected = [
            ("option_a", "cyclic", 6, 60, 5, 180, 11),
            ("option_a", "all_pairs", 30, 60, 5, 180, 11),
            ("option_b", "cyclic", 7, 150, 75, 2700, 13),
            ("option_b", "all_pairs", 42, 150, 75, 2700, 13),
        ]
        for scheme, mode, n_folds, e4, e8, enest, n_tested in expected:
            m = build_split_manifest(
                self.ipf,
                self.ctrl,
                split_scheme=scheme,
                pairing_mode=mode,
                sealed_pair=(self.ipf[0], self.ctrl[0]) if scheme == "option_a" else None,
                draw_seed=3,
                model_seed=17,
                donor_to_tma=self.tma,
            )
            self.assertIsInstance(m, SplitManifest)
            self.assertEqual(len(m.folds), n_folds)
            self.assertEqual(len(m.test_weight_sums), n_tested)
            self.assertTrue(m.imbalance_metrics["equal_test_weight_verified"])
            self.assertTrue(m.imbalance_metrics["all_nested_4_in_8"])
            self.assertEqual(m.imbalance_metrics["unique_set4_per_fold_min"], 5)
            self.assertEqual(m.imbalance_metrics["unique_set8_per_fold_min"], 5)
            for d, total in m.test_weight_sums.items():
                self.assertAlmostEqual(total, 1.0, places=12, msg=f"{scheme}/{mode}/{d}")
            for fold in m.folds:
                self.assertIsInstance(fold, OuterFoldPlan)
                self.assertEqual(fold.n_eligible_set4, e4)
                self.assertEqual(fold.n_eligible_set8, e8)
                self.assertEqual(fold.n_eligible_nested_pairs, enest)
            self.assertIn("tma_analysis", m.imbalance_metrics)
            self.assertTrue(len(m.digest()) == 64)

    def test_draw_seed_separated_from_model_seed(self) -> None:
        m1 = build_split_manifest(
            self.ipf, self.ctrl, split_scheme="option_b", pairing_mode="cyclic", draw_seed=5, model_seed=17
        )
        m2 = build_split_manifest(
            self.ipf, self.ctrl, split_scheme="option_b", pairing_mode="cyclic", draw_seed=5, model_seed=999
        )
        m3 = build_split_manifest(
            self.ipf, self.ctrl, split_scheme="option_b", pairing_mode="cyclic", draw_seed=6, model_seed=17
        )
        self.assertEqual(m1.folds, m2.folds)
        self.assertEqual(m1.donor_inclusion_counts_4, m2.donor_inclusion_counts_4)
        self.assertEqual(m1.donor_inclusion_counts_8, m2.donor_inclusion_counts_8)
        self.assertEqual(m1.test_weight_sums, m2.test_weight_sums)
        self.assertEqual(m1.imbalance_metrics, m2.imbalance_metrics)
        self.assertNotEqual(m1.digest(), m2.digest())  # model_seed bound in manifest digest
        self.assertNotEqual(m1.folds, m3.folds)

    def test_manifest_input_order_invariance(self) -> None:
        m1 = build_split_manifest(
            self.ipf, self.ctrl, split_scheme="option_a", pairing_mode="cyclic", draw_seed=11, model_seed=17
        )
        m2 = build_split_manifest(
            list(reversed(self.ipf)),
            list(reversed(self.ctrl)),
            split_scheme="option_a",
            pairing_mode="cyclic",
            draw_seed=11,
            model_seed=17,
        )
        self.assertEqual(m1.digest(), m2.digest())

    def test_manifest_validation_errors(self) -> None:
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, split_scheme="option_b", sealed_pair=(self.ipf[0], self.ctrl[0]))
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, split_scheme="option_a", sealed_pair=(self.ipf[0], self.ipf[1]))
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, split_scheme="bad_scheme")
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, pairing_mode="random")
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, protocol_rule="bad_rule")
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, draw_seed=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            build_split_manifest(self.ipf, self.ctrl, donor_to_tma={self.ipf[0]: "TMA1"})


class TestTileWeighting(unittest.TestCase):
    def test_all_schemes_sum_to_one_and_respect_active_mask(self) -> None:
        paired, _ = build_base_synthetic_fixture(SyntheticFixtureSpec())
        mask = np.ones(len(paired.row_id), dtype=bool)
        mask[:10] = False
        for scheme in (
            "equal_group_donor_sample_tile",
            "equal_donor_sample_tile",
            "equal_sample_tile",
            "equal_tile",
            "equal_group_donor_sample",
            "hierarchical",
        ):
            w = compute_tile_weights(
                paired.donor, paired.sample, paired.disease_group, scheme=scheme, active_mask=mask
            )
            self.assertEqual(w.shape, (len(paired.row_id),))
            self.assertTrue(np.all(w >= 0.0))
            self.assertTrue(np.all(w[~mask] == 0.0))
            self.assertAlmostEqual(float(w.sum()), 1.0, places=12)

    def test_tile_duplication_exact_invariance(self) -> None:
        rng = np.random.default_rng(123)
        donor = np.array(["D1", "D1", "D1", "D2", "D3", "D3", "D4"])
        sample = np.array(["S1a", "S1a", "S1b", "S2", "S3", "S3", "S4"])
        group = np.array(["IPF", "IPF", "IPF", "IPF", "Control", "Control", "Control"])
        X = rng.normal(size=(len(donor), 5))

        w_base = compute_tile_weights(donor, sample, group, scheme="equal_group_donor_sample_tile")

        # Duplicate every tile of sample S1a three times.
        s1a_idx = np.flatnonzero(sample == "S1a")
        dup_idx = np.concatenate([np.arange(len(donor)), s1a_idx, s1a_idx])
        w_dup = compute_tile_weights(
            donor[dup_idx], sample[dup_idx], group[dup_idx], scheme="equal_group_donor_sample_tile"
        )

        for d in sorted(set(donor.tolist())):
            self.assertAlmostEqual(
                float(w_base[donor == d].sum()),
                float(w_dup[donor[dup_idx] == d].sum()),
                places=12,
            )
        for s in sorted(set(sample.tolist())):
            self.assertAlmostEqual(
                float(w_base[sample == s].sum()),
                float(w_dup[sample[dup_idx] == s].sum()),
                places=12,
            )
        # Weighted gene mean and weighted covariance invariance.
        mean_base = np.average(X, axis=0, weights=w_base)
        mean_dup = np.average(X[dup_idx], axis=0, weights=w_dup)
        np.testing.assert_allclose(mean_base, mean_dup, atol=1e-12)

        centered_base = X - mean_base
        cov_base = (centered_base * w_base[:, None]).T @ centered_base
        centered_dup = X[dup_idx] - mean_dup
        cov_dup = (centered_dup * w_dup[:, None]).T @ centered_dup
        np.testing.assert_allclose(cov_base, cov_dup, atol=1e-12)

    def test_weighting_validation_errors(self) -> None:
        with self.assertRaises(ValueError):
            compute_tile_weights(["D1", "D1"], ["S1", "S1"], ["IPF", "Control"])
        with self.assertRaises(ValueError):
            compute_tile_weights(["D1", "D2"], ["S1", "S1"], ["IPF", "IPF"])
        with self.assertRaises(ValueError):
            compute_tile_weights(["D1"], ["S1"], ["IPF"], active_mask=[False])
        with self.assertRaises(ValueError):
            compute_tile_weights(["D1"], ["S1"], ["IPF"], scheme="unknown_scheme")


class TestDesignComparison(unittest.TestCase):
    def test_coded_b1_evidence_and_b19_toggle(self) -> None:
        ret = analyze_coded_b1_evidence(include_b19=True)
        exc = analyze_coded_b1_evidence(include_b19=False)
        self.assertEqual(ret["n_samples"], 15)
        self.assertEqual(exc["n_samples"], 14)
        self.assertEqual(ret["total_tiles_kept"], 28517)
        self.assertEqual(exc["total_tiles_kept"], 28517 - 2042)
        self.assertEqual(ret["total_zero_total_tiles"], 81)
        self.assertEqual(exc["total_zero_total_tiles"], 81)

    def test_compare_option_a_vs_option_b(self) -> None:
        res = compare_option_a_vs_option_b(draw_seed=0, model_seed=17)
        self.assertIn("manifests", res)
        self.assertEqual(
            set(res["manifests"].keys()),
            {"option_a_cyclic", "option_a_all_pairs", "option_b_cyclic", "option_b_all_pairs"},
        )
        # Verify production generator fixes Option A legacy set8 collision (3 -> 5).
        opt_a = res["manifests"]["option_a_cyclic"]
        self.assertEqual(opt_a["imbalance_metrics"]["unique_set8_per_fold_min"], 5)
        self.assertLess(opt_a["legacy_raw_seeds_0_4"]["unique_set8_per_fold_max"], 5)
        # Verify sealed pair statistical limits.
        limits = res["sealed_pair_limits"]
        self.assertEqual(limits["n_sealed_donors"], 2)
        self.assertEqual(limits["n_distinct_bootstrap_means"], 3)
        self.assertAlmostEqual(limits["min_two_sided_sign_test_p"], 0.5, places=12)
        self.assertFalse(limits["ci_valid_for_group_inference"])


if __name__ == "__main__":
    unittest.main()
