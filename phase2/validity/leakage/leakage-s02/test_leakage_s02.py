"""Deterministic synthetic perturbation and isolation tests for leakage-s02."""

import copy
import sys
from pathlib import Path
import unittest

import numpy as np

try:
    from . import audit
except ImportError:
    _HERE = str(Path(__file__).resolve().parent)
    if _HERE not in sys.path:
        sys.path.insert(0, _HERE)
    import audit  # type: ignore


def _copy_batch(batch: dict) -> dict:
    return {k: v.copy() for k, v in batch.items()}


def _perturb_donor_rna(batch: dict, donors: list[str], factor: int = 17, offset: int = 500) -> dict:
    out = _copy_batch(batch)
    mask = np.isin(out["patient"], donors)
    out["Y"][mask] = out["Y"][mask] * factor + offset
    return out


class TestPerturbationInvariance(unittest.TestCase):
    def setUp(self):
        self.cohort = audit.make_synthetic_cohort()
        self.batch = self.cohort["batch"]
        self.strata = self.cohort["strata"]
        self.eval_donors = self.cohort["eval_donors"]
        self.sealed_donors = self.cohort["sealed_donors"]
        self.heldout = self.eval_donors + self.sealed_donors
        self.all_patients = sorted(self.strata)
        self.train4 = audit.design.draw(self.all_patients, self.strata, self.heldout, 4, seed=11)
        self.unselected = [d for d in self.cohort["pool"] if d not in self.train4]
        self.assertEqual(len(self.train4), 4)
        self.assertEqual(len(self.unselected), 4)

    def _run_harness(self, batch: dict, atlas_y: np.ndarray | None = None):
        split = audit.splits.assemble(self.train4, self.eval_donors, batch["patient"].tolist())
        idx_tr = split["model_inputs"]["X_train"]
        idx_q = split["model_inputs"]["X_query"]
        y_tr_norm, zero_tr = audit.harness_normalize_log1p(batch["Y"][idx_tr])
        basis = audit.harness_fit_pca_basis(y_tr_norm, atlas_y=atlas_y, rank=3)
        selected_cols = audit.harness_select_features(y_tr_norm, top_k=4)
        fit = audit.harness_weighted_ridge_fit_predict(
            batch["X"][idx_tr], y_tr_norm[:, selected_cols], batch["X"][idx_q]
        )
        return idx_tr, idx_q, y_tr_norm, zero_tr, basis, selected_cols, fit

    def test_evaluation_rna_perturbation_production_and_harness(self):
        perturbed = _perturb_donor_rna(self.batch, self.eval_donors)
        # Production: design.draw does not depend on RNA at all.
        self.assertEqual(
            self.train4,
            audit.design.draw(self.all_patients, self.strata, self.heldout, 4, seed=11),
        )
        # Production: benchmark.predict predictions identical across mean/ridge/mlp.
        for method in ("mean", "ridge", "mlp"):
            p0 = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, method, seed=7)
            p1 = audit.benchmark.predict(perturbed, self.train4, self.eval_donors, method, seed=7)
            np.testing.assert_array_equal(p0, p1)
        # Harness: normalization, PCA basis, feature selection, scaling, tuning, early stopping, weights.
        b0 = self._run_harness(self.batch, atlas_y=self.cohort["atlas_y"])
        b1 = self._run_harness(perturbed, atlas_y=self.cohort["atlas_y"])
        self.assertEqual(b0[0], b1[0])
        self.assertEqual(b0[1], b1[1])
        np.testing.assert_array_equal(b0[2], b1[2])
        np.testing.assert_array_equal(b0[3], b1[3])
        np.testing.assert_array_equal(b0[4]["paired_mean"], b1[4]["paired_mean"])
        np.testing.assert_array_equal(b0[4]["components"], b1[4]["components"])
        np.testing.assert_array_equal(b0[5], b1[5])
        for key in ("x_mean", "x_std", "coef", "intercept", "pred", "early_stop_pred", "loss_weights"):
            np.testing.assert_array_equal(b0[6][key], b1[6][key])
        self.assertEqual(b0[6]["best_alpha"], b1[6]["best_alpha"])
        self.assertEqual(b0[6]["early_stop_epoch"], b1[6]["early_stop_epoch"])

    def test_sealed_donor_rna_perturbation(self):
        perturbed = _perturb_donor_rna(self.batch, self.sealed_donors, factor=99, offset=12345)
        for method in ("mean", "ridge", "mlp"):
            p0 = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, method, seed=13)
            p1 = audit.benchmark.predict(perturbed, self.train4, self.eval_donors, method, seed=13)
            np.testing.assert_array_equal(p0, p1)
        b0 = self._run_harness(self.batch)
        b1 = self._run_harness(perturbed)
        np.testing.assert_array_equal(b0[4]["components"], b1[4]["components"])
        np.testing.assert_array_equal(b0[5], b1[5])
        np.testing.assert_array_equal(b0[6]["pred"], b1[6]["pred"])
        self.assertEqual(b0[6]["best_alpha"], b1[6]["best_alpha"])
        self.assertEqual(b0[6]["early_stop_epoch"], b1[6]["early_stop_epoch"])

    def test_unselected_training_donor_rna_perturbation(self):
        perturbed = _perturb_donor_rna(self.batch, self.unselected, factor=31, offset=777)
        for method in ("mean", "ridge", "mlp"):
            p0 = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, method, seed=19)
            p1 = audit.benchmark.predict(perturbed, self.train4, self.eval_donors, method, seed=19)
            np.testing.assert_array_equal(p0, p1)
        b0 = self._run_harness(self.batch)
        b1 = self._run_harness(perturbed)
        np.testing.assert_array_equal(b0[2], b1[2])
        np.testing.assert_array_equal(b0[4]["components"], b1[4]["components"])
        np.testing.assert_array_equal(b0[5], b1[5])
        np.testing.assert_array_equal(b0[6]["pred"], b1[6]["pred"])

    def test_evaluation_sample_ordering_invariance(self):
        base_rows = copy.deepcopy(self.cohort["rows"])
        eval_set = set(self.eval_donors)
        train_rows = [r for r in base_rows if self.cohort["donors"][r["name"]] not in eval_set]
        eval_rows = [r for r in base_rows if self.cohort["donors"][r["name"]] in eval_set]
        reordered_rows = train_rows + list(reversed(eval_rows))
        batch_rev = audit.data.make_batch(reordered_rows, self.cohort["donors"], self.cohort["genes"])

        q0 = np.isin(self.batch["patient"], self.eval_donors)
        q1 = np.isin(batch_rev["patient"], self.eval_donors)
        ids0 = list(self.batch["row_id"][q0])
        ids1 = list(batch_rev["row_id"][q1])
        remap = [ids1.index(rid) for rid in ids0]

        for method in ("mean", "ridge", "mlp"):
            p0 = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, method, seed=23)
            p1 = audit.benchmark.predict(batch_rev, self.train4, self.eval_donors, method, seed=23)
            np.testing.assert_allclose(p0, p1[remap], rtol=1e-12, atol=1e-12)
            s0 = audit.design.score(
                self.batch["patient"][q0], self.batch["sample"][q0], np.log1p(self.batch["Y"][q0]), p0
            )
            s1 = audit.design.score(
                batch_rev["patient"][q1], batch_rev["sample"][q1], np.log1p(batch_rev["Y"][q1]), p1
            )
            self.assertEqual(set(s0), set(s1))
            for pid in s0:
                self.assertAlmostEqual(s0[pid]["pcc"], s1[pid]["pcc"], places=12)
                self.assertAlmostEqual(s0[pid]["mse"], s1[pid]["mse"], places=12)
                self.assertEqual(s0[pid]["n_degenerate"], s1[pid]["n_degenerate"])

    def test_duplicate_samples_same_donor_stay_together_and_reject_conflicts(self):
        # Donor syn_d00 has 2 samples; both must land on the same split side.
        donor_rows = self.batch["patient"].tolist()
        train_set = ["syn_d00", "syn_d01", "syn_d02", "syn_d03"]
        split = audit.splits.assemble(train_set, self.eval_donors, donor_rows)
        train_samples = set(self.batch["sample"][split["model_inputs"]["X_train"]])
        test_samples = set(self.batch["sample"][split["model_inputs"]["X_query"]])
        self.assertTrue({"syn_s00_0", "syn_s00_1"}.issubset(train_samples))
        self.assertTrue({"syn_s08_0", "syn_s08_1"}.issubset(test_samples))
        self.assertFalse(train_samples & test_samples)

        # Production make_batch rejects duplicate row_id.
        dup_rows = self.cohort["rows"] + [copy.deepcopy(self.cohort["rows"][0])]
        with self.assertRaises(ValueError):
            audit.data.make_batch(dup_rows, self.cohort["donors"], self.cohort["genes"])

        # Production design.score rejects a single sample ID mapped to two patients.
        with self.assertRaises(ValueError):
            audit.design.score(
                ["syn_d00", "syn_d01"],
                ["syn_s00_0", "syn_s00_0"],
                np.array([[1.0, 2.0], [3.0, 4.0]]),
                np.array([[1.0, 2.0], [3.0, 4.0]]),
            )

    def test_atlas_donor_identity_perturbation(self):
        # Paired-only predictions must not change if atlas donor IDs change.
        renamed_atlas = [f"atl_renamed_{j:02d}" for j in range(len(self.cohort["atlas_donors"]))]
        iso0 = audit.check_identity_isolation(self.all_patients, self.cohort["atlas_donors"])
        iso1 = audit.check_identity_isolation(self.all_patients, renamed_atlas)
        self.assertEqual(iso0["normalized_overlap_count"], 0)
        self.assertEqual(iso1["normalized_overlap_count"], 0)
        self.assertFalse(iso0["biological_independence_proven"])
        self.assertFalse(iso1["biological_independence_proven"])

        # Production linkage.audit reports exact overlap when linkage is present.
        meta_disjoint = {
            "spatial": {
                "samples": ["syn_s00_0", "syn_s01_0"],
                "genes": ["SG_A", "SG_B"],
                "sample_to_donor": {"syn_s00_0": "syn_d00", "syn_s01_0": "syn_d01"},
                "revision": "syn-r1",
            },
            "atlas": {
                "samples": ["atl_s00_0", "atl_s01_0"],
                "genes": ["SG_B", "SG_A"],
                "sample_to_donor": {"atl_s00_0": "atl_d00", "atl_s01_0": "atl_d01"},
                "revision": "atl-r1",
            },
            "linkage": {
                "evidence": "synthetic-fixture-crosswalk",
                "spatial": {"syn_d00": "canon_0", "syn_d01": "canon_1"},
                "atlas": {"atl_d00": "canon_a", "atl_d01": "canon_b"},
            },
        }
        rep_disjoint = audit.linkage.audit(meta_disjoint)
        self.assertEqual(rep_disjoint["overlapping_donors"], 0)

        meta_overlap = copy.deepcopy(meta_disjoint)
        meta_overlap["linkage"]["atlas"]["atl_d00"] = "canon_0"
        rep_overlap = audit.linkage.audit(meta_overlap)
        self.assertEqual(rep_overlap["overlapping_donors"], 1)

    def test_gene_ordering_and_panel_membership(self):
        perm = [3, 0, 5, 1, 4, 2]
        genes_perm = [self.cohort["genes"][i] for i in perm]
        rows_perm = []
        for r in self.cohort["rows"]:
            rc = copy.deepcopy(r)
            rc["spot_gexp"] = r["spot_gexp"][perm]
            rows_perm.append(rc)
        batch_perm = audit.data.make_batch(rows_perm, self.cohort["donors"], genes_perm)
        self.assertEqual(batch_perm["genes"].tolist(), genes_perm)

        # For mean and ridge, permuting genes permutes output columns identically.
        for method in ("mean", "ridge"):
            p0 = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, method, seed=5)
            p1 = audit.benchmark.predict(batch_perm, self.train4, self.eval_donors, method, seed=5)
            np.testing.assert_allclose(p0[:, perm], p1, rtol=1e-12, atol=1e-12)

        # Panel subsetting preserves caller order and restricts output width.
        sub_idx = [0, 2, 4]
        genes_sub = [self.cohort["genes"][i] for i in sub_idx]
        rows_sub = []
        for r in self.cohort["rows"]:
            rc = copy.deepcopy(r)
            rc["spot_gexp"] = r["spot_gexp"][sub_idx]
            rows_sub.append(rc)
        batch_sub = audit.data.make_batch(rows_sub, self.cohort["donors"], genes_sub)
        p_sub = audit.benchmark.predict(batch_sub, self.train4, self.eval_donors, "ridge", seed=5)
        self.assertEqual(p_sub.shape[1], len(sub_idx))
        p_full = audit.benchmark.predict(self.batch, self.train4, self.eval_donors, "ridge", seed=5)
        np.testing.assert_allclose(p_full[:, sub_idx], p_sub, rtol=1e-12, atol=1e-12)


class TestBudgetAndExposure(unittest.TestCase):
    def test_four_donor_run_blocks_fifth_donor_across_all_stages(self):
        ledger = audit.ExposureLedger(max_paired_donors=4, sealed_donors={"syn_d10", "syn_d11"})
        draw4 = ["syn_d00", "syn_d01", "syn_d02", "syn_d03"]
        fifth = ["syn_d04"]
        for stage in ("preprocessing", "feature_selection", "fitting", "tuning", "early_stopping"):
            ledger.record(stage, draw4)
        self.assertEqual(ledger.summary()["within_run_count"], 4)
        self.assertEqual(ledger.summary()["dev_exposure_count"], 4)
        for stage in ("preprocessing", "feature_selection", "fitting", "tuning", "early_stopping"):
            with self.assertRaises(ValueError):
                ledger.record(stage, fifth)
        with self.assertRaises(ValueError):
            ledger.record("fitting", ["syn_d10"])

    def test_within_run_vs_development_wide_exposure_separation(self):
        cohort = audit.make_synthetic_cohort()
        held = cohort["eval_donors"] + cohort["sealed_donors"]
        all_patients = sorted(cohort["strata"])
        ledger = audit.ExposureLedger(max_paired_donors=4, sealed_donors=set(cohort["sealed_donors"]))
        seen_draws = set()
        for seed in range(100, 120):
            selected = audit.design.draw(all_patients, cohort["strata"], held, 4, seed=seed)
            if selected in seen_draws:
                continue
            seen_draws.add(selected)
            ledger.start_new_run()
            ledger.record("fitting", selected)
            self.assertEqual(len(ledger.within_run_donors), 4)
            if len(seen_draws) == 5:
                break
        self.assertEqual(len(seen_draws), 5)
        self.assertGreater(len(ledger.dev_exposure_donors), 4)
        self.assertFalse(ledger.dev_exposure_donors & set(cohort["sealed_donors"]))


class TestIdentityAndMatrix(unittest.TestCase):
    def test_identifier_normalization_and_alias_collision(self):
        # Production linkage.audit uses exact string matching and misses case/punctuation aliases.
        meta_alias = {
            "spatial": {
                "samples": ["syn_s00_0"],
                "genes": ["SG_A"],
                "sample_to_donor": {"syn_s00_0": "syn_d00"},
                "revision": "syn-r1",
            },
            "atlas": {
                "samples": ["atl_s00_0"],
                "genes": ["SG_A"],
                "sample_to_donor": {"atl_s00_0": "atl_d00"},
                "revision": "atl-r1",
            },
            "linkage": {
                "evidence": "synthetic-alias-test",
                "spatial": {"syn_d00": "Donor-01"},
                "atlas": {"atl_d00": "donor_01"},
            },
        }
        prod_report = audit.linkage.audit(meta_alias)
        self.assertEqual(prod_report["overlapping_donors"], 0)

        # Harness alias check catches the normalized collision.
        harn_report = audit.check_identity_isolation(["Donor-01"], ["donor_01"], linkage_evidence="synthetic")
        self.assertEqual(harn_report["exact_overlap_count"], 0)
        self.assertEqual(harn_report["normalized_overlap_count"], 1)
        self.assertFalse(harn_report["biological_independence_proven"])

    def test_unknown_atlas_independence_is_explicit(self):
        meta_no_link = {
            "spatial": {
                "samples": ["syn_s00_0"],
                "genes": ["SG_A"],
                "sample_to_donor": {"syn_s00_0": "syn_d00"},
                "revision": "syn-r1",
            },
            "atlas": {
                "samples": ["atl_s00_0"],
                "genes": ["SG_A"],
                "sample_to_donor": {"atl_s00_0": "atl_d00"},
                "revision": "atl-r1",
            },
        }
        prod_report = audit.linkage.audit(meta_no_link)
        self.assertIsNone(prod_report["overlapping_donors"])

        harn_report = audit.check_identity_isolation(["syn_d00"], ["atl_d00"], linkage_evidence=None)
        self.assertEqual(harn_report["atlas_independence_status"], "unknown_or_overlapping")
        self.assertFalse(harn_report["biological_independence_proven"])

    def test_verification_matrix_distinguishes_missing_interfaces(self):
        matrix = audit.build_verification_matrix()
        statuses = {row["status"] for row in matrix}
        self.assertEqual(statuses, {"production_verified", "harness_verified", "missing_interface"})
        inventory = audit.interface_inventory()
        self.assertGreater(len(inventory["production"]), 0)
        self.assertGreater(len(inventory["missing"]), 0)
        # No missing interface may be claimed as production_verified.
        prod_rows = [r["component"] for r in matrix if r["status"] == "production_verified"]
        for comp in prod_rows:
            self.assertIn(comp, inventory["production"])


if __name__ == "__main__":
    unittest.main()
