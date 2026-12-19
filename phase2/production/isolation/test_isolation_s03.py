"""Comprehensive unit tests for phase2.production.isolation (isolation-s03)."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unicodedata
import unittest

import numpy as np

from phase2.production.isolation import (
    ExposureBudgetError,
    IdentityCollisionError,
    PartitionOverlapError,
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    UndeclaredAccessError,
    audit_canonical_identities,
    canonicalize_donor_id,
    donor_collision_key,
    run_perturbation_suite,
    verify_disjoint_partitions,
)
from phase2.production.types import (
    EXPOSURE_OPERATIONS,
    ExposureTrackerProtocol,
    OutcomeAccessGuardProtocol,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


def _reference_isolated_pipeline(
    cohort,
    atlas,
    *,
    train_donors: tuple[str, ...],
    eval_donors: tuple[str, ...],
    sealed_donors: tuple[str, ...],
    budget: int = 4,
):
    """Canonicalized, row/gene-order-invariant pipeline guarded by SealedOutcomeBoundary."""
    boundary = SealedOutcomeBoundary(
        cohort,
        sealed_donors=sealed_donors,
        eval_donors=eval_donors,
        source="synthetic_spatial_b1",
    )
    ledger = PersistentExposureLedger(
        allowed_budgets=(4, 8),
        sealed_donors=sealed_donors,
        source="synthetic_spatial_b1",
        atlas_source="synthetic_atlas_gse136831",
        atlas_independence_status=atlas.independence_status,
    )
    X_tr, Y_tr, meta_tr = boundary.training_view(
        train_donors,
        declared_operation="preprocessing",
        ledger=ledger,
        budget=budget,
        run_key="fold0_draw0",
    )
    # Sort rows by row_id and genes alphabetically for strict order invariance.
    row_order = np.argsort(meta_tr["row_id"])
    gene_order = np.argsort(cohort.genes)
    X_tr = X_tr[row_order]
    Y_tr = Y_tr[row_order][:, gene_order]

    # Log1p 10k normalization
    totals = Y_tr.sum(axis=1, keepdims=True)
    safe = np.where(totals == 0.0, 1.0, totals)
    Y_norm = np.where(totals == 0.0, 0.0, np.log1p(Y_tr * (10_000.0 / safe)))

    x_mean = X_tr.mean(axis=0)
    x_std = np.where(X_tr.std(axis=0) == 0.0, 1.0, X_tr.std(axis=0))
    Xz_tr = (X_tr - x_mean) / x_std

    # PCA basis (rank 4)
    ledger.record_exposure(
        operation="pca",
        paired_donors=train_donors,
        budget=budget,
        run_key="fold0_draw0",
    )
    yc = Y_norm - Y_norm.mean(axis=0)
    _, _, vt = np.linalg.svd(yc, full_matrices=False)
    pca_basis = vt[:4].copy()

    # Deterministic ridge fit on training inputs only
    ledger.record_exposure(
        operation="model_fitting",
        paired_donors=train_donors,
        budget=budget,
        run_key="fold0_draw0",
    )
    alpha = 1.0
    ym = Y_norm.mean(axis=0)
    coef = np.linalg.solve(Xz_tr.T @ Xz_tr + alpha * np.eye(Xz_tr.shape[1]), Xz_tr.T @ (Y_norm - ym))

    # Outcome-free query view
    q_view = boundary.query_view(eval_donors)
    q_order = np.argsort(q_view.row_id)
    Xq = (q_view.X[q_order] - x_mean) / x_std
    preds = Xq @ coef + ym

    return {
        "preprocessing_params": {"x_mean": x_mean, "x_std": x_std},
        "pca_basis": pca_basis,
        "training_inputs": Xz_tr,
        "selected_hyperparameters": {"alpha": alpha},
        "model_params": {"coef": coef, "intercept": ym},
        "predictions": preds,
    }


class TestCanonicalization(unittest.TestCase):
    def test_canonicalize_preserves_distinct_ids(self) -> None:
        d01 = canonicalize_donor_id("syn_ipf_d01", source="spatial")
        d10 = canonicalize_donor_id("syn_ipf_d10", source="spatial")
        ipf = canonicalize_donor_id("IPF_01", source="spatial")
        ctrl = canonicalize_donor_id("CTRL_01", source="spatial")
        self.assertEqual(len({d01, d10, ipf, ctrl}), 4)
        self.assertNotEqual(donor_collision_key(d01), donor_collision_key(d10))
        self.assertNotEqual(donor_collision_key(ipf), donor_collision_key(ctrl))

    def test_canonicalize_nfc_and_source_prefix(self) -> None:
        composed = unicodedata.normalize("NFC", "D\u00e901")
        decomposed = unicodedata.normalize("NFD", "D\u00e901")
        self.assertEqual(
            canonicalize_donor_id(composed, source="SPATIAL"),
            canonicalize_donor_id(decomposed, source="spatial"),
        )
        self.assertEqual(
            canonicalize_donor_id("spatial:D01", source="spatial"),
            "spatial:D01",
        )
        with self.assertRaises(IdentityCollisionError):
            canonicalize_donor_id("atlas:D01", source="spatial")

    def test_canonicalize_rejects_whitespace_and_placeholders(self) -> None:
        for bad in ("", " ", " D01", "D01 ", "unknown", "NA", "n/a", "None", "null", "?", "missing"):
            with self.assertRaises(IdentityCollisionError):
                canonicalize_donor_id(bad, source="spatial")

    def test_audit_detects_case_punctuation_and_cross_source_collisions(self) -> None:
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "Donor_01", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r2", "sample": "s2", "donor": "donor_01", "source": "spatial", "slide": "TMA1"},
                ]
            )
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "Donor-01", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r2", "sample": "s2", "donor": "Donor_01", "source": "spatial", "slide": "TMA1"},
                ]
            )
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "D01", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r2", "sample": "s2", "donor": "d-01", "source": "atlas", "slide": "ATL1"},
                ]
            )

    def test_audit_enforces_five_axes_separation(self) -> None:
        # Duplicate row_id
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "d1", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r1", "sample": "s1", "donor": "d1", "source": "spatial", "slide": "TMA1"},
                ]
            )
        # Sample mapped to two slides
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "d1", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r2", "sample": "s1", "donor": "d1", "source": "spatial", "slide": "TMA2"},
                ]
            )
        # row_id colliding with donor namespace
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                [
                    {"row_id": "d1", "sample": "s1", "donor": "d1", "source": "spatial", "slide": "TMA1"},
                ]
            )

    def test_audit_unknown_vs_documented_disjoint_crosswalk(self) -> None:
        records = [
            {"row_id": "r1", "sample": "s1", "donor": "sp_01", "source": "spatial", "slide": "TMA1"},
            {"row_id": "r2", "sample": "s2", "donor": "at_01", "source": "atlas", "slide": "ATL1"},
        ]
        # No crosswalk -> unknown
        res_unknown = audit_canonical_identities(records)
        self.assertEqual(res_unknown["atlas_independence_status"], "unknown")
        self.assertFalse(res_unknown["biological_independence_proven"])

        # Crosswalk without evidence -> still unknown
        res_no_ev = audit_canonical_identities(
            records,
            crosswalk={("spatial", "sp_01"): "SUBJ_A", ("atlas", "at_01"): "SUBJ_B"},
        )
        self.assertEqual(res_no_ev["atlas_independence_status"], "unknown")
        self.assertFalse(res_no_ev["biological_independence_proven"])

        # Complete crosswalk + evidence -> documented_disjoint, still not biologically proven
        res_doc = audit_canonical_identities(
            records,
            crosswalk={("spatial", "sp_01"): "SUBJ_A", ("atlas", "at_01"): "SUBJ_B"},
            crosswalk_evidence="verified_manifest_doc_v1",
        )
        self.assertEqual(res_doc["atlas_independence_status"], "documented_disjoint")
        self.assertFalse(res_doc["biological_independence_proven"])

        # Ambiguous crosswalk rejected
        with self.assertRaises(IdentityCollisionError):
            audit_canonical_identities(
                records,
                crosswalk={("spatial", "sp_01"): "SUBJ_A", ("spatial", "SP-01"): "SUBJ_B"},
                crosswalk_evidence="bad",
            )

    def test_verify_disjoint_partitions(self) -> None:
        clean = verify_disjoint_partitions(
            {
                "train": ["syn_ipf_d01", "syn_ctrl_d01"],
                "inner_val": ["syn_ipf_d02"],
                "outer_eval": ["syn_ipf_d03"],
                "sealed": ["syn_ipf_d04"],
                "prohibited_atlas": ["syn_ipf_d05"],
            }
        )
        self.assertEqual(len(clean), 5)
        with self.assertRaises(PartitionOverlapError):
            verify_disjoint_partitions(
                {
                    "train": ["Donor_01"],
                    "outer_eval": ["donor-01"],
                }
            )
        with self.assertRaises(IdentityCollisionError):
            verify_disjoint_partitions({"train": ["Donor_01", "donor_01"]})


class TestExposureLedger(unittest.TestCase):
    def test_protocol_conformance(self) -> None:
        ledger = PersistentExposureLedger()
        self.assertIsInstance(ledger, ExposureTrackerProtocol)

    def test_enforces_4_donor_budget_across_all_8_operations(self) -> None:
        for op in EXPOSURE_OPERATIONS:
            ledger = PersistentExposureLedger(
                allowed_budgets=(4, 8),
                sealed_donors=("syn_ipf_d06", "syn_ctrl_d05"),
                source="synthetic_spatial_b1",
            )
            ledger.record_exposure(
                operation="model_fitting",
                paired_donors=["syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01"],
                budget=4,
                run_key="fold0_draw0",
            )
            with self.assertRaises(ExposureBudgetError):
                ledger.record_exposure(
                    operation=op,
                    paired_donors=["syn_ipf_d02"],
                    budget=4,
                    run_key="fold0_draw0",
                )

    def test_4_and_8_budgets_tracked_separately_plus_dev_wide_and_atlas(self) -> None:
        ledger = PersistentExposureLedger(
            allowed_budgets=(4, 8),
            sealed_donors=("syn_ipf_d06", "syn_ctrl_d05"),
            source="spatial",
            atlas_source="atlas",
            atlas_independence_status="unknown",
        )
        ledger.record_exposure(
            operation="model_fitting",
            paired_donors=["d0", "d1", "d2", "d3"],
            budget=4,
            atlas_donors=["a0", "a1"],
            run_key="fold0_draw0",
        )
        ledger.record_exposure(
            operation="model_fitting",
            paired_donors=["d0", "d1", "d2", "d3", "d4", "d5", "d6", "d7"],
            budget=8,
            atlas_donors=["a1", "a2"],
            run_key="fold0_draw0",
        )
        self.assertEqual(len(ledger.within_run_donors("fold0_draw0", 4)), 4)
        self.assertEqual(len(ledger.within_run_donors("fold0_draw0", 8)), 8)
        self.assertEqual(len(ledger.dev_wide_paired_donors), 8)
        self.assertEqual(len(ledger.atlas_exposed_donors), 3)

        # Sealed donor rejected even with case/punctuation alias
        with self.assertRaises(ExposureBudgetError):
            ledger.record_exposure(
                operation="preprocessing",
                paired_donors=["SYN-IPF-D06"],
                budget=4,
                run_key="fold1_draw0",
            )

    def test_persistence_and_tamper_detection(self) -> None:
        ledger = PersistentExposureLedger(
            allowed_budgets=(4, 8),
            sealed_donors=("s0",),
            source="spatial",
        )
        ledger.record_exposure(
            operation="preprocessing",
            paired_donors=["d0", "d1", "d2", "d3"],
            budget=4,
            atlas_donors=["atl0"],
            run_key="f0_d0",
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ledger.json"
            ledger.save(path)
            loaded = PersistentExposureLedger.load(path)
            self.assertEqual(loaded.validate()["valid"], True)
            self.assertEqual(loaded.dev_wide_paired_donors, ledger.dev_wide_paired_donors)
            self.assertEqual(loaded.atlas_exposed_donors, ledger.atlas_exposed_donors)

            # Tamper with stored payload
            raw = json.loads(path.read_text(encoding="utf-8"))
            raw["events"][0]["paired_donors"].append("spatial:d99")
            path.write_text(json.dumps(raw), encoding="utf-8")
            with self.assertRaises(ExposureBudgetError):
                PersistentExposureLedger.load(path)


class TestSealedOutcomeBoundary(unittest.TestCase):
    def setUp(self) -> None:
        self.cohort, self.atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=101))
        self.train = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
        self.eval = ("syn_ipf_d02", "syn_ctrl_d02")
        self.sealed = ("syn_ipf_d06", "syn_ctrl_d05")
        self.boundary = SealedOutcomeBoundary(
            self.cohort,
            sealed_donors=self.sealed,
            eval_donors=self.eval,
            source="synthetic_spatial_b1",
        )
        self.ledger = PersistentExposureLedger(
            allowed_budgets=(4, 8),
            sealed_donors=self.sealed,
            source="synthetic_spatial_b1",
        )

    def test_protocol_conformance(self) -> None:
        self.assertIsInstance(self.boundary, OutcomeAccessGuardProtocol)

    def test_training_view_isolates_and_records(self) -> None:
        X_tr, Y_tr, meta = self.boundary.training_view(
            self.train,
            declared_operation="model_fitting",
            ledger=self.ledger,
            budget=4,
            run_key="f0_d0",
        )
        self.assertEqual(X_tr.shape[0], Y_tr.shape[0])
        self.assertEqual(set(meta["donor"].tolist()), set(self.train))
        self.assertEqual(len(self.ledger.within_run_donors("f0_d0", 4)), 4)

        # Undeclared operation rejected
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.training_view(
                self.train,
                declared_operation="secret_peek",
                ledger=self.ledger,
                budget=4,
            )
        # Eval and sealed blocked
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.training_view(
                self.eval,
                declared_operation="preprocessing",
                ledger=self.ledger,
                budget=4,
            )
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.training_view(
                self.sealed,
                declared_operation="preprocessing",
                ledger=self.ledger,
                budget=4,
            )

    def test_query_view_strips_outcomes(self) -> None:
        q = self.boundary.query_view(self.eval)
        self.assertIsNone(q.Y_counts)
        self.assertEqual(set(q.donor.tolist()), set(self.eval))

    def test_scoring_outcomes_gates_sealed_stage4(self) -> None:
        y_eval, meta = self.boundary.scoring_outcomes(self.eval)
        self.assertEqual(set(meta["donor"].tolist()), set(self.eval))
        self.assertEqual(y_eval.shape[0], len(meta["row_id"]))

        # Sealed blocked unless BOTH flags True
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.scoring_outcomes(self.sealed)
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.scoring_outcomes(self.sealed, is_sealed_stage4=True, stage4_authorized=False)
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.scoring_outcomes(self.sealed, is_sealed_stage4=False, stage4_authorized=True)

        y_sealed, meta_s = self.boundary.scoring_outcomes(
            self.sealed,
            is_sealed_stage4=True,
            stage4_authorized=True,
            execution_token="verified-controller-token-v1",
        )
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.scoring_outcomes(
                self.sealed,
                is_sealed_stage4=True,
                stage4_authorized=True,
                execution_token=None,
            )
        self.assertEqual(set(meta_s["donor"].tolist()), set(self.sealed))
        self.assertEqual(y_sealed.shape[0], len(meta_s["row_id"]))

        # Undeclared purpose rejected
        with self.assertRaises(UndeclaredAccessError):
            self.boundary.authorize_outcome_access(purpose="debug_dump", requested_donors=self.eval)


class TestPerturbationSuite(unittest.TestCase):
    def test_full_11_perturbation_suite_passes(self) -> None:
        cohort, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=202))
        train = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
        unsel = ("syn_ipf_d03", "syn_ctrl_d03")
        ev = ("syn_ipf_d02", "syn_ctrl_d02")
        sealed = ("syn_ipf_d06", "syn_ctrl_d05")

        res = run_perturbation_suite(
            lambda c, a: _reference_isolated_pipeline(
                c, a, train_donors=train, eval_donors=ev, sealed_donors=sealed
            ),
            cohort,
            atlas,
            train_donors=train,
            eval_donors=ev,
            sealed_donors=sealed,
            unselected_train_donors=unsel,
        )
        self.assertEqual(res["n_checks"], 11)
        self.assertTrue(res["all_passed"], msg=f"Failed checks: {res['checks']}")

    def test_suite_catches_leaky_pipeline(self) -> None:
        cohort, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=202))
        train = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")
        unsel = ("syn_ipf_d03", "syn_ctrl_d03")
        ev = ("syn_ipf_d02", "syn_ctrl_d02")
        sealed = ("syn_ipf_d06", "syn_ctrl_d05")

        def leaky_pipeline(c, a):
            # Leaks evaluation RNA mean directly into output
            assert c.Y_counts is not None
            return {"leaked_mean": c.Y_counts.mean(axis=0)}

        res = run_perturbation_suite(
            leaky_pipeline,
            cohort,
            atlas,
            train_donors=train,
            eval_donors=ev,
            sealed_donors=sealed,
            unselected_train_donors=unsel,
        )
        self.assertFalse(res["all_passed"])
        self.assertFalse(res["checks"]["eval_rna_perturbation"]["passed"])
        self.assertFalse(res["checks"]["sealed_rna_perturbation"]["passed"])
        self.assertFalse(res["checks"]["unselected_train_rna_perturbation"]["passed"])


if __name__ == "__main__":
    unittest.main()
