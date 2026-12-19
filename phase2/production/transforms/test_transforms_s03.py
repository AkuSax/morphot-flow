"""Unit and mathematical-reference tests for production RNA transforms and PCA (s03)."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.transforms import (
    FeatureScaler,
    FittedPCABasis,
    TRANSFORM_SCHEMA_VERSION,
    align_and_project_panel,
    canonicalize_svd_signs,
    compute_hierarchical_tile_weights,
    determine_common_feasible_rank,
    fit_atlas_assisted_pca,
    fit_paired_pca,
    load_transform,
    normalize_counts_10k_log1p,
    save_transform,
    serialize_transform,
)
from phase2.production.types import (
    LOCKED_PANEL_SHA256,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    load_reference_panels,
    panel_sha256,
)


class _RecordingGuard:
    def __init__(self, forbidden_donors: set[str] | None = None) -> None:
        self.calls: list[dict[str, object]] = []
        self.forbidden = forbidden_donors or set()

    def authorize_outcome_access(
        self,
        *,
        purpose: str,
        requested_donors: object,
        execution_token: str | None = None,
    ) -> None:
        donors = tuple(requested_donors)  # type: ignore[arg-type]
        self.calls.append({"purpose": purpose, "requested_donors": donors})
        bad = set(donors) & self.forbidden
        if bad:
            raise PermissionError(f"forbidden donors requested: {sorted(bad)}")


class _RecordingTracker:
    def __init__(self) -> None:
        self.events: list[dict[str, object]] = []

    def record_exposure(
        self,
        *,
        operation: str,
        paired_donors: object,
        budget: int | None = None,
        atlas_donors: object = (),
        run_key: str = "",
    ) -> dict[str, object]:
        event: dict[str, object] = {
            "operation": operation,
            "paired_donors": tuple(paired_donors),  # type: ignore[arg-type]
            "atlas_donors": tuple(atlas_donors),  # type: ignore[arg-type]
            "budget": budget,
            "run_key": run_key,
        }
        self.events.append(event)
        return event


class TestPanelAlignment(unittest.TestCase):
    def test_locked_343_to_336_projection_and_vpreb3_preserved(self) -> None:
        panels = load_reference_panels()
        self.assertEqual(panels.spatial_343_sha256, LOCKED_PANEL_SHA256)
        self.assertEqual(len(panels.spatial_343), 343)
        self.assertEqual(len(panels.shared_336), 336)
        self.assertIn("VPREB3", panels.shared_336)

        rng = np.random.default_rng(7)
        counts = rng.integers(0, 10, size=(5, 343)).astype(np.float32)
        vpreb_idx = panels.spatial_343.index("VPREB3")
        counts[:, vpreb_idx] = 0.0

        proj = align_and_project_panel(
            counts,
            panels.spatial_343,
            panels.shared_336,
            documented_zero_retained=("VPREB3",),
            require_exact_order=True,
        )
        self.assertEqual(proj.counts.shape, (5, 336))
        self.assertEqual(proj.genes, panels.shared_336)
        self.assertEqual(proj.zero_retained_present, ("VPREB3",))
        self.assertEqual(proj.zero_retained_all_zero, ("VPREB3",))
        self.assertEqual(len(proj.dropped_source_genes), 7)
        self.assertFalse(proj.reordered)

    def test_valid_alias_ctgf_to_ccn2(self) -> None:
        src_genes = ("AAA", "CTGF", "BBB")
        tgt_genes = ("AAA", "CCN2", "BBB")
        counts = np.array([[1, 2, 3], [4, 5, 6]], dtype=np.float64)
        proj = align_and_project_panel(
            counts, src_genes, tgt_genes, alias_map={"CTGF": "CCN2"}, require_exact_order=True
        )
        np.testing.assert_array_equal(proj.counts, counts)
        self.assertEqual(proj.applied_aliases, {"CTGF": "CCN2"})

    def test_alias_collisions_and_ambiguity_rejected(self) -> None:
        counts = np.array([[1, 2, 3]], dtype=np.float64)
        # Alias collides with already-present target gene in source
        with self.assertRaises(ValueError):
            align_and_project_panel(
                counts, ("CTGF", "CCN2", "AAA"), ("CCN2", "AAA"), alias_map={"CTGF": "CCN2"}
            )
        # Two aliases map to the same target
        with self.assertRaises(ValueError):
            align_and_project_panel(
                counts,
                ("CTGF", "G2", "AAA"),
                ("CCN2", "AAA"),
                alias_map={"CTGF": "CCN2", "G2": "CCN2"},
            )
        # Duplicate gene in source
        with self.assertRaises(ValueError):
            align_and_project_panel(counts, ("AAA", "AAA", "BBB"), ("AAA", "BBB"))
        # Case-fold collision in source
        with self.assertRaises(ValueError):
            align_and_project_panel(counts, ("AAA", "aaa", "BBB"), ("AAA", "BBB"))
        # Missing target gene
        with self.assertRaises(ValueError):
            align_and_project_panel(counts, ("AAA", "BBB", "CCC"), ("AAA", "MISSING"))
        # Silent column reordering rejected when require_exact_order=True
        with self.assertRaises(ValueError):
            align_and_project_panel(
                counts, ("BBB", "AAA", "CCC"), ("AAA", "BBB", "CCC"), require_exact_order=True
            )
        # Explicit reordering allowed when require_exact_order=False
        proj = align_and_project_panel(
            counts, ("BBB", "AAA", "CCC"), ("AAA", "BBB", "CCC"), require_exact_order=False
        )
        self.assertTrue(proj.reordered)
        np.testing.assert_array_equal(proj.counts, np.array([[2, 1, 3]], dtype=np.float64))


class TestNormalizationAndScaler(unittest.TestCase):
    def test_normalize_10k_log1p_with_zero_total_rows(self) -> None:
        genes = ("G1", "G2", "G3")
        counts = np.array([[10, 30, 60], [0, 0, 0], [5, 0, 15]], dtype=np.float32)
        res = normalize_counts_10k_log1p(counts, genes, target_total=10_000.0)
        self.assertEqual(res.n_zero_total, 1)
        np.testing.assert_array_equal(res.zero_total_mask, np.array([False, True, False]))
        np.testing.assert_array_equal(res.Y_norm[1], np.zeros(3, dtype=np.float64))
        expected_row0 = np.log1p(np.array([1000.0, 3000.0, 6000.0]))
        np.testing.assert_allclose(res.Y_norm[0], expected_row0, rtol=1e-12, atol=1e-12)
        self.assertTrue(np.isfinite(res.Y_norm).all())

    def test_normalize_rejects_invalid_counts(self) -> None:
        genes = ("G1", "G2")
        with self.assertRaises(ValueError):
            normalize_counts_10k_log1p(np.array([[-1, 2]]), genes)
        with self.assertRaises(ValueError):
            normalize_counts_10k_log1p(np.array([[1.5, 2.0]]), genes)
        with self.assertRaises(ValueError):
            normalize_counts_10k_log1p(np.array([[1.0, np.nan]]), genes)

    def test_feature_scaler_zero_variance_and_guards(self) -> None:
        X_train = np.array([[1.0, 5.0], [3.0, 5.0], [5.0, 5.0]], dtype=np.float64)
        donors = ("d1", "d1", "d2")
        guard = _RecordingGuard()
        tracker = _RecordingTracker()

        scaler = FeatureScaler().fit(
            X_train,
            train_donors=donors,
            allowed_train_donors=("d1", "d2"),
            access_guard=guard,
            exposure_tracker=tracker,
            split_fold_draw_id="f0_d0",
        )
        Z = scaler.transform(np.array([[3.0, 9.0]]))
        self.assertTrue(np.isfinite(Z).all())
        np.testing.assert_allclose(Z, np.array([[0.0, 4.0]]), atol=1e-12)
        np.testing.assert_array_equal(scaler.zero_variance_mask_, np.array([False, True]))
        self.assertEqual(guard.calls[0]["purpose"], "preprocessing")
        self.assertEqual(tracker.events[0]["operation"], "preprocessing")

        with self.assertRaises(ValueError):
            FeatureScaler().fit(
                X_train,
                train_donors=("d1", "d1", "EVAL"),
                allowed_train_donors=("d1", "d2"),
            )


class TestPCAAndReferenceMath(unittest.TestCase):
    def test_paired_and_atlas_pca_match_explicit_covariance_eigh(self) -> None:
        rng = np.random.default_rng(123)
        genes = tuple(f"G{i}" for i in range(6))
        Yp = rng.normal(2.0, 1.5, size=(10, 6))
        Ya = rng.normal(-3.0, 2.0, size=(8, 6))
        wp = rng.uniform(0.5, 2.0, size=(10,))
        wp /= wp.sum()
        wa = rng.uniform(0.5, 2.0, size=(8,))
        wa /= wa.sum()

        mu_p = wp @ Yp
        mu_a = wa @ Ya
        Cp = (Yp - mu_p).T @ ((wp[:, None]) * (Yp - mu_p))
        Ca = (Ya - mu_a).T @ ((wa[:, None]) * (Ya - mu_a))
        Cjoint = 0.5 * Cp + 0.5 * Ca

        evals_p, evecs_p = np.linalg.eigh(Cp)
        order_p = np.argsort(evals_p)[::-1][:4]
        ref_evals_p = evals_p[order_p]
        ref_comp_p = canonicalize_svd_signs(evecs_p[:, order_p].T)

        evals_j, evecs_j = np.linalg.eigh(Cjoint)
        order_j = np.argsort(evals_j)[::-1][:4]
        ref_evals_j = evals_j[order_j]
        ref_comp_j = canonicalize_svd_signs(evecs_j[:, order_j].T)

        donors = [f"d{i % 2}" for i in range(10)]
        p_fit = fit_paired_pca(
            Yp, genes, donors, ("d0", "d1"), paired_weights=wp, requested_rank=4
        )
        a_fit = fit_atlas_assisted_pca(
            Yp,
            Ya,
            genes,
            donors,
            ("d0", "d1"),
            atlas_donors=("a0", "a1"),
            paired_weights=wp,
            atlas_weights=wa,
            requested_rank=4,
        )

        np.testing.assert_allclose(p_fit.mu_paired, mu_p, atol=1e-12)
        np.testing.assert_allclose(p_fit.explained_variance, ref_evals_p, atol=1e-11)
        np.testing.assert_allclose(p_fit.components, ref_comp_p, atol=1e-11)

        np.testing.assert_allclose(a_fit.mu_paired, mu_p, atol=1e-12)
        np.testing.assert_allclose(a_fit.mu_atlas, mu_a, atol=1e-12)
        np.testing.assert_allclose(a_fit.explained_variance, ref_evals_j, atol=1e-11)
        np.testing.assert_allclose(a_fit.components, ref_comp_j, atol=1e-11)

        # Projection and reconstruction round-trip with paired mean
        Y_unseen = rng.normal(10.0, 3.0, size=(3, 6))
        scores = a_fit.project(Y_unseen)
        recon = a_fit.reconstruct(scores)
        self.assertEqual(scores.shape, (3, 4))
        self.assertEqual(recon.shape, (3, 6))
        # Orthogonal projection invariant
        residual = Y_unseen - recon
        np.testing.assert_allclose(residual @ a_fit.components.T, 0.0, atol=1e-11)

    def test_constant_genes_and_rank_deficient_common_rank_fallback(self) -> None:
        rng = np.random.default_rng(11)
        genes = tuple(f"G{i}" for i in range(24))
        # Paired matrix has rank 3; atlas has rank 10
        Zp = rng.normal(size=(12, 3))
        Bp = rng.normal(size=(3, 24))
        Bp[:, -2:] = 0.0  # constant genes
        Yp = Zp @ Bp + 1.5
        Ya = rng.normal(size=(20, 24))
        Ya[:, -2:] = 0.0

        wp = np.full(12, 1.0 / 12.0)
        wa = np.full(20, 1.0 / 20.0)
        common_k = determine_common_feasible_rank(
            Yp - wp @ Yp, wp, Ya - wa @ Ya, wa, max_rank=16
        )
        self.assertEqual(common_k, 3)

        p_fit = fit_paired_pca(
            Yp, genes, ["d0"] * 6 + ["d1"] * 6, ("d0", "d1"), requested_rank=16, effective_rank=common_k
        )
        a_fit = fit_atlas_assisted_pca(
            Yp,
            Ya,
            genes,
            ["d0"] * 6 + ["d1"] * 6,
            ("d0", "d1"),
            atlas_donors=("a0", "a1"),
            requested_rank=16,
            effective_rank=common_k,
        )
        self.assertEqual(p_fit.effective_rank, 3)
        self.assertEqual(a_fit.effective_rank, 3)
        self.assertTrue(np.isfinite(p_fit.components).all())
        self.assertTrue(np.isfinite(a_fit.components).all())

    def test_tile_duplication_and_unequal_tile_count_invariance(self) -> None:
        rng = np.random.default_rng(99)
        genes = tuple(f"G{i}" for i in range(20))
        Y = rng.normal(size=(12, 20))
        donors = ["ipf_0", "ipf_0", "ipf_0", "ipf_1", "ipf_1", "ipf_1", "ctrl_0", "ctrl_0", "ctrl_0", "ctrl_1", "ctrl_1", "ctrl_1"]
        samples = ["s0", "s0", "s0", "s1", "s1", "s1", "s2", "s2", "s2", "s3", "s3", "s3"]
        groups = ["IPF"] * 6 + ["Control"] * 6

        w1 = compute_hierarchical_tile_weights(donors, samples, groups)
        p1 = fit_paired_pca(Y, genes, donors, sorted(set(donors)), paired_weights=w1, requested_rank=8)

        # Duplicate all tiles of sample s0 three times
        idx = [0, 1, 2, 0, 1, 2, 0, 1, 2] + list(range(3, 12))
        Y2 = Y[idx]
        d2 = [donors[i] for i in idx]
        s2 = [samples[i] for i in idx]
        g2 = [groups[i] for i in idx]
        w2 = compute_hierarchical_tile_weights(d2, s2, g2)
        p2 = fit_paired_pca(Y2, genes, d2, sorted(set(d2)), paired_weights=w2, requested_rank=8)

        np.testing.assert_allclose(p1.mu_paired, p2.mu_paired, atol=1e-12)
        np.testing.assert_allclose(p1.explained_variance, p2.explained_variance, atol=1e-12)
        np.testing.assert_allclose(p1.components, p2.components, atol=1e-11)

    def test_zero_total_exclusion_float32_precision_and_determinism(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=42))
        proj = align_and_project_panel(
            paired.Y_counts, paired.genes, atlas.genes, require_exact_order=False
        )
        norm_p = normalize_counts_10k_log1p(proj.counts, proj.genes)
        self.assertGreater(norm_p.n_zero_total, 0)

        train_donors = sorted(set(paired.donor.tolist()))[:4]
        mask = np.isin(paired.donor, train_donors)
        Yp = norm_p.Y_norm[mask]
        zmask = norm_p.zero_total_mask[mask]
        wp = compute_hierarchical_tile_weights(
            paired.donor[mask],
            paired.sample[mask],
            paired.disease_group[mask],
            zero_total_mask=zmask,
        )
        self.assertTrue(np.all(wp[zmask] == 0.0))

        fit64 = fit_paired_pca(
            Yp.astype(np.float64),
            proj.genes,
            paired.donor[mask],
            train_donors,
            paired_weights=wp,
            zero_total_mask=zmask,
            requested_rank=16,
        )
        fit32 = fit_paired_pca(
            Yp.astype(np.float32),
            proj.genes,
            paired.donor[mask],
            train_donors,
            paired_weights=wp,
            zero_total_mask=zmask,
            requested_rank=16,
        )
        fit64_repeat = fit_paired_pca(
            Yp.astype(np.float64),
            proj.genes,
            paired.donor[mask],
            train_donors,
            paired_weights=wp,
            zero_total_mask=zmask,
            requested_rank=16,
        )
        np.testing.assert_array_equal(fit64.components, fit64_repeat.components)
        np.testing.assert_allclose(fit64.mu_paired, fit32.mu_paired, atol=1e-6)
        np.testing.assert_allclose(fit64.explained_variance, fit32.explained_variance, rtol=1e-5, atol=1e-5)
        self.assertEqual(fit64.fit_scope["n_zero_total_excluded"], int(np.sum(zmask)))

    def test_evaluation_donor_guard_and_perturbation_invariance(self) -> None:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=101))
        all_donors = sorted(set(paired.donor.tolist()))
        train_donors = all_donors[:4]
        eval_donors = set(all_donors[4:])

        # Hard guard rejects evaluation donor
        guard = _RecordingGuard(forbidden_donors=eval_donors)
        tracker = _RecordingTracker()
        proj = align_and_project_panel(paired.Y_counts, paired.genes, atlas.genes)
        norm_p = normalize_counts_10k_log1p(proj.counts, proj.genes)
        with self.assertRaises(ValueError):
            fit_paired_pca(
                norm_p.Y_norm,
                proj.genes,
                paired.donor,
                train_donors,
                access_guard=guard,
                exposure_tracker=tracker,
            )

        # Perturbing held-out donor RNA before slicing leaves fitted transform identical
        mask_train = np.isin(paired.donor, train_donors)
        fit_clean = fit_paired_pca(
            norm_p.Y_norm[mask_train],
            proj.genes,
            paired.donor[mask_train],
            train_donors,
            zero_total_mask=norm_p.zero_total_mask[mask_train],
            access_guard=guard,
            exposure_tracker=tracker,
        )
        self.assertEqual(tracker.events[-1]["operation"], "pca")
        self.assertTrue(set(tracker.events[-1]["paired_donors"]).isdisjoint(eval_donors))  # type: ignore[arg-type]

        perturbed = paired.Y_counts.copy()
        mask_eval = ~mask_train
        perturbed[mask_eval] = perturbed[mask_eval] * 50.0 + 999.0
        proj_pert = align_and_project_panel(perturbed, paired.genes, atlas.genes)
        norm_pert = normalize_counts_10k_log1p(proj_pert.counts, proj_pert.genes)
        fit_pert = fit_paired_pca(
            norm_pert.Y_norm[mask_train],
            proj_pert.genes,
            paired.donor[mask_train],
            train_donors,
            zero_total_mask=norm_pert.zero_total_mask[mask_train],
        )
        np.testing.assert_array_equal(fit_clean.mu_paired, fit_pert.mu_paired)
        np.testing.assert_array_equal(fit_clean.components, fit_pert.components)


class TestSerialization(unittest.TestCase):
    def test_roundtrip_and_tamper_or_reuse_rejection(self) -> None:
        rng = np.random.default_rng(5)
        genes = tuple(f"G{i}" for i in range(12))
        Yp = rng.normal(size=(16, 12))
        Ya = rng.normal(size=(14, 12))
        basis = fit_atlas_assisted_pca(
            Yp,
            Ya,
            genes,
            ["d0"] * 8 + ["d1"] * 8,
            ("d0", "d1"),
            atlas_donors=("a0", "a1"),
            requested_rank=6,
            split_fold_draw_id="fold0_draw2",
            provenance={"note": "unit-test"},
        )
        raw = serialize_transform(basis)
        parsed = json.loads(raw)
        self.assertEqual(parsed["schema_version"], TRANSFORM_SCHEMA_VERSION)

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pca.json"
            save_transform(basis, path)
            loaded = load_transform(
                path,
                expected_genes=genes,
                expected_panel_sha256=panel_sha256(genes),
                expected_fit_scope={"split_fold_draw_id": "fold0_draw2"},
            )
            assert isinstance(loaded, FittedPCABasis)
            np.testing.assert_array_equal(loaded.mu_paired, basis.mu_paired)
            np.testing.assert_array_equal(loaded.components, basis.components)
            np.testing.assert_array_equal(loaded.project(Yp[:2]), basis.project(Yp[:2]))

            # Wrong gene order rejected
            with self.assertRaises(ValueError):
                load_transform(path, expected_genes=tuple(reversed(genes)))
            # Wrong panel SHA rejected
            with self.assertRaises(ValueError):
                load_transform(path, expected_panel_sha256="0" * 64)
            # Cross-fold/cross-draw reuse rejected
            with self.assertRaises(ValueError):
                load_transform(path, expected_fit_scope={"split_fold_draw_id": "fold1_draw0"})
            # Tampered payload rejected
            parsed["mu_paired"][0] += 1.0
            tampered_path = Path(tmp) / "tampered.json"
            tampered_path.write_text(json.dumps(parsed), encoding="utf-8")
            with self.assertRaises(ValueError):
                load_transform(tampered_path)

            # FeatureScaler round-trip
            scaler = FeatureScaler().fit(
                Yp, train_donors=["d0"] * 8 + ["d1"] * 8, allowed_train_donors=("d0", "d1")
            )
            spath = Path(tmp) / "scaler.json"
            save_transform(scaler, spath)
            sloaded = load_transform(spath)
            assert isinstance(sloaded, FeatureScaler)
            np.testing.assert_array_equal(sloaded.transform(Yp[:3]), scaler.transform(Yp[:3]))


if __name__ == "__main__":
    unittest.main()
