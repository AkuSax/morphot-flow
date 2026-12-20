"""Unit and synthetic benchmark tests for phase2.production.composition (s04)."""
from __future__ import annotations

import hashlib
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.composition import (
    ALL_COMPOSITION_CLAIMS,
    B1_PATCH_GEOMETRY,
    COMPOSITION_TIERS,
    RANKED_CANDIDATES,
    RUIFROK_FEATURE_NAMES,
    CompositionEstimate,
    ImageOnlyCompositionEstimator,
    RuifrokStainNucleiEstimator,
    SyntheticCompositionAdapter,
    evaluate_composition_claim_permissions,
    get_composition_feasibility_assessment,
    inspect_local_cellvit_checkpoint,
)

_DUMMY_SHA = hashlib.sha256(b"composition-s04-test").hexdigest()


def _make_synthetic_he_patch(
    *,
    n_nuclei: int = 0,
    with_eosin_bg: bool = True,
    patch_px: int = 256,
    radius_px: int = 9,
    seed: int = 7,
    elongated: bool = False,
) -> np.ndarray:
    """Create a deterministic synthetic H&E-like ``(H, W, 3)`` uint8 RGB patch."""
    if not with_eosin_bg:
        return np.full((patch_px, patch_px, 3), 248, dtype=np.uint8)

    # Light pink eosin-like tissue background (high R, lower G, moderate-high B).
    img = np.empty((patch_px, patch_px, 3), dtype=np.uint8)
    img[:, :, 0] = 228
    img[:, :, 1] = 175
    img[:, :, 2] = 212

    if n_nuclei <= 0:
        return img

    rng = np.random.default_rng(seed)
    yy, xx = np.ogrid[:patch_px, :patch_px]
    margin = radius_px * 2 + 4
    centers: list[tuple[int, int]] = []
    min_dist = radius_px * 2 + 6
    attempts = 0
    while len(centers) < n_nuclei and attempts < n_nuclei * 200:
        attempts += 1
        cy = int(rng.integers(margin, patch_px - margin))
        cx = int(rng.integers(margin, patch_px - margin))
        if all((cy - py) ** 2 + (cx - px) ** 2 >= min_dist**2 for py, px in centers):
            centers.append((cy, cx))

    ry = radius_px
    rx = max(4, radius_px // 2) if elongated else radius_px
    for cy, cx in centers:
        mask = ((yy - cy) / float(ry)) ** 2 + ((xx - cx) / float(rx)) ** 2 <= 1.0
        # Dark purple/blue hematoxylin-like nucleus.
        img[mask, 0] = 72
        img[mask, 1] = 48
        img[mask, 2] = 128
    return img


class TestCompositionInterface(unittest.TestCase):
    def test_tiers_exact_order(self) -> None:
        self.assertEqual(
            COMPOSITION_TIERS,
            (
                "tissue_fraction",
                "nuclei_density",
                "nuclear_morphology",
                "broad_predicted_cell_categories",
                "validated_cell_type_composition",
            ),
        )

    def test_composition_estimate_valid_and_immutable(self) -> None:
        feats = np.array([[0.2, 0.8], [0.5, 0.5]], dtype=np.float64)
        est = CompositionEstimate(
            features=feats,
            feature_names=("cat_a", "cat_b"),
            row_ids=("r1", "r2"),
            tier="broad_predicted_cell_categories",
            estimator_id="test_est",
            is_synthetic=False,
            uses_rna=False,
            license_status="permissive_test",
            domain_shift_notes="none",
            provenance_sha256=_DUMMY_SHA,
        )
        self.assertFalse(est.uses_rna)
        self.assertFalse(est.features.flags.writeable)
        meta = est.to_metadata_dict()
        self.assertEqual(meta["n_rows"], 2)
        self.assertEqual(meta["n_features"], 2)
        self.assertEqual(len(meta["features_sha256"]), 64)

    def test_composition_estimate_rejects_uses_rna_and_bad_inputs(self) -> None:
        feats = np.array([[0.2, 0.8]], dtype=np.float64)
        with self.assertRaisesRegex(ValueError, "uses_rna"):
            CompositionEstimate(
                features=feats,
                feature_names=("a", "b"),
                row_ids=("r1",),
                tier="nuclei_density",
                estimator_id="bad",
                is_synthetic=False,
                uses_rna=True,
                license_status="permissive",
                provenance_sha256=_DUMMY_SHA,
            )
        with self.assertRaises(ValueError):
            CompositionEstimate(
                features=np.array([[np.nan, 0.1]]),
                feature_names=("a", "b"),
                row_ids=("r1",),
                tier="nuclei_density",
                estimator_id="bad",
                is_synthetic=False,
                license_status="permissive",
                provenance_sha256=_DUMMY_SHA,
            )
        with self.assertRaises(ValueError):
            CompositionEstimate(
                features=np.array([[0.1, 0.2], [0.3, 0.4]]),
                feature_names=("a", "b"),
                row_ids=("r1",),  # mismatched length
                tier="nuclei_density",
                estimator_id="bad",
                is_synthetic=False,
                license_status="permissive",
                provenance_sha256=_DUMMY_SHA,
            )
        with self.assertRaises(ValueError):
            CompositionEstimate(
                features=feats,
                feature_names=("a", "b"),
                row_ids=("r1",),
                tier="unknown_tier",
                estimator_id="bad",
                is_synthetic=False,
                license_status="permissive",
                provenance_sha256=_DUMMY_SHA,
            )
        with self.assertRaises(ValueError):
            CompositionEstimate(
                features=feats,
                feature_names=("a", "b"),
                row_ids=("r1",),
                tier="nuclei_density",
                estimator_id="bad",
                is_synthetic=False,
                license_status="permissive",
                provenance_sha256="not-a-sha",
            )


class TestClaimPermissions(unittest.TestCase):
    def test_synthetic_blocks_all_real_claims_across_every_tier(self) -> None:
        for tier in COMPOSITION_TIERS:
            for validated in (False, True):
                res = evaluate_composition_claim_permissions(
                    tier,
                    is_synthetic=True,
                    validated_on_lung_tissue=validated,
                )
                self.assertEqual(res["permitted_claims"], ["synthetic_qualification_only"])
                self.assertFalse(res["real_scientific_claim_eligible"])
                self.assertFalse(res["blocks_primary_c3_c4_experiment"])
                self.assertIn("C1_morphology_beyond_density", res["blocked_claims"])
                self.assertIn("C2_morphology_beyond_composition", res["blocked_claims"])

    def test_proxy_tiers_strengthen_c1_only(self) -> None:
        for tier in ("tissue_fraction", "nuclei_density", "nuclear_morphology"):
            res = evaluate_composition_claim_permissions(tier, is_synthetic=False)
            self.assertIn("C1_morphology_beyond_density", res["permitted_claims"])
            self.assertIn("C2_beyond_broad_nuclear_categories", res["blocked_claims"])
            self.assertIn("C2_validated_cell_type_composition", res["blocked_claims"])
            self.assertIn("C2_morphology_beyond_composition", res["blocked_claims"])
            self.assertFalse(res["blocks_primary_c3_c4_experiment"])

    def test_broad_categories_only_unlocks_exploratory_c2(self) -> None:
        for validated in (False, True):
            res = evaluate_composition_claim_permissions(
                "broad_predicted_cell_categories",
                is_synthetic=False,
                validated_on_lung_tissue=validated,
            )
            self.assertIn("C2_beyond_broad_nuclear_categories", res["permitted_claims"])
            self.assertIn("C2_validated_cell_type_composition", res["blocked_claims"])
            self.assertIn("C2_morphology_beyond_composition", res["blocked_claims"])
            self.assertTrue(len(res["caveats"]) >= 1)

    def test_only_validated_lung_composition_unlocks_full_c2(self) -> None:
        unval = evaluate_composition_claim_permissions(
            "validated_cell_type_composition",
            is_synthetic=False,
            validated_on_lung_tissue=False,
        )
        self.assertIn("C2_morphology_beyond_composition", unval["blocked_claims"])

        val = evaluate_composition_claim_permissions(
            "validated_cell_type_composition",
            is_synthetic=False,
            validated_on_lung_tissue=True,
        )
        self.assertIn("C2_validated_cell_type_composition", val["permitted_claims"])
        self.assertIn("C2_morphology_beyond_composition", val["permitted_claims"])
        self.assertEqual(set(val["permitted_claims"]) | set(val["blocked_claims"]), set(ALL_COMPOSITION_CLAIMS))


class TestSyntheticAdapterAndRuifrokProxy(unittest.TestCase):
    def test_synthetic_adapter_protocol_determinism_and_row_ids(self) -> None:
        adapter = SyntheticCompositionAdapter()
        self.assertIsInstance(adapter, ImageOnlyCompositionEstimator)
        self.assertTrue(adapter.is_synthetic)

        imgs = np.stack(
            [
                _make_synthetic_he_patch(n_nuclei=0, with_eosin_bg=False),
                _make_synthetic_he_patch(n_nuclei=6, seed=1),
                _make_synthetic_he_patch(n_nuclei=18, seed=2),
            ],
            axis=0,
        )
        rids = ("tile_blank", "tile_low", "tile_high")
        e1 = adapter.estimate(imgs, rids)
        e2 = adapter.estimate(imgs, rids)
        self.assertTrue(e1.is_synthetic)
        self.assertFalse(e1.uses_rna)
        self.assertEqual(e1.row_ids, rids)
        self.assertEqual(e1.provenance_sha256, e2.provenance_sha256)
        np.testing.assert_array_equal(e1.features, e2.features)
        np.testing.assert_allclose(np.sum(e1.features, axis=1), 1.0, atol=1e-12)

    def test_ruifrok_proxy_recovers_blank_vs_eosin_vs_low_vs_high_nuclei(self) -> None:
        est = RuifrokStainNucleiEstimator()
        self.assertIsInstance(est, ImageOnlyCompositionEstimator)
        self.assertFalse(est.is_synthetic)
        self.assertEqual(est.tier, "nuclear_morphology")

        blank = _make_synthetic_he_patch(n_nuclei=0, with_eosin_bg=False)
        eosin_only = _make_synthetic_he_patch(n_nuclei=0, with_eosin_bg=True)
        low_nuc = _make_synthetic_he_patch(n_nuclei=4, radius_px=10, seed=11)
        high_nuc = _make_synthetic_he_patch(n_nuclei=24, radius_px=10, seed=22)
        elong_nuc = _make_synthetic_he_patch(n_nuclei=8, radius_px=14, seed=33, elongated=True)

        batch = np.stack([blank, eosin_only, low_nuc, high_nuc, elong_nuc], axis=0)
        rids = ("blank", "eosin", "low_nuc", "high_nuc", "elong_nuc")
        out1 = est.estimate(batch, rids, mpp_um_per_px=0.2125)
        out2 = est.estimate(batch, rids, mpp_um_per_px=0.2125)

        # Determinism & contract
        self.assertEqual(out1.row_ids, rids)
        self.assertEqual(out1.feature_names, RUIFROK_FEATURE_NAMES)
        self.assertFalse(out1.uses_rna)
        self.assertFalse(out1.is_synthetic)
        self.assertEqual(out1.provenance_sha256, out2.provenance_sha256)
        np.testing.assert_array_equal(out1.features, out2.features)

        col = {name: i for i, name in enumerate(RUIFROK_FEATURE_NAMES)}
        f = out1.features

        # Blank patch: zero tissue and zero nuclei.
        self.assertEqual(f[0, col["tissue_fraction"]], 0.0)
        self.assertEqual(f[0, col["nuclei_count"]], 0.0)
        self.assertEqual(f[0, col["nuclei_density_per_mm2"]], 0.0)

        # Eosin-only patch: high tissue fraction, zero nuclei.
        self.assertGreater(f[1, col["tissue_fraction"]], 0.99)
        self.assertEqual(f[1, col["nuclei_count"]], 0.0)

        # Low-nuclei vs high-nuclei recovery.
        self.assertEqual(int(f[2, col["nuclei_count"]]), 4)
        self.assertEqual(int(f[3, col["nuclei_count"]]), 24)
        self.assertGreater(f[3, col["nuclei_density_per_mm2"]], f[2, col["nuclei_density_per_mm2"]])
        self.assertGreater(f[3, col["nuclear_area_fraction"]], f[2, col["nuclear_area_fraction"]])
        self.assertGreater(f[3, col["hematoxylin_od_q90"]], f[2, col["hematoxylin_od_q90"]])

        # Elongated nuclei should have higher eccentricity than circular nuclei.
        self.assertGreater(f[4, col["nuclear_mean_eccentricity"]], f[2, col["nuclear_mean_eccentricity"]])
        self.assertGreater(f[4, col["nuclear_mean_eccentricity"]], 0.65)

    def test_ruifrok_float_unit_range_matches_uint8(self) -> None:
        est = RuifrokStainNucleiEstimator()
        u8 = np.stack([_make_synthetic_he_patch(n_nuclei=5, seed=9)], axis=0)
        f01 = u8.astype(np.float64) / 255.0
        out_u8 = est.estimate(u8, ("p0",))
        out_f01 = est.estimate(f01, ("p0",))
        np.testing.assert_allclose(out_u8.features, out_f01.features, atol=1e-12)

    def test_ruifrok_rejects_invalid_inputs(self) -> None:
        est = RuifrokStainNucleiEstimator()
        with self.assertRaises(ValueError):
            est.estimate(np.zeros((256, 256, 3), dtype=np.uint8), ("p0",))
        with self.assertRaises(ValueError):
            est.estimate(np.zeros((1, 32, 32, 4), dtype=np.uint8), ("p0",))
        with self.assertRaises(ValueError):
            est.estimate(np.full((1, 32, 32, 3), np.nan), ("p0",))
        with self.assertRaises(ValueError):
            est.estimate(np.zeros((1, 32, 32, 3), dtype=np.uint8), ("p0",), mpp_um_per_px=0.0)


class TestAssessmentAndInspection(unittest.TestCase):
    def test_assessment_structure_and_non_blocking_c3_c4(self) -> None:
        a = get_composition_feasibility_assessment()
        self.assertEqual(a["composition_tiers"], list(COMPOSITION_TIERS))
        self.assertEqual(len(a["ranked_candidates"]), len(RANKED_CANDIDATES))
        self.assertEqual(a["ranked_candidates"][0]["candidate_id"], "cellvit_pannuke")
        self.assertEqual(a["b1_patch_geometry"]["fov_um"], B1_PATCH_GEOMETRY["fov_um"])
        narrow = a["claim_narrowing_specification"]
        self.assertFalse(narrow["validated_lung_cell_type_estimator_available"])
        self.assertFalse(narrow["blocks_primary_c3_c4_experiment"])
        self.assertFalse(narrow["rna_derived_composition_allowed"])

    def test_checkpoint_inspector_handles_missing_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            rep = inspect_local_cellvit_checkpoint(Path(tmp) / "missing.pth", load_metadata=False)
            self.assertFalse(rep["exists"])
            self.assertEqual(rep["size_bytes"], 0)
            self.assertIn("checkpoint_file", rep["missing_for_bounded_pilot"])
            self.assertFalse(rep["ready_in_current_env"])


if __name__ == "__main__":
    unittest.main()
