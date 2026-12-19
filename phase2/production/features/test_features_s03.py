"""Deterministic offline unit tests for phase2.production.features (s03, 17 requirements)."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.features import (
    CROP_FOV_UM,
    INPUT_TILE_PX,
    MODEL_INPUT_PX,
    NATIVE_FOV_UM,
    NATIVE_UM_PER_PX,
    RESIZE_EFFECTIVE_UM_PER_PX,
    DeterministicMockEncoder,
    assess_harmful_slide_dependence,
    build_gpu_benchmark_spec,
    compare_extraction_reproducibility,
    describe_tile_geometry,
    dry_run_multiscale_sensitivity,
    dry_run_spatial_offset_sensitivity,
    extract_features_resumable,
    load_b1_coded_slide_summary,
    preprocess_tiles,
    quantify_slide_disease_imbalance,
    run_disease_stratified_slide_probe,
    run_donor_disjoint_slide_probe,
    validate_rgb_tiles,
    verify_extracted_features,
)


def _make_synthetic_tiles(n: int = 12, px: int = INPUT_TILE_PX, seed: int = 42) -> np.ndarray:
    """Generate distinct synthetic tissue-like RGB tiles with varied color and spatial gradients."""
    rng = np.random.default_rng(seed)
    yy, xx = np.meshgrid(
        np.linspace(-1.0, 1.0, px, dtype=np.float32),
        np.linspace(-1.0, 1.0, px, dtype=np.float32),
        indexing="ij",
    )
    tiles = np.empty((n, px, px, 3), dtype=np.uint8)
    for i in range(n):
        base = rng.uniform(0.15, 0.85, size=(1, 1, 3)).astype(np.float32)
        gx, gy = rng.uniform(-0.35, 0.35, size=(2, 3)).astype(np.float32)
        field = base + xx[:, :, None] * gx[None, None, :] + yy[:, :, None] * gy[None, None, :]
        noise = rng.normal(0.0, 0.08, size=(px, px, 3)).astype(np.float32)
        tiles[i] = np.clip((field + noise) * 255.0, 0, 255).astype(np.uint8)
    return tiles


def _make_synthetic_slide_cohort(
    *,
    seed: int = 7,
    slide_shift_strength: float = 0.0,
    harmful_rna_shift: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate a synthetic donor-disjoint cohort across 4 slides and 2 disease groups."""
    rng = np.random.default_rng(seed)
    slides = ("TMA1", "TMA2", "TMA3", "TMA4")
    # 16 donors: 2 IPF + 2 Control per slide
    n_tiles_per_donor = 24
    embed_dim = 16
    n_genes = 12

    W_true = rng.normal(0.0, 0.7, size=(embed_dim, n_genes))
    # Slide shift lives strictly along the first 3 coordinates
    slide_vecs = {
        "TMA1": np.array([1.0, 0.0, 0.0]),
        "TMA2": np.array([-1.0, 0.0, 0.0]),
        "TMA3": np.array([0.0, 1.0, 0.0]),
        "TMA4": np.array([0.0, -1.0, 0.0]),
    }

    if not harmful_rna_shift:
        # True RNA depends on coordinates 3..embed_dim, orthogonal to benign slide stain shift.
        W_true[:3, :] = 0.0
    else:
        # RNA prediction depends strongly on slide-coupled directions.
        W_true[3:, :] = 0.0

    X_list, Y_list, s_list, d_list, sl_list, g_list = [], [], [], [], [], []
    d_idx = 0
    for sl in slides:
        for grp in ("IPF", "Control"):
            for _ in range(2):
                donor_id = f"syn_d{d_idx:02d}"
                sample_id = f"syn_s{d_idx:02d}"
                d_idx += 1
                x = rng.normal(0.0, 1.0, size=(n_tiles_per_donor, embed_dim))
                x[:, :3] += slide_shift_strength * slide_vecs[sl][None, :]
                y = x @ W_true + rng.normal(0.0, 0.5, size=(n_tiles_per_donor, n_genes))
                if harmful_rna_shift and sl in ("TMA3", "TMA4"):
                    # Break RNA predictability on TMA3/TMA4 so cross-slide PCC disparity is real.
                    y = rng.normal(0.0, 1.5, size=(n_tiles_per_donor, n_genes))
                X_list.append(x)
                Y_list.append(y)
                s_list.extend([sample_id] * n_tiles_per_donor)
                d_list.extend([donor_id] * n_tiles_per_donor)
                sl_list.extend([sl] * n_tiles_per_donor)
                g_list.extend([grp] * n_tiles_per_donor)

    return (
        np.vstack(X_list),
        np.vstack(Y_list),
        np.asarray(s_list, dtype=str),
        np.asarray(d_list, dtype=str),
        np.asarray(sl_list, dtype=str),
        np.asarray(g_list, dtype=str),
    )


class TestTileGeometryAndPreprocessing(unittest.TestCase):
    def test_geometry_resize_vs_crop_explicitly_distinct(self) -> None:
        rz = describe_tile_geometry("fov_preserving_resize_224")
        cr = describe_tile_geometry("center_crop_224")

        self.assertEqual(rz.input_px, INPUT_TILE_PX)
        self.assertEqual(rz.model_px, MODEL_INPUT_PX)
        self.assertAlmostEqual(rz.fov_um, NATIVE_FOV_UM, places=12)
        self.assertAlmostEqual(rz.effective_um_per_px, RESIZE_EFFECTIVE_UM_PER_PX, places=12)
        self.assertAlmostEqual(rz.area_retained_fraction, 1.0, places=12)

        self.assertAlmostEqual(cr.fov_um, CROP_FOV_UM, places=12)
        self.assertAlmostEqual(cr.effective_um_per_px, NATIVE_UM_PER_PX, places=12)
        self.assertAlmostEqual(cr.area_retained_fraction, (224 / 256) ** 2, places=12)
        self.assertNotAlmostEqual(rz.fov_um, cr.fov_um, places=3)
        self.assertNotAlmostEqual(rz.effective_um_per_px, cr.effective_um_per_px, places=3)

        with self.assertRaises(ValueError):
            describe_tile_geometry("ambiguous_224")

    def test_validate_rgb_tiles_rejects_bad_inputs(self) -> None:
        good_u8 = _make_synthetic_tiles(2)
        out_u8 = validate_rgb_tiles(good_u8)
        self.assertEqual(out_u8.dtype, np.float32)
        self.assertEqual(out_u8.shape, (2, 256, 256, 3))

        good_f = out_u8.copy()
        self.assertEqual(validate_rgb_tiles(good_f).shape, (2, 256, 256, 3))

        with self.assertRaises(ValueError):
            validate_rgb_tiles(np.zeros((2, 224, 224, 3), dtype=np.uint8))
        with self.assertRaises(ValueError):
            validate_rgb_tiles(np.zeros((2, 256, 256, 1), dtype=np.uint8))
        bad_range = np.full((1, 256, 256, 3), 1.5, dtype=np.float32)
        with self.assertRaises(ValueError):
            validate_rgb_tiles(bad_range)
        bad_nan = np.full((1, 256, 256, 3), np.nan, dtype=np.float32)
        with self.assertRaises(ValueError):
            validate_rgb_tiles(bad_nan)

    def test_resize_and_crop_produce_distinct_outputs_on_border_signal(self) -> None:
        # Place bright signal only in the 16-pixel border lost by center crop.
        tiles = np.zeros((1, 256, 256, 3), dtype=np.uint8)
        tiles[:, :12, :, :] = 255
        rz, rz_geom = preprocess_tiles(tiles, "fov_preserving_resize_224")
        cr, cr_geom = preprocess_tiles(tiles, "center_crop_224")
        self.assertEqual(rz.shape, (1, 224, 224, 3))
        self.assertEqual(cr.shape, (1, 224, 224, 3))
        self.assertEqual(rz_geom.fov_um, 54.4)
        self.assertEqual(cr_geom.fov_um, 47.6)
        self.assertGreater(float(np.max(rz)), float(np.max(cr)))


class TestResumableExtractionAndIntegrity(unittest.TestCase):
    def test_resumable_matches_uninterrupted_bitwise_and_batch_invariant(self) -> None:
        tiles = _make_synthetic_tiles(13, seed=11)
        row_ids = [f"tile_{i:03d}" for i in range(13)]
        enc = DeterministicMockEncoder(embed_dim=24, seed=99)

        with tempfile.TemporaryDirectory() as tmp:
            full_dir = Path(tmp) / "full"
            resume_dir = Path(tmp) / "resume"
            bs16_dir = Path(tmp) / "bs16"

            feats_full, rids_full, man_full = extract_features_resumable(
                tiles, row_ids, enc, full_dir, batch_size=4
            )
            assert man_full is not None
            self.assertEqual(man_full.input_px, 256)
            self.assertEqual(man_full.model_px, 224)
            self.assertAlmostEqual(man_full.native_um_per_px, 0.2125, places=8)
            self.assertAlmostEqual(man_full.effective_um_per_px, 54.4 / 224, places=10)
            self.assertAlmostEqual(man_full.fov_um, 54.4, places=8)
            self.assertEqual(man_full.preprocessing_strategy, "fov_preserving_resize_224")

            # Interrupt after 2 chunks, then resume until complete.
            p_feats, p_rids, p_man = extract_features_resumable(
                tiles, row_ids, enc, resume_dir, batch_size=4, max_chunks_this_call=2
            )
            self.assertIsNone(p_man)
            self.assertEqual(p_feats.shape[0], 8)
            self.assertEqual(p_rids.tolist(), row_ids[:8])

            feats_res, rids_res, man_res = extract_features_resumable(
                tiles, row_ids, enc, resume_dir, batch_size=4
            )
            assert man_res is not None
            repro = compare_extraction_reproducibility(feats_full, rids_full, feats_res, rids_res)
            self.assertTrue(repro["passed"])
            self.assertTrue(repro["row_id_exact"])
            self.assertTrue(repro["bitwise_identical"])
            self.assertEqual(man_full.embeddings_sha256, man_res.embeddings_sha256)
            self.assertEqual(man_full.config_sha256, man_res.config_sha256)

            # Batch-size invariance (batch_size=4 vs batch_size=16)
            feats_16, rids_16, man_16 = extract_features_resumable(
                tiles, row_ids, enc, bs16_dir, batch_size=16
            )
            assert man_16 is not None
            repro_bs = compare_extraction_reproducibility(feats_full, rids_full, feats_16, rids_16)
            self.assertTrue(repro_bs["passed"])
            self.assertTrue(repro_bs["bitwise_identical"])

            # Verify manifest saved on disk matches returned manifest.
            disk_man = json.loads((resume_dir / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(disk_man["embeddings_sha256"], man_res.embeddings_sha256)

            # Mismatched strategy on existing out_dir must fail loudly.
            with self.assertRaises(ValueError):
                extract_features_resumable(
                    tiles, row_ids, enc, resume_dir, batch_size=4, strategy="center_crop_224"
                )

    def test_verify_detects_missing_duplicate_reordered_truncated_nonfinite_collapse(self) -> None:
        tiles = _make_synthetic_tiles(16, seed=19)
        row_ids = [f"r_{i:02d}" for i in range(16)]
        enc = DeterministicMockEncoder(embed_dim=16, seed=5)
        prepped, _ = preprocess_tiles(tiles, "fov_preserving_resize_224")
        feats = enc.encode_batch(prepped)

        ok = verify_extracted_features(feats, row_ids, row_ids, expected_dim=16)
        self.assertTrue(ok["passed"], ok)

        # Missing row
        miss = verify_extracted_features(feats[:-1], row_ids[:-1], row_ids)
        self.assertFalse(miss["passed"])
        self.assertIn("missing_row_ids", miss["issues"])

        # Duplicate row
        dup_rids = row_ids[:-1] + [row_ids[0]]
        dup = verify_extracted_features(feats, dup_rids, row_ids)
        self.assertFalse(dup["passed"])
        self.assertIn("duplicate_row_ids", dup["issues"])

        # Reordered rows
        reord_rids = list(reversed(row_ids))
        reord = verify_extracted_features(feats, reord_rids, row_ids)
        self.assertFalse(reord["passed"])
        self.assertIn("reordered_row_ids", reord["issues"])

        # Truncated payload
        trunc = verify_extracted_features(feats[:-2], row_ids, row_ids)
        self.assertFalse(trunc["passed"])
        self.assertIn("truncated_or_mismatched_rows", trunc["issues"])

        # Non-finite values
        bad = feats.copy()
        bad[3, 2] = np.nan
        nf = verify_extracted_features(bad, row_ids, row_ids)
        self.assertFalse(nf["passed"])
        self.assertIn("non_finite_values", nf["issues"])

        # Feature collapse (constant / identical rows)
        collapsed = np.ones_like(feats) * 0.5
        col = verify_extracted_features(collapsed, row_ids, row_ids)
        self.assertFalse(col["passed"])
        self.assertIn("feature_collapse_variance", col["issues"])
        self.assertIn("feature_collapse_rank", col["issues"])
        self.assertIn("feature_collapse_cosine", col["issues"])

        # Checksum mismatch
        cs = verify_extracted_features(feats, row_ids, row_ids, expected_sha256="0" * 64)
        self.assertFalse(cs["passed"])
        self.assertIn("checksum_mismatch", cs["issues"])


class TestSlideProbeAndLOSO(unittest.TestCase):
    def test_donor_disjoint_probe_and_disease_stratification(self) -> None:
        X, _, _, donor, slide, group = _make_synthetic_slide_cohort(
            seed=13, slide_shift_strength=2.5, harmful_rna_shift=False
        )
        probe = run_donor_disjoint_slide_probe(X, slide, donor, n_permutations=49, seed=1)
        self.assertEqual(probe["status"], "evaluated")
        self.assertGreater(probe["donor_balanced_accuracy"], 0.85)
        self.assertLessEqual(probe["permutation_p_value"], 0.05)

        strat = run_disease_stratified_slide_probe(
            X, slide, donor, group, groups=("IPF", "Control", "EmptyGroup"), n_permutations=19
        )
        self.assertEqual(strat["IPF"]["status"], "evaluated")
        self.assertEqual(strat["Control"]["status"], "evaluated")
        self.assertEqual(strat["EmptyGroup"]["status"], "empty")

    def test_benign_slide_predictability_is_not_misread_as_harmful(self) -> None:
        # C04 critical distinction: strong slide predictability, orthogonal to within-sample RNA.
        X, Y, sample, donor, slide, _ = _make_synthetic_slide_cohort(
            seed=21, slide_shift_strength=3.0, harmful_rna_shift=False
        )
        res = assess_harmful_slide_dependence(
            X, Y, sample, donor, slide, n_permutations=99, seed=21, ablation_drop_threshold=0.05
        )
        self.assertTrue(res["slide_predictable"])
        self.assertFalse(res["harmful_slide_dependence"])
        self.assertEqual(res["classification"], "benign_slide_predictability_only")
        self.assertGreater(res["ablated_donor_equal_pcc"], 0.5)

    def test_harmful_slide_dependence_is_detected(self) -> None:
        X, Y, sample, donor, slide, _ = _make_synthetic_slide_cohort(
            seed=22, slide_shift_strength=3.0, harmful_rna_shift=True
        )
        res = assess_harmful_slide_dependence(
            X, Y, sample, donor, slide, n_permutations=99, seed=22, ablation_drop_threshold=0.05
        )
        self.assertTrue(res["harmful_slide_dependence"])
        self.assertEqual(res["classification"], "harmful_slide_dependence_detected")

    def test_b1_coded_slide_summary_flags_tma2_loso_infeasibility(self) -> None:
        summary = load_b1_coded_slide_summary()
        self.assertEqual(summary["slides"], ["TMA1", "TMA2", "TMA3", "TMA4"])
        infeas = summary["infeasible_loso"]
        self.assertEqual(len(infeas), 1)
        self.assertEqual(infeas[0]["held_out_slide"], "TMA2")
        self.assertEqual(infeas[0]["budget"], 8)
        self.assertEqual(infeas[0]["limiting_group"], "Control")
        self.assertEqual(infeas[0]["available_per_arm"], 3)

        # Verify generic imbalance calculator agrees on synthetic cohort.
        _, _, sample, donor, slide, group = _make_synthetic_slide_cohort(seed=3)
        imb = quantify_slide_disease_imbalance(sample, donor, slide, group, budgets=(4, 8))
        self.assertEqual(len(imb["loso"]), 4)
        self.assertEqual(imb["cross_slide_donors"], [])


class TestMultiscaleOffsetAndGpuSpec(unittest.TestCase):
    def test_multiscale_and_spatial_offset_dry_run_interfaces(self) -> None:
        rng = np.random.default_rng(77)
        # 544x544 context tiles comfortably support 512px (108.8 um) + +/-4 um (~19px) shifts.
        ctx = rng.integers(0, 256, size=(4, 544, 544, 3), dtype=np.uint8)
        enc = DeterministicMockEncoder(embed_dim=16, seed=12)

        ms = dry_run_multiscale_sensitivity(ctx, enc)
        self.assertTrue(ms["dry_run"])
        self.assertFalse(ms["uses_rna"])
        self.assertIn("target_54p4um_vs_context_108p8um", ms["comparisons"])
        cos_ms = ms["comparisons"]["target_54p4um_vs_context_108p8um"]["mean_cosine"]
        self.assertTrue(np.isfinite(cos_ms) and -1.0 <= cos_ms <= 1.0)

        off = dry_run_spatial_offset_sensitivity(ctx, enc)
        self.assertTrue(off["dry_run"])
        self.assertFalse(off["uses_rna"])
        self.assertEqual(len(off["offsets"]), 9)
        zero = off["offsets"][0]
        self.assertEqual(zero["radial_um"], 0.0)
        self.assertAlmostEqual(zero["mean_cosine"], 1.0, places=6)

    def test_gpu_benchmark_spec_is_complete_and_unexecuted(self) -> None:
        spec = build_gpu_benchmark_spec()
        self.assertTrue(spec["authorization_required"])
        self.assertFalse(spec["executed"])
        self.assertFalse(spec["uses_rna"])
        self.assertEqual(spec["geometry"]["primary_strategy"], "fov_preserving_resize_224")
        self.assertEqual(spec["cohort_scope"]["total_tiles_all_24"], 56_707)
        midnight = [c for c in spec["candidate_encoders"] if c["id"] == "Midnight-12k"][0]
        self.assertEqual(midnight["local_partial_bytes"], 259_911_680)
        self.assertEqual(midnight["expected_bytes"], 4_546_005_432)
        self.assertEqual(midnight["weight_license"], "MIT")


if __name__ == "__main__":
    unittest.main()
