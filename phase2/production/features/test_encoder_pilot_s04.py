"""Deterministic offline unit tests for phase2.production.features.midnight_pilot (s04)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.features import (
    INPUT_TILE_PX,
    MIDNIGHT_CANDIDATE_SPEC,
    MIDNIGHT_EXPECTED_BYTES,
    MIDNIGHT_EXPECTED_SHA256,
    MIDNIGHT_GATED,
    MIDNIGHT_LICENSE,
    MIDNIGHT_NORMALIZE_MEAN,
    MIDNIGHT_NORMALIZE_STD,
    MIDNIGHT_REPO_ID,
    MIDNIGHT_REVISION,
    MIDNIGHT_TRAINING_SCALES_UM_PER_PX,
    DeterministicMockEncoder,
    MidnightFrozenEncoder,
    TinyPyTorchFrozenEncoder,
    build_real_image_pilot_manifest,
    compare_extraction_reproducibility,
    download_midnight_checkpoint,
    preprocess_tiles,
    project_extraction_costs,
    run_encoder_qualification_benchmark,
    select_batch_size,
    validate_inference_environment,
    verify_checkpoint_integrity,
    write_pilot_plan_to_scratch,
)


def _make_synthetic_tiles(n: int = 16, px: int = INPUT_TILE_PX, seed: int = 123) -> np.ndarray:
    rng = np.random.default_rng(seed)
    yy, xx = np.meshgrid(
        np.linspace(-1.0, 1.0, px, dtype=np.float32),
        np.linspace(-1.0, 1.0, px, dtype=np.float32),
        indexing="ij",
    )
    tiles = np.empty((n, px, px, 3), dtype=np.uint8)
    for i in range(n):
        base = rng.uniform(0.1, 0.9, size=(1, 1, 3)).astype(np.float32)
        gx, gy = rng.uniform(-0.4, 0.4, size=(2, 3)).astype(np.float32)
        field = base + xx[:, :, None] * gx[None, None, :] + yy[:, :, None] * gy[None, None, :]
        noise = rng.normal(0.0, 0.06, size=(px, px, 3)).astype(np.float32)
        tiles[i] = np.clip((field + noise) * 255.0, 0, 255).astype(np.uint8)
    return tiles


class TestMidnightCandidateMetadataAndVerification(unittest.TestCase):
    def test_candidate_spec_matches_authoritative_metadata(self) -> None:
        self.assertEqual(MIDNIGHT_REPO_ID, "kaiko-ai/midnight")
        self.assertEqual(MIDNIGHT_REVISION, "adc6b15679c981cce6f9b018bbad09d16eeeda9f")
        self.assertEqual(MIDNIGHT_EXPECTED_BYTES, 4_546_005_432)
        self.assertEqual(
            MIDNIGHT_EXPECTED_SHA256,
            "52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1",
        )
        self.assertEqual(MIDNIGHT_LICENSE, "MIT")
        self.assertFalse(MIDNIGHT_GATED)
        self.assertEqual(MIDNIGHT_NORMALIZE_MEAN, (0.5, 0.5, 0.5))
        self.assertEqual(MIDNIGHT_NORMALIZE_STD, (0.5, 0.5, 0.5))
        self.assertEqual(MIDNIGHT_TRAINING_SCALES_UM_PER_PX, (2.0, 1.0, 0.5, 0.25))
        self.assertEqual(MIDNIGHT_CANDIDATE_SPEC.status, "candidate_only_not_final_protocol")
        self.assertEqual(MIDNIGHT_CANDIDATE_SPEC.embed_dim, 3072)
        self.assertAlmostEqual(MIDNIGHT_CANDIDATE_SPEC.fov_um, 54.4, places=8)
        self.assertAlmostEqual(MIDNIGHT_CANDIDATE_SPEC.effective_um_per_px, 54.4 / 224.0, places=10)

    def test_verify_checkpoint_integrity_states(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            wdir = Path(tmp)
            miss = verify_checkpoint_integrity(wdir, "0" * 64, 100)
            self.assertFalse(miss["passed"])
            self.assertEqual(miss["status"], "missing")

            payload = b"midnight-test-checkpoint-bytes"
            digest = hashlib.sha256(payload).hexdigest()
            (wdir / "model.safetensors").write_bytes(payload)

            ok = verify_checkpoint_integrity(wdir, digest, len(payload))
            self.assertTrue(ok["passed"])
            self.assertEqual(ok["status"], "verified")
            self.assertTrue(ok["size_match"])
            self.assertTrue(ok["sha256_match"])

            partial = verify_checkpoint_integrity(wdir, digest, len(payload) + 50)
            self.assertFalse(partial["passed"])
            self.assertEqual(partial["status"], "partial")
            self.assertLess(partial["complete_pct"], 100.0)

            bad_sha = verify_checkpoint_integrity(wdir, "f" * 64, len(payload))
            self.assertFalse(bad_sha["passed"])
            self.assertEqual(bad_sha["status"], "sha256_mismatch")

    def test_download_midnight_checkpoint_dry_run_makes_no_network_call(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "weights"
            plan = download_midnight_checkpoint(dest, dry_run=True)
            self.assertFalse(plan["executed"])
            self.assertTrue(plan["dry_run"])
            self.assertEqual(plan["status"], "dry_run_plan_only")
            self.assertFalse(plan["requires_new_license_acceptance"])
            self.assertEqual(plan["revision"], MIDNIGHT_REVISION)
            self.assertEqual(plan["expected_sha256"], MIDNIGHT_EXPECTED_SHA256)
            self.assertFalse(dest.exists())


class TestEnvironmentAndPyTorchFrozenEncoder(unittest.TestCase):
    def test_validate_inference_environment_reports_runtime_fields(self) -> None:
        env = validate_inference_environment(require_cuda=False)
        self.assertIn("packages", env)
        self.assertIn("memory", env)
        self.assertIn("cuda", env)
        self.assertIn("determinism", env)
        self.assertTrue(env["passed"], env)
        self.assertIsNotNone(env["packages"]["torch"])
        self.assertIsNotNone(env["packages"]["transformers"])

    def test_tiny_pytorch_encoder_is_frozen_deterministic_and_batch_invariant(self) -> None:
        enc = TinyPyTorchFrozenEncoder(embed_dim=32, patch_size=32, seed=7)
        self.assertIsInstance(enc, MidnightFrozenEncoder)
        self.assertTrue(enc.all_params_frozen)
        self.assertFalse(enc.model.training)
        self.assertEqual(enc.embed_dim, 32)

        tiles = _make_synthetic_tiles(8, seed=21)
        prepped, _ = preprocess_tiles(tiles, "fov_preserving_resize_224")

        out_full = enc.encode_batch(prepped)
        out_repeat = enc.encode_batch(prepped)
        out_split = np.vstack([enc.encode_batch(prepped[:3]), enc.encode_batch(prepped[3:])])

        self.assertEqual(out_full.shape, (8, 32))
        self.assertEqual(out_full.dtype, np.float32)
        self.assertTrue(np.isfinite(out_full).all())

        r1 = compare_extraction_reproducibility(
            out_full, [f"r{i}" for i in range(8)], out_repeat, [f"r{i}" for i in range(8)]
        )
        self.assertTrue(r1["passed"], r1)
        self.assertTrue(r1["bitwise_identical"])

        r2 = compare_extraction_reproducibility(
            out_full,
            [f"r{i}" for i in range(8)],
            out_split,
            [f"r{i}" for i in range(8)],
            atol=1e-5,
            min_cosine_threshold=0.99999,
        )
        self.assertTrue(r2["passed"], r2)

    def test_select_batch_size_profiles(self) -> None:
        cpu_small = select_batch_size("cpu", available_mem_gb=8.0)
        cpu_large = select_batch_size("cpu", available_mem_gb=64.0)
        gpu_a100 = select_batch_size("cuda", available_mem_gb=40.0)
        gpu_a100_80 = select_batch_size("cuda", available_mem_gb=80.0)
        self.assertLessEqual(cpu_small["batch_size"], cpu_large["batch_size"])
        self.assertLess(gpu_a100["batch_size"], gpu_a100_80["batch_size"])


class TestQualificationBenchmarkCostsAndPilotManifest(unittest.TestCase):
    def test_qualification_benchmark_runs_end_to_end_mock_and_pytorch(self) -> None:
        tiles = _make_synthetic_tiles(16, seed=31)
        row_ids = [f"syn_t_{i:03d}" for i in range(16)]
        slide_ids = ["TMA1"] * 4 + ["TMA2"] * 4 + ["TMA3"] * 4 + ["TMA4"] * 4
        donor_ids = [f"d{i // 2:02d}" for i in range(16)]

        for enc in (
            DeterministicMockEncoder(embed_dim=32, seed=9),
            TinyPyTorchFrozenEncoder(embed_dim=32, patch_size=32, seed=9),
        ):
            with tempfile.TemporaryDirectory() as tmp:
                res = run_encoder_qualification_benchmark(
                    tiles,
                    row_ids,
                    slide_ids,
                    donor_ids,
                    enc,
                    Path(tmp) / "bench",
                    batch_sizes=(4, 16),
                    n_probe_permutations=9,
                )
                self.assertTrue(res["all_gates_passed"], res)
                self.assertFalse(res["uses_rna"])
                self.assertTrue(res["checks"]["repeated_inference_reproducibility"]["passed"])
                self.assertTrue(res["checks"]["batch_size_invariance"]["passed"])
                self.assertTrue(res["checks"]["resumable_interruption_verified"]["interrupted_manifest_was_none"])
                self.assertTrue(res["checks"]["resumable_interruption_verified"]["passed"])
                self.assertTrue(res["checks"]["feature_integrity_and_collapse"]["passed"])
                self.assertEqual(
                    res["checks"]["preprocessing_scale_sensitivity"]["area_discarded_by_crop_pct"],
                    23.44,
                )
                self.assertTrue((Path(tmp) / "bench" / "qualification_benchmark.json").is_file())

    def test_project_extraction_costs_covers_all_target_skus(self) -> None:
        proj = project_extraction_costs(measured_tiles_per_s_cpu=0.45)
        profiles = {p["profile"] for p in proj["projections"]}
        self.assertIn("local_16_cpu", profiles)
        self.assertIn("gcp_n2_standard_80_cpu", profiles)
        self.assertIn("gcp_c2_standard_60_cpu", profiles)
        self.assertIn("gcp_t4_n1_standard_4", profiles)
        self.assertIn("gcp_l4_g2_standard_4", profiles)
        self.assertIn("gcp_a100_a2_highgpu_1g", profiles)
        for p in proj["projections"]:
            self.assertEqual(p["primary_tiles"], 28517)
            self.assertEqual(p["all_tiles"], 56707)
            self.assertGreater(p["all_minutes"], p["primary_minutes"])

    def test_build_real_image_pilot_manifest_separates_public_and_private(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = root / "inputs"
            run1 = root / "run1"
            samples = []
            for tma in (1, 2, 3, 4):
                sid = f"SYN_S_{tma}"
                he_name = f"{sid}_he.tif"
                (inputs / sid).mkdir(parents=True)
                (inputs / sid / he_name).write_bytes(b"fake-tiff-bytes")
                (run1 / sid).mkdir(parents=True)
                rids = [f"{sid}:x{i * 256}:y0:s256" for i in range(10)]
                (run1 / sid / "row_ids.txt").write_text("\n".join(rids) + "\n", encoding="utf-8")
                samples.append({"sample": sid, "tma": tma, "files": {"he": {"name": he_name}}})

            man_path = root / "manifest.json"
            man_path.write_text(json.dumps({"samples": samples}), encoding="utf-8")

            bundle = build_real_image_pilot_manifest(
                man_path, run1, tiles_per_tma=4, seed=20261220, b1_inputs_dir=inputs
            )
            pub = bundle["public_summary"]
            priv = bundle["private_execution_plan"]

            self.assertFalse(pub["uses_rna"])
            self.assertFalse(pub["contains_private_ids"])
            self.assertTrue(pub["all_four_tmas_covered"])
            self.assertEqual(pub["total_selected_tiles"], 16)
            pub_text = json.dumps(pub)
            for tma in (1, 2, 3, 4):
                self.assertNotIn(f"SYN_S_{tma}", pub_text)
            self.assertTrue(priv["do_not_commit"])
            self.assertEqual(len(priv["entries"]), 4)

            pub_path, priv_path = write_pilot_plan_to_scratch(bundle, root / "scratch")
            self.assertTrue(pub_path.is_file())
            self.assertTrue(priv_path.is_file())


if __name__ == "__main__":
    unittest.main()
