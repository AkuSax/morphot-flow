"""Offline CPU unit tests for Phase 1 HEST loader, runner, resume, and L4/T4 VM launcher."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from explore.v2.jepa.hest_loader import (
    ALLOWED_DEV_FOLDS,
    DEFAULT_MANIFEST,
    DROPPED_DUPLICATE_IDS,
    assert_unsealed_path,
    load_dev_manifest,
    spatial_px_to_um,
)
from explore.v2.jepa.launch_jepa_vm import build_gcloud_command, build_startup_script
from explore.v2.jepa.run_phase1 import main as run_phase1_main


class TestPhase1GuardsAndLoader(unittest.TestCase):
    def test_real_manifest_dev_filter_and_dedup(self) -> None:
        cfg = load_dev_manifest(DEFAULT_MANIFEST)
        rows = cfg["rows"]
        ids = {r["id"] for r in rows}
        folds = {int(r["fold"]) for r in rows}

        # Strictly folds 0, 1, 2 (reserved folds 3 and 4 excluded).
        self.assertEqual(folds, {0, 1, 2})
        # None of the 8 V2 duplicate H5AD IDs may remain.
        self.assertTrue(ids.isdisjoint(DROPPED_DUPLICATE_IDS))
        # 302 dev sections minus 8 dropped duplicates (7 in fold 0, 1 in fold 2) = 294 sections!
        self.assertEqual(len(rows), 294)
        self.assertEqual(len(cfg["panel"]), 1321)

    def test_refuses_reserved_folds_and_sealed_cohorts(self) -> None:
        with self.assertRaises(PermissionError):
            load_dev_manifest(DEFAULT_MANIFEST, allowed_folds={0, 1, 2, 3})
        with self.assertRaises(PermissionError):
            load_dev_manifest(DEFAULT_MANIFEST, allowed_folds={4})

        for bad in (
            "gs://agrosbio-morphot-data/staging_f/GSE335979/file.h5ad",
            "gs://agrosbio-morphot-data/staging_f/GSE268014/counts.npz",
            "gs://agrosbio-morphot-data/archive/phase2_lung_sealed/GSE250346/",
        ):
            with self.assertRaises(PermissionError):
                assert_unsealed_path(bad)

    def test_spatial_px_to_um_recovers_100um_pitch_and_array_fallback(self) -> None:
        # Synthetic pixel lattice at 200 px per 100 um spot pitch (mpp = 0.5 um/px).
        gx, gy = np.meshgrid(np.arange(6) * 200.0, np.arange(6) * 200.0, indexing="ij")
        px = np.column_stack([gx.ravel(), gy.ravel()])
        um = spatial_px_to_um(px)
        self.assertEqual(um.shape, (36, 2))
        # Nearest neighbor distance should be exact 100.0 um.
        d0 = np.linalg.norm(um - um[0], axis=1)
        nn = float(np.sort(d0)[1])
        self.assertAlmostEqual(nn, 100.0, places=3)

        # Fallback when spatial_px contains NaNs.
        px_nan = np.full((6, 2), np.nan, dtype=np.float32)
        rows = np.array([0, 0, 0, 1, 1, 1])
        cols = np.array([0, 2, 4, 1, 3, 5])
        um_fb = spatial_px_to_um(px_nan, array_row=rows, array_col=cols)
        self.assertTrue(np.isfinite(um_fb).all())
        self.assertEqual(um_fb.shape, (6, 2))


class TestPhase1RunnerAndLauncher(unittest.TestCase):
    def test_pilot_end_to_end_and_checkpoint_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "pilot_out"
            rc = run_phase1_main(
                [
                    "--mode",
                    "pilot",
                    "--out",
                    str(out_dir),
                    "--epochs",
                    "3",
                    "--seeds",
                    "0",
                    "--ablations",
                    "jepa_sadl,supervised_only",
                    "--device",
                    "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res_path = out_dir / "results_phase1.json"
            md_path = out_dir / "SUMMARY.md"
            self.assertTrue(res_path.is_file())
            self.assertTrue(md_path.is_file())

            payload = json.loads(res_path.read_text(encoding="utf-8"))
            self.assertEqual(set(payload["summary"].keys()), {"jepa_sadl", "supervised_only"})
            # 3 folds x 2 modes x 1 seed = 6 atomic checkpoint files + weights + 3 cached baselines.
            done_files = list((out_dir / "done").glob("*.json"))
            self.assertEqual(len(done_files), 6)
            self.assertEqual(len(list((out_dir / "weights").glob("*.pt"))), 6)
            self.assertEqual(len(list((out_dir / "baselines").glob("fold*.pt"))), 3)
            sample_rec = json.loads(done_files[0].read_text(encoding="utf-8"))
            self.assertEqual(sample_rec.get("scorer_version"), "v2_no_qconst_floor")
            self.assertTrue(len(sample_rec.get("per_slide", [])) > 0)

            # Corrupt one checkpoint to look like a legacy (pre-fix) checkpoint; resume must recompute it.
            legacy_path = done_files[0]
            legacy_obj = json.loads(legacy_path.read_text(encoding="utf-8"))
            legacy_obj.pop("scorer_version", None)
            legacy_path.write_text(json.dumps(legacy_obj), encoding="utf-8")

            # Re-running with the same --out should resume valid checkpoints & recompute legacy ones.
            rc2 = run_phase1_main(
                [
                    "--mode",
                    "pilot",
                    "--out",
                    str(out_dir),
                    "--epochs",
                    "3",
                    "--seeds",
                    "0",
                    "--ablations",
                    "jepa_sadl,supervised_only",
                    "--device",
                    "cpu",
                ]
            )
            self.assertEqual(rc2, 0)
            repaired = json.loads(legacy_path.read_text(encoding="utf-8"))
            self.assertEqual(repaired.get("scorer_version"), "v2_no_qconst_floor")

    def test_launcher_l4_and_t4_dry_run_bundle_under_limit(self) -> None:
        script = build_startup_script(epochs=40, d_model=256)
        self.assertLess(len(script), 256 * 1024)
        self.assertIn("explore.v2.jepa.run_phase1", script)
        self.assertIn("shutdown -h now", script)

        cmd_l4 = build_gcloud_command(gpu="l4", zone="us-central1-a", spot=True)
        self.assertIn("--machine-type=g2-standard-8", cmd_l4)
        self.assertIn("--provisioning-model=SPOT", cmd_l4)
        self.assertIn("--instance-termination-action=DELETE", cmd_l4)

        cmd_t4 = build_gcloud_command(gpu="t4", zone="us-central1-a", spot=True)
        self.assertIn("--machine-type=n1-standard-8", cmd_t4)
        self.assertIn("--accelerator=type=nvidia-tesla-t4,count=1", cmd_t4)


if __name__ == "__main__":
    unittest.main()
