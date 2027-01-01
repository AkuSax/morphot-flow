"""Offline CPU unit tests for Locked Prospective Multi-Organ STP-Bench runner & launcher."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from explore.v2.jepa.launch_prospective_stp_vm import (
    PROJECT,
    build_gcloud_command,
    build_startup_script,
)
from explore.v2.jepa.run_prospective_stp import (
    assert_prospective_guards,
    main as prosp_main,
)


class TestProspectiveSTP(unittest.TestCase):
    def test_guards_verify_locked_model_sha256_and_block_sealed(self) -> None:
        assert_prospective_guards("snu/GBM", verify_model_lock=True)
        assert_prospective_guards("ncche/visium", verify_model_lock=True)
        assert_prospective_guards("wustl/BRCA", verify_model_lock=True)
        assert_prospective_guards("wustl/PDAC", verify_model_lock=True)
        with self.assertRaises(PermissionError):
            assert_prospective_guards("GSE250346", verify_model_lock=True)
        with self.assertRaises(PermissionError):
            assert_prospective_guards("unknown/cohort", verify_model_lock=True)

    def test_prospective_pilot_all_baselines_plus_locked_model_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "prosp_pilot"
            rc = prosp_main(
                [
                    "--cohort", "pilot",
                    "--out", str(out_dir),
                    "--jepa-seeds", "0,1",
                    "--baselines", "LinearProb,Path2Space,DeepSpot,TRIPLEX-UNI2h",
                    "--epochs", "5",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res = json.loads((out_dir / "results_prospective_stp.json").read_text(encoding="utf-8"))
            self.assertEqual(
                set(res["summary"].keys()),
                {"LinearProb", "Path2Space", "DeepSpot", "TRIPLEX-UNI2h", "MorphoJEPA_locked", "MorphoJEPA_sup_only"},
            )
            self.assertEqual(res["summary"]["MorphoJEPA_locked"]["n_seeds"], 2)
            self.assertTrue((out_dir / "SUMMARY.md").is_file())

            # Second call resumes cleanly with zero retraining
            rc2 = prosp_main(
                [
                    "--cohort", "pilot",
                    "--out", str(out_dir),
                    "--jepa-seeds", "0,1",
                    "--baselines", "LinearProb,Path2Space,DeepSpot,TRIPLEX-UNI2h",
                    "--epochs", "5",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)

    def test_prospective_launcher_spot_and_under_metadata_limit(self) -> None:
        for cohort in ("snu/GBM", "ncche/visium", "wustl/BRCA", "wustl/PDAC"):
            script = build_startup_script(cohort=cohort, out_root=f"gs://test/{cohort}")
            self.assertLess(len(script), 256 * 1024)
            self.assertIn("run_prospective_stp", script)
            self.assertIn("gse250346", script)  # guard assertion present
            self.assertIn("shutdown -h now", script)
        cmd = build_gcloud_command(gpu="a100", zone="us-central1-f", vm_name="morphot-prosp-snu-gbm")
        self.assertEqual(PROJECT, "hande-519404")
        self.assertIn("--project=hande-519404", cmd)
        self.assertIn("--provisioning-model=SPOT", cmd)
        self.assertIn("--boot-disk-auto-delete", cmd)
        self.assertIn("--instance-termination-action=DELETE", cmd)


if __name__ == "__main__":
    unittest.main()
