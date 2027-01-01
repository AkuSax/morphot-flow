"""Offline CPU unit tests for JEPA-Zero on Official STP-Bench (`ncche/xenium`)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import torch

from explore.v2.jepa.launch_stp_bench_vm import (
    PROJECT,
    build_gcloud_command,
    build_startup_script,
)
from explore.v2.jepa.stp_bench_jepa import (
    STPCGLLoss,
    STPJEPAConfig,
    STPJEPAModel,
    _compute_fold_stats,
    assert_stp_dev_only,
    main as stp_main,
    make_synthetic_stp_cohort,
    sample_spatial_block_mask,
    stp_pearson_per_gene,
)


class TestSTPBenchJEPA(unittest.TestCase):
    def test_guards_block_held_out_and_sealed_cohorts(self) -> None:
        assert_stp_dev_only("Xenium_LUAD_No14")
        assert_stp_dev_only("Xenium_TSU-41")
        for bad in (
            "GSE250346_lung",
            "snu_GBM_01",
            "wustl_BRCA_01",
            "ncche_visium_01",
            "staging_f/file",
        ):
            with self.assertRaises(PermissionError):
                assert_stp_dev_only(bad)

    def test_stp_pearson_exact_and_handles_constant_genes(self) -> None:
        rng = np.random.default_rng(7)
        y = rng.normal(size=(60, 5))
        y[:, 2] = 1.0  # constant target gene -> must be NaN just like official score.py
        pred = y * 2.0 + 3.0
        pred[:, 4] = -y[:, 4]
        r = stp_pearson_per_gene(pred, y)
        self.assertAlmostEqual(float(r[0]), 1.0, places=10)
        self.assertTrue(np.isnan(r[2]))
        self.assertAlmostEqual(float(r[4]), -1.0, places=10)

    def test_model_invariants_and_gradients(self) -> None:
        slides, _, total_genes, _ = make_synthetic_stp_cohort(
            n_slides=4, grid_side=6, img_dim=24, n_genes=16, seed=3
        )
        s = next(iter(slides.values()))
        cfg = STPJEPAConfig(
            img_dim=24, n_genes=16, d_model=32, d_proj=32,
            img_layers=2, rna_layers=1, pred_layers=1, n_heads=4,
            k_neighbors=8, n_global_tokens=4, n_landmarks=8, head_width=32,
        )
        model = STPJEPAModel(cfg)
        model.set_fold_stats(*_compute_fold_stats([s]))
        spot_mask = sample_spatial_block_mask(s.coords, target_frac=0.35, rng=np.random.default_rng(1))
        self.assertTrue(bool(spot_mask.any()) and not bool(spot_mask.all()))
        out = model(
            s.x_global, s.x_target, s.x_neighbor, s.mask_tb, s.coords,
            y_log1p=s.y_log1p, compute_targets=True, spot_mask=spot_mask,
        )
        self.assertEqual(tuple(out["pred"].shape), (len(s.coords), 16))
        self.assertEqual(tuple(out["d_hat"].shape), (len(s.coords), 1))
        self.assertIn("z_rna", out)
        self.assertIn("z_hat_masked", out)
        self.assertIn("pred_tile", out)

        y_spot_std = (s.y_log1p.mean(dim=1, keepdim=True) - model.y_spot_mean_ref) / model.y_spot_std_ref
        loss_fn = STPCGLLoss()
        loss, stats = loss_fn(
            out["pred"], out["pred_lin"], out["pred_net"], out["pred_tile"],
            out["d_hat"], s.y_log1p, y_spot_std,
        )
        jepa_masked = torch.nn.functional.smooth_l1_loss(
            out["z_hat_masked"][spot_mask], out["z_rna"].detach()[spot_mask]
        )
        total_loss = loss + 0.15 * jepa_masked
        self.assertTrue(torch.isfinite(total_loss))
        self.assertTrue(all(np.isfinite(v) for v in stats.values()))
        total_loss.backward()
        for name in (
            "target_attn.tile_proj.0.weight",
            "target_attn.pos_emb",
            "neighbor_attn.tile_proj.0.weight",
            "neighbor_attn.pos_emb",
            "img_encoder.blocks.0.landmarks",
            "img_encoder.coord_enc.0.weight",
            "jepa_mask_token",
            "density_lin.weight",
            "density_mlp.0.weight",
            "alpha_density",
            "gate_lin",
            "gate_net",
            "gate_tile",
            "micro_linear.weight",
            "micro_head.0.weight",
            "macro_head.0.weight",
            "aux_tile_head.0.weight",
        ):
            p = dict(model.named_parameters())[name]
            self.assertIsNotNone(p.grad, f"Missing grad on {name}")
            self.assertTrue(torch.isfinite(p.grad).all(), f"Non-finite grad on {name}")

    def test_pilot_end_to_end_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "stp_pilot"
            rc = stp_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "12",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res = json.loads((out_dir / "results_stp_bench.json").read_text(encoding="utf-8"))
            self.assertEqual(set(res["summary"].keys()), {"jepa_sadl", "supervised_only"})
            # Must learn strong positive gene correlation on synthetic multi-scale tissue!
            self.assertGreater(res["summary"]["jepa_sadl"]["genewise_302_median"], 0.30)
            self.assertGreater(res["summary"]["jepa_sadl"]["test_id_lift_mean"], 0.25)
            self.assertTrue((out_dir / "SUMMARY.md").is_file())
            self.assertEqual(len(list((out_dir / "done").glob("*.json"))), 4)

            # Second call resumes cleanly with 0 retraining.
            rc2 = stp_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "12",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)

    def test_launcher_hande_spot_and_under_metadata_limit(self) -> None:
        script = build_startup_script(epochs=35, d_model=256)
        self.assertLess(len(script), 256 * 1024)
        self.assertIn("explore.v2.jepa.stp_bench_jepa", script)
        self.assertIn("Xenium_", script)
        self.assertIn("shutdown -h now", script)

        cmd = build_gcloud_command(gpu="a100", zone="us-central1-c", spot=True, board_question="qtest")
        self.assertEqual(PROJECT, "hande-519404")
        self.assertIn("--project=hande-519404", cmd)
        self.assertIn("--provisioning-model=SPOT", cmd)
        self.assertIn("--boot-disk-auto-delete", cmd)
        self.assertIn("--instance-termination-action=DELETE", cmd)


if __name__ == "__main__":
    unittest.main()
