"""Offline CPU unit tests for JEPA-Zero-STP v4 (shuffled cross-slide mini-batches + Masked JEPA)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import torch

from explore.v2.jepa.launch_stp_bench_vm import build_startup_script
from explore.v2.jepa.stp_bench_jepa import make_synthetic_stp_cohort
from explore.v2.jepa.stp_bench_jepa_v4 import (
    STPJEPAV4Config,
    STPJEPAV4Model,
    STPV4Loss,
    _compute_fold_stats_v4,
    _precompute_slide_context,
    main as stp_v4_main,
)


class TestSTPBenchJEPAV4(unittest.TestCase):
    def test_self_excluded_spatial_context_has_no_self_leak(self) -> None:
        slides, _, _, _ = make_synthetic_stp_cohort(n_slides=2, grid_side=5, img_dim=16, n_genes=12, seed=5)
        s = next(iter(slides.values()))
        # Set spot 0 to a huge spike; self-excluded x_knn8[0] must NOT contain spot 0!
        s.x_global = torch.zeros_like(s.x_global)
        s.x_global[0] = 1000.0
        pre = _precompute_slide_context(s)
        self.assertLess(float(pre.x_knn8[0].abs().max()), 1e-4)
        self.assertLess(float(pre.x_knn32[0].abs().max()), 1e-4)
        # Neighbor spots should see a positive contribution from spot 0
        self.assertGreater(float(pre.x_knn8[1].abs().max()), 1.0)

    def test_v4_model_invariants_and_masked_jepa_gradients(self) -> None:
        slides, _, _, _ = make_synthetic_stp_cohort(n_slides=3, grid_side=5, img_dim=24, n_genes=16, seed=9)
        pre = _precompute_slide_context(next(iter(slides.values())))
        cfg = STPJEPAV4Config(
            img_dim=24, n_genes=16, d_model=32, d_proj=32,
            n_heads=4, n_ensemble=4, ens_hidden=32,
        )
        model = STPJEPAV4Model(cfg)
        model.set_fold_stats(*_compute_fold_stats_v4([pre]))
        n = pre.x_global.shape[0]
        out = model(
            x_global=pre.x_global,
            x_target=pre.x_target,
            x_neighbor=pre.x_neighbor,
            mask_tb=pre.mask_tb,
            d_cues_raw=pre.d_cues,
            x_knn8=pre.x_knn8,
            x_knn32=pre.x_knn32,
            x_slide_mean=pre.x_slide_mean.expand(n, -1),
            x_slide_std=pre.x_slide_std.expand(n, -1),
            y_log1p=pre.y_log1p,
            y_knn16=pre.y_knn16,
            compute_targets=True,
        )
        self.assertEqual(tuple(out["pred"].shape), (n, 16))
        self.assertEqual(tuple(out["head_preds"].shape), (4, n, 16))
        self.assertEqual(tuple(out["z_hat_masked"].shape), (n, 32))
        self.assertEqual(tuple(out["z_rna"].shape), (n, 32))

        loss_fn = STPV4Loss()
        loss, stats = loss_fn(out["pred"], out["head_preds"], out["pred_lin"], pre.y_log1p)
        jepa_loss = torch.nn.functional.smooth_l1_loss(out["z_hat_masked"], out["z_rna"].detach())
        total = loss + 0.12 * jepa_loss
        self.assertTrue(torch.isfinite(total))
        self.assertTrue(all(np.isfinite(v) for v in stats.values()))
        total.backward()
        for name in (
            "target_attn.tile_proj.0.weight",
            "neighbor_attn.tile_proj.0.weight",
            "center_proj.0.weight",
            "graph_proj.0.weight",
            "slide_proj.0.weight",
            "mask_token_center",
            "mask_token_target",
            "mask_token_query",
            "jepa_predictor.1.weight",
            "lin_skip.weight",
            "skip_scale",
            "ens_heads.0.1.weight",
            "ens_heads.3.5.weight",
        ):
            p = dict(model.named_parameters())[name]
            self.assertIsNotNone(p.grad, f"Missing grad on {name}")
            self.assertTrue(torch.isfinite(p.grad).all(), f"Non-finite grad on {name}")

    def test_v4_pilot_end_to_end_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "stp_v4_pilot"
            rc = stp_v4_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "10",
                    "--batch-size", "64",
                    "--d-model", "48",
                    "--n-ensemble", "4",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res = json.loads((out_dir / "results_stp_bench.json").read_text(encoding="utf-8"))
            self.assertEqual(set(res["summary"].keys()), {"jepa_sadl", "supervised_only"})
            self.assertGreater(res["summary"]["jepa_sadl"]["genewise_302_median"], 0.35)
            self.assertGreater(res["summary"]["jepa_sadl"]["test_id_lift_mean"], 0.30)
            self.assertTrue((out_dir / "SUMMARY.md").is_file())
            self.assertEqual(len(list((out_dir / "done").glob("*.json"))), 4)

            # Second call resumes cleanly with 0 retraining
            rc2 = stp_v4_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "10",
                    "--batch-size", "64",
                    "--d-model", "48",
                    "--n-ensemble", "4",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)

    def test_v4_launcher_bundle_under_limit(self) -> None:
        script = build_startup_script(epochs=35, d_model=512, runner="v4")
        self.assertLess(len(script), 256 * 1024)
        self.assertIn("explore.v2.jepa.stp_bench_jepa_v4", script)


if __name__ == "__main__":
    unittest.main()
