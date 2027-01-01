"""Offline CPU unit tests for Unified MorphoJEPA (`stp` + `hest` readouts, ablations, & launchers)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import torch

from explore.v2.jepa.launch_unified_vm import PROJECT, build_gcloud_command, build_startup_script
from explore.v2.jepa.run_unified_hest import main as hest_main
from explore.v2.jepa.run_unified_stp import main as stp_main
from explore.v2.jepa.stp_bench_jepa import make_synthetic_stp_cohort
from explore.v2.jepa.stp_bench_jepa_v4 import _compute_fold_stats_v4, _precompute_slide_context
from explore.v2.jepa.train import make_synthetic_cohort
from explore.v2.jepa.unified_model import (
    MorphoJEPAConfig,
    MorphoJEPAModel,
    compute_self_excluded_knn,
    extract_single_scale_density_cues,
)


class TestUnifiedMorphoJEPA(unittest.TestCase):
    def test_self_excluded_knn_has_zero_self_leakage(self) -> None:
        coords = torch.tensor([[0.0, 0.0], [100.0, 0.0], [0.0, 100.0], [100.0, 100.0]])
        mat = torch.zeros(4, 8)
        mat[0] = 1000.0
        knn = compute_self_excluded_knn(mat, coords, k=2, sigma_um=150.0, exclude_self=True)
        self.assertLess(float(knn[0].abs().max()), 1e-5)
        self.assertGreater(float(knn[1].abs().max()), 100.0)

    def test_unified_model_both_readouts_and_masked_jepa_grads(self) -> None:
        # 1. STP-Bench multi-tile log1p readout
        slides, _, _, _ = make_synthetic_stp_cohort(n_slides=2, grid_side=5, img_dim=24, n_genes=16, seed=2)
        pre = _precompute_slide_context(next(iter(slides.values())))
        cfg_stp = MorphoJEPAConfig(
            img_dim=24, n_genes=16, d_model=32, d_proj=32, n_heads=4,
            has_tiles=True, n_ensemble=4, ens_hidden=32, readout_type="log1p",
        )
        m_stp = MorphoJEPAModel(cfg_stp)
        m_stp.set_fold_stats(*_compute_fold_stats_v4([pre]))
        n = pre.x_global.shape[0]
        out_stp = m_stp(
            x_global=pre.x_global, d_cues_raw=pre.d_cues,
            x_knn8=pre.x_knn8, x_knn32=pre.x_knn32,
            x_slide_mean=pre.x_slide_mean.expand(n, -1), x_slide_std=pre.x_slide_std.expand(n, -1),
            x_target=pre.x_target, x_neighbor=pre.x_neighbor, mask_tb=pre.mask_tb,
            y_target=pre.y_log1p, y_knn16=pre.y_knn16, compute_targets=True,
        )
        self.assertEqual(tuple(out_stp["pred"].shape), (n, 16))
        self.assertEqual(tuple(out_stp["head_preds"].shape), (4, n, 16))
        loss_stp = (
            torch.nn.functional.mse_loss(out_stp["pred"], pre.y_log1p)
            + 0.12 * torch.nn.functional.smooth_l1_loss(out_stp["z_hat_masked"], out_stp["z_rna"].detach())
        )
        loss_stp.backward()
        for pname in ("mask_token_center", "mask_token_target", "mask_token_query", "ens_heads.0.1.weight", "lin_skip.weight"):
            p = dict(m_stp.named_parameters())[pname]
            self.assertIsNotNone(p.grad, f"Missing STP grad on {pname}")
            self.assertTrue(torch.isfinite(p.grad).all())

        # 2. HEST Visium single-scale CGL multinomial readout
        h_slides = make_synthetic_cohort(n_studies=2, slides_per_study=1, grid_side=5, img_dim=24, n_genes=16, seed=3)
        hs = h_slides[0]
        k8 = compute_self_excluded_knn(hs.x_img, hs.coords_um, k=8, sigma_um=180.0, exclude_self=True)
        k32 = compute_self_excluded_knn(hs.x_img, hs.coords_um, k=16, sigma_um=450.0, exclude_self=True)
        dc = extract_single_scale_density_cues(hs.x_img, k8, k32)
        sm = hs.x_img.mean(dim=0, keepdim=True)
        ss = hs.x_img.std(dim=0, unbiased=False, keepdim=True).clamp_min(1e-3)
        cfg_hest = MorphoJEPAConfig(
            img_dim=24, n_genes=16, d_model=32, d_proj=32, n_heads=4,
            has_tiles=False, n_ensemble=4, ens_hidden=32, readout_type="cgl_multinomial",
        )
        m_hest = MorphoJEPAModel(cfg_hest)
        p_ref = (hs.counts.numpy().sum(axis=0) + 1.0)
        p_ref = p_ref / p_ref.sum()
        from explore.v2.jepa.losses import normalize_composition_rna
        y_comp = normalize_composition_rna(hs.counts.float())
        m_hest.set_fold_stats(
            sm.squeeze(0), ss.squeeze(0), dc.mean(0), dc.std(0).clamp_min(1e-3),
            y_comp.mean(0), y_comp.std(0).clamp_min(1e-3), p_ref=p_ref,
        )
        nh = hs.x_img.shape[0]
        out_h = m_hest(
            x_global=hs.x_img, d_cues_raw=dc, x_knn8=k8, x_knn32=k32,
            x_slide_mean=sm.expand(nh, -1), x_slide_std=ss.expand(nh, -1),
            y_target=y_comp, y_knn16=y_comp, compute_targets=True,
        )
        self.assertEqual(tuple(out_h["logits"].shape), (nh, 16))
        self.assertEqual(tuple(out_h["head_u"].shape), (4, nh, 16))
        loss_h = (
            out_h["logits"].square().mean()
            + 0.12 * torch.nn.functional.smooth_l1_loss(out_h["z_hat_masked"], out_h["z_rna"].detach())
        )
        loss_h.backward()
        for pname in ("mask_token_center", "macro_linear.0.weight", "slide_gate_head.2.weight", "ens_heads.0.1.weight"):
            p = dict(m_hest.named_parameters())[pname]
            self.assertIsNotNone(p.grad, f"Missing HEST grad on {pname}")
            self.assertTrue(torch.isfinite(p.grad).all())

    def test_unified_stp_pilot_all_ablations_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "unified_stp_pilot"
            arms = "full_jepa:0,1;supervised_only:0;no_spatial:0;single_head:0;no_skip:0"
            rc = stp_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--arm-seeds", arms,
                    "--epochs", "6",
                    "--batch-size", "64",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res = json.loads((out_dir / "results_unified_stp.json").read_text(encoding="utf-8"))
            self.assertEqual(
                set(res["arm_aggregates"].keys()),
                {"full_jepa", "supervised_only", "no_spatial", "single_head", "no_skip"},
            )
            self.assertEqual(res["arm_aggregates"]["full_jepa"]["n_seeds"], 2)
            self.assertGreater(res["arm_aggregates"]["full_jepa"]["genewise_302_median"], 0.30)
            self.assertTrue((out_dir / "SUMMARY.md").is_file())

            # Clean resume with zero retraining
            rc2 = stp_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--arm-seeds", arms,
                    "--epochs", "6",
                    "--batch-size", "64",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)

    def test_unified_hest_pilot_end_to_end_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "unified_hest_pilot"
            rc = hest_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "3",
                    "--steps-per-epoch", "6",
                    "--oof-folds", "2",
                    "--oof-epochs", "2",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--seeds", "0",
                    "--ablations", "masked_jepa,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res = json.loads((out_dir / "results_unified_hest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(res["summary"]["modes"].keys()), {"masked_jepa", "supervised_only"})
            self.assertTrue((out_dir / "SUMMARY.md").is_file())

            rc2 = hest_main(
                [
                    "--mode", "pilot",
                    "--out", str(out_dir),
                    "--epochs", "3",
                    "--steps-per-epoch", "6",
                    "--oof-folds", "2",
                    "--oof-epochs", "2",
                    "--d-model", "32",
                    "--n-ensemble", "4",
                    "--seeds", "0",
                    "--ablations", "masked_jepa,supervised_only",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)

    def test_unified_launchers_spot_only_and_under_metadata_limit(self) -> None:
        for bm in ("stp", "hest"):
            script = build_startup_script(benchmark=bm, out_root=f"gs://test/{bm}")
            self.assertLess(len(script), 256 * 1024)
            self.assertIn(f"run_unified_{bm}", script)
            self.assertIn("shutdown -h now", script)
        cmd = build_gcloud_command(gpu="a100", zone="us-central1-f", vm_name="morphot-unified-stp")
        self.assertEqual(PROJECT, "hande-519404")
        self.assertIn("--project=hande-519404", cmd)
        self.assertIn("--provisioning-model=SPOT", cmd)
        self.assertIn("--boot-disk-auto-delete", cmd)
        self.assertIn("--instance-termination-action=DELETE", cmd)


if __name__ == "__main__":
    unittest.main()
