"""Phase 0 CPU unit tests for Multimodal Spatial JEPA (SIGReg + SADL)."""

from __future__ import annotations

import unittest

import numpy as np
import torch
from torch import nn

from explore.v2.jepa.eval_bridge import (
    evaluate_predictions,
    evaluate_slidecal_ladder,
    naive_spatial_smoothing,
)
from explore.v2.jepa.losses import (
    CompositionMassLoss,
    SADLLoss,
    SIGRegLoss,
    collapse_telemetry,
    normalize_composition_rna,
)
from explore.v2.jepa.masking import (
    build_knn_graph,
    sample_rna_mask,
    select_physical_windows,
    split_slide_halves,
)
from explore.v2.jepa.model import DifferentiableSlideCal, JEPAConfig, MultimodalSpatialJEPA
from explore.v2.jepa.train import TrainConfig, make_synthetic_cohort, train_model


class TestSIGRegAndSADL(unittest.TestCase):
    def test_sigreg_distinguishes_gaussian_from_collapsed(self) -> None:
        torch.manual_seed(0)
        sigreg = SIGRegLoss(num_slices=256, num_points=17)

        z_gauss = torch.randn(512, 32, requires_grad=True)
        z_collapsed = torch.ones(512, 32) * 3.0 + 1e-3 * torch.randn(512, 32)
        z_collapsed.requires_grad_(True)

        g = torch.Generator().manual_seed(123)
        loss_gauss = sigreg(z_gauss, generator=g)
        g2 = torch.Generator().manual_seed(123)
        loss_coll = sigreg(z_collapsed, generator=g2)

        self.assertGreater(float(loss_coll), 5.0 * float(loss_gauss))
        loss_coll.backward()
        self.assertTrue(torch.isfinite(z_collapsed.grad).all())
        self.assertGreater(float(z_collapsed.grad.norm()), 0.0)

    def test_sadl_catches_quiet_collapse_and_respects_stop_grad(self) -> None:
        torch.manual_seed(1)
        sigreg = SIGRegLoss(num_slices=128, num_points=17)
        sadl = SADLLoss(reg_scale=1.0, cca_ridge=1e-2)

        # Quiet collapse: H is dominated by a shared constant vector + tiny noise,
        # while a BatchNorm projector inflates Z to look perfectly N(0, I).
        shared_mean = torch.ones(1, 32) * 10.0
        noise = torch.randn(128, 32)
        h_collapsed = (shared_mean + 1e-3 * noise).detach().requires_grad_(True)
        z_bn = ((h_collapsed - h_collapsed.mean(0)) / (h_collapsed.std(0) + 1e-6)).detach().requires_grad_(True)

        d_loss = sigreg(z_bn)
        s_loss, stats = sadl(h_collapsed, z_bn, d_loss)

        self.assertLess(stats["sadl_k_exc"], 1e-3)
        self.assertGreater(stats["sadl_q"], 0.5)
        self.assertGreater(float(s_loss), 1.0)

        s_loss.backward()
        self.assertIsNotNone(h_collapsed.grad)
        self.assertGreater(float(h_collapsed.grad.norm()), 0.0)
        # Stop-gradient guarantee: Z must receive zero gradient from SADL.
        self.assertIsNone(z_bn.grad)

    def test_sadl_restores_quietly_collapsed_encoder(self) -> None:
        """Stress test: BatchNorm projector hides collapse from SIGReg; SADL fixes H."""
        torch.manual_seed(7)
        x = torch.randn(128, 16)
        sigreg = SIGRegLoss(num_slices=128, num_points=17)
        sadl = SADLLoss(reg_scale=1.0, cca_ridge=1e-2)

        def make_collapsed_net() -> tuple[nn.Linear, nn.BatchNorm1d]:
            enc = nn.Linear(16, 16)
            with torch.no_grad():
                enc.weight.mul_(1e-3)  # tiny input sensitivity
                enc.bias.fill_(5.0)    # large shared mean component
            proj_bn = nn.BatchNorm1d(16, affine=False)
            return enc, proj_bn

        # 1. SIGReg alone on BN(enc(x)): BN hides the shared mean, so k_exc stays tiny.
        enc_no_sadl, bn1 = make_collapsed_net()
        opt1 = torch.optim.Adam(enc_no_sadl.parameters(), lr=5e-2)
        for _ in range(80):
            h = enc_no_sadl(x)
            z = bn1(h)
            loss = sigreg(z)
            opt1.zero_grad()
            loss.backward()
            opt1.step()
        with torch.no_grad():
            h1 = enc_no_sadl(x)
            k_exc_no_sadl = float((h1 - h1.mean(0)).square().sum() / (h1.square().sum() + 1e-6))

        # 2. SIGReg + SADL: restores real variance in H until supply k meets demand q.
        enc_sadl, bn2 = make_collapsed_net()
        opt2 = torch.optim.Adam(enc_sadl.parameters(), lr=5e-2)
        s_init = None
        for step in range(100):
            h = enc_sadl(x)
            z = bn2(h)
            d_loss = sigreg(z)
            s_loss, s_stats = sadl(h, z, d_loss)
            if step == 0:
                s_init = float(s_loss.detach())
            loss = d_loss + 1.0 * s_loss
            opt2.zero_grad()
            loss.backward()
            opt2.step()
        with torch.no_grad():
            h2 = enc_sadl(x)
            k_exc_sadl = float((h2 - h2.mean(0)).square().sum() / (h2.square().sum() + 1e-6))

        self.assertGreater(k_exc_sadl, 0.5)
        self.assertGreater(k_exc_sadl, 5.0 * k_exc_no_sadl)
        self.assertLess(s_stats["sadl_S"], 0.05 * float(s_init))

    def test_sadl_handles_rank_deficient_small_slide_n_lt_d(self) -> None:
        """Regression test for CUDA cuSOLVER eigh failure when N < D (repeated eigenvalues)."""
        torch.manual_seed(0)
        sigreg = SIGRegLoss(num_slices=64, num_points=17)
        sadl = SADLLoss(reg_scale=1.0, cca_ridge=1e-2)

        # N=40 spots < D=256 dims -> 216 repeated zero eigenvalues in cov_hh!
        h = (torch.ones(1, 256) * 5.0 + 1e-2 * torch.randn(40, 256)).detach().requires_grad_(True)
        z = torch.randn(40, 256)
        d_loss = sigreg(z)
        s_loss, stats = sadl(h, z, d_loss)
        self.assertTrue(torch.isfinite(s_loss))
        s_loss.backward()
        self.assertIsNotNone(h.grad)
        self.assertTrue(torch.isfinite(h.grad).all())
        self.assertGreater(float(h.grad.norm()), 0.0)


class TestMaskingAndModel(unittest.TestCase):
    def test_masking_and_guard_band_invariants(self) -> None:
        gx, gy = np.meshgrid(np.arange(12) * 100.0, np.arange(12) * 100.0, indexing="ij")
        coords = np.stack([gx.ravel(), gy.ravel()], axis=1).astype(np.float32)
        coords_t = torch.from_numpy(coords)

        # k-NN graph: slot 0 must always be self.
        graph = build_knn_graph(coords_t, k=16, max_radius_um=350.0)
        self.assertTrue(torch.equal(graph.knn_idx[:, 0], torch.arange(len(coords))))
        self.assertTrue(graph.knn_valid[:, 0].all())

        # Zero-shot mask: 100% masked.
        m0, reg0 = sample_rna_mask(coords_t, regime="zeroshot")
        self.assertEqual(reg0, "zeroshot")
        self.assertTrue(m0.all())

        # Window mask: has anchors, respects max_anchor_frac.
        rng = np.random.default_rng(0)
        mw, regw = sample_rna_mask(
            coords_t,
            regime="windows",
            num_windows=(2, 4),
            window_radius_um=(150.0, 250.0),
            max_anchor_frac=0.25,
            rng=rng,
        )
        self.assertEqual(regw, "windows")
        n_anchors = int((~mw).sum())
        self.assertGreater(n_anchors, 0)
        self.assertLessEqual(n_anchors, int(0.25 * len(coords)) + 1)

        # Guard band: minimum x-distance between acq and test halves >= guard_um.
        acq, test = split_slide_halves(coords, guard_um=200.0, axis=0)
        self.assertGreater(len(acq), 0)
        self.assertGreater(len(test), 0)
        gap = float(coords[test, 0].min() - coords[acq, 0].max())
        self.assertGreaterEqual(gap, 200.0 - 1e-6)

        # V-optimal windows must lie strictly inside acquisition half.
        feats = np.random.default_rng(1).normal(size=(len(coords), 16))
        win_idx = select_physical_windows(
            coords, feats, acq, test, num_windows=4, window_radius_um=200.0, method="v_optimal"
        )
        self.assertGreater(len(win_idx), 0)
        self.assertTrue(set(win_idx.tolist()).issubset(set(acq.tolist())))

    def test_zero_rna_leakage_from_masked_spots_into_anchors(self) -> None:
        torch.manual_seed(0)
        slides = make_synthetic_cohort(
            n_studies=1, slides_per_study=1, grid_side=8, img_dim=32, n_genes=12, seed=0
        )
        s = slides[0]
        cfg = JEPAConfig(
            img_dim=32, n_genes=12, d_model=32, d_proj=32,
            img_layers=2, rna_layers=2, pred_layers=2, n_heads=4, k_neighbors=8,
        )
        model = MultimodalSpatialJEPA(cfg).eval()

        y_clean = normalize_composition_rna(s.counts, s.totals)
        rna_mask, _ = sample_rna_mask(
            s.coords_um, regime="windows", num_windows=(2, 2),
            window_radius_um=(150.0, 200.0), rng=np.random.default_rng(0),
        )
        # Corrupt all masked spots' RNA with huge garbage values; anchors stay untouched.
        y_corrupted = y_clean.clone()
        y_corrupted[rna_mask] = 1e6

        with torch.no_grad():
            out_a = model(s.x_img, s.coords_um, y_comp=y_clean, rna_mask=rna_mask, compute_targets=False)
            out_b = model(s.x_img, s.coords_um, y_comp=y_corrupted, rna_mask=rna_mask, compute_targets=False)

        self.assertTrue(torch.allclose(out_a["z_hat_rna"], out_b["z_hat_rna"], atol=1e-6))
        self.assertTrue(torch.allclose(out_a["pred_counts"], out_b["pred_counts"], atol=1e-6))

        # 0-window mode works cleanly with y_comp=None.
        with torch.no_grad():
            out_0 = model(s.x_img, s.coords_um, y_comp=None, rna_mask=None, compute_targets=False)
        self.assertEqual(tuple(out_0["pred_counts"].shape), tuple(s.counts.shape))
        self.assertTrue(torch.isfinite(out_0["pred_counts"]).all())

    def test_differentiable_slidecal_eb_loocv_and_grads(self) -> None:
        torch.manual_seed(0)
        cal = DifferentiableSlideCal(init_lambda=10.0, init_tau=20.0, prog_rank=8)
        for train_mode in (True, False):
            cal.train(train_mode)
            z_img = torch.randn(64, 32, requires_grad=True)
            x_img = torch.randn(64, 48)
            anchor_idx = torch.arange(20)
            logits_0_a = torch.randn(20, 16)
            # Sparse counts with many zeros to verify zero-safe Empirical-Bayes residual.
            counts_a = torch.poisson(torch.full((20, 16), 0.3))
            delta = cal(z_img, x_img, anchor_idx, logits_0_a, counts_a=counts_a)
            self.assertEqual(tuple(delta.shape), (64, 16))
            self.assertTrue(torch.isfinite(delta).all())
            # Zero-safe check: delta should never explode to -10+ from zero counts.
            self.assertLess(float(delta.abs().max()), 10.0)
            if train_mode:
                cal.zero_grad()
                delta.square().mean().backward()
                self.assertIsNotNone(z_img.grad)
                self.assertGreater(float(z_img.grad.norm()), 0.0)
                for p in (cal.log_lambda, cal.log_tau, cal.log_tau_slide, cal.raw_img_mix, cal.raw_prog_mix, cal.slope_scale):
                    self.assertIsNotNone(p.grad)
                    self.assertTrue(torch.isfinite(p.grad))

        # Exact post-softmax MLE intercept check: even with STRONG spatially varying
        # logits u_a (where pre-softmax mean shifts fail via Jensen's inequality),
        # _exact_mle_intercept must match the pooled anchor UMI distribution to <1e-3.
        cal.eval()
        u_varied = 2.0 * torch.randn(80, 16)
        rates = torch.full((80, 16), 2.0)
        rates[:, 0] = 20.0
        counts_shifted = torch.poisson(rates)
        b_mle = cal._exact_mle_intercept(u_varied, u_varied, counts_a=counts_shifted, y_comp_a=None)
        q_cal = torch.softmax(u_varied.double() + b_mle, dim=-1)
        w_a = counts_shifted.double().sum(dim=-1, keepdim=True)
        w_a = w_a / w_a.sum()
        pred_mean_p = (w_a * q_cal).sum(dim=0)
        emp_p = counts_shifted.double().sum(0) / counts_shifted.double().sum()
        self.assertLess(float((pred_mean_p - emp_p).abs().max()), 5e-3)


class TestEndToEndPhase0(unittest.TestCase):
    def test_constant_prediction_has_zero_spatial_gain(self) -> None:
        """Regression test (F20261230-4d0159): constant predictions must give delta_G_spatial == 0."""
        g = 1321
        row = np.ones(g, dtype=np.float64)
        row[0] = 1320.0
        rates = np.tile(row, (6, 1))
        counts = rates.copy()
        counts[:, 1] += np.arange(6, dtype=np.float64)  # unequal depths across spots
        p_ref = np.full(g, 1.0 / g, dtype=np.float64)

        res = evaluate_predictions(counts, rates, p_ref)
        q = rates / rates.sum(axis=1, keepdims=True)
        direct_g_s = float((counts * np.log(q / p_ref[None, :])).sum() / counts.sum())

        self.assertAlmostEqual(res["G_s"], direct_g_s, delta=1e-12)
        self.assertAlmostEqual(res["G_const"], direct_g_s, delta=1e-12)
        self.assertAlmostEqual(res["delta_G_spatial"], 0.0, delta=1e-12)

    def test_training_all_modes_and_slidecal_ladder(self) -> None:
        slides = make_synthetic_cohort(
            n_studies=4, slides_per_study=2, grid_side=10, img_dim=32, n_genes=12, seed=42
        )
        train_slides = [s for s in slides if s.study_id in ("study_0", "study_1", "study_2")]
        test_slides = [s for s in slides if s.study_id == "study_3"]

        cfg = JEPAConfig(
            img_dim=32, n_genes=12, d_model=48, d_proj=48,
            img_layers=2, rna_layers=2, pred_layers=2, n_heads=4,
            k_neighbors=12, max_radius_um=400.0, head_width=64, dropout=0.05,
        )

        # Verify all 3 ablation modes train cleanly without NaNs.
        for mode in ("jepa_sadl", "jepa_sigreg_only", "supervised_only"):
            model = MultimodalSpatialJEPA(cfg)
            tcfg = TrainConfig(
                mode=mode, epochs=6, lr=1e-3, sigreg_slices=64, seed=0, device="cpu",
            )
            hist = train_model(model, train_slides, tcfg)
            self.assertEqual(len(hist), 6)
            self.assertTrue(np.isfinite(hist[-1]["loss_total"]))
            if mode == "jepa_sadl":
                # Loss should decrease and representations should stay non-collapsed.
                self.assertLess(hist[-1]["loss_read"], hist[0]["loss_read"])
                self.assertGreater(hist[-1]["H_img_eff_rank"], 4.0)
                self.assertGreater(hist[-1]["Z_img_eff_rank"], 4.0)
                self.assertGreater(hist[-1]["H_rna_eff_rank"], 3.0)
                jepa_model = model

        # Run full SlideCal + Phase 3 metrics ladder on held-out study_3.
        ladder = evaluate_slidecal_ladder(
            model=jepa_model,
            train_slides=train_slides,
            test_slides=test_slides,
            num_windows=4,
            window_radius_um=200.0,
            guard_um=200.0,
            device="cpu",
        )
        expected_arms = {
            "public_ridge", "smooth_ridge",
            "slidecal_4win", "jepa_0win", "jepa_4win", "jepa_4win_own",
            "same_slide_oracle",
        }
        self.assertEqual(set(ladder.keys()), expected_arms)
        for arm, metrics in ladder.items():
            for key in ("G_s", "G_const", "delta_G_spatial", "panel_r", "comp_delta_id_res", "raw_r", "shuf_r"):
                self.assertIn(key, metrics, f"Missing {key} in {arm}")
                self.assertTrue(np.isfinite(metrics[key]), f"Non-finite {key} in {arm}")


if __name__ == "__main__":
    unittest.main()
