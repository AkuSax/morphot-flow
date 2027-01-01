"""Offline CPU unit tests for JEPA-Zero (Protocol v4.3 metrics, CGL-Linear, ZeroShotSpatialJEPA, runner & launcher)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import torch

from explore.v2.jepa.launch_zero_shot_vm import (
    PROJECT,
    build_gcloud_command,
    build_startup_script,
)
from explore.v2.jepa.run_zero_shot import (
    ZeroShotTrainConfig,
    main as run_zero_shot_main,
    predict_zero_shot_slide,
    train_zero_shot_model,
)
from explore.v2.jepa.sota_competitors import (
    CompetitorTrainConfig,
    DeepSpotModel,
    TriplexModel,
    evaluate_competitor_fold,
)
from explore.v2.jepa.train import make_synthetic_cohort
from explore.v2.jepa.eval_bridge import _he_residual_delta_id, _wrong_gene_shuffle_corr
from explore.v2.jepa.zero_shot_baselines import (
    ZEROSHOT_SCORER_VERSION,
    _he_residual_delta_id_fast,
    _solve_cgl_from_stats,
    _wrong_gene_shuffle_corr_fast,
    evaluate_zero_shot_predictions,
    fit_cgl_linear_cv,
    shrink_probs_within_slide,
)
from explore.v2.jepa.zero_shot_model import (
    CGLMultinomialLoss,
    ZeroShotJEPAConfig,
    ZeroShotSpatialJEPA,
)


class TestZeroShotMetricsAndCGL(unittest.TestCase):
    def test_constant_prediction_scores_exact_zero_on_l_equal_and_l_matched(self) -> None:
        rng = np.random.default_rng(7)
        n_spots, n_genes = 80, 1200
        # Zipfian realistic gene distribution with many rare genes far below 1e-3.
        ranks = np.arange(1, n_genes + 1, dtype=np.float64)
        p_true = (1.0 / (ranks ** 1.15))
        p_true /= p_true.sum()
        p_ref = (1.0 / (ranks ** 1.05))
        p_ref /= p_ref.sum()
        totals = rng.integers(50, 1500, size=(n_spots, 1)).astype(np.float64)
        counts = rng.poisson(totals * p_true[None, :]).astype(np.float64)

        q_const = np.broadcast_to(p_true[None, :], (n_spots, n_genes)).copy()
        pred_counts = totals * q_const
        m = evaluate_zero_shot_predictions(counts, pred_counts, p_ref, pred_probs=q_const)
        self.assertAlmostEqual(m["L_equal"], 0.0, places=11)
        self.assertAlmostEqual(m["L_matched"], 0.0, places=11)

        # Arbitrary varying q shrunk to tau=0 must also yield exact 0.0 on both matched metrics.
        q_var = rng.dirichlet(np.ones(n_genes) * 0.5, size=n_spots)
        q_shrunk = shrink_probs_within_slide(q_var, tau=0.0)
        m2 = evaluate_zero_shot_predictions(counts, totals * q_shrunk, p_ref, pred_probs=q_shrunk)
        self.assertAlmostEqual(m2["L_equal"], 0.0, places=11)
        self.assertAlmostEqual(m2["L_matched"], 0.0, places=11)

    def test_fast_shuffle_and_he_residual_match_naive_to_1e12(self) -> None:
        rng = np.random.default_rng(123)
        y_true = rng.normal(size=(90, 64))
        y_pred = 0.4 * y_true + rng.normal(scale=0.8, size=(90, 64))
        he_dens = rng.uniform(0.1, 0.9, size=(90,))
        self.assertLess(
            abs(_wrong_gene_shuffle_corr_fast(y_true, y_pred) - _wrong_gene_shuffle_corr(y_true, y_pred)),
            1e-12,
        )
        self.assertLess(
            abs(_he_residual_delta_id_fast(y_true, y_pred, he_dens) - _he_residual_delta_id(y_true, y_pred, he_dens)),
            1e-12,
        )

    def test_cgl_gamma_zero_matches_exact_uncentered_ridge(self) -> None:
        slides = make_synthetic_cohort(
            n_studies=3, slides_per_study=2, grid_side=6, img_dim=16, n_genes=8, seed=11
        )
        alpha = 1e2
        xs, ys = [], []
        tot_n = 0.0
        x_sum = np.zeros(16, dtype=np.float64)
        y_sum = np.zeros(8, dtype=np.float64)
        gb_raw = np.zeros((16, 16), dtype=np.float64)
        cb_raw = np.zeros((16, 8), dtype=np.float64)
        gw = np.zeros((16, 16), dtype=np.float64)
        cw = np.zeros((16, 8), dtype=np.float64)

        for s in slides:
            x = s.x_img.numpy().astype(np.float64)
            c = s.counts.numpy().astype(np.float64)
            y = np.log1p(1e4 * c / np.maximum(c.sum(axis=1, keepdims=True), 1.0))
            xs.append(x)
            ys.append(y)
            ns = float(len(x))
            xb, yb = x.mean(axis=0), y.mean(axis=0)
            xw, yw = x - xb[None, :], y - yb[None, :]
            tot_n += ns
            x_sum += ns * xb
            y_sum += ns * yb
            gb_raw += ns * np.outer(xb, xb)
            cb_raw += ns * np.outer(xb, yb)
            gw += xw.T @ xw
            cw += xw.T @ yw

        w_cgl, b_cgl = _solve_cgl_from_stats(
            tot_n, x_sum, y_sum, gb_raw, cb_raw, gw, cw, alpha=alpha, gamma=0.0
        )

        # Direct closed-form ridge on concatenated data:
        x_all = np.vstack(xs)
        y_all = np.vstack(ys)
        xm, ym = x_all.mean(axis=0), y_all.mean(axis=0)
        xc, yc = x_all - xm[None, :], y_all - ym[None, :]
        w_ref = np.linalg.solve(xc.T @ xc + alpha * np.eye(16), xc.T @ yc)
        b_ref = ym - xm @ w_ref

        self.assertLess(float(np.max(np.abs(w_cgl - w_ref))), 1e-10)
        self.assertLess(float(np.max(np.abs(b_cgl - b_ref))), 1e-10)

        # Also verify fit_cgl_linear_cv runs cleanly with both cp and clr targets.
        fit_cp = fit_cgl_linear_cv(slides, alphas=(1e1, 1e3), gammas=(0.0, 3.0), target_kind="cp")
        fit_clr = fit_cgl_linear_cv(slides, alphas=(1e1, 1e3), gammas=(0.0, 3.0), target_kind="clr")
        self.assertEqual(fit_cp["W"].shape, (16, 8))
        self.assertEqual(fit_clr["W"].shape, (16, 8))
        self.assertTrue(np.isfinite(fit_cp["W"]).all())
        self.assertTrue(np.isfinite(fit_clr["W"]).all())


class TestZeroShotModelAndPipeline(unittest.TestCase):
    def test_model_invariants_zero_mean_delta_p_ref_anchor_and_gradients(self) -> None:
        slides = make_synthetic_cohort(
            n_studies=2, slides_per_study=1, grid_side=6, img_dim=24, n_genes=12, seed=5
        )
        slide = slides[0]
        cfg = ZeroShotJEPAConfig(
            img_dim=24, n_genes=12, d_model=32, d_proj=32,
            img_layers=2, rna_layers=1, pred_layers=1, n_heads=4,
            k_neighbors=8, n_global_tokens=4, head_width=32,
        )
        model = ZeroShotSpatialJEPA(cfg)
        p_ref = np.linspace(1.0, 5.0, 12, dtype=np.float64)
        p_ref /= p_ref.sum()
        model.set_p_ref(torch.as_tensor(p_ref, dtype=torch.float32))

        model.eval()
        out = model(slide.x_img, slide.coords_um, compute_targets=False)
        # Delta logits must be strictly zero-mean across spots on every slide.
        self.assertLess(float(out["delta_logits"].mean(dim=0).abs().max()), 1e-5)
        # Initial slide_gate must be exact 1.0 (zero-initialized last layer -> 2*sigmoid(0) = 1).
        self.assertAlmostEqual(float(out["slide_gate"].item()), 1.0, places=5)

        # tau_override=0 & tau_macro_override=0 must reproduce exact p_ref identically on every spot.
        out_prior = model(
            slide.x_img, slide.coords_um, compute_targets=False,
            tau_override=0.0, tau_macro_override=0.0,
        )
        q_prior = out_prior["pred_probs"].detach().numpy()
        self.assertLess(float(np.max(np.abs(q_prior - p_ref[None, :]))), 1e-5)

        # Verify gradients flow through CGLMultinomialLoss (with v2 equal-gene CP MSE & gate reg).
        model.train()
        loss_fn = CGLMultinomialLoss(w_corr=0.60, w_cp_mse=0.25, w_gate_reg=0.05)
        out_tr = model(slide.x_img, slide.coords_um, compute_targets=False)
        loss, stats = loss_fn(
            out_tr["b_slide"], out_tr["scaled_delta"], out_tr["comp_logits"],
            out_tr["pred_mass"], slide.counts, slide.totals, slide_gate=out_tr["slide_gate"],
        )
        self.assertTrue(torch.isfinite(loss))
        self.assertTrue(all(np.isfinite(v) for v in stats.values()))
        self.assertGreater(stats["loss_cp_mse"], 0.0)
        loss.backward()
        for name in (
            "macro_linear.0.weight",
            "macro_mlp.0.weight",
            "micro_linear.weight",
            "micro_head.0.weight",
            "slide_gate.2.weight",
            "raw_alpha_spatial",
        ):
            param = dict(model.named_parameters())[name]
            self.assertIsNotNone(param.grad, f"Missing grad on {name}")
            self.assertTrue(torch.isfinite(param.grad).all(), f"Non-finite grad on {name}")

    def test_triplex_and_deepspot_forward_and_oof(self) -> None:
        slides = make_synthetic_cohort(
            n_studies=3, slides_per_study=2, grid_side=6, img_dim=24, n_genes=12, seed=19
        )
        tr_s = slides[:4]
        va_s = slides[4:]
        c_sum = np.sum([s.counts.numpy().sum(axis=0) for s in tr_s], axis=0)
        p_ref = (c_sum + 0.5) / (c_sum.sum() + 0.5 * 12)

        for arch in ("triplex", "deepspot"):
            cfg = CompetitorTrainConfig(
                arch=arch, epochs=3, d_model=32, n_heads=4, k_neighbors=8, seed=0, device="cpu", use_amp=False
            )
            res = evaluate_competitor_fold(arch, tr_s, va_s, p_ref, cfg, oof_folds=2, oof_epochs=2)
            self.assertEqual(res["arch"], arch)
            self.assertEqual(len(res["per_slide_raw"]), len(va_s))
            self.assertEqual(len(res["per_slide_oof"]), len(va_s))
            self.assertTrue(np.isfinite(res["summary_oof"]["L_equal"]))
            self.assertTrue(np.isfinite(res["summary_oof"]["G_s"]))

    def test_pilot_end_to_end_resume_and_weight_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "zs_pilot"
            rc = run_zero_shot_main(
                [
                    "--mode", "pilot",
                    "--model-version", "v2",
                    "--out", str(out_dir),
                    "--epochs", "15",
                    "--comp-epochs", "4",
                    "--oof-folds", "2",
                    "--oof-epochs", "8",
                    "--mlp-epochs", "5",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--competitors", "triplex,deepspot",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc, 0)
            res_path = out_dir / "results_zero_shot.json"
            md_path = out_dir / "SUMMARY.md"
            self.assertTrue(res_path.is_file())
            self.assertTrue(md_path.is_file())

            payload = json.loads(res_path.read_text(encoding="utf-8"))
            self.assertEqual(set(payload["summary"].keys()), {"jepa_sadl", "supervised_only"})
            done_files = list((out_dir / "done").glob("*.json"))
            self.assertEqual(len(done_files), 6)
            self.assertEqual(len(list((out_dir / "weights").glob("*.pt"))), 6)
            self.assertEqual(len(list((out_dir / "baselines").glob("fold*.pt"))), 3)
            self.assertEqual(len(list((out_dir / "baselines").glob("tau_*.json"))), 6)
            self.assertEqual(len(list((out_dir / "competitors").glob("*.json"))), 6)

            expected_arms = {
                "public_ridge", "public_ridge_oof",
                "cgl_linear", "cgl_linear_oof", "cgl_linear_clr",
                "cgl_smooth", "cgl_smooth_oof", "p3_mlp",
                "triplex", "triplex_oof", "deepspot", "deepspot_oof",
                "jepa_zero", "jepa_zero_oof", "jepa_zero_oof_2d",
            }
            rec0 = json.loads(done_files[0].read_text(encoding="utf-8"))
            self.assertEqual(rec0["scorer_version"], ZEROSHOT_SCORER_VERSION)
            self.assertEqual(set(rec0["ladder"].keys()), expected_arms)
            # Check JEPA-Zero beats constant baseline (L_equal > 0) on synthetic spatial cohort.
            sm = payload["summary"]["jepa_sadl"]["study_mean"]["jepa_zero"]
            self.assertGreater(sm["L_equal"], 0.0)
            self.assertGreater(sm["comp_delta_id_res"], 0.0)

            # Test float16 weight checkpoint reload & pure 0-shot inference replay.
            w_ckpt = torch.load(out_dir / rec0["weights_file"], map_location="cpu", weights_only=False)
            m_reload = ZeroShotSpatialJEPA(ZeroShotJEPAConfig(**w_ckpt["jcfg"]))
            m_reload.load_state_dict({k: v.float() for k, v in w_ckpt["state_dict"].items()})
            synth = make_synthetic_cohort(
                n_studies=1, slides_per_study=1, grid_side=6, img_dim=32, n_genes=16, seed=99
            )[0]
            pred = predict_zero_shot_slide(
                m_reload, synth, tau_macro=w_ckpt["tau_macro_oof"], tau_spatial=w_ckpt["tau_spatial_oof"]
            )
            self.assertTrue(np.isfinite(pred["pred_probs"]).all())
            self.assertTrue(np.allclose(pred["pred_probs"].sum(axis=1), 1.0, atol=1e-5))

            # Corrupt one checkpoint version -> resume must recompute only that legacy file.
            legacy_path = done_files[0]
            legacy_obj = json.loads(legacy_path.read_text(encoding="utf-8"))
            legacy_obj["scorer_version"] = "legacy_v0"
            legacy_path.write_text(json.dumps(legacy_obj), encoding="utf-8")
            rc2 = run_zero_shot_main(
                [
                    "--mode", "pilot",
                    "--model-version", "v2",
                    "--out", str(out_dir),
                    "--epochs", "4",
                    "--comp-epochs", "4",
                    "--oof-folds", "2",
                    "--oof-epochs", "2",
                    "--mlp-epochs", "3",
                    "--seeds", "0",
                    "--ablations", "jepa_sadl,supervised_only",
                    "--competitors", "triplex,deepspot",
                    "--device", "cpu",
                ]
            )
            self.assertEqual(rc2, 0)
            repaired = json.loads(legacy_path.read_text(encoding="utf-8"))
            self.assertEqual(repaired["scorer_version"], ZEROSHOT_SCORER_VERSION)

    def test_launcher_uses_hande_project_spot_l4_and_under_metadata_limit(self) -> None:
        script = build_startup_script(
            epochs=25,
            d_model=256,
            model_version="v2",
            competitors="triplex,deepspot",
            seed_baselines_from="gs://agrosbio-morphot-data/experiments/jepa_zero_v1/out/baselines",
        )
        self.assertLess(len(script), 256 * 1024)
        self.assertIn("explore.v2.jepa.run_zero_shot", script)
        self.assertIn("--model-version \"v2\"", script)
        self.assertIn("--competitors \"triplex,deepspot\"", script)
        self.assertIn("fold*.pt", script)
        self.assertIn("shutdown -h now", script)

        cmd = build_gcloud_command(gpu="l4", zone="us-central1-a", spot=True, board_question="q20261231-test")
        self.assertIn(f"--project={PROJECT}", cmd)
        self.assertEqual(PROJECT, "hande-519404")
        self.assertIn("--machine-type=g2-standard-8", cmd)
        self.assertIn("--provisioning-model=SPOT", cmd)
        self.assertIn("--boot-disk-type=pd-balanced", cmd)
        self.assertIn("--boot-disk-auto-delete", cmd)
        self.assertIn("--instance-termination-action=DELETE", cmd)
        self.assertIn("--labels=board-person=bnovey,board-question=q20261231-test", cmd)


if __name__ == "__main__":
    unittest.main()
