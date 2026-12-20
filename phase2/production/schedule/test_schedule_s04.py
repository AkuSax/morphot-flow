"""Comprehensive Phase 2 s04 regression tests for evaluation completeness and integrity."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from typing import Any

import numpy as np

from phase2.production.schedule import (
    CompletedRunArtifact,
    ConcurrencyLockError,
    EXECUTION_MODES,
    EvaluationIntegrityError,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    build_declared_manifest,
    can_unlock_final_evaluation,
    file_sha256,
    is_partial_or_shortened,
)
from phase2.production.types import (
    ExperimentConfig,
    SEALED_EVALUATION_CLASSIFICATION,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
    sha256_hex,
)


def _write_json_artifact(directory: Path, name: str, content: dict[str, Any]) -> tuple[str, str]:
    path = directory / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(content, sort_keys=True) + "\n", encoding="utf-8")
    return str(path), file_sha256(path)


def _fake_split_manifest(n_folds: int) -> SimpleNamespace:
    return SimpleNamespace(folds=tuple(SimpleNamespace(fold_index=i) for i in range(n_folds)))


class TestScheduleS04(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.state_dir = self.root / "state"
        self.artifacts_dir = self.root / "artifacts"
        self.cohort, _ = build_base_synthetic_fixture(
            SyntheticFixtureSpec(seed=20261220, n_ipf_donors=7, n_ctrl_donors=6, n_genes_small=24)
        )
        strata = self.cohort.donor_strata()
        self.ipf_donors = sorted(d for d, g in strata.items() if g == "IPF")
        self.ctrl_donors = sorted(d for d, g in strata.items() if g == "Control")
        self.sealed_pair = (self.ipf_donors[0], self.ctrl_donors[0])
        self.dev_ipf = [d for d in self.ipf_donors if d != self.sealed_pair[0]]
        self.dev_ctrl = [d for d in self.ctrl_donors if d != self.sealed_pair[1]]
        self.dev_donors = tuple(sorted(self.dev_ipf + self.dev_ctrl))
        self.all_donors = tuple(sorted(self.ipf_donors + self.ctrl_donors))

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _cfg(
        self,
        *,
        split_scheme: str = "option_a",
        budgets: tuple[int, ...] = (4, 8),
        draws_per_fold: int = 5,
        methods: tuple[str, ...] = ("paired_pca", "atlas_pca"),
        model_seed: int = 17,
    ) -> ExperimentConfig:
        return ExperimentConfig(
            split_scheme=split_scheme,
            budgets=budgets,
            draws_per_fold=draws_per_fold,
            methods=methods,
            model_seed=model_seed,
            sealed_donors=self.sealed_pair if split_scheme == "option_a" else None,
            gene_panel_sha256="syn-panel-sha256",
        )

    def _init_option_a(self, state_dir: Path | None = None) -> PersistentEvaluationController:
        sd = state_dir if state_dir is not None else self.state_dir
        ctrl = PersistentEvaluationController(
            sd,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        return ctrl

    def _init_option_b(self, state_dir: Path | None = None) -> PersistentEvaluationController:
        sd = state_dir if state_dir is not None else self.state_dir
        return PersistentEvaluationController(
            sd,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_b",
        )

    def _make_artifact(
        self,
        *,
        manifest: EvaluationManifest,
        config: ExperimentConfig,
        fold_id: str,
        budget: int,
        draw_index: int,
        method: str,
        seed: int,
        idx: int = 0,
        execution_status: str = "completed",
        prediction_sha256: str | None = "default",
        method_requirement: str | None = None,
        override_config_digest: str | None = None,
        payload_extra: dict[str, Any] | None = None,
    ) -> CompletedRunArtifact:
        key = manifest.make_run_key(fold_id, budget, draw_index, method, seed)
        donors = list(manifest.expected_dev_donors)
        eval_d = (donors[idx % len(donors)],)
        train_d = tuple(d for d in donors if d not in eval_d)
        if not train_d:
            train_d = (donors[0],)
            eval_d = (donors[-1],)
        cfg_dig = override_config_digest if override_config_digest is not None else config.digest()
        pred_sha = (
            sha256_hex(f"pred:{key}:{cfg_dig}")
            if prediction_sha256 == "default" and execution_status == "completed"
            else (None if prediction_sha256 == "default" else prediction_sha256)
        )
        req = (
            method_requirement
            if method_requirement is not None
            else manifest.method_requirement_for(method)
        )
        payload: dict[str, Any] = {
            "run_key": key,
            "config_digest": cfg_dig,
            "status": execution_status,
            "prediction_sha256": pred_sha,
        }
        if payload_extra:
            payload.update(payload_extra)
        safe = key.replace("|", "__")
        path, sha = _write_json_artifact(self.artifacts_dir, f"{safe}.json", payload)
        return CompletedRunArtifact(
            run_key=key,
            fold_id=fold_id,
            budget=budget,
            draw_index=draw_index,
            method=method,
            seed=seed,
            train_donors=train_d,
            eval_donors=eval_d,
            artifact_path=path,
            artifact_sha256=sha,
            config_digest=cfg_dig,
            execution_status=execution_status,
            prediction_sha256=pred_sha,
            method_requirement=req,
        )

    def _register_filtered(
        self,
        ctrl: PersistentEvaluationController,
        manifest: EvaluationManifest,
        config: ExperimentConfig,
        *,
        fold_ids: tuple[str, ...] | None = None,
        draw_indices: tuple[int, ...] | None = None,
        budgets: tuple[int, ...] | None = None,
        methods: tuple[str, ...] | None = None,
        seeds: tuple[int, ...] | None = None,
        allow_resume_idempotent: bool = False,
        optional_unavailable_methods: set[str] | None = None,
        prediction_sha256_override: str | None = "default",
    ) -> list[CompletedRunArtifact]:
        f_set = set(fold_ids) if fold_ids is not None else set(manifest.fold_ids)
        d_set = set(draw_indices) if draw_indices is not None else set(manifest.draw_indices)
        b_set = set(budgets) if budgets is not None else set(manifest.budgets)
        m_set = set(methods) if methods is not None else set(manifest.methods)
        s_set = set(seeds) if seeds is not None else set(manifest.seeds)
        opt_unavail = optional_unavailable_methods or set()

        arts: list[CompletedRunArtifact] = []
        idx = 0
        for fi, fold_id in enumerate(manifest.fold_ids):
            for budget in manifest.budgets:
                for draw_idx in manifest.draw_indices:
                    for method in manifest.methods:
                        for seed in manifest.seeds:
                            if (
                                fold_id not in f_set
                                or draw_idx not in d_set
                                or budget not in b_set
                                or method not in m_set
                                or seed not in s_set
                            ):
                                continue
                            is_unavail = method in opt_unavail
                            art = self._make_artifact(
                                manifest=manifest,
                                config=config,
                                fold_id=fold_id,
                                budget=budget,
                                draw_index=draw_idx,
                                method=method,
                                seed=seed,
                                idx=fi + idx,
                                execution_status=(
                                    "unresolved_dependency_missing_image_only_estimator"
                                    if is_unavail
                                    else "completed"
                                ),
                                prediction_sha256=None if is_unavail else prediction_sha256_override,
                            )
                            ctrl.register_completed_run(
                                art, allow_resume_idempotent=allow_resume_idempotent
                            )
                            arts.append(art)
                            idx += 1
        return arts

    def test_execution_modes_and_helper_guards(self) -> None:
        self.assertEqual(EXECUTION_MODES, ("final", "qualification", "smoke", "shortened"))
        self.assertFalse(is_partial_or_shortened(max_folds=6, max_draws=5, declared_folds=6, declared_draws=5, execution_mode="final"))
        self.assertTrue(is_partial_or_shortened(max_folds=6, max_draws=1, declared_folds=6, declared_draws=5, execution_mode="final"))
        self.assertTrue(is_partial_or_shortened(max_folds=5, max_draws=5, declared_folds=6, declared_draws=5, execution_mode="final"))
        self.assertTrue(is_partial_or_shortened(execution_mode="smoke"))
        self.assertTrue(is_partial_or_shortened(execution_mode="shortened"))
        self.assertFalse(is_partial_or_shortened(execution_mode="qualification"))
        self.assertTrue(can_unlock_final_evaluation(declared_folds=6, declared_draws=5, execution_mode="final"))
        self.assertFalse(can_unlock_final_evaluation(max_draws=1, declared_folds=6, declared_draws=5, execution_mode="final"))
        self.assertFalse(can_unlock_final_evaluation(execution_mode="shortened"))
        self.assertFalse(can_unlock_final_evaluation(manifest_complete=False))
        self.assertFalse(can_unlock_final_evaluation(config_digest_matches=False))

    def test_max_draws_1_to_4_blocked_from_freeze_and_stage4(self) -> None:
        cfg = self._cfg(draws_per_fold=5, budgets=(4, 8), methods=("paired_pca", "atlas_pca"))
        split_m = _fake_split_manifest(6)
        full_manifest = build_declared_manifest(cfg, split_m, self.dev_donors)
        self.assertEqual(len(full_manifest.expected_run_keys()), 120)

        for max_draws in (1, 2, 3, 4):
            with self.subTest(max_draws=max_draws):
                sd = self.root / f"state_md_{max_draws}"
                ctrl = self._init_option_a(sd)
                ctrl.register_manifest(full_manifest, config=cfg, execution_mode="final")
                self._register_filtered(
                    ctrl,
                    full_manifest,
                    cfg,
                    draw_indices=tuple(range(max_draws)),
                )
                self.assertEqual(len(ctrl.get_completed_run_keys()), 6 * max_draws * 2 * 2)
                self.assertEqual(len(ctrl.get_remaining_run_keys()), 120 - 6 * max_draws * 2 * 2)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.freeze_configuration(cfg)
                loader = GuardedCohortLoader(self.cohort, ctrl)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.execute_sealed_final_check(loader, lambda c, y: {"ok": True}, config=cfg)

                # Also verify a shortened manifest with fewer draws cannot be registered as "final"
                sd2 = self.root / f"state_md_reg_{max_draws}"
                ctrl2 = self._init_option_a(sd2)
                short_m = EvaluationManifest(
                    split_scheme="option_a",
                    fold_ids=full_manifest.fold_ids,
                    budgets=cfg.budgets,
                    draw_indices=tuple(range(max_draws)),
                    methods=cfg.methods,
                    seeds=(cfg.model_seed,),
                    expected_dev_donors=self.dev_donors,
                )
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl2.register_manifest(short_m, config=cfg, execution_mode="final")

    def test_max_folds_below_declared_blocked(self) -> None:
        cfg = self._cfg(draws_per_fold=2, budgets=(4,), methods=("paired_pca",))
        full_manifest = build_declared_manifest(cfg, _fake_split_manifest(6), self.dev_donors)
        ctrl = self._init_option_a()
        ctrl.register_manifest(full_manifest, config=cfg, execution_mode="final")
        self._register_filtered(ctrl, full_manifest, cfg, fold_ids=full_manifest.fold_ids[:5])
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.freeze_configuration(cfg)

        # Registering a 5-fold manifest with declared_fold_count=6 as final is rejected
        ctrl2 = self._init_option_a(self.root / "state_fold_short")
        short_fold_m = EvaluationManifest(
            split_scheme="option_a",
            fold_ids=full_manifest.fold_ids[:5],
            budgets=cfg.budgets,
            draw_indices=full_manifest.draw_indices,
            methods=cfg.methods,
            seeds=(cfg.model_seed,),
            expected_dev_donors=self.dev_donors,
            declared_fold_count=6,
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl2.register_manifest(short_fold_m, config=cfg, execution_mode="final")

    def test_missing_models_budgets_seeds_and_individual_folds(self) -> None:
        cfg = self._cfg(draws_per_fold=2, budgets=(4, 8), methods=("paired_pca", "atlas_pca"))
        split_m = _fake_split_manifest(3)
        full_m = build_declared_manifest(cfg, split_m, self.dev_donors, seeds=(17, 23))

        cases = [
            ("missing_model", {"methods": ("paired_pca",)}),
            ("missing_budget", {"budgets": (4,)}),
            ("missing_seed", {"seeds": (17,)}),
            ("missing_fold", {"fold_ids": full_m.fold_ids[:2]}),
        ]
        for label, filter_kwargs in cases:
            with self.subTest(case=label):
                ctrl = self._init_option_a(self.root / f"state_{label}")
                ctrl.register_manifest(full_m, config=cfg, execution_mode="final")
                self._register_filtered(ctrl, full_m, cfg, **filter_kwargs)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.freeze_configuration(cfg)

    def test_duplicate_runs_conflicting_vs_idempotent_resume(self) -> None:
        cfg = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",))
        manifest = build_declared_manifest(cfg, _fake_split_manifest(2), self.dev_donors)
        ctrl = self._init_option_a()
        ctrl.register_manifest(manifest, config=cfg)

        art = self._make_artifact(
            manifest=manifest,
            config=cfg,
            fold_id=manifest.fold_ids[0],
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
        )
        first = ctrl.register_completed_run(art)
        self.assertFalse(first["idempotent_resume"])

        # Strict duplicate rejected
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(art)

        # Idempotent resume succeeds when identical
        resumed = ctrl.register_completed_run(art, allow_resume_idempotent=True)
        self.assertTrue(resumed["idempotent_resume"])
        self.assertEqual(resumed["completed_count"], 1)

        # Conflicting duplicate with different prediction_sha256 rejected even with allow_resume_idempotent=True
        conflicting = self._make_artifact(
            manifest=manifest,
            config=cfg,
            fold_id=manifest.fold_ids[0],
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            prediction_sha256=sha256_hex("different-prediction"),
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(conflicting, allow_resume_idempotent=True)

    def test_corrupted_artifacts_required_unavailable_and_optional_unavailable(self) -> None:
        cfg = self._cfg(
            draws_per_fold=1,
            budgets=(4,),
            methods=("paired_pca", "image_cell_composition"),
        )
        manifest = build_declared_manifest(
            cfg,
            _fake_split_manifest(2),
            self.dev_donors,
            optional_methods=("image_cell_composition",),
        )

        # 1. Optional unavailable method allowed, required completed -> freeze succeeds
        ctrl_ok = self._init_option_a(self.root / "state_opt_ok")
        ctrl_ok.register_manifest(manifest, config=cfg)
        self._register_filtered(
            ctrl_ok,
            manifest,
            cfg,
            optional_unavailable_methods={"image_cell_composition"},
        )
        comp = ctrl_ok.validate_manifest_completeness(expected_config=cfg, require_prediction_sha256=True)
        self.assertEqual(comp["run_count"], 4)
        self.assertEqual(comp["completed_prediction_count"], 2)
        self.assertEqual(len(comp["optional_unavailable_keys"]), 2)
        ctrl_ok.freeze_configuration(cfg, require_prediction_sha256=True)

        # 2. Required method unavailable -> blocked
        ctrl_req = self._init_option_a(self.root / "state_req_unavail")
        ctrl_req.register_manifest(manifest, config=cfg)
        bad_art = self._make_artifact(
            manifest=manifest,
            config=cfg,
            fold_id=manifest.fold_ids[0],
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            execution_status="unavailable",
            prediction_sha256=None,
        )
        ctrl_req.register_completed_run(bad_art)
        self._register_filtered(
            ctrl_req,
            manifest,
            cfg,
            fold_ids=(manifest.fold_ids[1],),
            methods=("paired_pca",),
        )
        self._register_filtered(
            ctrl_req,
            manifest,
            cfg,
            methods=("image_cell_composition",),
            optional_unavailable_methods={"image_cell_composition"},
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl_req.freeze_configuration(cfg)

        # 3. Attempting to downgrade required method to optional rejected
        ctrl_down = self._init_option_a(self.root / "state_req_downgrade")
        ctrl_down.register_manifest(manifest, config=cfg)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl_down.register_completed_run(
                self._make_artifact(
                    manifest=manifest,
                    config=cfg,
                    fold_id=manifest.fold_ids[0],
                    budget=4,
                    draw_index=0,
                    method="paired_pca",
                    seed=17,
                    method_requirement="optional",
                )
            )

        # 4. Corrupted JSON artifact rejected even if hash matches
        ctrl_corrupt = self._init_option_a(self.root / "state_corrupt_json")
        ctrl_corrupt.register_manifest(manifest, config=cfg)
        corrupt_path = self.artifacts_dir / "corrupt.json"
        corrupt_path.write_text("{not valid json", encoding="utf-8")
        corrupt_art = CompletedRunArtifact(
            run_key=manifest.make_run_key(manifest.fold_ids[0], 4, 0, "paired_pca", 17),
            fold_id=manifest.fold_ids[0],
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            train_donors=self.dev_donors[:-1],
            eval_donors=(self.dev_donors[-1],),
            artifact_path=str(corrupt_path),
            artifact_sha256=file_sha256(corrupt_path),
            config_digest=cfg.digest(),
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl_corrupt.register_completed_run(corrupt_art)

        # 5. Missing required prediction_sha256 rejected when strict flag enabled
        ctrl_nops = self._init_option_a(self.root / "state_no_pred_sha")
        ctrl_nops.register_manifest(manifest, config=cfg)
        self._register_filtered(
            ctrl_nops,
            manifest,
            cfg,
            optional_unavailable_methods={"image_cell_composition"},
            prediction_sha256_override=None,
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl_nops.freeze_configuration(cfg, require_prediction_sha256=True)

        # 6. Malformed prediction_sha256 rejected at construction
        with self.assertRaises(EvaluationIntegrityError):
            CompletedRunArtifact(
                run_key=manifest.make_run_key(manifest.fold_ids[0], 4, 0, "paired_pca", 17),
                fold_id=manifest.fold_ids[0],
                budget=4,
                draw_index=0,
                method="paired_pca",
                seed=17,
                train_donors=self.dev_donors[:-1],
                eval_donors=(self.dev_donors[-1],),
                artifact_path=str(corrupt_path),
                artifact_sha256=file_sha256(corrupt_path),
                config_digest=cfg.digest(),
                prediction_sha256="not-a-64-hex-hash",
            )

    def test_stale_config_digest_rejected(self) -> None:
        cfg_v1 = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",), model_seed=17)
        cfg_v2 = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",), model_seed=17)
        cfg_stale = ExperimentConfig(
            split_scheme="option_a",
            budgets=(4,),
            draws_per_fold=1,
            methods=("paired_pca",),
            model_seed=17,
            pca_rank=8,
            sealed_donors=self.sealed_pair,
            gene_panel_sha256="syn-panel-sha256",
        )
        self.assertEqual(cfg_v1.digest(), cfg_v2.digest())
        self.assertNotEqual(cfg_v1.digest(), cfg_stale.digest())

        manifest = build_declared_manifest(cfg_v1, _fake_split_manifest(2), self.dev_donors)
        ctrl = self._init_option_a()
        ctrl.register_manifest(manifest, config=cfg_v1)

        stale_art = self._make_artifact(
            manifest=manifest,
            config=cfg_v1,
            fold_id=manifest.fold_ids[0],
            budget=4,
            draw_index=0,
            method="paired_pca",
            seed=17,
            override_config_digest=cfg_stale.digest(),
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(stale_art)

        self._register_filtered(ctrl, manifest, cfg_v1)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.freeze_configuration(cfg_stale)

        ctrl.freeze_configuration(cfg_v1)
        loader = GuardedCohortLoader(self.cohort, ctrl)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, lambda c, y: {"ok": True}, config=cfg_stale)

    def test_resume_from_partial_to_completion_and_single_stage4(self) -> None:
        cfg = self._cfg(draws_per_fold=2, budgets=(4,), methods=("paired_pca",))
        manifest = build_declared_manifest(cfg, _fake_split_manifest(3), self.dev_donors)

        ctrl1 = self._init_option_a()
        ctrl1.register_manifest(manifest, config=cfg)
        full_ids = manifest.fold_ids[:1]
        first_arts = self._register_filtered(ctrl1, manifest, cfg, fold_ids=full_ids)
        self.assertEqual(len(first_arts), 2)
        self.assertEqual(len(ctrl1.get_remaining_run_keys()), 4)

        # Resume on a fresh controller instance
        ctrl2 = PersistentEvaluationController(self.state_dir)
        self.assertEqual(ctrl2.get_completed_run_keys(), {a.run_key for a in first_arts})
        # Replay first artifact idempotently
        replay = ctrl2.register_completed_run(first_arts[0], allow_resume_idempotent=True)
        self.assertTrue(replay["idempotent_resume"])

        # Complete remaining folds
        self._register_filtered(ctrl2, manifest, cfg, fold_ids=manifest.fold_ids[1:])
        self.assertEqual(ctrl2.get_remaining_run_keys(), ())

        # Cannot replace/reduce manifest after initialization even on reload
        reduced_m = EvaluationManifest(
            split_scheme="option_a",
            fold_ids=full_ids,
            budgets=(4,),
            draw_indices=(0,),
            methods=("paired_pca",),
            seeds=(17,),
            expected_dev_donors=self.dev_donors,
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl2.register_manifest(reduced_m, config=cfg)

        ctrl2.freeze_configuration(cfg)
        ctrl3 = PersistentEvaluationController(self.state_dir)
        loader = GuardedCohortLoader(self.cohort, ctrl3)
        res = ctrl3.execute_sealed_final_check(
            loader,
            lambda c, y: {"mean_y": float(np.mean(y))},
            config=cfg,
        )
        self.assertEqual(res["classification"], SEALED_EVALUATION_CLASSIFICATION)
        self.assertFalse(res["ci_available"])
        self.assertFalse(res["statistical_confirmation"])
        self.assertTrue(res["sealed_consumed"])

        # Second attempt permanently blocked
        with self.assertRaises(EvaluationIntegrityError):
            ctrl3.execute_sealed_final_check(loader, lambda c, y: {"mean_y": 0.0}, config=cfg)

    def test_interrupted_execution_before_and_after_outcome_access(self) -> None:
        cfg = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",))
        manifest = build_declared_manifest(cfg, _fake_split_manifest(2), self.dev_donors)
        ctrl = self._init_option_a()
        ctrl.register_manifest(manifest, config=cfg)
        self._register_filtered(ctrl, manifest, cfg)
        ctrl.freeze_configuration(cfg)
        loader = GuardedCohortLoader(self.cohort, ctrl)

        # Interruption BEFORE outcome access (bad config) does NOT consume sealed holdout
        bad_cfg = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",), model_seed=999)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, lambda c, y: {"ok": True}, config=bad_cfg)
        self.assertFalse(ctrl.sealed_consumed)
        self.assertEqual(ctrl.stage_4_status, "not_started")

        # Interruption AFTER outcome access permanently consumes sealed holdout
        def _crash_after_access(masked_cohort, sealed_y: np.ndarray) -> dict[str, Any]:
            self.assertGreater(sealed_y.shape[0], 0)
            raise RuntimeError("crash after sealed outcome access")

        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, _crash_after_access, config=cfg)
        reloaded = PersistentEvaluationController(self.state_dir)
        self.assertTrue(reloaded.sealed_consumed)
        self.assertEqual(reloaded.stage_4_status, "failed_consumed")
        with self.assertRaises(EvaluationIntegrityError):
            reloaded.execute_sealed_final_check(
                GuardedCohortLoader(self.cohort, reloaded),
                lambda c, y: {"ok": True},
                config=cfg,
            )

    def test_concurrent_final_evaluation_attempts_blocked(self) -> None:
        cfg = self._cfg(draws_per_fold=1, budgets=(4,), methods=("paired_pca",))
        manifest = build_declared_manifest(cfg, _fake_split_manifest(2), self.dev_donors)
        ctrl1 = self._init_option_a()
        ctrl1.register_manifest(manifest, config=cfg)
        self._register_filtered(ctrl1, manifest, cfg)
        ctrl1.freeze_configuration(cfg)

        ctrl2 = PersistentEvaluationController(self.state_dir)
        loader2 = GuardedCohortLoader(self.cohort, ctrl2)
        with ctrl1.lock():
            with self.assertRaises(ConcurrencyLockError):
                ctrl2.execute_sealed_final_check(loader2, lambda c, y: {"ok": True}, config=cfg)

    def test_smoke_and_shortened_modes_debug_cleanly_without_unlocking_final(self) -> None:
        cfg = self._cfg(draws_per_fold=5, budgets=(4, 8), methods=("paired_pca", "atlas_pca"))
        full_split = _fake_split_manifest(6)
        full_m = build_declared_manifest(cfg, full_split, self.dev_donors)

        for mode in ("smoke", "shortened"):
            with self.subTest(execution_mode=mode):
                sd = self.root / f"state_{mode}"
                ctrl = self._init_option_a(sd)
                short_m = EvaluationManifest(
                    split_scheme="option_a",
                    fold_ids=full_m.fold_ids[:1],
                    budgets=cfg.budgets,
                    draw_indices=(0,),
                    methods=cfg.methods,
                    seeds=(cfg.model_seed,),
                    expected_dev_donors=self.dev_donors[:4],
                    declared_config_digest=cfg.digest(),
                    declared_draws_per_fold=cfg.draws_per_fold,
                    declared_fold_count=len(full_m.fold_ids),
                    execution_mode=mode,
                )
                ctrl.register_manifest(short_m, config=cfg, execution_mode=mode)
                self._register_filtered(ctrl, short_m, cfg)
                self.assertEqual(ctrl.execution_mode, mode)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.freeze_configuration(cfg)
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl.execute_sealed_final_check(
                        GuardedCohortLoader(self.cohort, ctrl),
                        lambda c, y: {"ok": True},
                        config=cfg,
                    )
                # Cannot promote shortened manifest to final on a fresh controller
                ctrl_promote = self._init_option_a(self.root / f"state_promote_{mode}")
                with self.assertRaises(EvaluationIntegrityError):
                    ctrl_promote.register_manifest(short_m, config=cfg, execution_mode="final")

    def test_option_b_full_and_shortened_behavior(self) -> None:
        cfg = self._cfg(split_scheme="option_b", draws_per_fold=2, budgets=(4,), methods=("paired_pca",))
        full_m = build_declared_manifest(cfg, _fake_split_manifest(2), self.all_donors)

        ctrl = self._init_option_b()
        ctrl.register_manifest(full_m, config=cfg)
        self._register_filtered(ctrl, full_m, cfg)
        ctrl.freeze_configuration(cfg)
        rec = ctrl.record_option_b_execution(config=cfg, description="s04 option_b full")
        self.assertEqual(rec["role"], "option_b_primary")
        self.assertEqual(rec["n_donors"], 13)

        # Stage 4 remains strictly prohibited in option_b
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(
                GuardedCohortLoader(self.cohort, ctrl),
                lambda c, y: {"ok": True},
                config=cfg,
            )


if __name__ == "__main__":
    unittest.main()
