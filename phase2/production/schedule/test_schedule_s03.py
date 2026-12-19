"""Comprehensive tests for PersistentEvaluationController and GuardedCohortLoader (schedule-s03)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from typing import Any

import numpy as np

from phase2.production.schedule import (
    CompletedRunArtifact,
    ConcurrencyLockError,
    EvaluationIntegrityError,
    EvaluationManifest,
    GuardedCohortLoader,
    PersistentEvaluationController,
    file_sha256,
)
from phase2.production.types import (
    ExperimentConfig,
    OutcomeAccessGuardProtocol,
    SEALED_EVALUATION_CLASSIFICATION,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


def _load_s02_design_schedule():
    """Import historical s02 design_schedule.py strictly read-only for defect reproduction."""
    root = Path(__file__).resolve().parents[3]
    target = root / "phase2" / "validity" / "design" / "design-s02" / "design_schedule.py"
    spec = importlib.util.spec_from_file_location("s02_design_schedule_ro", target)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _write_artifact(directory: Path, name: str, content: dict[str, Any]) -> tuple[str, str]:
    path = directory / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(content, sort_keys=True) + "\n", encoding="utf-8")
    return str(path), file_sha256(path)


class TestScheduleS03(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.state_dir = self.root / "state"
        self.artifacts_dir = self.root / "artifacts"
        self.cohort, _ = build_base_synthetic_fixture(
            SyntheticFixtureSpec(seed=20261219, n_ipf_donors=7, n_ctrl_donors=6, n_genes_small=24)
        )
        strata = self.cohort.donor_strata()
        self.ipf_donors = sorted(d for d, g in strata.items() if g == "IPF")
        self.ctrl_donors = sorted(d for d, g in strata.items() if g == "Control")
        self.sealed_pair = (self.ipf_donors[0], self.ctrl_donors[0])
        self.dev_ipf = [d for d in self.ipf_donors if d != self.sealed_pair[0]]
        self.dev_ctrl = [d for d in self.ctrl_donors if d != self.sealed_pair[1]]
        self.dev_donors = sorted(self.dev_ipf + self.dev_ctrl)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _option_a_config(self, sealed_donors: tuple[str, str] | None = None) -> ExperimentConfig:
        return ExperimentConfig(
            split_scheme="option_a",
            budgets=(4,),
            draws_per_fold=1,
            methods=("ridge",),
            sealed_donors=self.sealed_pair if sealed_donors is None else sealed_donors,
            gene_panel_sha256="syn-panel-sha256",
        )

    def _option_b_config(self) -> ExperimentConfig:
        return ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=1,
            methods=("ridge",),
            sealed_donors=None,
            gene_panel_sha256="syn-panel-sha256",
        )

    def _make_manifest(
        self,
        *,
        split_scheme: str = "option_a",
        fold_ids: tuple[str, ...] = ("fold_0",),
        budgets: tuple[int, ...] = (4,),
        draw_indices: tuple[int, ...] = (0,),
        methods: tuple[str, ...] = ("ridge",),
        seeds: tuple[int, ...] = (17,),
        expected_dev_donors: tuple[str, ...] | None = None,
    ) -> EvaluationManifest:
        if expected_dev_donors is None:
            donors = tuple(self.dev_donors) if split_scheme == "option_a" else tuple(sorted(self.ipf_donors + self.ctrl_donors))
        else:
            donors = expected_dev_donors
        return EvaluationManifest(
            split_scheme=split_scheme,
            fold_ids=fold_ids,
            budgets=budgets,
            draw_indices=draw_indices,
            methods=methods,
            seeds=seeds,
            expected_dev_donors=donors,
        )

    def _register_all_dev_runs(
        self,
        ctrl: PersistentEvaluationController,
        manifest: EvaluationManifest,
        config: ExperimentConfig,
        *,
        cover_all_donors: bool = True,
    ) -> list[CompletedRunArtifact]:
        keys = manifest.expected_run_keys()
        registered: list[CompletedRunArtifact] = []
        dev_list = list(manifest.expected_dev_donors)
        cfg_digest = config.digest()
        for idx, fold_id in enumerate(manifest.fold_ids):
            for budget in manifest.budgets:
                for draw_idx in manifest.draw_indices:
                    for method in manifest.methods:
                        for seed in manifest.seeds:
                            key = manifest.make_run_key(fold_id, budget, draw_idx, method, seed)
                            if cover_all_donors:
                                eval_d = (dev_list[idx % len(dev_list)],)
                                train_d = tuple(d for d in dev_list if d not in eval_d)
                            else:
                                # Only touch 1 donor pair (leaves rest uncovered)
                                train_d = (dev_list[0],)
                                eval_d = (dev_list[1],)
                            path, sha = _write_artifact(
                                self.artifacts_dir,
                                f"{idx}_{budget}_{draw_idx}_{method}_{seed}.json",
                                {"run_key": key, "status": "ok"},
                            )
                            art = CompletedRunArtifact(
                                run_key=key,
                                fold_id=fold_id,
                                budget=budget,
                                draw_index=draw_idx,
                                method=method,
                                seed=seed,
                                train_donors=train_d,
                                eval_donors=eval_d,
                                artifact_path=path,
                                artifact_sha256=sha,
                                config_digest=cfg_digest,
                            )
                            ctrl.register_completed_run(art)
                            registered.append(art)
        self.assertEqual(len(registered), len(keys))
        return registered

    def test_reproduce_s02_exploit_and_block_in_s03(self) -> None:
        # 1. Reproduce defect in read-only s02 EvaluationSchedule
        s02 = _load_s02_design_schedule()
        sched = s02.EvaluationSchedule(self.ipf_donors, self.ctrl_donors)
        si, sc = sched.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        # Only 1 of 11 dev donors recorded!
        dev_info = sched.record_option_a_development([self.dev_donors[0]], note="incomplete dev")
        self.assertEqual(dev_info["donors_used_total"], 1)
        self.assertEqual(dev_info["dev_pool_size"], 11)
        fake_spec = {k: "placeholder" for k in s02.REQUIRED_FROZEN_FIELDS}
        digest = sched.freeze_specification(fake_spec)
        # Caller supplies arbitrary fake outcomes and s02 accepts with retain_as_confirmatory=True!
        res = sched.evaluate_sealed_pair_once(
            spec_digest=digest,
            outcomes={si: {"fake_pcc": 0.99}, sc: {"fake_pcc": 0.99}},
        )
        self.assertTrue(res["retain_as_confirmatory"])
        self.assertEqual(res["sealed_evaluated_count"], 1)

        # 2. Prove s03 PersistentEvaluationController + GuardedCohortLoader block every step
        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        loader = GuardedCohortLoader(self.cohort, ctrl)
        self.assertIsInstance(loader, OutcomeAccessGuardProtocol)

        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        manifest = self._make_manifest(split_scheme="option_a")
        ctrl.register_manifest(manifest)
        cfg = self._option_a_config()

        # Premature sealed outcome access denied via GuardedCohortLoader
        with self.assertRaises(EvaluationIntegrityError):
            loader.get_outcomes(self.sealed_pair, purpose="development")
        with self.assertRaises(EvaluationIntegrityError):
            loader.get_outcomes(self.sealed_pair, purpose="stage_4_sealed_final_check", execution_token="forged")

        # Incomplete dev coverage (only 2 of 11 donors touched) blocks freeze
        self._register_all_dev_runs(ctrl, manifest, cfg, cover_all_donors=False)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.freeze_configuration(cfg)

        # Direct Stage 4 call before freeze is blocked
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, lambda c, y: {"pcc": 0.99}, config=cfg)

        # Arbitrary caller-supplied dict instead of callable executor is blocked even in a fresh frozen controller
        state_dir_2 = self.root / "state2"
        ctrl2 = PersistentEvaluationController(
            state_dir_2,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        loader2 = GuardedCohortLoader(self.cohort, ctrl2)
        ctrl2.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        ctrl2.register_manifest(manifest)
        self._register_all_dev_runs(ctrl2, manifest, cfg, cover_all_donors=True)
        ctrl2.freeze_configuration(cfg)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl2.execute_sealed_final_check(
                loader2,
                {si: {"fake_pcc": 0.99}, sc: {"fake_pcc": 0.99}},  # type: ignore[arg-type]
                config=cfg,
            )

    def test_option_a_lifecycle_with_restarts_and_post_stage4_invalidation(self) -> None:
        cfg = self._option_a_config()
        manifest = self._make_manifest(split_scheme="option_a", fold_ids=("fold_0", "fold_1"))

        # Stage 0 -> 1
        c0 = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        with self.assertRaises(EvaluationIntegrityError):
            c0.select_and_seal_pair(*self.sealed_pair, user_approved=False)
        c0.select_and_seal_pair(*self.sealed_pair, user_approved=True)

        # Restart before manifest
        c1 = PersistentEvaluationController(self.state_dir)
        self.assertEqual(c1.stage_name, "stage_1_sealed_pair_selected")
        self.assertEqual(c1.sealed_pair, self.sealed_pair)
        c1.register_manifest(manifest)

        # Restart before runs
        c2 = PersistentEvaluationController(self.state_dir)
        self._register_all_dev_runs(c2, manifest, cfg, cover_all_donors=True)

        # Restart before freeze
        c3 = PersistentEvaluationController(self.state_dir)
        self.assertEqual(c3.stage_name, "stage_2_development")
        frozen_digest = c3.freeze_configuration(cfg)
        self.assertEqual(frozen_digest, cfg.digest())

        # Restart before Stage 4
        c4 = PersistentEvaluationController(self.state_dir)
        self.assertEqual(c4.stage_name, "stage_3_spec_frozen")
        loader = GuardedCohortLoader(self.cohort, c4)

        # Stale config digest rejected
        stale_cfg = ExperimentConfig(
            split_scheme="option_a",
            budgets=(4,),
            draws_per_fold=1,
            methods=("ridge",),
            model_seed=999,
            sealed_donors=self.sealed_pair,
            gene_panel_sha256="syn-panel-sha256",
        )
        with self.assertRaises(EvaluationIntegrityError):
            c4.execute_sealed_final_check(loader, lambda c, y: {"mean_pcc": 0.1}, config=stale_cfg)

        # Valid Stage 4 execution
        def _exec(masked_cohort, sealed_y: np.ndarray) -> dict[str, Any]:
            self.assertIsNone(masked_cohort.Y_counts)
            self.assertGreater(sealed_y.shape[0], 0)
            return {"mean_pcc": float(np.mean(sealed_y > 0)), "n_tiles": int(sealed_y.shape[0])}

        res = c4.execute_sealed_final_check(loader, _exec, config=cfg)
        self.assertEqual(res["classification"], SEALED_EVALUATION_CLASSIFICATION)
        self.assertFalse(res["ci_available"])
        self.assertFalse(res["statistical_confirmation"])
        self.assertNotIn("retain_as_confirmatory", res)
        self.assertTrue(res["sealed_consumed"])
        prov_digest = res["execution_provenance"]["provenance_digest"]

        # Restart and confirm duplicate Stage 4 is permanently blocked
        c5 = PersistentEvaluationController(self.state_dir)
        self.assertTrue(c5.sealed_consumed)
        loader5 = GuardedCohortLoader(self.cohort, c5)
        with self.assertRaises(EvaluationIntegrityError):
            c5.execute_sealed_final_check(loader5, _exec, config=cfg)

        # Stage 5 Option B sensitivity does not overwrite Stage 4 result
        sens = c5.record_option_b_sensitivity(description="all-13 cyclic sensitivity")
        self.assertEqual(sens["role"], "sensitivity_only")
        self.assertEqual(c5.stage_4_execution_provenance["provenance_digest"], prov_digest)  # type: ignore[index]

        # Post-Stage-4 selection explicitly invalidates holdout while preserving Stage 4
        sel = c5.record_post_stage4_selection(source="option_b", rationale="tuned on all-13")
        self.assertEqual(sel["status"], "post_sealed_exploratory_invalidates_holdout")
        self.assertTrue(sel["holdout_invalidated"])
        self.assertTrue(c5.holdout_invalidated)
        self.assertEqual(c5.stage_4_execution_provenance["provenance_digest"], prov_digest)  # type: ignore[index]

        # Audit log hash chain verifies intact across all restarts
        entries = c5.verify_audit_log()
        self.assertGreaterEqual(len(entries), 6)

    def test_failed_stage4_remains_consumed_across_restarts(self) -> None:
        cfg = self._option_a_config()
        manifest = self._make_manifest(split_scheme="option_a")
        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        ctrl.register_manifest(manifest)
        self._register_all_dev_runs(ctrl, manifest, cfg)
        ctrl.freeze_configuration(cfg)
        loader = GuardedCohortLoader(self.cohort, ctrl)

        def _boom(masked_cohort, sealed_y: np.ndarray) -> dict[str, Any]:
            raise RuntimeError("simulated mid-Stage-4 crash")

        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, _boom, config=cfg)

        reloaded = PersistentEvaluationController(self.state_dir)
        self.assertTrue(reloaded.sealed_consumed)
        self.assertEqual(reloaded.stage_4_status, "failed_consumed")
        with self.assertRaises(EvaluationIntegrityError):
            reloaded.execute_sealed_final_check(
                GuardedCohortLoader(self.cohort, reloaded),
                lambda c, y: {"ok": True},
                config=cfg,
            )

    def test_manifest_and_artifact_integrity_checks(self) -> None:
        cfg = self._option_a_config()
        manifest = self._make_manifest(split_scheme="option_a", methods=("ridge", "mean"))
        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        ctrl.register_manifest(manifest)

        # Register first run (valid)
        p1, s1 = _write_artifact(self.artifacts_dir, "run1.json", {"ok": 1})
        key1 = manifest.make_run_key("fold_0", 4, 0, "mean", 17)
        art1 = CompletedRunArtifact(
            run_key=key1,
            fold_id="fold_0",
            budget=4,
            draw_index=0,
            method="mean",
            seed=17,
            train_donors=tuple(self.dev_donors[:-1]),
            eval_donors=(self.dev_donors[-1],),
            artifact_path=p1,
            artifact_sha256=s1,
            config_digest=cfg.digest(),
        )
        ctrl.register_completed_run(art1)

        # Duplicate run rejected
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(art1)

        # Incomplete manifest blocks freeze
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.freeze_configuration(cfg)

        # Unknown run key rejected
        unknown_key = manifest.make_run_key("fold_9", 4, 0, "mean", 17)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(
                CompletedRunArtifact(
                    run_key=unknown_key,
                    fold_id="fold_9",
                    budget=4,
                    draw_index=0,
                    method="mean",
                    seed=17,
                    train_donors=tuple(self.dev_donors[:-1]),
                    eval_donors=(self.dev_donors[-1],),
                    artifact_path=p1,
                    artifact_sha256=s1,
                    config_digest=cfg.digest(),
                )
            )

        # Missing artifact rejected
        key2 = manifest.make_run_key("fold_0", 4, 0, "ridge", 17)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.register_completed_run(
                CompletedRunArtifact(
                    run_key=key2,
                    fold_id="fold_0",
                    budget=4,
                    draw_index=0,
                    method="ridge",
                    seed=17,
                    train_donors=tuple(self.dev_donors[:-1]),
                    eval_donors=(self.dev_donors[-1],),
                    artifact_path=str(self.artifacts_dir / "does_not_exist.json"),
                    artifact_sha256="0" * 64,
                    config_digest=cfg.digest(),
                )
            )

        # Tampered artifact hash rejected after registration before freeze
        p2, s2 = _write_artifact(self.artifacts_dir, "run2.json", {"ok": 2})
        ctrl.register_completed_run(
            CompletedRunArtifact(
                run_key=key2,
                fold_id="fold_0",
                budget=4,
                draw_index=0,
                method="ridge",
                seed=17,
                train_donors=tuple(self.dev_donors[:-1]),
                eval_donors=(self.dev_donors[-1],),
                artifact_path=p2,
                artifact_sha256=s2,
                config_digest=cfg.digest(),
            )
        )
        Path(p2).write_text('{"tampered": true}\n', encoding="utf-8")
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.freeze_configuration(cfg)

    def test_recovery_from_truncated_state_and_tampered_audit_log(self) -> None:
        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)

        # Simulate partial/truncated write to state.json while state.json.bak is intact
        ctrl.state_path.write_text('{"schema_version": "schedule.s03.v1", "st', encoding="utf-8")
        recovered = PersistentEvaluationController(self.state_dir)
        self.assertEqual(recovered.recovered_from, "backup")
        self.assertEqual(recovered.stage_name, "stage_1_sealed_pair_selected")
        self.assertEqual(recovered.sealed_pair, self.sealed_pair)

        # Unrecoverable malformed state raises EvaluationIntegrityError
        bad_dir = self.root / "bad_state"
        bad_dir.mkdir(parents=True, exist_ok=True)
        (bad_dir / "state.json").write_text("{corrupt", encoding="utf-8")
        with self.assertRaises(EvaluationIntegrityError):
            PersistentEvaluationController(bad_dir)

        # Tampered audit log detected
        lines = ctrl.audit_log_path.read_text(encoding="utf-8").splitlines()
        entry = json.loads(lines[-1])
        entry["event"] = "forged_event"
        lines[-1] = json.dumps(entry)
        ctrl.audit_log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        with self.assertRaises(EvaluationIntegrityError):
            PersistentEvaluationController(self.state_dir)

    def test_concurrency_lock_and_stale_lock_recovery(self) -> None:
        ctrl1 = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl2 = PersistentEvaluationController(self.state_dir)
        with ctrl1.lock():
            with self.assertRaises(ConcurrencyLockError):
                ctrl2.select_and_seal_pair(*self.sealed_pair, user_approved=True)
            # Live PID cannot be recovered without force=True
            with self.assertRaises(ConcurrencyLockError):
                ctrl2.recover_stale_lock(force=False, reason="test")

        # Write a synthetic dead-PID lockfile and verify safe recovery
        ctrl1.lock_path.write_text(
            json.dumps({"pid": 99999999, "token": "dead", "acquired_utc": "2026-01-01T00:00:00+00:00"}),
            encoding="utf-8",
        )
        info = ctrl2.inspect_lock()
        self.assertIsNotNone(info)
        rec = ctrl2.recover_stale_lock(force=False, reason="unit_test_dead_pid_cleanup")
        self.assertTrue(rec["recovered"])
        ctrl2.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        self.assertEqual(ctrl2.stage_name, "stage_1_sealed_pair_selected")

    def test_journal_recovery_from_interrupted_commit(self) -> None:
        from phase2.production.schedule.controller import _wrap_state
        from phase2.production.types import canonical_json

        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_a",
        )
        ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)
        # Simulate an interrupted write where journal holds valid state, state.json is partial, and backup is corrupt.
        wrapped = _wrap_state(ctrl._state)
        ctrl.journal_path.write_text(canonical_json(wrapped) + "\n", encoding="utf-8")
        ctrl.state_path.write_text("{partial", encoding="utf-8")
        ctrl.backup_path.write_text("{corrupt", encoding="utf-8")

        recovered = PersistentEvaluationController(self.state_dir)
        self.assertEqual(recovered.recovered_from, "journal")
        self.assertEqual(recovered.stage_name, "stage_1_sealed_pair_selected")
        self.assertEqual(recovered.sealed_pair, self.sealed_pair)

    def test_option_b_mode_end_to_end_and_stage4_prohibited(self) -> None:
        cfg = self._option_b_config()
        manifest = self._make_manifest(split_scheme="option_b")
        ctrl = PersistentEvaluationController(
            self.state_dir,
            ipf_donors=self.ipf_donors,
            ctrl_donors=self.ctrl_donors,
            split_scheme="option_b",
        )
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.select_and_seal_pair(*self.sealed_pair, user_approved=True)

        ctrl.register_manifest(manifest)
        self._register_all_dev_runs(ctrl, manifest, cfg, cover_all_donors=True)
        ctrl.freeze_configuration(cfg)

        loader = GuardedCohortLoader(self.cohort, ctrl)
        with self.assertRaises(EvaluationIntegrityError):
            ctrl.execute_sealed_final_check(loader, lambda c, y: {"pcc": 0.5}, config=cfg)

        art_path, _ = _write_artifact(self.artifacts_dir, "opt_b_summary.json", {"mean_pcc": 0.42})
        rec = ctrl.record_option_b_execution(
            config=cfg,
            description="option_b all-13 primary",
            artifact_path=art_path,
        )
        self.assertEqual(rec["role"], "option_b_primary")
        self.assertEqual(rec["n_donors"], 13)
        self.assertEqual(rec["config_digest"], cfg.digest())

        # Development access via GuardedCohortLoader works for all 13 donors in option_b
        y_all = loader.get_outcomes(self.ipf_donors + self.ctrl_donors, purpose="option_b_execution")
        self.assertEqual(y_all.shape[0], self.cohort.X.shape[0])


if __name__ == "__main__":
    unittest.main()
