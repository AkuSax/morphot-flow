# Phase 2 `schedule-s04` Report

## Question

Does the Phase 2 `s03` evaluation controller allow shortened or partial runs (specifically Finding A: `max_draws=1` with `draws_per_fold=5`) to freeze configuration and unlock Stage 4 sealed evaluation, and do the `s04` corrections in `phase2/production/schedule/` eliminate that bypass while preserving all `s03` guarantees and supporting safe crash resumption?

## Evidence inventory

- `local/phase2/schedule-s04/reproduce_finding_a.json`: Independent reproduction against unmodified `experiment_runner.py` (`split_scheme="option_a"`, 6 outer folds, 5 declared draws per fold, budgets `(4, 8)`, methods `("paired_pca", "atlas_pca")`, `max_draws=1`). Observed `expected_run_count=120`, `actual_run_count=24`, `actual_draws_registered=1`, `stage_name="stage_4_sealed_evaluated_once"`, `stage_4_status="completed"`, `sealed_consumed=True`, `stage_4_accepted=True`, `frozen_config_digest="2a84af144881f788f12d5c44c9d09a29f78f9db8d0f9ef43d01c566264715234"`, `manifest_digest="1c9ff8dfa44f56d41602ea4894435063f6127110984acbc494c661d40821f93c"`.
- `phase2/production/schedule/controller.py`: Upgraded `EvaluationManifest`, `CompletedRunArtifact`, and `PersistentEvaluationController`; added `EXECUTION_MODES`, `SHORTENED_EXECUTION_MODES`, `METHOD_REQUIREMENTS`, `build_declared_manifest`, `is_partial_or_shortened`, and `can_unlock_final_evaluation`.
- `phase2/production/schedule/__init__.py`: Exported all new `s04` symbols cleanly.
- `phase2/production/schedule/test_schedule_s03.py`: Preserved unchanged; all 8 historical `s03` regression tests pass.
- `phase2/production/schedule/test_schedule_s04.py`: Added 12 regression tests covering all `s04` completeness, corruption, resumption, concurrency, execution-mode, and Option A/B requirements.

## Assessment

Finding A was caused by deriving the registered `EvaluationManifest` *after* slicing `active_folds` and `n_draws_active` in `experiment_runner.py`, combined with `PersistentEvaluationController` lacking binding between `EvaluationManifest`, declared `ExperimentConfig`, execution mode, and per-run completion semantics.

In `schedule-s04`, every layer of this bypass is now closed inside `phase2/production/schedule/controller.py`:

1. **Execution modes (`EXECUTION_MODES`):** `("final", "qualification", "smoke", "shortened")`. Shortened or smoke runs (`execution_mode in ("smoke", "shortened")`, `max_folds < declared_folds`, or `max_draws < declared_draws`) are explicitly allowed to execute for debugging, but are permanently blocked from `freeze_configuration` and `execute_sealed_final_check`, and cannot be promoted to `"final"`.
2. **Pre-limit declared manifest construction:** `build_declared_manifest(config, split_manifest, expected_dev_donors, ...)` always constructs the complete expected manifest from the full declared `ExperimentConfig` and full `SplitManifest` before any `max_folds`/`max_draws` limits are applied, binding `declared_config_digest`, `declared_draws_per_fold`, `declared_fold_count`, `required_methods`, `optional_methods`, and `execution_mode`.
3. **Config-bound registration & immutability:** `register_manifest(manifest, *, config=..., execution_mode=...)` validates exact `split_scheme`, `budgets`, `methods`, `seeds`, full `draw_indices == tuple(range(config.draws_per_fold))` (for non-shortened modes), and `config.digest()`. Once persisted, the manifest cannot be replaced or reduced even across restarts.
4. **Artifact, digest, and method-requirement checks:** `CompletedRunArtifact` adds backward-compatible `execution_status`, `prediction_sha256` (validated 64-hex when present), and `method_requirement` (`"required"` / `"optional"`). `register_completed_run` rejects stale `config_digest`, downgrades of required methods, SHA-256 mismatches, and corrupted/empty/mismatched JSON artifact payloads. Optional unavailable methods (e.g., `image_cell_composition`) are excluded from `completed_prediction_count` and tracked in `optional_unavailable_keys`.
5. **Safe crash resumption & Stage 4 sealing:** `get_completed_run_keys()`, `get_remaining_run_keys()`, and `allow_resume_idempotent=True` support clean interruption/resumption without allowing conflicting overwrites. `validate_manifest_completeness(expected_config=..., require_prediction_sha256=...)` is re-run in both `freeze_configuration` and immediately before Stage 4 sealed outcome access. Pre-access rejections leave `sealed_consumed=False`; post-access crashes leave `sealed_consumed=True` (`stage_4_status="failed_consumed"`). Stage 4 preserves `descriptive_final_check` (`ci_available=False`, `statistical_confirmation=False`).

## Utilities and tests

- Command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/schedule -p "test_*.py" -v`
- Result: `20/20` tests passing (`0` errors, `0` failures, `-W error` clean).
- `test_schedule_s03.py` (`8` tests): s02 exploit block, Option A lifecycle with restarts and post-Stage-4 invalidation, failed Stage 4 remains consumed, manifest/artifact integrity, truncated state recovery and tampered audit log, concurrency locking and stale-lock recovery, journal recovery, Option B end-to-end.
- `test_schedule_s04.py` (`12` tests): `EXECUTION_MODES` & helpers, `max_draws=1..4` (vs 5 declared) blocked, `max_folds < declared_folds` blocked, missing models/budgets/seeds/folds blocked, duplicate runs (strict reject vs idempotent resume vs conflicting reject), corrupted JSON / required unavailable / required downgrade / optional unavailable / malformed `prediction_sha256` / strict missing `prediction_sha256`, stale config digests across all gates, partial-to-full resume and manifest immutability on reload, interrupted Stage 4 before vs after sealed outcome access, concurrent Stage 4 lock rejection, smoke/shortened debugging without unlocking final evaluation, Option B full behavior and Stage 4 prohibition.

## Unresolved dependencies

- **Wave 2 `experiment_runner.py` integration (owner: coordinator, blocking: true):** `phase2/production/runner/experiment_runner.py` was strictly read-only for this workstream. Coordinator must wire the new `schedule-s04` APIs below in Wave 2 before running full `s04` integration tests.

### Exact API calls for Wave 2 `experiment_runner.py` integration

1. **Determine effective execution mode before registering the manifest:**
   ```python
   from phase2.production.schedule import (
       build_declared_manifest,
       is_partial_or_shortened,
       can_unlock_final_evaluation,
   )
   shortened = is_partial_or_shortened(
       max_folds=max_folds,
       max_draws=max_draws,
       declared_folds=len(split_manifest.folds),
       declared_draws=bound_config.draws_per_fold,
       execution_mode=execution_mode,
   )
   effective_mode = "shortened" if shortened and execution_mode not in ("smoke", "shortened") else execution_mode
   ```
2. **Build the FULL declared manifest from `bound_config` + full `split_manifest` BEFORE slicing `max_folds` / `max_draws`:**
   ```python
   eval_manifest = build_declared_manifest(
       bound_config,
       split_manifest,
       expected_dev_donors=tuple(sorted(set(dev_i) | set(dev_c))),
       seeds=(bound_config.model_seed,),
       optional_methods=("image_cell_composition",) if "image_cell_composition" in bound_config.methods else (),
       execution_mode=effective_mode,
   )
   controller.register_manifest(eval_manifest, config=bound_config, execution_mode=effective_mode)
   ```
3. **Pass `s04` metadata on each `CompletedRunArtifact` (with `allow_resume_idempotent=True` when resuming):**
   ```python
   controller.register_completed_run(
       CompletedRunArtifact(
           run_key=run_key,
           fold_id=fold_id,
           budget=budget,
           draw_index=draw.draw_index,
           method=method_id,
           seed=bound_config.model_seed,
           train_donors=train_donors,
           eval_donors=eval_donors,
           artifact_path=str(art_path),
           artifact_sha256=file_sha256(art_path),
           config_digest=bound_config.digest(),
           execution_status=m_res.status,
           prediction_sha256=pred_sha if m_res.status == "completed" else None,
           method_requirement=eval_manifest.method_requirement_for(method_id),
       ),
       allow_resume_idempotent=resume,
   )
   ```
4. **Gate freeze & Stage 4 on `can_unlock_final_evaluation(...)` and pass `require_prediction_sha256=True`:**
   ```python
   if can_unlock_final_evaluation(
       max_folds=max_folds,
       max_draws=max_draws,
       declared_folds=len(split_manifest.folds),
       declared_draws=bound_config.draws_per_fold,
       execution_mode=effective_mode,
   ):
       controller.freeze_configuration(bound_config, require_prediction_sha256=True)
       # ...
       stage4_summary = restarted_ctrl.execute_sealed_final_check(
           restarted_loader,
           _stage4_executor,
           config=bound_config,
           frozen_artifact_paths=[ledger_path],
           require_prediction_sha256=True,
       )
   ```

## Recommendation

Accept `schedule-s04` as ready for Wave 2 integration. Immediately wire the four API calls above into `phase2/production/runner/experiment_runner.py` and re-run Finding A against the integrated runner to confirm `max_draws=1` is blocked from both `freeze_configuration` and `execute_sealed_final_check`.
