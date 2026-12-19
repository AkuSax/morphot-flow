# `schedule-s03` Report: Persistent Evaluation Integrity

## Question

How do we eliminate the `s02` in-memory `EvaluationSchedule` integrity gaps — accepting 1-of-11 donor development, arbitrary caller-supplied sealed outcomes, default `retain_as_confirmatory=True`, and restart state loss — in a reusable production controller supporting both `option_a` and `option_b`?

## Evidence inventory

- Historical baseline (read-only): `phase2/validity/design/design-s02/design_schedule.py`
- Shared contract & types: `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`
- Worker brief: `phase2/s03/briefs/schedule-s03.md`
- Production implementation: `phase2/production/schedule/__init__.py`, `phase2/production/schedule/controller.py`
- Executable tests: `phase2/production/schedule/test_schedule_s03.py`

## Assessment

The `s02` exploit is directly reproduced against `design_schedule.EvaluationSchedule`: sealing two synthetic donors, logging only 1 of 11 dev donors, freezing a placeholder spec, and submitting fabricated caller-supplied outcomes returns an accepted Stage 4 result with `retain_as_confirmatory=True`.

In `phase2/production/schedule/controller.py`, `PersistentEvaluationController` and `GuardedCohortLoader` close every step of this path:

1. **Persistence, recovery, and audit chain:** State is persisted to `state_dir/state.json` via temp-file write, `fsync`, and `os.replace`, paired with a write-ahead `state.json.journal`, `state.json.bak` snapshot recovery, and SHA-256 envelope checks. All lifecycle events are appended to a hash-chained `audit_log.jsonl` verified on load.
2. **Concurrency control:** Mutating operations acquire `controller.lock` via atomic `os.open(..., O_CREAT | O_EXCL | O_WRONLY)` with PID/token/timestamp metadata. Conflicting mutations raise `ConcurrencyLockError`. `inspect_lock()` and `recover_stale_lock()` refuse live-PID recovery without `force=True` and log every recovery.
3. **Manifest and config freeze:** `freeze_configuration(config)` requires 100% completion of declared `EvaluationManifest` run keys, zero unknown or duplicate runs, 100% development donor coverage, and matching on-disk SHA-256 digests for every `CompletedRunArtifact`.
4. **Execution-provenance Stage 4 gate:** `GuardedCohortLoader` implements `OutcomeAccessGuardProtocol` and blocks sealed donor `Y_counts` access outside an active, single-use ephemeral token minted inside `execute_sealed_final_check(loader, executor_fn, config=...)`. Non-callable outcome dicts are rejected. Pre-execution consumption (`sealed_consumed=True`, `stage_4_in_progress`) is persisted before outcome access so crashed/failed runs (`failed_consumed`) cannot be silently re-run.
5. **Descriptive framing & dual modes:** Both `option_a` (sealed pair + Stage 4 + optional Stage 5 sensitivity) and `option_b` (no sealed pair, Stage 4 prohibited, full 13-donor manifest and execution provenance) are supported. The `n=2` sealed check is strictly `"descriptive_final_check"` with `ci_available=False`, `statistical_confirmation=False`, and no confirmatory defaults. Post-Stage-4 selection is recorded explicitly as `"post_sealed_exploratory_invalidates_holdout"` without mutating the Stage 4 record.

### Guarantees vs OS Filesystem Boundaries

- **Enforced by `PersistentEvaluationController` and `GuardedCohortLoader`:** All production Python API paths, stage transitions, manifest completeness, on-disk artifact/config SHA-256 provenance, atomic restart persistence, hash-chained audit tamper detection, lockfile concurrency exclusion, and single-use Stage 4 execution provenance.
- **Not enforceable by user-space Python:** A privileged user or process bypassing the Python controller can read raw `.npy`/`.csv.gz` outcome files directly from the OS filesystem, or modify both `state.json`, `state.json.bak`, and `audit_log.jsonl` consistently outside the API. Physical isolation requires OS-level permissions, separate encrypted storage, or institutional escrow.

## Utilities and tests

- Public exports in `phase2/production/schedule/__init__.py`: `EvaluationIntegrityError`, `ConcurrencyLockError`, `EvaluationManifest`, `CompletedRunArtifact`, `GuardedCohortLoader`, `PersistentEvaluationController`, `STAGES`, `file_sha256`.
- Test suite: `phase2/production/schedule/test_schedule_s03.py` (8 tests, all passing under `-W error`).
- Command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/schedule -p "test_*.py" -v` (2.753s, 8 OK).

## Unresolved dependencies

- Coordinator integration of `PersistentEvaluationController` and `GuardedCohortLoader` into `phase2/production/runner/` (`coord-s03`).
- Independent end-to-end adversarial testing of schedule/lock/provenance boundaries in `challenge-s03`.
- User decision on physical/OS-level escrow for real sealed donor files prior to January 20 execution.

## Recommendation

Adopt `PersistentEvaluationController` and `GuardedCohortLoader` as the mandatory lifecycle gate for the production runner (`coord-s03`), enforce `option_a` or `option_b` explicitly from `ExperimentConfig`, and pair Python controller checks with OS-level access controls if physical holdout isolation is required for real data.
