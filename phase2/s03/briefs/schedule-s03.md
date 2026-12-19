# Worker Brief: `schedule-s03` — Persistent Evaluation Integrity

- **Run ID:** `schedule-s03` (Priority: P0, Wave 1)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/validity/design/design-s02/design_schedule.py`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/schedule/` (`__init__.py`, `controller.py`, `test_schedule_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/schedule-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/schedule-s03/`
- **Preserve untouched:** `phase2/validity/design/design-s02/design_schedule.py` and all historical files.

## Background Defect to Reproduce and Eliminate

In `phase2/validity/design/design-s02/design_schedule.py`:
1. Seal 1 synthetic IPF donor and 1 synthetic Control donor.
2. Record development access to only 1 of 11 eligible donors.
3. Freeze a specification.
4. Submit arbitrary caller-supplied sealed outcomes.
5. Receive an accepted Stage 4 result (with `retain_as_confirmatory=True` by default, in-memory state lost on restart, and no execution-provenance binding).

Include a direct reproduction test against `design_schedule.EvaluationSchedule` (imported read-only) demonstrating this defect, and prove `PersistentEvaluationController` blocks every step of that exploit.

## Required Public Production Interface (`phase2/production/schedule/__init__.py`)

Export:
- `EvaluationIntegrityError(ValueError)`
- `ConcurrencyLockError(EvaluationIntegrityError)`
- `EvaluationManifest` (dataclass/dict builder specifying required outer folds, matched draw indices, budgets, methods, seeds, and expected dev donor pool)
- `CompletedRunArtifact` (dataclass binding `run_key`, `fold_id`, `budget`, `draw_index`, `method`, `seed`, `train_donors`, `eval_donors`, `artifact_path`, `artifact_sha256`, `config_digest`)
- `GuardedCohortLoader`: wraps a `PairedCohortData` and a `PersistentEvaluationController`, implementing `OutcomeAccessGuardProtocol` (`authorize_outcome_access`) and `get_outcomes(donors, *, purpose, execution_token=None)` so sealed donor `Y_counts` cannot be retrieved through the production execution path prior to an active, controller-issued one-time Stage 4 execution token.
- `PersistentEvaluationController`:
  1. Persists full state + append-only/hash-chained audit log to disk (`state_dir: Path`) across process restarts using atomic temp-file write + `os.replace` and journal/backup recovery from interrupted or partial writes.
  2. Uses an exclusive lock file (`controller.lock` with PID/token/timestamp and atomic `O_CREAT | O_EXCL` acquisition) to detect and reject conflicting concurrent evaluation attempts (`ConcurrencyLockError`), with explicit stale-lock inspection/recovery API.
  3. Supports **both** `split_scheme="option_a"` (seal 1 IPF + 1 Control donor with explicit `user_approved=True`; Stage 4 descriptive final check + optional Stage 5 Option B sensitivity) **and** `split_scheme="option_b"` (Option B-only execution with no sealed pair, tracking full 13-donor development manifest, config freeze, and execution provenance while prohibiting Stage 4 sealed calls).
  4. Validates completed development runs against a declared `EvaluationManifest`:
     - Tracks required folds, budgets, matched draws, methods, seeds, and completed artifact SHA-256 digests on disk.
     - Rejects missing required runs, duplicated runs, unknown runs, mismatched artifact hashes, missing artifact files, or incomplete development donor coverage before allowing `freeze_configuration(config: ExperimentConfig)`.
  5. Freezes the complete `ExperimentConfig` (`config.digest()`), binding code version (`code_commit`), `data_manifest_sha256`, `gene_panel_sha256`, preprocessing, model settings, seeds, and evaluation rules.
  6. Enforces Stage 4 sealed outcome evaluation **only** via `execute_sealed_final_check(loader: GuardedCohortLoader, executor_fn: Callable[[PairedCohortData, np.ndarray], Mapping[str, Any]], *, config: ExperimentConfig)`:
     - Rejects any direct/arbitrary caller-supplied sealed outcomes dictionary without validated execution provenance!
     - Mints an ephemeral one-time `execution_token` valid only inside `execute_sealed_final_check`, verifies `config.digest() == frozen_config_digest`, verifies on-disk frozen model/artifact provenance, runs `executor_fn` against `loader`, records execution provenance digest, and permanently marks Stage 4 consumed on disk **before** and **after** execution so interrupted or crashed Stage 4 runs cannot be silently re-run without explicit failure state detection!
  7. Explicitly classifies the two-donor sealed pair (`n=2`) as `"descriptive_final_check"` (`ci_available=False`, `statistical_confirmation=False`). Remove ALL `retain_as_confirmatory=True` defaults and unsupported confirmatory language from new production code.
  8. Prevents subsequent post-Stage-4 model selection or Option B sensitivity runs from overwriting, mutating, or silently invalidating the recorded Stage 4 descriptive check (recording any post-check selection explicitly as `"post_sealed_exploratory_invalidates_holdout"`).

## Required Tests (`test_schedule_s03.py`) & Documentation

Test with `-W error`:
- Reproduction of the `s02` 1-donor incomplete-dev + caller-supplied outcome defect.
- Process restart simulation (re-instantiating `PersistentEvaluationController` from `state_dir` at every stage).
- Incomplete runs, duplicate run registrations, missing artifact files, tampered/mismatched artifact hashes, stale `ExperimentConfig` digests.
- Malformed JSON state, partial/truncated write recovery, concurrent lock contention, invalid stage transitions.
- Duplicate Stage 4 evaluation across restarts, premature sealed outcome access via `GuardedCohortLoader`, post-Stage-4 model selection invalidation tracking, and both `option_a` and `option_b` workflows.
- In `REPORT.md`, explicitly document what `PersistentEvaluationController` and `GuardedCohortLoader` **can** enforce (all production Python API paths, artifact/config provenance, atomic restart persistence, concurrency locks) and what user-space Python **cannot** enforce against a privileged user bypassing Python to read raw `.npy`/`.csv.gz` files directly from the OS filesystem.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/schedule -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check schedule-s03`
