# schedule-s04 Summary

- **Status:** `complete`
- **Headline:** Independently reproduced Finding A (`max_draws=1`, 6 outer folds, 5 declared draws, budgets `(4, 8)`, 2 methods -> 24 of 120 runs accepted by Stage 4 in `s03`) and closed the defect in `phase2/production/schedule/` with backward-compatible `s04` completeness, execution-mode, method-requirement, config-digest, payload-integrity, and idempotent crash-resume guards.
- **Tests:** 20/20 unit tests passing under `-W error` (`8` existing `test_schedule_s03.py` + `12` new `test_schedule_s04.py`).
- **Remaining limitations:** Runner integration (`phase2/production/runner/experiment_runner.py`) is intentionally left untouched for Wave 2 coordinator integration. Stage 4 remains strictly descriptive (`descriptive_final_check`, `ci_available=False`, `statistical_confirmation=False`) for `n=2` sealed donors.
- **Next dependency:** Coordinator wires `build_declared_manifest`, `execution_mode`, `CompletedRunArtifact` s04 fields, and `expected_config` checks into `experiment_runner.py` in Wave 2.
