# Phase 2 Experimental Qualification and Pilot Preparation Contract v4.0 (`s04`)

- **Parent baseline:** Commit `ac21b07` (`473/473` Phase 2 tests passing under `-W error`; `28/28` historical receipts intact; clean working tree).
- **Contract version:** `4.0.0`
- **Objective:** Close all independent-review engineering defects from `s03`, execute full protocol-equivalent synthetic qualification (`343/336` genes, `100`-cell mixtures, rank-`16` PCA, matched MLP, all `13` methods including dual gene-shuffle controls and lineage stratification), establish real-data adapters with metadata-only preflight, deliver a graphical blinded registration review UI for the `288` overlays, qualify the candidate frozen encoder (`Midnight-12k`), assess image-only composition feasibility, and clear independent adversarial qualification (`challenge-s04`).

---

## 1. Strict Preservation & Scientific Boundaries

1. **Do not modify any historical sealed directories, receipts, or contracts:**
   - `phase2/feasibility/`, `phase2/b1/`, `phase2/runs/*-s01/`, `phase2/validity/`, `phase2/s03/` (including `phase2/s03/CONTRACT_S03.md`, `phase2/s03/reports/*`, `phase2/s03/receipts/*`), and `phase2/EXPERIMENT.md`.
   - Preserve `local/phase2/s03-integration/run1/` and `run2/` untouched; all accounting reconciliations are additive.
   - Preserve all `288` original overlay PNGs in `local/phase2/b1-s01/vm/overlays/` and existing review records untouched.
2. **Strict scientific & privacy prohibitions:**
   - Never inspect Phase 1 replication outcomes.
   - Never train real image-to-RNA models or use real B1 RNA for model fitting, fitted preprocessing, outcome-driven selection, or experimental scoring.
   - Never designate actual sealed donors or fabricate human landmark annotations.
   - Never accept new licenses or upload private identifiers, credentials, or restricted datasets.
   - Never print or commit private donor/sample/GSM identifiers in tracked files (`phase2/`).
   - Never rewrite Git history or push to remote repositories.
3. **Compute & GCP governance:**
   - Only the **coordinator** may manage GCP resources (`agrosbio`, $50 incremental ceiling). Workers must never invoke `gcloud` provisioning commands, spawn nested subagents, or run `git commit`.

---

## 2. Disjoint Workstream Ownership

| Wave | Role | Run ID | Exclusive Production Paths | Report Dir (committed) | Scratch (ignored) |
|---:|---|---|---|---|---|
| 0 | Coordinator | `coord-s04` | `phase2/production/types.py`, `phase2/production/runner/`, `phase2/production/integrity/` | `phase2/s04/` | `local/phase2/s04-integration/` |
| 1 | Agent 1 | `schedule-s04` | `phase2/production/schedule/` | `phase2/s04/reports/schedule-s04/` | `local/phase2/schedule-s04/` |
| 1 | Agent 2 | `evidence-s04` | `phase2/production/evidence/` | `phase2/s04/reports/evidence-s04/` | `local/phase2/evidence-s04/` |
| 1 | Agent 3 | `qualification-s04` | `phase2/production/controls/`, `phase2/production/qualification/` | `phase2/s04/reports/qualification-s04/` | `local/phase2/qualification-s04/` |
| 1 | Agent 4 | `adapters-s04` | `phase2/production/adapters/` | `phase2/s04/reports/adapters-s04/` | `local/phase2/adapters-s04/` |
| 1 | Agent 5 | `review-ui-s04` | `phase2/production/registration/` | `phase2/s04/reports/review-ui-s04/` | `local/phase2/review-ui-s04/` |
| 1 | Agent 6 | `encoder-pilot-s04` | `phase2/production/features/` | `phase2/s04/reports/encoder-pilot-s04/` | `local/phase2/encoder-pilot-s04/` |
| 1 | Agent 7 | `composition-s04` | `phase2/production/composition/` | `phase2/s04/reports/composition-s04/` | `local/phase2/composition-s04/` |
| 3 | Agent 8 | `challenge-s04` | `phase2/production/challenge/` | `phase2/s04/reports/challenge-s04/` | `local/phase2/challenge-s04/` |

---

## 3. Shared Cross-Workstream Interface Contracts

### A. Evaluation Completeness & Method Requirement Semantics (Agent 1 <-> Agent 2 <-> Coordinator)
- **Execution modes:** `EXECUTION_MODES = ("final", "qualification", "smoke", "shortened")`.
  - Shortened or smoke runs (`execution_mode in ("smoke", "shortened")` OR `max_folds < declared_n_folds` OR `max_draws < config.draws_per_fold`) MUST NEVER freeze a configuration or unlock Stage 4 sealed evaluation.
  - Full expected `EvaluationManifest` MUST be derived strictly from the original declared `ExperimentConfig` + complete `SplitManifest` BEFORE applying any debug limits (`max_folds`, `max_draws`).
- **Required vs. Optional method semantics:**
  - `CompletedRunArtifact` preserves backward compatibility with `s03` while supporting optional `execution_status: str = "completed"`, `prediction_sha256: str | None = None`, and `method_requirement: str = "required"`.
  - Required methods must have `execution_status == "completed"` and a valid 64-hex `prediction_sha256` before `freeze_configuration` or `execute_sealed_final_check` succeeds.
  - Optional methods (e.g., `image_cell_composition` when no verified real image-only estimator exists) may record `execution_status = "unresolved_dependency_..."` with `prediction_sha256 = None` without unlocking claims that depend on them (`C2`), and must NEVER be counted as successful predictions or matching prediction hashes.

### B. 13-Method Protocol-Equivalent Comparison Matrix (Agent 3 <-> Agent 2 <-> Coordinator)
Canonical method IDs in `phase2/production/controls`:
1. `training_mean`
2. `low_level_image_density`
3. `image_cell_composition`
4. `frozen_embedding_ridge`
5. `frozen_embedding_mlp`
6. `knn5_cosine`
7. `paired_pca`
8. `atlas_pca`
9. `gene_shuffled_atlas_pca_global` *(with `gene_shuffled_atlas_pca` preserved as backward-compatible alias)*
10. `gene_shuffled_atlas_pca_abundance_stratified`
11. `lineage_stratified_atlas_pca`
12. `within_slide_permutation`
13. `spatial_registration_sensitivity`

### C. Provenance & Real vs. Synthetic Separation (Agent 2 <-> Agent 4 <-> Coordinator)
- Every experiment result must distinguish `execution_context` (`"synthetic"` vs `"real"`) and attach live-captured provenance (actual executing Git commit, dirty status, production source digest, data manifest SHA-256, gene-panel SHA-256, encoder checkpoint digest, dependency versions, fitted transform digests, experiment config digest, hardware/environment).
- Placeholder tokens (`64d9a2c`, `synthetic-manifest-v1`, `synthetic-mock-sha256-v1`, etc.) MUST be hard-rejected in real execution mode.
- Synthetic results MUST NEVER be promoted to real scientific claim eligibility (`real_scientific_claim_eligible = False`).

---

## 4. Worker Handoff Rules

Every `s04` worker must populate:
1. Production code and `test_<name>_s04.py` (stdlib `unittest`, passing with `-W error` both directly and with all existing `s03` tests intact) inside its exclusive production directory.
2. Evidence report directory `phase2/s04/reports/<run_id>/` containing:
   - `__init__.py`
   - `SUMMARY.md` (`<= 200` words: status, headline, test count, remaining limitations, next dependency)
   - `REPORT.md` (ordered H2 sections: `Question`, `Evidence inventory`, `Assessment`, `Utilities and tests`, `Unresolved dependencies`, `Recommendation`)
   - `findings.json` (schema v1 validated by `.\run.ps1 python -m phase2.s04.handoff_s04 check <run_id>`)
3. Run `.\run.ps1 python -m phase2.s04.handoff_s04 check <run_id>` and focused `-W error` tests before returning.
