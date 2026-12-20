# Independent Reproduction of `s03` Review Findings (`s04` Pre-Correction Baseline)

- **Baseline commit verified:** `ac21b07` (`phase2(s03): seal 10 s03 receipts, add synthesis deliverables, and update STATE.md`)
- **Date:** December 20, 2026
- **Scope:** Direct executable reproduction of Findings `A`–`F` from the independent Codex review prior to implementing any `s04` corrections.

## Summary of Reproduction Verdicts

| Finding | Description | Verdict | Direct Executable Evidence at `ac21b07` |
|---|---|---|---|
| **A** | `max_draws=1` with `draws_per_fold=5` reaches sealed Stage 4 | **CONFIRMED** | Option A, `6` outer folds, `5` declared draws, budgets `(4, 8)`, `2` methods (`training_mean`, `paired_pca`), `max_draws=1`: expected `120` runs, executed `24`, `stage4_metrics present = True`, `stage4_execution_provenance present = True`. Root cause: `experiment_runner.py` built `EvaluationManifest` using `range(n_draws_active)` instead of `range(bound_config.draws_per_fold)` and `controller.py` did not validate `EvaluationManifest` against `ExperimentConfig`. |
| **B** | Saved `s03` double-run reported `600` matching predictions; only `540` were prediction hashes | **CONFIRMED** | Both `local/phase2/s03-integration/run1/experiment_result.json` and `run2/experiment_result.json` contain `600` entries in `prediction_digests`: `540` actual 64-hex SHA-256 prediction digests and `60` status strings (`"status:unresolved_dependency_missing_image_only_estimator"`). |
| **C** | Saved `s03` integration experiment used reduced configuration instead of intended Jan 20 protocol | **CONFIRMED** | Inspected `run1/experiment_result.json`: `pca_predictor="ridge"` (not `"mlp"`), `pca_rank=8` (not `16`), `atlas_cells_per_mixture=40` (not `100`), `frozen_embedding_mlp` absent, `lineage_stratified_atlas_pca` absent, only `1` `gene_shuffled_atlas_pca` arm (`gene_shuffle_mode=None` -> global only), and `image_cell_composition` unavailable (`60/60` unresolved). |
| **D** | Saved experiment configuration carried placeholder provenance | **CONFIRMED** | Inspected `run1/experiment_result.json`: `code_commit="64d9a2c"` (stale parent commit rather than executing `a3a77d1`/`ac21b07`), `data_manifest_sha256="synthetic-manifest-v1"`, `encoder_digest="synthetic-mock-sha256-v1"`. |
| **E** | Synthetic scientific claims can pass without required controls or predictive evidence | **CONFIRMED** | Direct call to `evaluate_scientific_claims`: (1) `C1_morphology_beyond_density` returned `True` with empty `within_slide_permutation={}` due to `perm_pcc is None or ...`; (2) `C6_generalizes_to_independent_donors` returned `True` solely from `atlas_independence_status="documented_disjoint"` with zero held-out predictive evidence; (3) `C3` omitted abundance-stratified shuffle & competitive direct baselines; (4) `C4` omitted positive budget-slope (`paired8 > paired4`) check. |
| **F** | All `288` blinded overlay codes exist; `0` human landmark reviews complete | **CONFIRMED** | Inspected `local/phase2/registration-s03/blinded_review_sheet.csv`: `288` rows present, `0` completed human annotations (`288` blank). |

All six independent review findings (`A`–`F`) are confirmed by direct execution at `ac21b07` and routed to Wave 1 corrective workstreams.
