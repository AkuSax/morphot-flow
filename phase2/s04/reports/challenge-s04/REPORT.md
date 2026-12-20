# Phase 2 `s04` Independent Final Adversarial Qualification (`challenge-s04`)

## Question

Do all 23 required adversarial attack vectors (`C01`–`C23`) against the actual integrated Phase 2 `s04` production codebase fail closed with executable evidence, do all 18 historical `s03` adversarial vectors continue passing, and do the saved full protocol-equivalent qualification outputs (`Option A` and `Option B`) independently verify as claimed?

## Evidence inventory

- `phase2/production/challenge/adversarial_s04.py`: direct executable implementations of `C01`–`C23`, `verify_full_qualification_artifacts()`, and `run_all_s04_challenges()`.
- `phase2/production/challenge/test_challenge_s04.py`: 24 stdlib `unittest` checks covering `C01`–`C23` and independent verification of saved full qualification artifacts.
- `phase2/production/challenge/adversarial.py` & `test_challenge_s03.py`: untouched and fully passing (18 vectors, 19 unit tests).
- `local/phase2/challenge-s04/challenge_s04_results.json`: complete machine-readable challenge report with per-vector evidence and independent qualification audit.
- Read-only verification targets: `local/phase2/s04-integration/full_qualification_summary.json`, `qual_option_a_run1/experiment_result.json`, `qual_option_a_run2/experiment_result.json`, `qual_option_b_run1/experiment_result.json`, `qual_option_b_run2/experiment_result.json`, `local/phase2/s03-integration/run1/experiment_result.json`, and `local/phase2/registration-s03/blinded_review_sheet.csv`.

## Assessment

Every one of the 23 executable `s04` adversarial challenges was rejected with direct evidence (`23/23` `Rejected with evidence`, `0` `Confirmed blocking defect`, `0` `Documented scientific limitation`):

- **Completeness & manifest integrity (`C01`–`C03`, `C10`, `C11`):** `max_draws=1` with `5` declared draws and `max_folds=2` on `6`/`7`-fold runs fail to freeze/unlock Stage 4 in both the runner and controller; omitting a method artifact fails `validate_manifest_completeness` and `freeze_configuration`; Stage 4 remains permanently consumed after completion or mid-execution crash + disk reload; replacing or reducing a registered manifest is blocked before and after reload.
- **Accounting, controls & scientific claims (`C04`–`C07`, `C18`, `C23`):** Unresolved-dependency records are never counted as successful predictions or valid hashes and block freeze when required; status-only strings are excluded from `prediction_digests` and matching-hash counts; omitting `within_slide_permutation` or `gene_shuffled_atlas_pca_abundance_stratified` blocks `C1`/`C3`; invalid `C1`–`C4`/`C6`/`C7` claims are rejected; synthetic runs yield `real_scientific_claim_eligible=False` across all claims; `confirmatory` classification and unverified atlas independence upgrades are hard-rejected.
- **Provenance & isolation (`C08`, `C09`, `C12`, `C13`, `C21`):** Placeholder tokens (`64d9a2c`, `synthetic-manifest-v1`, `synthetic-mock-sha256-v1`) and wrong 40-hex commits raise `ProvenanceValidationError` in real mode; eval RNA injection into `training_view` and `fit_paired_pca` is blocked, and corrupting eval/sealed `Y_counts` to `9999` leaves predictions and transforms bit-identical; a 5th donor exposure in a budget-`4` run raises `ExposureBudgetError`; metadata-only preflight and `RealB1CohortAdapter(allow_outcomes=False)` report `outcomes_loaded=False`, `real_rna_fitted=False`, and raise `OutcomeClosedError`.
- **Data, model, GUI & preservation integrity (`C14`–`C17`, `C19`, `C20`, `C22`):** Reversed/permuted gene orders and mismatched `gene_panel_sha256` are rejected; wrong-dim, NaN/Inf, reordered/duplicate `row_id`, collapsed embeddings, and mock feature sources are rejected; protocol config enforces `atlas_cells_per_mixture=100` without replacement and rejects `<=0` or infeasible sizes; all 5 PCA arms share identical `architecture_signature_sha256` and `common_rank` while capacity mismatches are detected; `RealB1CohortAdapter` rejects duplicate `row_id`s, detects reordered `v2` vs `v1` tile coordinate order, and rejects inconsistent donor/group metadata; all 28 historical receipts pass artifact integrity, `s03-integration/run1/experiment_result.json` is intact, and `blinded_review_sheet.csv` has `288` rows with `0` fabricated marks; GUI coordinate conversion round-trips under `< 0.15 um` error across native, resized, `2x`/`4x` zoom, pan, and `1.5x`/`2.0x` High-DPI views while rejecting outside clicks and refusing `overlay_key.json`.

**Independent full qualification audit (`all_verified=True`):** Directly reading `full_qualification_summary.json` and `qual_option_{a,b}_run{1,2}/experiment_result.json` confirmed live Git HEAD commit match, `13` methods, locked `343`-gene spatial panel SHA-256, `atlas_cells_per_mixture=100`, rank-`16` PCA across all 5 PCA arms, matched MLP predictor with `1` unique architecture signature, `780`/`780` (Option A) and `910`/`910` (Option B) valid prediction hashes, exact double-run `reproducibility_digest` match, and all real claims blocked in synthetic mode.

## Utilities and tests

- Command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/challenge -p "test_*.py" -v`
- Result: `43` tests passed (`19` `test_challenge_s03.py` + `24` `test_challenge_s04.py`), `0` failures, `0` warnings under `-W error`, duration `63.806s`.
- JSON export: `local/phase2/challenge-s04/challenge_s04_results.json` (`n_vectors=23`, `Rejected with evidence=23`, `Confirmed blocking defect=0`, `qual_verified=True`).

## Unresolved dependencies

- Human blinded landmark review of the `288` overlays (`0` human marks recorded yet).
- Full frozen encoder embeddings (e.g., `Midnight-12k`) for all `28,517` primary B1 tiles.
- Verified image-only lung cell-composition estimator to unlock claim `C2`.
- Documented cross-study donor crosswalk or procurement statement for `GSE136831` vs `GSE250346` to evaluate `C6`.
- User-approved prespecified `acceptable_loss_margin_pcc` for `C4`.
- Independent external validation spatial cohort for `C7`.

## Recommendation

Clear `challenge-s04` with **0 confirmed blocking defects** and **23/23** vectors rejected with evidence. Keep real B1 RNA outcomes strictly closed until all external human/data/protocol pre-outcome gates above are resolved.
