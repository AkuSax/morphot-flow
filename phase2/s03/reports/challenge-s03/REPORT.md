# Independent End-to-End Adversarial Review (`challenge-s03`)

## Question

Do the integrated `phase2/production/` modules and execution path (`runner/experiment_runner.py`, `schedule/controller.py`, `draws/`, `transforms/`, `atlas/`, `isolation/`, `controls/`, and `features/`) withstand all 18 prespecified adversarial attack vectors without leaking sealed or evaluation RNA, violating donor budgets, corrupting comparisons, or overstating confirmatory conclusions?

## Evidence inventory

- Inspected production modules: `types.py`, `runner/experiment_runner.py`, `runner/scenarios.py`, `schedule/controller.py`, `draws/generator.py`, `draws/weighting.py`, `draws/design_comparison.py`, `transforms/rna.py`, `transforms/pca.py`, `transforms/serialization.py`, `atlas/mixtures.py`, `atlas/controls.py`, `isolation/canonical.py`, `isolation/exposure.py`, `isolation/guards.py`, `isolation/perturbation.py`, `controls/baselines.py`, `controls/matrix.py`, and `features/slide_probe.py`.
- Executable adversarial attack suite: `phase2/production/challenge/adversarial.py` (`run_all_adversarial_attacks`, covering `V01`–`V18`).
- Executable unit tests: `phase2/production/challenge/test_challenge_s03.py` (`19` tests, `unittest`, `-W error`).
- No real B1 RNA outcomes, Phase 1 replication outcomes, or private donor/sample identifiers were accessed.

## Assessment

Initial adversarial review confirmed zero blocking defects (`Blocking before real modelling`: 0, `Blocking before interpretation`: 0) and three `Nonblocking engineering issue` defects (`V01`, `V06`, `V10`). Following coordinator patches, an independent executable recheck verified all three fixes: **17/18** vectors are now `Rejected with evidence` and **1/18** is `Documented scientific limitation` (`V18`).

| Vector | Attack | Tier | Outcome |
|---|---|---|---|
| V01 | Premature sealed-donor access | `Rejected with evidence` | Initially confirmed dummy token fallback (`"stage4-authorized"`) in `guards.py:223-242`. **Recheck confirmed fixed:** `SealedOutcomeBoundary.scoring_outcomes(..., is_sealed_stage4=True)` now raises `UndeclaredAccessError` for `execution_token=None` and blank strings (`guards.py:223-250`). |
| V02 | Repeated sealed evaluation after restarting | `Rejected with evidence` | Replay after restart blocked, corrupt `state.json` recovers `sealed_consumed=True` from backup, and mid-Stage-4 crash leaves Stage 4 permanently `failed_consumed`. |
| V03 | Freezing incomplete development | `Rejected with evidence` | Premature freeze at Stage 1, uncovered dev donors, and tampered on-disk artifact SHA-256 are all rejected by `PersistentEvaluationController.freeze_configuration`. |
| V04 | Training-budget violations through preprocessing | `Rejected with evidence` | `FeatureScaler.fit`, `fit_paired_pca`, and `PersistentExposureLedger` reject 5th-donor access under `budget=4`. |
| V05 | Evaluation RNA leakage through fitted transforms | `Rejected with evidence` | Direct eval donor injection into `fit_paired_pca` fails; corrupting eval/sealed `Y_counts` to `99999` leaves `prediction_digests` and `serialized_transform_digests` bit-identical. |
| V06 | Hidden fifth-donor exposure | `Rejected with evidence` | Initially confirmed `_stage4_executor` omitted `exposure_tracker`/`budget` and hardcoded `donors_4`. **Recheck confirmed fixed:** `_stage4_executor` (`experiment_runner.py:841-951`) selects `s4_budget` dynamically (`4` or `8`), logs all paired Stage 4 exposure events with exact budget (and atlas-only exposure with `budget=None`), and persists updated `exposure_ledger.json`. |
| V07 | Atlas donor identifier collisions | `Rejected with evidence` | Case/punctuation collisions, whitespace padding, and cross-source collisions raise `IdentityCollisionError`; prohibited alias `ATL-IPF-D00` excludes `atl_ipf_d00` from `sample_atlas_mixtures`. |
| V08 | Duplicate matched draws | `Rejected with evidence` | Both Option A and Option B yield 5 unique `set4` and 5 unique `set8` per fold across all cyclic folds; over-requesting draws without `allow_fewer=True` fails. |
| V09 | Non-nested four-versus-eight comparisons | `Rejected with evidence` | `MatchedDrawPair` rejects non-nested pairs; all Option A/B cyclic and all-pairs manifests maintain strict `set4 ⊂ set8`. |
| V10 | Incorrect weighting under duplicated tiles | `Rejected with evidence` | Initially confirmed Ridge unweighted `StandardScaler`/penalty scaling (`0.0239` diff) and ignored `sample_weight` in MLP/kNN. **Recheck confirmed weighting/deduplication fixed:** `_collapse_exact_duplicate_rows` + `sample_weight` yield `direct_ridge=0.0`, `direct_mlp=0.0`, `knn5=0.0`, `pca_ridge=1.95e-14`, `max_donor_weight_abs_diff=1.11e-16`, `max_pca_component_abs_diff=9.16e-16`, and collapsed `X`/`w` diff `0.0`. Note: `PCA+MLP` (`L-BFGS`) exhibits non-convex line-search sensitivity (`0.0832`) to a `1.78e-15` float64 rounding difference in projected PCA scores, not a weighting bug. |
| V11 | Silent gene reordering | `Rejected with evidence` | `align_and_project_panel(..., require_exact_order=True)` and `load_transform(..., expected_genes=...)` reject reversed gene order; explicit re-indexing aligns permuted gene columns exactly. |
| V12 | Invalid normalization | `Rejected with evidence` | Negative, fractional, `NaN`, and non-positive `target_total` are rejected; zero-total tiles map cleanly to finite `0.0` with `zero_total_mask` flagged. |
| V13 | Inconsistent PCA rank | `Rejected with evidence` | On `S12_rank_deficient_rna_matrices`, all 4 PCA arms share identical reduced `effective_rank < 16`; shifting atlas counts does not leak into `basis.mu_paired`. |
| V14 | Leakage through early stopping or tuning | `Rejected with evidence` | `PersistentExposureLedger` blocks 5th-donor/sealed access under `early_stopping` and `hyperparameter_selection`; default `tuning_mode` is `"fixed"` with no eval-driven stopping loop. |
| V15 | Slide-only shortcut learning | `Rejected with evidence` | On `S04_slide_only_signal`, donor-disjoint `slide_probe_accuracy > 0.60`, within-sample PCC stays `<0.15`, and `C1_morphology_beyond_density` is `False`. |
| V16 | Density-only shortcut learning | `Rejected with evidence` | On `S05_cell_density_only_signal`, `low_level_image_density` achieves `>0.30` PCC, `paired_pca - density <= 0.08`, and `C1_morphology_beyond_density` is `False`. |
| V17 | Unsupported confirmatory conclusions | `Rejected with evidence` | `ExperimentConfig` rejects `sealed_classification="confirmatory"`; `C4` (no approved margin), `C5`, `C6` (unknown independence), and `C7` remain `False`. |
| V18 | Misleading uncertainty statements | `Documented scientific limitation` | `paired_donor_bootstrap_ci` omits CI for `n < 2`, flags `conditional_on_overlapping_cv_folds=True`, caps `effective_independent_patients_upper_bound` at unique donor count, and `audit_canonical_identities` always sets `biological_independence_proven=False`. Small donor count (`n <= 13`) and `unknown` `GSE136831` independence remain inherent scientific limitations. |

## Utilities and tests

- `phase2/production/challenge/adversarial.py`: standalone deterministic attack functions for `V01`–`V18` and `run_all_adversarial_attacks`.
- `phase2/production/challenge/test_challenge_s03.py`: 19 stdlib `unittest` checks covering all 18 vectors plus aggregate tier accounting.
- Execution command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/challenge -p "test_*.py" -v`.

## Unresolved dependencies

- User approval of `acceptable_loss_margin_pcc` and verification of `GSE136831` biological donor independence remain open before confirmatory interpretation.
- Optional future numerical stability note: `PCA+MLP` (`L-BFGS`) can bifurcate on `~1.8e-15` float64 score perturbations when recomputing duplicate-tile PCA projections.

## Recommendation

Accept `challenge-s03` as **complete** with zero open engineering or blocking defects after independent recheck of `V01`, `V06`, and `V10`. Seal `phase2/s03/receipts/challenge-s03.json` and maintain open user-decision gates before real-data interpretation.
