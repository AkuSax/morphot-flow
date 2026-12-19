# January 20 Execution Readiness Checklist (`s03`)

Every requirement is classified into one of the nine mandated `s03` status categories:
1. `Implemented and independently verified`
2. `Implemented but awaiting real-data validation`
3. `Partially implemented`
4. `Confirmed scientific limitation`
5. `Requires user decision`
6. `Requires human review`
7. `Requires unavailable data`
8. `Requires authorized compute`
9. `Blocked by an implementation defect` *(count: **0**)*

---

## 1. Requirement-by-Requirement Status Classification

| Domain | Requirement | Classification | Evidence / Remaining Action |
|---|---|---|---|
| **Evaluation Integrity (`schedule-s03`)** | Persistent experiment state, hash-chained audit log, journal/backup crash recovery, & `O_CREAT\|O_EXCL` lockfile concurrency | `Implemented and independently verified` | `phase2/production/schedule/controller.py` (`test_schedule_s03.py`, `challenge-s03 V02`) |
| **Evaluation Integrity (`schedule-s03`)** | `EvaluationManifest` completeness & on-disk artifact SHA-256 verification before `freeze_configuration` | `Implemented and independently verified` | Blocks `s02` 1-of-11 donor incomplete-development exploit (`test_schedule_s03.py`, `V03`) |
| **Evaluation Integrity (`schedule-s03`)** | Stage 4 execution-provenance gate (`GuardedCohortLoader`, single-use token, pre/post consumption lock, `"descriptive_final_check"` label) | `Implemented and independently verified` | Rejects caller-supplied outcomes, confirmatory labels, & dummy boundary tokens (`V01`, `V17`) |
| **Evaluation Integrity (`schedule-s03`)** | Out-of-band OS filesystem read prevention outside Python interfaces | `Confirmed scientific limitation` | User-space Python cannot block privileged direct OS reads of raw `.npy`/`.csv.gz` files (documented in `schedule-s03/REPORT.md`) |
| **Matched Draws & Design (`draws-s03`)** | Deterministic Option A (`60/5/180`, all `5` unique `set8`) & Option B (`150/75/2700`, `5/5` unique `set4` & `set8`) matched nested `4⊂8` generator | `Implemented and independently verified` | `phase2/production/draws/generator.py` (`test_draws_s03.py`, `V08`, `V09`) |
| **Matched Draws & Design (`draws-s03`)** | `draw_seed` vs `model_seed` separation, input-order invariance, equal `1.0` donor outer-fold weights, & tile-duplication-invariant hierarchical weights | `Implemented and independently verified` | `phase2/production/draws/weighting.py` + `controls/baselines.py` (`S11`, `V10` fixed) |
| **Matched Draws & Design (`draws-s03`)** | Selection of Option B vs Option A (`cyclic` vs `all_pairs`), `B19` protocol rule, sealed donor pair (if Option A), & `4`-vs-`8` acceptable loss margin | `Requires user decision` | Reserved for December 23 user approval ([DECISION_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/DECISION_S03.md)) |
| **RNA Preprocessing & PCA (`transforms-s03`)** | `343 -> 336` panel projection, explicit `alias_map`, `VPREB3` zero-retained preservation, `10k+log1p` with explicit zero-total handling | `Implemented and independently verified` | `phase2/production/transforms/rna.py` (`test_transforms_s03.py`, `S09`, `S13`, `V11`, `V12`) |
| **RNA Preprocessing & PCA (`transforms-s03`)** | Weighted paired PCA & `50/50` separately-centered atlas PCA, common rank fallback (`<=16`), `mu_paired` reconstruction, & pure-JSON provenance serialization | `Implemented and independently verified` | `phase2/production/transforms/{pca,serialization}.py` (`S12`, `V13`) |
| **Atlas & Negative Controls (`atlas-s03`)** | Deterministic `100`-cell single-donor disease/donor-balanced & lineage-stratified mixtures, prohibited-donor separator-normalized blocking, & dual deranged gene-shuffle controls | `Implemented and independently verified` | `phase2/production/atlas/{mixtures,controls}.py` (`test_atlas_s03.py`, `S14`, `V07`) |
| **Atlas & Negative Controls (`atlas-s03`)** | Real `GSE136831` biological donor disjointness from `GSE250346` & measured spatial-neighborhood equivalence of `100`-cell single-cell sums | `Confirmed scientific limitation` | `GSE136831` donor independence is `unknown` (`Claim C6 NO-GO`); `100`-cell sums exceed typical `~15–45` cells per `54.4 µm` lung tile and lack spatial niche geometry |
| **Leakage & Exposure (`isolation-s03`)** | Source-specific donor canonicalization, `5`-axis identity separation, `SealedOutcomeBoundary`, `PersistentExposureLedger` (`4`/`8`/dev-wide/atlas), & `11`-perturbation suite | `Implemented and independently verified` | `phase2/production/isolation/` (`test_isolation_s03.py`, `S15`, `V01`, `V04`, `V05`, `V06`) |
| **Baselines & Controls (`controls-s03`)** | `11/12` competitive baselines & negative controls (`mean`, `density`, `ridge`, `mlp`, `knn5_cosine`, `paired_pca`, `atlas_pca`, `gene_shuffled`, `lineage_stratified`, `within_slide_perm`, `registration_shift`) | `Implemented but awaiting real-data validation` | Verified offline on `15` synthetic scenarios (`test_controls_s03.py`, `test_runner_s03.py`); real B1 execution awaits pre-modelling gates |
| **Baselines & Controls (`controls-s03`)** | Verified RNA-free `image_cell_composition` estimator (`#3` of `12`, required for `Claim C2`) | `Requires unavailable data` *(external image-only estimator)* | Guarded interface implemented (`"unresolved_dependency_missing_image_only_estimator"`, hard-rejects RNA-derived inputs); real histology nuclei/cell-type model pending |
| **Registration (`registration-s03`)** | Uniform `288`-overlay randomized blinded queue, optional mixed-early analysis, resumable non-overwriting CLI, instructions, & `±2/±4 µm` sensitivity diagnostics | `Implemented and independently verified` | `phase2/production/registration/` + `local/phase2/registration-s03/blinded_review_sheet.csv` (`test_registration_s03.py`) |
| **Registration (`registration-s03`)** | Human landmark annotation and scoring of all `288` blinded overlays (`>=10/12` within `5.0 µm` per sample) | `Requires human review` | `0/288` overlays currently marked by a human reviewer (never fabricated) |
| **Receipt Integrity (`integrity-s03`)** | Unified `4`-generation receipt verifier (`6` feasibility + `6` `s01` + `6` `s02` + `10` `s03`), auto seal-commit resolution, clean-clone support, & float-tolerance addendum | `Implemented and independently verified` | `phase2/production/integrity/unified_verifier.py` (`test_integrity_s03.py`) |
| **Panel Reconstruction (`panel-s02`)** | Raw protocol v2 verification of the `4` descriptive `Other ILD` samples (`B06`, `B12`, `B23`, `B24`) | `Requires unavailable data` | `7` raw GEO files (`~3.1 GB`) absent locally; `15/15` primary `IPF+Control` samples are `100%` verified |
| **Encoder & Slide Readiness (`features-s03`)** | `256->224` `fov_preserving_resize_224` vs `center_crop_224`, crash-resumable batching, collapse checks, donor-disjoint slide probes, `C04` residual/ablation test, & GPU pilot spec | `Implemented and independently verified` | `phase2/production/features/` + `GPU_BENCHMARK_SPEC.md` (`test_features_s03.py`) |
| **Encoder & Slide Readiness (`features-s03`)** | Complete encoder checkpoint weights, cross-TMA GPU benchmark pilot, and full `56,707`-tile (`28,517` primary) feature extraction | `Requires authorized compute` *(and user encoder decision)* | Local `Midnight-12k` weights are partial (`259.9 MB / 4.55 GB`); GPU inference prohibited in `s03` |
| **External & Confirmatory Scope** | Independent external cohort zero-shot validation (`Claim C7`) & formal confirmatory label-efficiency testing (`Claim C5` / Verdict `J`) | `Confirmed scientific limitation` / `Requires unavailable data` | Primary B1 (`7 IPF + 6 Control`) supports exploratory evaluation only; external spatial cohort (`S-BSST1410`/`E-MTAB-14121`) not locally available |

---

## 2. Step-by-Step Operational Gate Sequence (December 23 → January 20)

- [x] **Gate 0 (Complete in `s03`):** Production software stack, persistent controller, matched draws, `343->336` transforms, dual atlas controls, leakage/exposure guards, blinded `288`-overlay review package, unified receipt verifier, `15`-scenario end-to-end synthetic validation, double-run reproducibility verification, and `18`-vector adversarial challenge (`0` open implementation defects).
- [ ] **Gate 1 (December 23 User Decisions):** Record user decisions on `GSE250346 B1`, `v2_retain_b19` vs `v1_exclude_b19`, `Option B` vs `Option A` (plus `1+1` sealed pair if Option A), hierarchical weighting, `4`-vs-`8` acceptable loss margin rule, and `Midnight-12k` vs gated encoder; apply approved amendment to `phase2/EXPERIMENT.md`.
- [ ] **Gate 2 (Blinded Human Landmark Review):** Human reviewer marks all `288` overlays in `local/phase2/registration-s03/blinded_review_sheet.csv` via `phase2.production.registration.cli`; coordinator runs `score` against `overlay_key.json` and verifies `>=10/12` landmarks within `5.0 µm` on every primary `IPF+Control` sample.
- [ ] **Gate 3 (Authorized GPU Encoder Pilot & Feature Extraction):** Fetch complete approved encoder checkpoint, run the bounded cross-TMA GPU pilot (`GPU_BENCHMARK_SPEC.md`) checking determinism, collapse, scale sensitivity, and donor-disjoint slide diagnostics, then run `extract_features_resumable` across primary/B1 tiles.
- [ ] **Gate 4 (Pre-Outcome Freeze):** Initialize `PersistentEvaluationController` (sealing the user-designated `1+1` pair if Option A), register `EvaluationManifest`, and freeze `ExperimentConfig` (`code_commit`, `data_manifest_sha256`, `gene_panel_sha256`, `encoder_digest`, seeds, and fixed hyperparameters) **before** opening any real B1 RNA outcomes.
- [ ] **Gate 5 (January 20 Execution & Exploratory Interpretation):** Execute outer folds, matched `4⊂8` draws, and all `12` baselines/negative controls (plus one-time Stage 4 `"descriptive_final_check"` if Option A), verify `PersistentExposureLedger` and controller audit chain, and evaluate `Claims C1–C5` strictly within exploratory scope (`Claims C6–C7` / confirmatory verdicts kept closed unless external data/crosswalk is resolved).
