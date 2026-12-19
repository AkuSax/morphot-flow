# MorphOT Phase 2 Production Implementation and Pre-Outcome Validation Report (`s03`) · December 19, 2026

- **Baseline commit:** `64d9a2c` (`337/337` Phase 2 tests passing under `-W error`; `18/18` historical receipts artifact-intact; clean working tree).
- **Execution model:** Coordinator + **10 Gemini Helium (Medium)** isolated workstreams across Waves 1–3 (`schedule-s03`, `draws-s03`, `transforms-s03`, `atlas-s03`, `isolation-s03`, `controls-s03`, `registration-s03`, `integrity-s03`, `features-s03`, `challenge-s03`) plus coordinator end-to-end synthetic integration (`phase2/production/runner/`).
- **Operating boundaries preserved:** Zero real B1 RNA outcomes opened or fitted; zero Phase 1 replication outcomes inspected; zero real sealed donors designated; zero pending December 23 user decisions permanently locked; zero human landmark marks fabricated (`0/288`); zero cloud instances started (**$0.00** cloud spend); zero GPU jobs, weight downloads, raw dataset downloads, or license acceptances; zero historical sealed directories, receipts, or `phase2/EXPERIMENT.md` modified; zero Git history rewrites or remote pushes.

---

## 1. Workstream Completion and Independent Verification Summary

| Wave | Run ID | Priority | Production Package | Status | Added Unit Tests | Key Production Deliverable & Defect Closed |
|---:|---|---|---|---|---:|---|
| 0 | `coord-s03` | P0 | `phase2/production/{types,runner}`, `phase2/s03/` | `complete` | `9` | `ExperimentConfig` (`s03.v1`), `343`/`336` reference panel loader, `PairedCohortData`/`AtlasReferenceData`, `handoff_s03`, end-to-end `experiment_runner.py`, and `15`-scenario suite |
| 1 | `schedule-s03` | P0 | `phase2/production/schedule/` | `complete` | `8` | `PersistentEvaluationController` & `GuardedCohortLoader`: closes `s02` 1-of-11 donor freeze exploit, caller-supplied outcomes, restart resets, & confirmatory defaults (`"descriptive_final_check"` only) |
| 1 | `draws-s03` | P0 | `phase2/production/draws/` | `complete` | `13` | `generate_matched_draws_for_pool` & `build_split_manifest`: fixes Option A `set8` seed collision (`5/5` unique `set4` & `set8`, strict `4⊂8` in Option A & B), separates `draw_seed`/`model_seed`, exact tile-duplication-invariant weights |
| 1 | `transforms-s03` | P0 | `phase2/production/transforms/` | `complete` | `12` | `343->336` panel alignment, explicit `alias_map`, `VPREB3` zero-retained preservation, `10k+log1p` zero-total handling, weighted paired & `50/50` atlas PCA with common-rank fallback & JSON provenance serialization |
| 1 | `atlas-s03` | P0 | `phase2/production/atlas/` | `complete` | `13` | `GSE136831_STATUS`, deterministic `100`-cell single-donor disease/donor/lineage mixtures, separator-normalized prohibited-donor guard, global & abundance-stratified (`54` `<1%`) deranged gene-shuffle controls |
| 1 | `isolation-s03` | P0 | `phase2/production/isolation/` | `complete` | `17` | Source-specific donor canonicalization, `5`-axis ID separation, `SealedOutcomeBoundary` (`V01` fixed), tamper-evident `PersistentExposureLedger` (`4`/`8`/dev-wide/atlas), & `11`-perturbation suite |
| 2 | `controls-s03` | P0 | `phase2/production/controls/` | `complete` | `11` | Complete `12`-method competitive baseline & scientific control matrix (`mean`, `density`, RNA-free-guarded `composition`, `ridge`, `mlp`, `knn5_cosine`, `paired_pca`, `atlas_pca`, `gene_shuffled`, `lineage_stratified`, `within_slide_perm`, `registration_shift`; `V10` fixed) |
| 2 | `registration-s03` | P1 | `phase2/production/registration/` | `partial` *(awaiting human marks)* | `14` | Uniform `288`-overlay randomized blinded queue (`max P(TMA1\|pos)=0.2825`, `NMI=0.0005` vs `1.0` deterministic block), resumable non-overwriting CLI, instructions, & `±2/±4 µm` sensitivity with RNA-selection guard |
| 2 | `integrity-s03` | P1 | `phase2/production/integrity/` | `complete` | `9` | Unified `4`-generation receipt verifier (`feasibility`, `s01`, `s02`, `s03`) with auto historical seal-commit resolution, clean-clone support, & additive `20`-sample float-tolerance (`3.391e-9`) reporting correction |
| 2 | `features-s03` | P1 | `phase2/production/features/` | `partial` *(awaiting GPU auth)* | `11` | `256->224` `fov_preserving_resize_224` (`0.2429 µm/px`, `54.4 µm`) vs `center_crop_224` (`47.6 µm`), crash-resumable extraction, collapse checks, donor-disjoint slide probes, `C04` residual/ablation test, & `GPU_BENCHMARK_SPEC.md` |
| 3 | `challenge-s03` | P0 | `phase2/production/challenge/` | `complete` | `19` | Independent `18`-vector adversarial attack suite against integrated production path: `0` blocking defects; `3` initial nonblocking issues (`V01`, `V06`, `V10`) fixed and independently re-verified (`17` `Rejected with evidence`, `1` `Documented scientific limitation`) |

---

## 2. Integrated Synthetic Experiment & 15-Scenario Validation (`phase2/production/runner/`)

Two independent end-to-end executions (`run1` vs `run2`) of `run_integrated_synthetic_experiment` across all `6` cyclic Option A outer folds × `5` matched `(4, 8)` nested draws × `10` methods + post-restart Stage 4 descriptive final check produced **bit-for-bit identical** reproducibility, prediction, and serialized-transform digests:
- **Reproducibility SHA-256 (`run1` == `run2`):** `57448dafec01720d76326724450debc89f319ac565884d8717d02b409ed60b25`
- **Hashed run predictions matched:** `600 / 600` (`100%` bitwise match)
- **Equal outer-fold donor test weights (`1.0` per donor):** `True`
- **Stage 4 classification:** `"descriptive_final_check"` (`statistical_confirmation=False`, `ci_available=False`, `sealed_consumed=True` persisted across restarts)

### Prespecified 15-Scenario Failure-Mode Detection Matrix

| Scenario ID | Known Synthetic Signal Structure | Prespecified Expected Safeguard / Behavior | Verified Result |
|---|---|---|---|
| `S01_strong_transferable_morphology` | Orthogonal embedding subspace linearly drives within-sample spatial RNA | `paired_pca` (`>0.35` PCC) beats `training_mean`, `low_level_image_density`, & `within_slide_permutation`; `C1=True` | **PASS** |
| `S02_no_image_to_rna_signal` | Independent `X` and Poisson `Y_counts` | All methods stay near zero within-sample PCC (`\|PCC\| < 0.15`); no false positive claims | **PASS** |
| `S03_disease_only_signal` | Strong between-donor IPF/Control shift in `X` & `Y_counts`, zero within-sample coupling | Within-sample PCC strips constant sample/disease offsets (`\|PCC\| < 0.15`) | **PASS** |
| `S04_slide_only_signal` | Strong `TMA1..4` signature in `X` & slide RNA offsets, zero within-sample coupling | Donor-disjoint slide probe detects slide signal (`>0.60`) while within-sample PCC stays `<0.15` | **PASS** |
| `S05_cell_density_only_signal` | Within-sample RNA driven purely by `3`-feature stain/cell density | `low_level_image_density` matches `paired_pca` (`gap <= 0.08`), rejecting `Claim C1` | **PASS** |
| `S06_cell_composition_only_signal` | Within-sample RNA driven purely by `4`-lineage cell proportions | Verified estimator exposes shortcut (`C2=False`); absent estimator flags `unresolved_dependency`; RNA-derived input rejected | **PASS** |
| `S07_atlas_covariance_aligned` | `4`-donor spatial counts share `4D` subspace with single-cell atlas | `atlas_pca` positive (`>0.15`), beats `gene_shuffled_atlas_pca` (`>0.0`), and exceeds orthogonal `S08` `atlas_minus_paired` | **PASS** |
| `S08_atlas_covariance_unrelated` | Atlas variance lives strictly on subspace orthogonal to spatial signal | No spurious `atlas_pca` gain over `paired_pca` (`<=0.05`); `Claim C3` rejected | **PASS** |
| `S09_permuted_gene_identities` | Reversed spatial columns (`require_exact_order`) & permuted atlas gene labels | Strict order check rejects silent reorder; permuting atlas genes degrades `atlas_pca` alignment | **PASS** |
| `S10_spatial_misregistration` | `4.0 µm` sub-tile boundary flux vs `54.4 µm` full-tile misregistration | Full-tile `54.4 µm` misregistration causes severe PCC drop (`>0.25` and `> 4.0 µm drop + 0.20`) | **PASS** |
| `S11_unequal_sample_and_donor_tile_counts` | Skewed sample tile counts + exact duplication of all tiles of `syn_s02` | Hierarchical weights keep donor weights & fitted PCA components invariant (`<1e-12`) | **PASS** |
| `S12_rank_deficient_rna_matrices` | Normalized RNA restricted to rank-`3` subspace (`< requested rank 16`) | Common-feasible-rank fallback reduces all `4` PCA arms to identical `effective_rank < 16` without NaNs | **PASS** |
| `S13_zero_total_tiles` | Every `7`th tile across donors has `0` total counts | Mapped to `0.0` without `-W error` warnings, excluded from fitting/scoring, exact counts reported (`>0`) | **PASS** |
| `S14_duplicate_donor_aliases` | Within-source, cross-partition, & prohibited-atlas punctuation/case aliases (`-` vs `_`) | `IdentityCollisionError`, `PartitionOverlapError`, and prohibited-donor exclusion catch all `3` cases | **PASS** |
| `S15_deliberate_evaluation_rna_contamination` | Direct eval/sealed/`5`th-donor injection + `9999` count corruption of eval/sealed RNA | All `4` direct injections blocked with exceptions; `9999` corruption yields bit-identical predictions & transforms | **PASS** |

---

## 3. Deliverables Index (All 16 Required `s03` Deliverables)

1. **`s03` Implementation Contract:** [CONTRACT_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/CONTRACT_S03.md)
2. **Production Module Inventory:** [PRODUCTION_INVENTORY.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/PRODUCTION_INVENTORY.md)
3. **Integrated Synthetic Experiment Runner:** [experiment_runner.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/runner/experiment_runner.py) & [scenarios.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/runner/scenarios.py)
4. **Matched-Draw Validation Report:** [draws-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/draws-s03/REPORT.md)
5. **Evaluation Integrity Report:** [schedule-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/schedule-s03/REPORT.md)
6. **End-to-End Leakage Matrix:** [LEAKAGE_MATRIX_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/LEAKAGE_MATRIX_S03.md) & [isolation-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/isolation-s03/REPORT.md)
7. **Statistical Design Comparison & 7-Claim Matrix:** [STATISTICAL_DESIGN_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/STATISTICAL_DESIGN_S03.md)
8. **Scientific Controls Matrix:** [SCIENTIFIC_CONTROLS_MATRIX_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/SCIENTIFIC_CONTROLS_MATRIX_S03.md) & [controls-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/controls-s03/REPORT.md)
9. **Blinded Human Registration Review Package:** [HUMAN_REVIEW_INSTRUCTIONS.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/registration/HUMAN_REVIEW_INSTRUCTIONS.md), [cli.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/registration/cli.py), & [registration-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/registration-s03/REPORT.md)
10. **Encoder Benchmark Dry-Run Specification:** [GPU_BENCHMARK_SPEC.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/features-s03/GPU_BENCHMARK_SPEC.md) & [features-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/features-s03/REPORT.md)
11. **Unified Receipt Verification Report & Reconstruction Addendum:** [UNIFIED_RECEIPT_REPORT_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/UNIFIED_RECEIPT_REPORT_S03.md), [RECONSTRUCTION_REPORTING_ADDENDUM.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/integrity-s03/RECONSTRUCTION_REPORTING_ADDENDUM.md), & [integrity-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/integrity-s03/REPORT.md)
12. **Independent Adversarial Review:** [challenge-s03/REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/challenge-s03/REPORT.md) & [adversarial.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/challenge/adversarial.py)
13. **Proposed `EXPERIMENT.md` Amendment:** [EXPERIMENT_AMENDMENT_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/EXPERIMENT_AMENDMENT_S03.md)
14. **Consolidated Risk Register:** [RISK_REGISTER_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/RISK_REGISTER_S03.md)
15. **Prioritized December 23 Decision Document (`A`–`J` Verdicts):** [DECISION_S03.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/DECISION_S03.md)
16. **January 20 Execution Readiness Checklist:** [JAN20_READINESS_CHECKLIST.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/JAN20_READINESS_CHECKLIST.md)
