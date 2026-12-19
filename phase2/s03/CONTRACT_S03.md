# Phase 2 Production Implementation and Validation Contract v3.0 (`s03`)

- **Parent baseline:** Commit `64d9a2c` (`337/337` Phase 2 tests passing under `-W error`; 6 feasibility + 6 `s01` + 6 `s02` receipts intact; clean working tree).
- **Contract version:** `3.0.0` (`phase2.production.types.S03_CONTRACT_VERSION`)
- **Objective:** Transition MorphOT Phase 2 from corrective auditing (`s02`) into **reusable production implementation, experimental integrity enforcement, and synthetic pre-outcome validation** for the January 20 experiment while preserving all December 23 user decisions and keeping real outcomes strictly closed.

---

## 1. Preservation and Operating Restrictions

1. **Do not modify** any sealed historical directories or files:
   - `phase2/feasibility/`
   - `phase2/b1/`
   - `phase2/runs/*-s01/`
   - `phase2/validity/` (including all `*-s01`, `*-s02` directories, `CONTRACT*.md`, `REPORT*.md`, `DECISION*.md`, and `phase2/validity/receipts/*.json`)
   - `phase2/EXPERIMENT.md` (propose amendments in `phase2/s03/EXPERIMENT_AMENDMENT_S03.md`; never overwrite `phase2/EXPERIMENT.md` without user approval)
   - Existing Phase 2 core modules (`phase2/data/`, `phase2/design/`, `phase2/models/`, `phase2/integration/`), which must remain backward-compatible and imported/reused where appropriate.
2. **Strict prohibitions:**
   - No real image-to-RNA outcome modelling and no opening of real B1 RNA outcomes for fitting/selection.
   - No inspection of Phase 1 replication outcomes.
   - No designation of actual sealed donors and no permanent adoption of pending December 23 user decisions.
   - No cloud instances, cloud expenditure, GPU jobs, new model-weight downloads, new raw dataset downloads, new license acceptances, or external uploads.
   - No fabricated human landmark annotations.
   - No private donor/sample identifiers or binary/large artifacts in Git.
   - No Git history rewriting (`git commit --amend`, `git rebase`, etc.) and no `git push`.
3. **Environment and memory rules:**
   - Run commands via `.\run.ps1 python ...` from repository root; run all tests with `-W error`.
   - Respect the 16 GB local RAM ceiling: keep at most one memory-intensive job active at a time.
   - Workers must not run `git commit`, spawn nested subagents, or edit shared coordinator files.

---

## 2. Production Module vs. Versioned `s03` Report Locations

Reusable production implementation is cleanly separated from `s03` audit/validation reports and receipts:

| Wave | Role | Run ID | Production Module & Tests (committed) | `s03` Report Dir (committed) | Scratch (ignored) |
|---:|---|---|---|---|---|
| 0 | Coordinator | `coord-s03` | `phase2/production/{__init__,types,test_types}.py`, `phase2/production/runner/` | `phase2/s03/` | `local/phase2/s03-integration/` |
| 1 | Agent 1 | `schedule-s03` | `phase2/production/schedule/` | `phase2/s03/reports/schedule-s03/` | `local/phase2/schedule-s03/` |
| 1 | Agent 2 | `draws-s03` | `phase2/production/draws/` | `phase2/s03/reports/draws-s03/` | `local/phase2/draws-s03/` |
| 1 | Agent 3 | `transforms-s03` | `phase2/production/transforms/` | `phase2/s03/reports/transforms-s03/` | `local/phase2/transforms-s03/` |
| 1 | Agent 4 | `atlas-s03` | `phase2/production/atlas/` | `phase2/s03/reports/atlas-s03/` | `local/phase2/atlas-s03/` |
| 1 | Agent 5 | `isolation-s03` | `phase2/production/isolation/` | `phase2/s03/reports/isolation-s03/` | `local/phase2/isolation-s03/` |
| 2 | Agent 6 | `controls-s03` | `phase2/production/controls/` | `phase2/s03/reports/controls-s03/` | `local/phase2/controls-s03/` |
| 2 | Agent 7 | `registration-s03` | `phase2/production/registration/` | `phase2/s03/reports/registration-s03/` | `local/phase2/registration-s03/` |
| 2 | Agent 8 | `integrity-s03` | `phase2/production/integrity/` | `phase2/s03/reports/integrity-s03/` | `local/phase2/integrity-s03/` |
| 2 | Agent 9 | `features-s03` | `phase2/production/features/` | `phase2/s03/reports/features-s03/` | `local/phase2/features-s03/` |
| 3 | Agent 10 | `challenge-s03` | `phase2/production/challenge/` | `phase2/s03/reports/challenge-s03/` | `local/phase2/challenge-s03/` |

- Sealed `s03` receipts are written by the coordinator to `phase2/s03/receipts/<run_id>.json` via `python -m phase2.s03.handoff_s03 seal <run_id>` **only after** committing the verified implementation/report tree, and never amended afterward.

---

## 3. Shared Production Interfaces, Array Shapes, and Conventions (`phase2/production/types.py`)

1. **Array shapes & types:**
   - Paired features `X`: finite `float32` / `float64` `[N_tiles, D_embed]`.
   - Paired counts `Y_counts`: nonnegative integer-valued finite `float32` / `float64` `[N_tiles, G_spatial]` (`None` when withheld behind `without_outcomes()` or `SealedDataBoundary`).
   - Normalized RNA `Y_norm`: `log1p(10_000 * counts / row_total)` on shared panel `[N_tiles, G_shared]`, with zero-total rows mapped deterministically to `0.0` and flagged in `zero_total_mask: bool[N_tiles]`.
   - Atlas single-cell counts: nonnegative integer-valued `[N_cells, G_atlas]`; 100-cell mixture counts `[N_mix, G_shared]`.
   - Aligned 1D string metadata arrays (`[N_tiles]`): `row_id` (unique per tile), `sample`, `donor` (`patient` alias), `source`, `slide`, `disease_group`.
2. **Identifiers & provenance:**
   - Keep `donor`, `sample`, `source`, `slide`, and `row_id` strictly distinct.
   - Placeholder tokens (`unknown`, `na`, `none`, `null`, `?`, etc.), whitespace padding, case-fold collisions, and cross-source alias collisions are rejected explicitly.
   - Atlas biological donor independence defaults to `"unknown"` (`ATLAS_INDEPENDENCE_STATES`) and must never be upgraded computationally.
3. **Splits, seeds, weighting, and Stage 4 framing:**
   - Support both `option_a` (`1 IPF + 1 Control` sealed pair as `"descriptive_final_check"`, `11` dev donors, `5` distinct `set4` and all `5` distinct `set8` per fold with `set4 ⊂ set8`) and `option_b` (`13` primary donors, `5` distinct `set4` and `5` distinct `set8` per fold with `set4 ⊂ set8`), across both `cyclic` and `all_pairs` outer pairings, and `v2_retain_b19` vs `v1_exclude_b19`.
   - Keep `draw_seed`, `model_seed`, `atlas_mixture_seed`, and `control_shuffle_seed` distinct in `ExperimentConfig`.
   - Canonical hierarchical weighting (`equal_group_donor_sample_tile`, alias `equal_group_donor_sample`) assigns each included tile in sample $s$ of donor $d$ in disease group $g$ weight proportional to $\frac{1}{|G| \cdot |D_g| \cdot |S_d| \cdot |T_s|}$, strictly invariant to duplicating all tiles of a sample.
   - Evaluation endpoint preserves `phase2.design.score` within-sample gene PCC averaged across samples per donor and weighted equally per donor across outer folds.
4. **Cross-module protocols (`ExposureTrackerProtocol`, `OutcomeAccessGuardProtocol`):**
   - `transforms` (`Agent 3`), `schedule` (`Agent 1`), `isolation` (`Agent 5`), and `runner` (`Coordinator`) share `ExposureTrackerProtocol` and `OutcomeAccessGuardProtocol` from `phase2.production.types`.

---

## 4. Synthetic Fixture Contract & Experiment Configuration Schema

- `ExperimentConfig` (`CONFIG_SCHEMA_VERSION = "s03.v1"`) binds `split_scheme`, `pairing_mode`, `protocol_rule`, `panel_mode`, `alias_map`, `weighting_scheme`, `budgets`, `draws_per_fold`, `draw_seed`, `model_seed`, `atlas_mixture_seed`, `control_shuffle_seed`, `norm_target_total`, `pca_rank`, `atlas_cells_per_mixture`, `atlas_mixtures_per_group`, `atlas_sampling_with_replacement`, `atlas_lineage_stratified`, `atlas_independence_status`, `encoder_name`, `encoder_digest`, `hyperparameters`, `methods`, `code_commit`, `data_manifest_sha256`, `gene_panel_sha256`, `sealed_donors`, `sealed_classification` (`"descriptive_final_check"` only), and `acceptable_loss_margin_pcc` (`None` until user-approved) into a canonical SHA-256 digest.
- `SyntheticFixtureSpec` and `build_base_synthetic_fixture` construct deterministic B1-shaped (`7 IPF + 6 Control`, multi-sample donors, `syn_sB19` zero-retained gene, zero-total tiles, 4 TMA slides, myeloid-skewed single-cell atlas with `independence_status="unknown"`) synthetic datasets using `phase2.data.make_batch`.

---

## 5. Acceptance Matrix (Requirement → Executable Test Module)

| Stream / Run ID | Core Requirements Covered | Executable Test Module |
|---|---|---|
| Shared (`coord-s03`) | Panels (343/336), `ExperimentConfig`, array validators, base synthetic fixture, `s03` handoff/sealing | `phase2/production/test_types.py`, `phase2/s03/test_handoff_s03.py` |
| Agent 1 (`schedule-s03`) | Persistent state across restarts, manifest completeness check before freeze, execution-provenance Stage 4 gate, lock/recovery, descriptive Stage 4 label, Option A & Option B-only modes | `phase2/production/schedule/test_schedule_s03.py` |
| Agent 2 (`draws-s03`) | Option A (5 unique `set4` & all 5 `set8`, `4⊂8`) & Option B matched draws, seed separation, inclusion balance, cyclic vs all-pairs, TMA imbalance, hierarchical tile-duplication invariance, B19 toggle | `phase2/production/draws/test_draws_s03.py` |
| Agent 3 (`transforms-s03`) | 343→336 panel & alias guards, zero-retained preservation, 10k+log1p+zero-total handling, weighted paired & 50/50 atlas rank-16/common-rank PCA, serialization, eval-RNA exclusion | `phase2/production/transforms/test_transforms_s03.py` |
| Agent 4 (`atlas-s03`) | Deterministic 100-cell mixtures, membership ledger, disease/donor/lineage modes, prohibited-donor exclusion, global & abundance-stratified/54-fixed gene-shuffle controls, mixture-size sensitivity | `phase2/production/atlas/test_atlas_s03.py` |
| Agent 5 (`isolation-s03`) | Source-specific donor canonicalization & collision rejection, 5-axis ID separation, sealed data-access boundary, persistent 4- vs 8-donor & dev-wide + atlas exposure ledger, full perturbation invariance | `phase2/production/isolation/test_isolation_s03.py` |
| Agent 6 (`controls-s03`) | All 12 required baselines & negative controls (`mean`, `density`, `composition` guard, `ridge`, `mlp`, `knn5_cosine`, `paired_pca`, `atlas_pca`, `gene_shuffled`, `lineage_stratified`, `within_slide_perm`, `registration_shift`), fixed-hyperparameter determinism | `phase2/production/controls/test_controls_s03.py` |
| Agent 7 (`registration-s03`) | Unbiased 288-overlay randomized & optional mixed-batch blinded queues, resumable/non-overwrite review CLI/CSV, 288 accounting & `>=10/12` within `5 µm` threshold vs completion, `±2/±4 µm` sensitivity | `phase2/production/registration/test_registration_s03.py` |
| Agent 8 (`integrity-s03`) | Unified historical (`ec5bcec`, `e0b91f1`, `5439ba6`, `5f6378d`) + live `s03` receipt verifier, artifact vs Git provenance split, clean-clone support, tampering tests, exact vs float-tolerance (`3.391e-9`) addendum | `phase2/production/integrity/test_integrity_s03.py` |
| Agent 9 (`features-s03`) | `256×256` (`54.4 µm`) → `224×224` (`0.2429 µm/px`) resize vs crop, row-ID batching/resume, corruption/collapse checks, donor-disjoint & disease-stratified slide probes, LOSO feasibility, GPU spec | `phase2/production/features/test_features_s03.py` |
| Integration (`coord-s03`) | End-to-end production runner across all 15 synthetic scenarios, double-run reproducibility digest match, full perturbation & negative-control verification | `phase2/production/runner/test_runner_s03.py` |
| Agent 10 (`challenge-s03`) | Independent end-to-end adversarial attack suite across all 18 challenge vectors against actual production runner & modules, with executable reproductions | `phase2/production/challenge/test_challenge_s03.py` |

---

## 6. Worker Handoff Rules

Every `s03` worker must populate:
1. Production code and `test_<role>_s03.py` (stdlib `unittest`, passing with `-W error` both directly and via `python -W error -m tools.suite phase2`) in `phase2/production/<role>/` (with `__init__.py`).
2. Evidence report directory `phase2/s03/reports/<run_id>/` containing:
   - `__init__.py`
   - `SUMMARY.md` (`<= 200` words: status, headline, test count, remaining limitations, next dependency)
   - `REPORT.md` (ordered H2 sections: `Question`, `Evidence inventory`, `Assessment`, `Utilities and tests`, `Unresolved dependencies`, `Recommendation`)
   - `findings.json` (schema v1 validated by `python -m phase2.s03.handoff_s03 check <run_id>`)
3. Run `.\run.ps1 python -m phase2.s03.handoff_s03 check <run_id>` before returning.
