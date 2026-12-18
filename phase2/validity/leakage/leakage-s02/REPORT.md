# Leakage Corrective Audit (`leakage-s02`)

## Question

Do existing Phase 2 production interfaces prevent evaluation, sealed-donor, unselected-donor, ordering, duplicate-sample, atlas-identity, and panel-order leakage across fitting, preprocessing, selection, tuning, early stopping, and scoring—and which pipeline interfaces are still missing from production code?

## Evidence inventory

Direct code inspection and deterministic offline tests (no real patient data, no real model training, no Phase 1 outcomes inspected):

- `phase2/data/__init__.py` (`make_batch`) — `measured`
- `phase2/design/__init__.py` (`draw`, `score`) — `measured`
- `phase2/models/__init__.py` (`fit_predict`) — `measured`
- `phase2/integration/benchmark.py` (`predict`, `schedule`) — `measured`
- `phase2/integration/linkage.py` (`audit`) — `measured`
- `phase2/b1/splits.py` (`assemble`) — `measured`
- `phase2/EXPERIMENT.md` (specified pipeline components not yet in production) — `measured`
- `phase2/validity/leakage/leakage-s02/audit.py` and `test_leakage_s02.py` (synthetic cohort, harness, and 12 `unittest` checks) — `measured`

All identifiers in this report and accompanying code are synthetic (`syn_d*`, `syn_s*`, `atl_d*`, `SG_*`).

## Assessment

### 1. Production interfaces vs missing interfaces (`measured`)

Eight production interfaces exist and were tested directly:
`phase2.data.make_batch`, `phase2.design.draw`, `phase2.design.score`, `phase2.models.fit_predict`, `phase2.integration.benchmark.predict`, `phase2.integration.benchmark.schedule`, `phase2.integration.linkage.audit`, and `phase2.b1.splits.assemble`.

Eleven components described in `phase2/EXPERIMENT.md` or required for full end-to-end leakage enforcement do **not** exist in production code:

1. Per-niche count normalization to 10,000 counts and zero-total niche reporting (`benchmark.predict` applies raw `np.log1p` only).
2. Paired-only and atlas-assisted rank-16 PCA basis fit (separate centering, 50/50 assay weighting, paired-mean reconstruction).
3. Atlas 100-cell mixture sampler, donor balancing within disease group, and gene-permutation negative control.
4. Feature selection interface.
5. Loss weighting interface.
6. Inner-CV hyperparameter tuning loop (`models.fit_predict` uses fixed hyperparameters).
7. Early-stopping training loop.
8. Five-nearest-neighbor cosine retrieval baseline.
9. Cumulative exposure ledger separating within-run donor budget from development-wide selection exposure.
10. Canonical identifier normalization / alias-collision checking in `linkage.audit` and `data.make_batch`.
11. Explicit sealed-donor guard enforced inside `design.draw`, `benchmark.predict`, and `b1.splits.assemble`.

### 2. Perturbation invariance & gaps (`measured`)

- **Evaluation, sealed, and unselected training donor RNA:** Perturbing RNA for evaluation, sealed, or unselected donors produces bit-identical predictions in `benchmark.predict` (`mean`, `ridge`, `mlp`) and bit-identical parameters/predictions in the synthetic harness (`harness_normalize_log1p`, `harness_fit_pca_basis`, `harness_select_features`, `harness_weighted_ridge_fit_predict`).
- **Evaluation sample ordering:** Reversing evaluation rows preserves predictions per `row_id` and yields identical `design.score` metrics (`pcc`, `mse`, `n_degenerate`).
- **Duplicate samples from the same donor:** `b1.splits.assemble` keeps multiple samples from the same donor on the same split side; `make_batch` rejects duplicate `row_id`; `design.score` rejects one sample ID mapped to two patients. Distinct sample IDs belonging to the same donor are averaged equally within that patient (no tissue deduplication).
- **Atlas donor identities & unknown independence:** `linkage.audit` reports `overlapping_donors=0` for disjoint exact IDs, `>0` for overlapping exact IDs, and `None` when linkage metadata is absent. **Caveat (`measured`):** `linkage.audit` uses exact string matching only, so `"Donor-01"` vs `"donor_01"` reports `overlapping_donors=0` even though normalized alias checking flags a collision. Computational isolation **never** proves biological donor independence (`biological_independence_proven=False`).
- **Gene ordering and panel membership:** `make_batch` preserves the caller's unique gene order; permuting genes permutes `mean` and `ridge` predictions identically; subsetting the panel restricts output columns identically.

### 3. Budget & exposure accounting (`measured` / `assumption`)

- Production `b1.splits.assemble` and `benchmark.predict` prevent non-training donors from entering `Y_train` within a single call, but do not track cumulative exposure across calls.
- In the synthetic harness, `ExposureLedger` blocks a 5th paired donor across `preprocessing`, `feature_selection`, `fitting`, `tuning`, and `early_stopping`, blocks any sealed donor, and tracks within-run exposure (4 donors) separately from development-wide selection exposure (union across 5 distinct draws > 4 donors).

### 4. Leakage verification matrix

| ID | Component | Status | Perturbation / Check | Key Finding |
|---|---|---|---|---|
| L-PROD-01 | `phase2.data.make_batch` | `production_verified` | duplicate `row_id`, panel order, unknown donor placeholders | Preserves panel order; `X` from `img_embed` only; rejects duplicate `row_id` and placeholders. |
| L-PROD-02 | `phase2.design.draw` | `production_verified` | no RNA accepted, canonical sort | Depends on IDs, strata, heldout, `k`, `seed` only. |
| L-PROD-03 | `phase2.design.score` | `production_verified` | eval order, cross-patient sample ID | Row-order invariant; rejects shared sample across patients. |
| L-PROD-04 | `phase2.models.fit_predict` | `production_verified` | train-only scaler/fit | Fixed hyperparameters; no query/donor leakage. |
| L-PROD-05 | `phase2.integration.benchmark.predict` | `production_verified` | eval/sealed/unselected RNA, eval order, gene order | Training mask applied before `log1p`; rejects train/test overlap. |
| L-PROD-06 | `phase2.b1.splits.assemble` | `production_verified` | train/test overlap, duplicate donor samples | Separates `model_inputs` from `scoring_only` `Y_test`. |
| L-PROD-07 | `phase2.integration.linkage.audit` | `production_verified` | exact overlap, missing linkage, panel order | Returns `None` when linkage missing; misses case/punctuation aliases. |
| L-HARN-01 | `harness_normalize_log1p` | `harness_verified` | eval/sealed/unselected RNA | Stand-in for missing 10k normalization + zero-total mask. |
| L-HARN-02 | `harness_fit_pca_basis` | `harness_verified` | eval/sealed/unselected RNA, atlas IDs | Stand-in for missing rank-16 paired/atlas PCA basis. |
| L-HARN-03 | `harness_select_features` | `harness_verified` | eval/sealed/unselected RNA | Stand-in for missing train-only feature selection. |
| L-HARN-04 | `harness_weighted_ridge_fit_predict` | `harness_verified` | eval/sealed/unselected RNA, weights, tuning, early stop | Stand-in for missing tuning, loss-weighting, early-stopping loops. |
| L-HARN-05 | `ExposureLedger` | `harness_verified` | 5th donor across all stages; within-run vs dev-wide | Enforces 4-donor cap and sealed exclusion in harness. |
| L-HARN-06 | `check_identity_isolation` | `harness_verified` | case/punctuation aliases, unknown independence | Catches aliases missed by exact matching; never claims biological proof. |
| L-MISS-01 | 10k norm, atlas PCA, gene-shuffle control | `missing_interface` | n/a | Not implemented in production code. |
| L-MISS-02 | tuning, early stopping, loss weights, feature selection | `missing_interface` | n/a | Not implemented in production code. |
| L-MISS-03 | sealed-donor guard & exposure ledger | `missing_interface` | n/a | Not implemented in production code. |
| L-MISS-04 | canonical ID normalization & biological independence | `missing_interface` | n/a | Exact string matching only; atlas independence unverified. |

## Utilities and tests

- Module: `phase2/validity/leakage/leakage-s02/audit.py`
- Tests: `phase2/validity/leakage/leakage-s02/test_leakage_s02.py` (12 deterministic offline `unittest` tests, 0 failures under `-W error`)
- Command: `.\run.ps1 python -W error -m unittest discover -s phase2/validity/leakage/leakage-s02 -p "test_*.py" -v`

## Unresolved dependencies

1. Production implementations of the `EXPERIMENT.md` pipeline (10k normalization, rank-16 paired/atlas PCA, atlas mixtures, gene-permutation control, tuning, early stopping, loss weights, feature selection) are not yet built (`coordinator`, blocking end-to-end verification).
2. Canonical identifier normalization and alias-collision detection are absent from `phase2.integration.linkage.audit` and `phase2.data.make_batch` (`coordinator`, blocking).
3. Biological donor independence between the spatial and atlas cohorts remains unverified and cannot be proven computationally (`authors` / `user`, blocking).
4. Explicit sealed-donor guards and a persistent within-run vs development-wide exposure ledger are not yet enforced in production code (`coordinator`, non-blocking for synthetic fixtures, blocking before real runs).

## Recommendation

Accept the existing Phase 2 primitive interfaces (`make_batch`, `draw`, `score`, `fit_predict`, `benchmark.predict`, `b1.splits.assemble`) as unit-level leakage-isolated on synthetic fixtures, while classifying overall leakage verification as **partial**. Before real model training or December 23 sign-off on end-to-end isolation, implement the missing `EXPERIMENT.md` production interfaces with built-in sealed-donor guards, cumulative exposure accounting, canonical donor-ID collision checks, and explicit provenance documentation for atlas independence.
