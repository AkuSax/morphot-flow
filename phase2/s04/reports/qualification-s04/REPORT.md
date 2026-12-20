# `qualification-s04` Report

## Question

Can the Phase 2 production pipeline execute all 13 required methods (including dual global and abundance-stratified gene-shuffle controls with identical mixture memberships and matched MLP architecture) on a full January 20 protocol-equivalent synthetic cohort (`343/336` genes, `54` low-detection genes, `100`-cell mixtures, rank-`16` PCA, `7` IPF + `6` Control donors, `15` samples across `4` TMAs), with verifiable double-run reproducibility digests and measured compute projections?

## Evidence inventory

- `phase2/production/controls/baselines.py`: Added `METHOD_IDS_S04` (13 canonical methods) and `EXTENDED_CONTROL_SPECS` (14 entries including legacy alias `gene_shuffled_atlas_pca` plus separate global and abundance-stratified specs) while keeping `METHOD_IDS` (12) and `SCIENTIFIC_CONTROL_SPECS` (12) unchanged for `s03` compatibility.
- `phase2/production/controls/matrix.py`: Added dual gene-shuffle execution in a single call, common feasible rank across all 5 PCA arms (`PCA_METHODS_S04`), `architecture_signature` + `architecture_signature_sha256`, `pca_basis_sha256`, `atlas_mixture_sha256`, `gene_permutation_sha256`, `prediction_sha256`, and explicit synthetic composition provenance tracking (`is_synthetic`).
- `phase2/production/controls/__init__.py`: Exported `METHOD_IDS_S04`, `PCA_METHODS_S04`, and `EXTENDED_CONTROL_SPECS`.
- `phase2/production/qualification/fixtures.py`: Implemented `build_protocol_equivalent_synthetic_fixture` matching locked `spatial_343` (`ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`), `shared_336` (`fe726172a1dff98eca25006ff2a1b9894eb011b186eb497afb6e3595db5910a8`), `54` low-detection genes, `15` samples (`syn_sB19` zero-retained `VPREB3`), `505` tiles, zero-total tiles in IPF (`2`) and Control (`2`), and `2640` atlas cells (`6` IPF + `6` Control donors, `220` cells/donor, `70%` myeloid skew). Fixture manifest SHA-256: `fca700fbd5bcb157d028e24e0844abfb3dd718d2f755cceee658be1388bf8731`.
- `phase2/production/qualification/config.py`: Implemented `build_protocol_qualification_config` (Option A and Option B) and documented `SCENARIO_EXTENSIONS_S16_S18`.
- `phase2/production/qualification/comparator.py`: Implemented `compare_qualification_runs` supporting bitwise-exact (`rtol=0.0, atol=0.0`) and numerical-tolerance comparison modes across digests, fitted transform parameters, mixture identities, fold/draw manifests, exposure ledgers, donor metrics, claim eligibility, and completed vs unresolved method counts.
- `phase2/production/qualification/benchmark.py`: Implemented local timing benchmark and runtime/cost projection saving `local/phase2/qualification-s04/timing_benchmark.json` and `local/phase2/qualification-s04/job_spec.json`.
- `phase2/production/qualification/test_qualification_s04.py`: Added 5 comprehensive unit tests covering fixture invariants, 13-method dual shuffle, Option A/B configs, comparator modes, and runtime projections.

## Assessment

1. **13-method dual gene-shuffle separation:** Both `gene_shuffled_atlas_pca_global` and `gene_shuffled_atlas_pca_abundance_stratified` execute separately in the same `run_comparison_matrix` call, share identical `atlas_mixture_sha256`, identical common `effective_rank = 16`, and identical `architecture_signature_sha256`, and emit distinct `shuffle_mode`, `gene_permutation_sha256`, and `pca_basis_sha256` values.
2. **Matched PCA MLP architecture:** All 5 PCA arms record identical fixed MLP architecture (`hidden_layer_sizes=[16]`, `activation="tanh"`, `alpha=1e-4`, `max_iter=500`, `tol=1e-4`, `seed=17`).
3. **Measured local timing benchmark (1 fold x 1 draw, budgets 4 & 8, 13 methods, 343/336, rank-16 MLP, 100-cell mixtures):**
   - Budget 4: `6.409 s` (`13/13` completed, rank `16`, `atlas_pca` PCC `0.5299`, `paired_pca` PCC `0.5045`).
   - Budget 8: `14.118 s` (`13/13` completed, rank `16`, `atlas_pca` PCC `0.7015`, `paired_pca` PCC `0.7133`).
   - Total per fold-draw: `20.527 s` on 16 local CPUs (Windows 11, Python `3.12.15`).
   - Projected Option A double run (`60` fold-draws): `20.53 min` sequential / `1.71 min` parallel (`75%` efficiency); GCP estimate `$0.0222` (`n2-standard-16`), `$0.0238` (`c2-standard-16`), `$0.0323` (`g2-standard-16_l4_gpu`).
   - Projected Option B double run (`70` fold-draws): `23.95 min` sequential / `2.00 min` parallel (`75%` efficiency); GCP estimate `$0.0258` (`n2-standard-16`), `$0.0278` (`c2-standard-16`), `$0.0377` (`g2-standard-16_l4_gpu`).
   - **GPU note:** `sklearn.neural_network.MLPRegressor` (`solver='lbfgs'`) is CPU-only; GPU instances add cost without accelerating sklearn MLP training.
4. **Scientific boundary:** All outputs are strictly synthetic (`real_scientific_claim_eligible = False`). Real B1 RNA was never accessed.

## Utilities and tests

- Command: `.\run.ps1 python -W error -m unittest phase2.production.controls.test_controls_s03 phase2.production.qualification.test_qualification_s04 -v`
- Result: `16/16` passed (`11/11` legacy `test_controls_s03.py` unchanged + `5/5` new `test_qualification_s04.py`) in `23.081 s` with zero warnings treated as errors.
- Benchmark command: `.\run.ps1 python -m phase2.production.qualification.benchmark` (exited `0`, wrote `timing_benchmark.json` and `job_spec.json` under `local/phase2/qualification-s04/`).

## Unresolved dependencies

- Verified real image-only cell-composition estimator for real B1 runs (`composition-s04` / user decision).
- GSE136831 vs GSE250346 biological donor independence remains `unknown`.
- Wave 2 coordinator wiring of `METHOD_IDS_S04`, `SCENARIO_EXTENSIONS_S16_S18`, and `compare_qualification_runs` into `phase2/production/runner/experiment_runner.py` and `scenarios.py` to execute the full 30/35-fold-draw double runs.

## Recommendation

Proceed to Wave 2 integration using local 16-CPU parallel execution (expected ~1.7–2.0 minutes per full Option A/B double run; no GCP GPU required). Wire `METHOD_IDS_S04` as the default qualification method tuple, propagate `pca_basis_sha256` and `atlas_mixture_sha256` from `MethodRunResult.provenance` into runner outputs for `compare_qualification_runs`, and register `SCENARIO_EXTENSIONS_S16_S18` in `scenarios.py`.
