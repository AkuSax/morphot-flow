# Worker Brief: `controls-s03` — Competitive Baselines and Scientific Controls

- **Run ID:** `controls-s03` (Priority: P0, Wave 2)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/models/__init__.py`, `phase2/design/__init__.py`, `phase2/EXPERIMENT.md`, `phase2/validity/challenge/challenge-s02/REPORT.md`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/controls/` (`__init__.py`, `baselines.py`, `matrix.py`, `test_controls_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/controls-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/controls-s03/`

## Objective

Implement the production benchmark and negative-control suite required to distinguish transferable molecular morphology and genuine atlas supervision from trivial density, composition, permutation, misregistration, or subspace-regularization explanations. Reuse `phase2.models.fit_predict` and `phase2.design.score` wherever compatible, and compose cleanly with `phase2.production.transforms` and `phase2.production.atlas` (or standalone numpy arrays when called directly). **Do not introduce optimal transport, flow matching, or complex architectures. Use small synthetic fixtures only.**

## Required 12-Method Comparison Matrix (`phase2/production/controls/__init__.py`)

Export `SCIENTIFIC_CONTROL_SPECS` (structured registry documenting for every one of the 12 methods/controls: `method_id`, `alternative_explanation_tested`, `weakens_morphology_claim_if`, `weakens_atlas_claim_if`, `unsupported_interpretation`), `MethodRunResult`, and `run_comparison_matrix(...)` supporting all 12 required entries:

1. `training_mean`: Training-mean predictor (weighted or unweighted per configuration, reusing/compatible with `phase2.models.fit_predict("mean", ...)`).
2. `low_level_image_density`: Ridge/MLP trained **strictly** on low-level image-only summary features (`low_level_density`: stain/intensity/texture/foreground-density stats; never RNA-derived!).
3. `image_cell_composition`: Image-derived cell-composition baseline **only** when a valid image-only composition estimator is supplied (`image_composition is not None` and `composition_source == "image_only_verified"`).
   - **Hard guard:** Explicitly reject (`ValueError`) any RNA-derived composition features (`composition_source` containing `"rna"` or unverified) and prevent evaluation RNA from ever entering composition generation! When no real image-only composition estimator exists (the current real-B1 status), return structured status `"unresolved_dependency_missing_image_only_estimator"` rather than silently substituting density or RNA!
4. `frozen_embedding_ridge`: Direct frozen-embedding Ridge regression (`phase2.models.fit_predict("ridge", ...)` / sample-weighted Ridge with fixed `alpha`).
5. `frozen_embedding_mlp`: Direct frozen-embedding MLP (`phase2.models.fit_predict("mlp", ...)` with fixed architecture/seed).
6. `knn5_cosine`: Five-nearest-neighbor cosine similarity retrieval in training-standardized frozen-embedding space (`k=5`, deterministic tie-breaking by training row order, handling zero-norm vectors safely without NaN).
7. `paired_pca`: Paired-only rank-`K` (`K <= 16` common feasible rank) PCA basis + frozen-embedding MLP/Ridge score predictor -> `scores @ components + mu_paired` reconstruction.
8. `atlas_pca`: Atlas-assisted 50/50 PCA basis (at exact same common rank `K`, exact same predictor capacity/architecture/hyperparameters/seed, and `mu_paired` reconstruction) + frozen-embedding predictor.
9. `gene_shuffled_atlas_pca`: Same as `atlas_pca` using gene-shuffled atlas mixtures (supporting both global deranged gene shuffle and abundance-stratified gene shuffle while keeping mixture cell membership identical).
10. `lineage_stratified_atlas_pca`: Same as `atlas_pca` using lineage-stratified atlas mixtures (testing sensitivity to `GSE136831`'s 68–77% myeloid predominance).
11. `within_slide_permutation`: Within-sample / within-slide image-to-RNA tile permutation control on training rows (destroys spatial patch-to-RNA pairing within each training sample while preserving sample-level expression marginals).
12. `spatial_registration_sensitivity`: Spatial registration offset control shifting tile-to-RNA pairing on a `54.4 µm` grid / simulated `±2 µm` and `±4 µm` boundary-flux perturbation (`registration_shift_control`) without touching evaluation RNA for offset selection.

## Scientific & Engineering Requirements

- Preserve identical donor splits, matched draws, eligible non-zero-total training tiles, fixed hyperparameters (avoiding unnecessary tuning exposure), and comparable model capacity (`hidden_layer_sizes`, `alpha`, `effective_rank`, `model_seed`) across `paired_pca` and `atlas_pca` arms.
- Preserve `phase2.design.score` within-sample gene PCC endpoint, reporting per-donor `pcc`, `mse`, `n_degenerate`, plus `n_zero_total_train_excluded` and `n_zero_total_eval_excluded`, handling constant truth (`excluded from PCC`) and constant predictions (`0.0` PCC contribution for variable truth) consistently.
- Verify deterministic execution across repeated runs and verify evaluation-RNA perturbation invariance.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/controls -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check controls-s03`
