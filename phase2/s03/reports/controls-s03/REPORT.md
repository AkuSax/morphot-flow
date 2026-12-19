# Competitive Baselines and Scientific Controls (`controls-s03`)

Status: **complete** (production implementation and synthetic unit validation only; no real B1 RNA outcomes opened, no optimal transport or flow matching introduced, no private identifiers committed).

## Question

Can the Phase 2 production benchmark reliably distinguish transferable molecular morphology and genuine single-cell atlas supervision from trivial mean offsets, low-level image density shortcuts, RNA-derived composition leakage, generic subspace regularization, spatial misregistration, or tile-pairing artifacts?

## Evidence inventory

| Source | Scope | Class | Notes |
|---|---|---|---|
| `phase2/s03/CONTRACT_S03.md` | Production contract v3.0 | `measured` | Write boundaries, array shapes, weighting, and `s03` handoff rules. |
| `phase2/s03/briefs/controls-s03.md` | Assignment specification | `measured` | Defines all 12 required baselines/controls and scientific guards. |
| `phase2/models/__init__.py` | Baseline predictors | `measured` | Reused directly for unweighted `mean`, `ridge`, and `mlp` fits. |
| `phase2/design/__init__.py` | Evaluation endpoint | `measured` | Reused `phase2.design.score` for per-donor `pcc`, `mse`, and `n_degenerate`. |
| `phase2/production/transforms/` | Normalization & PCA | `measured` | Composed `align_and_project_panel`, `normalize_counts_10k_log1p`, `compute_hierarchical_tile_weights`, `determine_common_feasible_rank`, `fit_paired_pca`, `fit_atlas_assisted_pca`, and `FeatureScaler`. |
| `phase2/production/atlas/` | Atlas mixtures & shuffles | `measured` | Composed `sample_atlas_mixtures`, `make_global_gene_shuffle_control`, and `make_abundance_stratified_gene_shuffle_control`. |
| `phase2/validity/challenge/challenge-s02/REPORT.md` | Adversarial concerns | `measured` | Addressed `C05` (density/composition shortcuts), `C06` (atlas exploitation), `C09` (registration shifts), and `C12` (missing negative controls). |

## Assessment

All 12 required comparison and negative-control entries are registered in `SCIENTIFIC_CONTROL_SPECS` (with `alternative_explanation_tested`, `weakens_morphology_claim_if`, `weakens_atlas_claim_if`, and `unsupported_interpretation`) and executed through `run_comparison_matrix`:

1. `training_mean`: Constant baseline reusing `phase2.models.fit_predict("mean", ...)` when unweighted or hierarchical weighted mean otherwise; yields `0.0` PCC on variable genes.
2. `low_level_image_density`: Strict image-only summary feature baseline (stain/intensity/texture/foreground stats); returns `"unresolved_dependency_missing_low_level_density"` when absent.
3. `image_cell_composition`: Hard-guarded by `validate_composition_source`, rejecting any RNA-derived, unverified, or missing `composition_source` (`ValueError`) and rejecting RNA-derived provenance flags. When no image-only estimator is supplied (`image_composition=None`), returns `"unresolved_dependency_missing_image_only_estimator"` without substitution.
4. `frozen_embedding_ridge`: Standardized Ridge baseline with fixed `alpha=1.0` reusing `phase2.models.fit_predict("ridge", ...)` when unweighted.
5. `frozen_embedding_mlp`: Standardized MLP baseline (`(16,)`, `tanh`, `lbfgs`, fixed seed) reusing `phase2.models.fit_predict("mlp", ...)`.
6. `knn5_cosine`: 5-NN cosine retrieval on `FeatureScaler`-standardized training embeddings with deterministic stable row-order tie-breaking and zero-norm protection without `NaN` or division warnings.
7. `paired_pca`: Weighted paired-only PCA basis at the shared common feasible rank `K <= pca_rank` with `mu_paired` reconstruction.
8. `atlas_pca`: 50/50 separately-centered atlas-assisted PCA at identical common rank `K`, predictor capacity, hyperparameters, `model_seed`, and `mu_paired` reconstruction.
9. `gene_shuffled_atlas_pca`: Supports both global deranged gene shuffle and abundance-stratified shuffle (with optional `fixed_low_detection_genes` in `own_stratum` or `held_fixed` modes) preserving identical mixture cell membership and row totals.
10. `lineage_stratified_atlas_pca`: Balanced multi-lineage atlas mixtures testing sensitivity to `GSE136831`'s 68–77% myeloid predominance.
11. `within_slide_permutation`: Strict within-sample (or within-slide) derangement of training image-to-RNA pairing preserving group expression marginals.
12. `spatial_registration_sensitivity`: Grid/boundary-flux shift sensitivity control (`±2 µm`, `±4 µm`, `±54.4 µm` on a `54.4 µm` pitch) applied strictly to training rows without touching evaluation RNA.

## Utilities and tests

- `phase2/production/controls/baselines.py`: `SCIENTIFIC_CONTROL_SPECS`, `METHOD_IDS`, `ControlSpec`, `validate_composition_source`, predictor functions, `permute_within_sample_rows`, and `shift_spatial_registration_rows`.
- `phase2/production/controls/matrix.py`: `MethodRunResult`, `PCA_METHODS`, and `run_comparison_matrix`.
- `phase2/production/controls/__init__.py`: Public package exports.
- `phase2/production/controls/test_controls_s03.py`: `11` deterministic offline `unittest` tests run under `-W error`.

Commands:

```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/production/controls -p "test_*.py" -v
.\run.ps1 python -m phase2.s03.handoff_s03 check controls-s03
```

## Unresolved dependencies

1. **Image-only cell-composition estimator (`user`/`coordinator`, blocking composition baseline on real B1):** No verified image-only estimator is currently available; `image_cell_composition` remains explicitly `"unresolved_dependency_missing_image_only_estimator"`.
2. **Real low-level image density features (`features-s03`, non-blocking for unit suite):** Real B1 stain/intensity/texture features are produced by the feature extraction stream.
3. **`GSE136831` biological donor independence (`authors`, blocking confirmatory atlas claims):** Remains `unknown`.

## Recommendation

Integrate `phase2.production.controls` into the coordinator's end-to-end `s03` production runner (`coord-s03`) and execute the Wave 3 adversarial suite (`challenge-s03`) against `run_comparison_matrix`. Keep `image_cell_composition` explicitly marked unresolved on real B1 until an image-only estimator is verified, and keep `ConvergenceWarning` handling narrow inside `predict_frozen_embedding_mlp` so all other warnings fail loudly under `-W error`.
