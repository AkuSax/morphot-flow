# Worker Brief: `transforms-s03` — Production RNA Preprocessing and PCA

- **Run ID:** `transforms-s03` (Priority: P0, Wave 1)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/EXPERIMENT.md`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/transforms/` (`__init__.py`, `rna.py`, `pca.py`, `serialization.py`, `test_transforms_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/transforms-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/transforms-s03/`

## Objective

Implement reusable, deterministic production RNA panel alignment, `10,000`-count + `log1p` normalization, training-only feature/target centering & scaling, hierarchical-weighted paired PCA, 50/50 assay-weighted atlas-assisted PCA, projection/reconstruction, and provenance-bound serialization. **Never fit on real B1 outcome data.**

## Required Public Production Interface (`phase2/production/transforms/__init__.py`)

Export:
1. `PanelProjection` & `align_and_project_panel(source_counts, source_genes, target_genes, *, alias_map=None, documented_zero_retained=()) -> PanelProjection`:
   - Validates ordered gene identities (`validate_gene_sequence`), supporting the locked `343`-gene spatial panel (`LOCKED_PANEL_SHA256`) and projection onto the `336` exact shared genes (`load_reference_panels()`).
   - Alias handling is **explicit and configurable** (`alias_map: Mapping[str, str] | None`, default `{}`):
     - Rejects ambiguous aliases (two source genes mapping to the same target gene, or an alias colliding with an already-present target gene!), duplicate genes, case-fold collisions, missing target genes, and silent column reordering (columns are indexed explicitly by verified gene identity, and any unexpected permutation without explicit alignment request raises `ValueError` when `require_exact_order=True`).
   - Preserves documented zero-retained genes (e.g. `VPREB3` on `B19` / `syn_sB19`) without dropping them or flagging them as missing targets, recording `zero_retained_present`.
2. `NormalizationResult` & `normalize_counts_10k_log1p(counts, genes, *, target_total=10_000.0) -> NormalizationResult`:
   - Validates nonnegative finite count matrix `[N, G]`.
   - Identifies `zero_total_mask = (row_totals == 0)` (`n_zero_total = int(zero_total_mask.sum())`).
   - For positive-total rows: `Y_norm = np.log1p(target_total * counts / row_totals[:, None])`.
   - For zero-total rows: explicitly sets `Y_norm[zero_total_mask] = 0.0` with **no** `NaN`, `Inf`, or division-by-zero warnings under `-W error`, and reports `zero_total_mask` and `row_totals` explicitly.
3. `FeatureScaler`: training-only centering and unit-variance scaling (`fit(X_train, *, train_donors, allowed_train_donors, sample_weight=None, exposure_tracker=None)`, `transform(X)`), handling zero-variance columns safely (`scale=1.0` where `std == 0`) so constant columns never yield `NaN`/`Inf`.
4. `FittedPCABasis` & `determine_common_feasible_rank(Y_paired_centered, w_paired, Y_atlas_centered=None, w_atlas=None, *, max_rank=16, svd_tol=1e-10) -> int` & `fit_paired_pca(...)` & `fit_atlas_assisted_pca(...)`:
   - Follows `phase2/EXPERIMENT.md` lines 36–49 strictly:
     - **Guard against evaluation RNA leakage:** `fit_*` requires `paired_donors` (per row) and `allowed_train_donors` (permitted `k`-donor set). If any row's donor is outside `allowed_train_donors`, raise `ValueError("non-training donor RNA prohibited in transform fit")`! If `access_guard: OutcomeAccessGuardProtocol` is passed, call `authorize_outcome_access(purpose="pca", requested_donors=unique_donors)`; if `exposure_tracker: ExposureTrackerProtocol` is passed, call `record_exposure(operation="pca", paired_donors=unique_donors, atlas_donors=unique_atlas_donors)`.
     - **Paired weights:** Accepts hierarchical tile weights `w_paired` (`sum == 1.0` over non-zero-total training tiles; zero-total tiles excluded or zero-weighted explicitly and documented) so paired centering mean `mu_paired = sum_i w_i y_i` and weighted covariance `C_paired = sum_i w_i (y_i - mu_paired)(y_i - mu_paired)^T` are invariant to sample tile duplication!
     - **Atlas weighting (documented separately):** Computes separate atlas mean `mu_atlas = sum_j w_atlas_j a_j` (supporting uniform-over-balanced-mixtures or equal-group-donor mixture weights, normalized to `sum(w_atlas) == 1.0`) and atlas covariance `C_atlas = sum_j w_atlas_j (a_j - mu_atlas)(a_j - mu_atlas)^T`. Forms combined 50/50 covariance `C_joint = 0.5 * C_paired + 0.5 * C_atlas` (or equivalent stacked `[sqrt(0.5 * w_paired) * (Y_p - mu_p); sqrt(0.5 * w_atlas) * (Y_a - mu_a)]` SVD with deterministic sign convention on singular vectors so output is 100% deterministic across platforms!).
     - **Common feasible rank:** Supports target rank `16`; when `paired` and `atlas` arms are compared, computes `effective_rank = min(requested_rank, rank_paired, rank_atlas_or_joint, n_genes)` and fits **both** competing arms at the exact same `effective_rank` with identical `mu_paired` reconstruction mean and target gene scaling!
     - **Projection and reconstruction:** `project(Y_norm) -> scores [N, K]` (`(Y_norm - mu_paired) @ components.T`) and `reconstruct(scores) -> Y_hat [N, G]` (`scores @ components + mu_paired`).
5. `serialize_transform(obj) -> str` / `save_transform(obj, path)` / `load_transform(path, *, expected_genes=None, expected_fit_scope=None, expected_panel_sha256=None)`:
   - Serializes pure JSON (no pickle!) containing `schema_version`, `transform_kind`, `genes`, `panel_sha256`, `fit_scope` (`allowed_train_donors_sha256`, `n_train_donors`, `n_train_rows`, `split_fold_draw_id`), `weighting_scheme`, `effective_rank`, `requested_rank`, `mu_paired`, `components`, `provenance`, and `payload_sha256`.
   - Rejects tampered payloads, wrong gene order, mismatched panel SHA-256, incompatible rank/dimensions, or cross-fold/cross-draw reuse (`expected_fit_scope` mismatch)!

## Required Mathematical & Edge-Case Tests (`test_transforms_s03.py`)

Test against direct small-matrix reference calculations (`np.cov` / explicit eigendecomposition) and test:
- Constant genes, zero-total rows, rank-deficient matrices (`rank < 16` common-rank fallback), duplicate samples (tile-duplication invariance under hierarchical weights), highly unequal tile counts, unseen evaluation values, missing genes, alias collisions (`CTGF -> CCN2` valid vs colliding/ambiguous rejected), float64/float32 precision, determinism (SVD sign canonicalization), JSON serialization/reload & incompatible reuse rejection, and evaluation-RNA perturbation invariance (perturbing held-out donor RNA before pipeline slice never changes fitted transforms).

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/transforms -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check transforms-s03`
