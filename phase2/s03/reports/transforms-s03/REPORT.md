# `transforms-s03` — Production RNA Preprocessing and PCA

## Question

Can MorphOT Phase 2 replace ad-hoc preprocessing with reusable, deterministic, leakage-guarded production transforms for RNA panel alignment (`343 -> 336`), `10,000`-count + `log1p` normalization, training-only feature scaling, hierarchical-weighted paired PCA, 50/50 separately-centered atlas-assisted PCA, and provenance-bound JSON serialization without opening real B1 RNA outcomes?

## Evidence inventory

- `phase2/s03/CONTRACT_S03.md` (v3.0.0 contract and write-boundary specification)
- `phase2/s03/briefs/transforms-s03.md` (workstream requirements and edge-case matrix)
- `phase2/production/types.py` (shared validators, `load_reference_panels()`, `LOCKED_PANEL_SHA256`, `OutcomeAccessGuardProtocol`, `ExposureTrackerProtocol`, `build_base_synthetic_fixture()`)
- `phase2/EXPERIMENT.md` lines 36–49 (paired-only vs atlas-assisted PCA specification)
- New production modules in `phase2/production/transforms/`:
  - `__init__.py`
  - `rna.py`
  - `pca.py`
  - `serialization.py`
  - `test_transforms_s03.py`

## Assessment

All required public interfaces and invariants are implemented and verified on synthetic data:

1. **Panel alignment & alias guards (`rna.py`):** `align_and_project_panel` validates ordered gene lists via `validate_gene_sequence`, projects the locked `343`-gene spatial panel onto the `336` exact shared panel, rejects duplicate genes, case-fold collisions, ambiguous or colliding aliases, missing target genes, and silent column reordering (when `require_exact_order=True`), while preserving documented zero-retained genes (`VPREB3`).
2. **Normalization (`rna.py`):** `normalize_counts_10k_log1p` validates nonnegative finite integer count matrices, maps positive-total rows to `log1p(10_000 * counts / row_total)`, maps zero-total rows deterministically to `0.0`, and reports `zero_total_mask` and `row_totals` with zero NaNs, Infs, or warnings under `-W error`.
3. **Training-only scaling (`rna.py`):** `FeatureScaler` enforces `allowed_train_donors`, notifies `OutcomeAccessGuardProtocol` and `ExposureTrackerProtocol`, handles zero-variance columns safely (`scale=1.0`), and rejects non-training donors.
4. **Weighted PCA & common feasible rank (`pca.py`):** `fit_paired_pca` and `fit_atlas_assisted_pca` implement hierarchical tile weighting (`equal_group_donor_sample_tile`), separate paired/atlas centering (`mu_paired`, `mu_atlas`), 50/50 joint covariance SVD with deterministic largest-magnitude sign canonicalization, automatic common-feasible-rank fallback below rank `16`, and `mu_paired` projection/reconstruction. Direct small-matrix `np.linalg.eigh` reference tests match to `< 1e-11`.
5. **Provenance-bound JSON serialization (`serialization.py`):** Pure JSON (`schema_version="s03.transform.v1"`, no pickle) binds `payload_sha256`, `panel_sha256`, ordered `genes`, `fit_scope`, and `provenance`. Tampered payloads, wrong gene order, mismatched panel hashes, and cross-fold/cross-draw reuse are rejected explicitly.

## Utilities and tests

- Focused suite command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/transforms -p "test_*.py" -v`
- Result: `12/12` tests passed in `0.395s` with zero failures and zero warnings.
- Covered edge cases: locked `343 -> 336` projection with `VPREB3`, valid alias (`CTGF -> CCN2`) vs colliding/ambiguous aliases, duplicate/case-fold/missing genes, silent reordering, zero-total rows, invalid counts, constant features/genes, rank-deficient common-rank fallback (`rank < 16`), exact tile-duplication invariance, unequal tile counts, float32 vs float64 precision, SVD sign determinism, evaluation-donor rejection, evaluation-RNA perturbation invariance, and JSON round-trip/tamper/reuse rejection.

## Unresolved dependencies

- User approval of any non-empty production `alias_map` (defaults to `{}`) and atlas donor-independence / mixture-weighting assumptions prior to the January 20 real experiment.
- Downstream integration into `phase2/production/runner/` (`coord-s03`), `phase2/production/controls/` (`controls-s03`), and `phase2/production/challenge/` (`challenge-s03`).

## Recommendation

Accept `transforms-s03` for Wave 1 sealing after coordinator review and wire its exported API into `controls-s03`, `runner`, and `challenge-s03`. Keep real B1 RNA outcomes closed until final protocol approval.
