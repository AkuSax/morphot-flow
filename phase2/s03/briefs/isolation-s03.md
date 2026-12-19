# Worker Brief: `isolation-s03` — Production Leakage Guards and Exposure Accounting

- **Run ID:** `isolation-s03` (Priority: P0, Wave 1)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/validity/leakage/leakage-s02/audit.py`, `phase2/integration/linkage.py`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/isolation/` (`__init__.py`, `canonical.py`, `exposure.py`, `guards.py`, `perturbation.py`, `test_isolation_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/isolation-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/isolation-s03/`
- **Preserve untouched:** `phase2/validity/leakage/leakage-s02/` and `phase2/integration/linkage.py`.

## Objective

Build production donor identifier canonicalization, 5-axis identity separation (`donor`, `sample`, `source`, `slide`, `tile`), sealed-outcome boundary protection, persistent 4-donor / 8-donor / development-wide / atlas donor exposure accounting, and deterministic perturbation invariance tests. Coordinate seamlessly with `schedule-s03` and `transforms-s03` by implementing `ExposureTrackerProtocol` and `OutcomeAccessGuardProtocol` from `phase2.production.types`.

## Required Public Production Interface (`phase2/production/isolation/__init__.py`)

Export:
1. `IdentityCollisionError(ValueError)` & `PartitionOverlapError(ValueError)` & `ExposureBudgetError(ValueError)` & `UndeclaredAccessError(PermissionError)`
2. `canonicalize_donor_id(raw_id: str, *, source: str) -> str` & `audit_canonical_identities(records: Sequence[Mapping[str, str]], *, crosswalk: Mapping[tuple[str, str], str] | None = None) -> dict[str, Any]`:
   - Canonicalizes donor identifiers using documented source-specific rules (trimming check, Unicode NFC normalization, case-folding + separator normalization `[-_./\s]+` collision key while preserving legitimate distinct digits/prefixes such as `syn_ipf_d01` vs `syn_ipf_d10` and `IPF_01` vs `CTRL_01`!).
   - Detects whitespace padding, case collisions (`Donor_01` vs `donor_01`), punctuation collisions (`Donor-01` vs `Donor_01`), placeholder tokens, and cross-source namespace collisions (`spatial:D01` vs `atlas:d-01`).
   - Rejects ambiguous mappings (two distinct raw IDs within a source collapsing to the same collision key, or a crosswalk mapping one raw ID to two canonical subjects) while preserving legitimate distinct identifiers.
   - Enforces strict distinctness across the 5 identity axes (`donor`, `sample`, `source`, `slide`, `row_id`/`tile`): e.g. rejects any sample mapped to multiple donors/slides/sources, duplicate `row_id`s, or a `row_id` colliding with a `donor`/`sample` identifier namespace when required.
   - Distinguishes `"unknown"` biological atlas independence (`biological_independence_proven=False`) from documented crosswalk donor separation (`"documented_disjoint"` requires non-empty `evidence` and complete bijective/validated crosswalk).
3. `verify_disjoint_partitions(partitions: Mapping[str, Sequence[str]], *, source: str = "spatial") -> dict[str, tuple[str, ...]]`:
   - Checks canonical + collision-normalized donor disjointness across arbitrary prohibited partitions (`train`, `inner_val`, `outer_eval`, `sealed`, `prohibited_atlas`) and raises `PartitionOverlapError` on any exact or normalized alias overlap!
4. `SealedOutcomeBoundary` (implements `OutcomeAccessGuardProtocol`):
   - Wraps `PairedCohortData`, holding `Y_counts` privately.
   - `training_view(allowed_train_donors: Sequence[str], *, declared_operation: str, ledger: PersistentExposureLedger, budget: int)`: validates `declared_operation in EXPOSURE_OPERATIONS`, blocks sealed/eval/undeclared donors, records exposure in `ledger`, and returns `(X_train, Y_train, meta)` ONLY for `allowed_train_donors`.
   - `query_view(query_donors: Sequence[str])`: returns `PairedCohortData.without_outcomes()` (`Y_counts=None`) so prediction paths physically receive no outcomes.
   - `scoring_outcomes(eval_donors: Sequence[str], *, is_sealed_stage4: bool = False, stage4_authorized: bool = False)`: blocks sealed donor outcomes unless `is_sealed_stage4=True` and `stage4_authorized=True`, and rejects undeclared access (`UndeclaredAccessError`).
5. `PersistentExposureLedger` (implements `ExposureTrackerProtocol`):
   - Tracks paired donor exposure across all 8 required operations (`EXPOSURE_OPERATIONS` in `phase2.production.types`: `model_fitting`, `preprocessing`, `pca`, `feature_selection`, `hyperparameter_selection`, `early_stopping`, `cross_sample_normalization`, `protocol_selection`).
   - Enforces the **4-donor budget** (`budget=4`) across **every** applicable operation within a `(fold, draw)` scope (e.g., if `preprocessing` or `early_stopping` or `hyperparameter_selection` touches a 5th paired donor, raises `ExposureBudgetError` immediately!).
   - Enforces the **8-donor budget** (`budget=8`) separately within its `(fold, draw)` scope.
   - Tracks cumulative **development-wide paired exposure** across folds/draws/protocol selections separately from within-run `(fold, draw, budget)` exposure.
   - Tracks **atlas donor exposure** separately along with `atlas_independence_status`.
   - Persists to JSON with SHA-256 integrity digest (`save(path)` / `load(path)` / `validate()`), detecting tampered or inconsistent ledger records.
6. `run_perturbation_suite(pipeline_fn, cohort: PairedCohortData, atlas: AtlasReferenceData, ...) -> dict[str, Any]`:
   - Deterministic perturbation verifier testing that **changing evaluation RNA** (or sealed RNA, or unselected training donor RNA) produces **bit-identical** fitted preprocessing parameters, PCA basis, training inputs, selected hyperparameters, model parameters, and pre-scoring predictions, plus testing duplicate donors, duplicate samples, misordered rows, gene permutations, missing donor metadata, atlas overlap, identifier collisions, and cross-source aliases.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/isolation -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check isolation-s03`
