# Report: `isolation-s03` — Production Leakage Guards and Exposure Accounting

## Question

How should MorphOT Phase 2 replace the `leakage-s02` synthetic harness guards with reusable production modules that enforce donor canonicalization, 5-axis identity separation, sealed/evaluation outcome boundaries, persistent 4- vs 8-donor / development-wide / atlas exposure accounting, and deterministic perturbation invariance without opening real outcomes or claiming computational proof of biological donor independence?

## Evidence inventory

- `phase2/s03/CONTRACT_S03.md` — v3.0.0 contract defining `isolation-s03` boundaries and protocols.
- `phase2/s03/briefs/isolation-s03.md` — required public interface and acceptance criteria.
- `phase2/production/types.py` — shared `EXPOSURE_OPERATIONS`, `ATLAS_INDEPENDENCE_STATES`, `ExposureTrackerProtocol`, `OutcomeAccessGuardProtocol`, `PairedCohortData`, `AtlasReferenceData`, and `build_base_synthetic_fixture`.
- `phase2/validity/leakage/leakage-s02/audit.py` — prior audit harness (preserved untouched).
- `phase2/integration/linkage.py` — prior exact-match linkage checker (preserved untouched).
- `phase2/production/isolation/` — production implementation (`__init__.py`, `canonical.py`, `exposure.py`, `guards.py`, `perturbation.py`, `test_isolation_s03.py`).

## Assessment

All required `isolation-s03` components are implemented in `phase2/production/isolation/` using offline stdlib and NumPy only:

1. **Canonicalization and 5-axis separation (`canonical.py`):** `canonicalize_donor_id` validates non-empty, whitespace-free, control-free, placeholder-free tokens with Unicode NFC normalization and source-specific namespacing (`<source>:<donor_part>`), rejecting embedded cross-source prefixes while preserving distinct digits and prefixes (`syn_ipf_d01` vs `syn_ipf_d10`, `IPF_01` vs `CTRL_01`). `donor_collision_key` collapses case and `[-_./\s]+` separators for collision checks. `audit_canonical_identities` enforces unique `row_id`, consistent sample-to-`(donor, source, slide)` ownership, optional namespace separation across `row_id`/`sample`/`donor`, within-source and cross-source collision rejection, and crosswalk ambiguity detection. It sets `atlas_independence_status` to `"unknown"` unless a complete crosswalk and non-empty `crosswalk_evidence` are supplied, and always keeps `biological_independence_proven=False`. `verify_disjoint_partitions` rejects exact and alias-normalized donor overlaps across partitions (`PartitionOverlapError`).
2. **Sealed outcome boundary (`guards.py`):** `SealedOutcomeBoundary` implements `OutcomeAccessGuardProtocol`, stores read-only private copies of `X` and `Y_counts`, gates `training_view` behind `EXPOSURE_OPERATIONS` and `ledger.record_exposure(...)`, returns outcome-free `PairedCohortData` (`Y_counts=None`) from `query_view`, and restricts `scoring_outcomes` for sealed donors unless both `is_sealed_stage4=True` and `stage4_authorized=True`. Undeclared purposes raise `UndeclaredAccessError`.
3. **Persistent exposure ledger (`exposure.py`):** `PersistentExposureLedger` implements `ExposureTrackerProtocol`, enforces 4-donor and 8-donor budgets independently per `(run_key, budget)` across all 8 `EXPOSURE_OPERATIONS`, rejects sealed donors (including normalized aliases), tracks cumulative development-wide paired exposure and separate atlas donor exposure, and persists canonical JSON with SHA-256 integrity verification and full event-replay validation on `load()` and `validate()`.
4. **Deterministic perturbation suite (`perturbation.py`):** `run_perturbation_suite` verifies all 11 required checks: evaluation RNA perturbation, sealed RNA perturbation, unselected training donor RNA perturbation, duplicate donor across multiple samples, duplicate `row_id`/sample conflict rejection, misordered rows, gene permutation, missing/placeholder/whitespace donor metadata, atlas overlap, case/punctuation identifier collisions, and cross-source alias collisions.

During validation, our `atlas_overlap` check caught an upstream bug in coordinator-owned `phase2/production/types.py`: `build_base_synthetic_fixture` uses `np.full(n, "synthetic_spatial_b1", dtype=str)` and `np.full(n, "synthetic_atlas_gse136831", dtype=str)`, which NumPy truncates to `<U1` (`"s"`), making both cohorts share the same source string `"s"`. `perturbation.py` uses explicit distinct `"spatial"` and `"atlas"` source labels for that synthetic overlap check, and the bug is logged as an unresolved dependency for the coordinator.

## Utilities and tests

- Public exports in `phase2/production/isolation/__init__.py`: `IdentityCollisionError`, `PartitionOverlapError`, `ExposureBudgetError`, `UndeclaredAccessError`, `canonicalize_donor_id`, `donor_collision_key`, `audit_canonical_identities`, `verify_disjoint_partitions`, `SealedOutcomeBoundary`, `PersistentExposureLedger`, and `run_perturbation_suite`.
- Focused test command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/isolation -p "test_*.py" -v`
- Result: 17 tests passed, 0 failures, 0 warnings.
- Handoff check: `.\run.ps1 python -m phase2.s03.handoff_s03 check isolation-s03`.

## Unresolved dependencies

- Coordinator (`coord-s03`): fix `np.full(..., dtype=str)` truncation in `phase2/production/types.py` (`build_base_synthetic_fixture`, lines 681 and 725) so `cohort.source` and `atlas.source` preserve full names instead of `"s"`.
- External / authors: real biological donor independence between the spatial cohort and single-cell atlas remains `"unknown"` until documented crosswalk evidence is supplied; computational isolation never proves biological independence.
- Integration (`coord-s03`): wire `SealedOutcomeBoundary` and `PersistentExposureLedger` into `phase2/production/runner/`.

## Recommendation

Proceed to Wave 2 integration and runner wiring using `SealedOutcomeBoundary`, `PersistentExposureLedger`, and `verify_disjoint_partitions` as mandatory guards, fix the `dtype=str` truncation in `phase2/production/types.py` before full cross-source fixture audits, and preserve `atlas_independence_status="unknown"` until verified crosswalk evidence exists.
