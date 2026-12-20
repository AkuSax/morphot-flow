# Real B1 and GSE136831 Data Adapters Audit (`adapters-s04`)

## Question

Can MorphOT Phase 2 ingest real B1 (GSE250346) and single-cell atlas (GSE136831) artifacts through strict, leak-free adapters that verify cohort structure, gene-panel hashes, row correspondence, and atlas independence status using metadata/header-only inspection — while keeping real B1 RNA outcomes strictly closed by default and hard-blocking premature real modeling?

## Evidence inventory

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | Real B1 metadata-only preflight | `local/phase2/adapters-s04/preflight_report.json` | `measured` | `status="pass_metadata_only"`, `outcomes_loaded=false`, `real_rna_fitted=false`, `data_manifest_sha256="584970bb0e1e6aa95d7b6b54bd189a304d847765b7d15ed30d70c3781863b310"` |
| E2 | B1 v1 & v2 header-only inventory | `phase2/production/adapters/b1_adapter.py` | `measured` | All 15/15 primary IPF+Control samples present in both v1 and v2; 7 IPF + 6 Control donors; exact 28,517 (`v2_retain_b19`) and 26,475 (`v1_exclude_b19`) primary tiles; `B19` `VPREB3` zero-retained (`82` raw, `0` retained) preserved; 4 Other-ILD samples (`B06`, `B12`, `B23`, `B24`) cleanly flagged unresolved |
| E3 | GSE136831 metadata-only adapter | `phase2/production/adapters/atlas_adapter.py` | `measured` | Verified 312,928 cells, 45,947 total genes, 337 extracted genes (`336` exact shared + `CTGF` alias candidate), 78 donors (`32` IPF, `28` Control, `18` COPD); `independence_status="unknown"` strictly enforced (`biological_independence_proven=false`) |
| E4 | Production CLI entry point | `phase2/production/adapters/entry.py` | `measured` | Default closed-outcome mode; `run` hard-blocks (exit code `2`) until all 4 pre-outcome gates pass |
| E5 | Adapter unit test suite | `phase2/production/adapters/test_adapters_s04.py` | `measured` | `11/11` tests passing under `-W error` covering duplicate/reordered/inconsistent IDs, mock-feature rejection, closed-outcome guard, atlas independence guard, header-only readers, real metadata preflight privacy, and real-metadata/synthetic-outcome isolation dry run |

## Assessment

### B1 (GSE250346) verification
- **Header-only safety:** `read_npy_header()` reads only NumPy magic + header metadata (`shape`, `dtype`, `fortran_order`, byte size) and never loads real RNA counts into memory during inventory or preflight.
- **Cohort & tile integrity:** Verified 24 total samples (15 primary IPF+Control, 9 Other ILD) across 19 coded donors (7 IPF, 6 Control, 6 Other ILD). All 15 primary samples pass v1-to-v2 cross-checks on row counts, tile coordinate ordering hashes, and locked 343-gene panel SHA-256 (`ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`).
- **Protocol rule tile counts:** `v2_retain_b19` yields exactly **28,517** primary tiles; `v1_exclude_b19` yields **26,475** primary tiles (`28,517 - 2,042`). `B19` preserves its documented zero-retained `VPREB3` column (`82` raw transcripts below QV 20).
- **Mock-feature rejection:** `RealB1CohortAdapter(allow_mock_features=False)` rejects placeholder/mock/synthetic `feature_source` strings and refuses to load `X.npy` when no verified frozen encoder embedding directory is provided.

### GSE136831 atlas verification
- **Header-only safety:** `read_npz_headers()` reads `.npy` headers inside `.npz` zip archives without decompressing count arrays.
- **Alignment & counts:** 45,947 total genes x 312,928 cells verified against `stream_info.json`; 337 extracted genes cover all 336 exact shared panel genes plus `CTGF` (the `CCN2` alias candidate, kept separate). All 3 `reference-s01` metadata `.gz` files and `GSE136831_RawCounts_Sparse.mtx.gz` are present on disk.
- **Independence invariant:** `GSE136831AtlasAdapter` strictly enforces `independence_status="unknown"` and raises `AtlasIndependenceError` if any caller attempts to upgrade independence status without documented crosswalk evidence.

### Audit: Can `experiment_runner.py` become the real experiment runner without bypassing safeguards?
- **Yes, with Wave 2 wiring (no safeguard bypasses needed):** `experiment_runner.py` already enforces `SealedOutcomeBoundary`, `GuardedCohortLoader`, `PersistentEvaluationController`, `PersistentExposureLedger`, `audit_canonical_identities`, and `verify_disjoint_partitions`.
- **Gaps closed in `adapters-s04`:**
  1. Real B1 v1/v2 inventory, header-only shape/dtype/hash verification, and coded-only redaction.
  2. Real GSE136831 metadata verification and hard `independence_status="unknown"` enforcement.
  3. Default closed-outcome gate (`OutcomeClosedError`) and mock-feature rejection (`MockFeatureRejectedError`).
  4. Real-metadata + synthetic-outcome dry run through `SealedOutcomeBoundary`, `GuardedCohortLoader`, and `run_integrated_synthetic_experiment`.
  5. Production CLI (`entry.py run`) that hard-blocks real outcome modeling until pre-outcome gates pass.
- **Remaining gaps for Wave 2 integration:**
  1. Wiring live provenance capture (actual executing Git commit, dirty status, production source digest, encoder checkpoint digest, live `data_manifest_sha256`) into `ExperimentConfig` and runner outputs (coordinated with `evidence-s04`).
  2. Enforcing `execution_mode` (`"final"` vs `"shortened"`/`"smoke"`) and required vs optional method semantics in `experiment_runner.py` (coordinated with `schedule-s04`).
  3. Replacing placeholder 6-dim RGB features with verified frozen encoder embeddings (e.g., `Midnight-12k`) across all 28,517 primary tiles (`encoder-pilot-s04`).
  4. Adding a verified real outcome-free loading path into `experiment_runner.py` only after human registration review and explicit user protocol approval unlock `entry.py run`.

## Utilities and tests

- `phase2/production/adapters/__init__.py`
- `phase2/production/adapters/b1_adapter.py`: `read_npy_header`, `file_sha256`, `inventory_b1_artifacts`, `RealB1CohortAdapter`, `AdapterValidationError`, `OutcomeClosedError`, `MockFeatureRejectedError`.
- `phase2/production/adapters/atlas_adapter.py`: `read_npz_headers`, `GSE136831AtlasAdapter`, `AtlasIndependenceError`.
- `phase2/production/adapters/preflight.py`: `run_metadata_only_preflight`, `run_real_metadata_synthetic_outcome_dry_run`.
- `phase2/production/adapters/entry.py`: `evaluate_real_run_gates`, CLI (`preflight`, `dry-run`, `run`).
- `phase2/production/adapters/test_adapters_s04.py`: `11/11` passing under `-W error` in `7.766s` via `.\run.ps1 python -W error -m unittest discover -s phase2/production/adapters -p "test_*.py" -v`.

## Unresolved dependencies

- `U1` (`encoder-pilot-s04` / coordinator): Full frozen encoder embeddings (e.g., Midnight-12k 3,072-dim) for all 28,517 primary B1 tiles.
- `U2` (`review-ui-s04` / user): Human blinded registration review of the 288 overlays.
- `U3` (user): Protocol approval (`v2_retain_b19` vs `v1_exclude_b19`, split scheme, acceptable-loss margin, explicit outcome unlock).
- `U4` (authors / user): Documented donor crosswalk or procurement statement for GSE136831 vs GSE250346.
- `U5` (coordinator): 4 deferred Other-ILD raw GEO sample rebuilds (`B06`, `B12`, `B23`, `B24`; ~3.1 GB) if Other-ILD modeling is ever requested.
- `U6` (coordinator): External validation spatial cohort (e.g., S-BSST1410 / E-MTAB-14121).

## Recommendation

Keep real B1 RNA outcomes strictly closed behind `OutcomeClosedError` and `entry.py run` hard gates. Adopt `adapters-s04` as the Wave 2 data-loading and preflight boundary for `experiment_runner.py`, feeding the deterministic `data_manifest_sha256` (`584970bb0e1e6aa95d7b6b54bd189a304d847765b7d15ed30d70c3781863b310`) into live provenance records while preserving `atlas_independence_status="unknown"`.
