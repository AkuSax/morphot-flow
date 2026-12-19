# Unified Receipt Integrity and Reporting Accuracy (`integrity-s03`)

## Question

Can a single offline, read-only verification command deeply verify all Phase 2 receipt generations (`feasibility`, `validity-s01`, `validity-s02`, and `s03`)—including superseded shared-directory `feasibility-s01` runs, clean `--no-local` clones, and the `panel-s01` provenance attestation—and accurately distinguish exact array equality from floating-point tolerance in the 20-sample protocol v2 reconstruction reporting?

## Evidence inventory

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | Live unified verification report | `local/phase2/integrity-s03/unified_report.json` | `measured` | `18/18` historical receipts pass deep artifact integrity; `17/18` pass Git provenance (`panel-s01` gap preserved); `3/3` superseded `feasibility-s01` runs resolved to `ec5bcec` |
| E2 | Preserved `panel-s01` attestation | `phase2/validity/provenance/provenance-s02/PROVENANCE_ATTESTATION.json` | `measured` | Present, valid, unchanged; records unreachable `0dbd8ae` replaced by `5439ba6` |
| E3 | Local protocol v2 reconstruction JSONs | `local/phase2/panel-s02/` | `measured` | `20/20` exact `Y` (`19` `exact_v1`, `1` `v1_plus_zero_VPREB3`), `20/20` exact `X`/rows/coords/discrete peak, `0/20` bitwise-identical float registration correlation diagnostics (`max_abs_diff = 3.391e-9 <= 1e-6`) |
| E4 | Additive reporting addendum | `phase2/s03/reports/integrity-s03/RECONSTRUCTION_REPORTING_ADDENDUM.md` | `measured` | Clarifies `panel-s02` "bit-for-bit" / `Reg exact` phrasing without modifying historical reports |

## Assessment

1. **Unified deep receipt verification:** `phase2.production.integrity.unified_verifier` consolidates verification across `phase2/feasibility/receipts/`, `phase2/validity/receipts/` (`s01` and `s02`), and `phase2/s03/receipts/` (dual-directory `production/<role>` + `s03/reports/<run>`). Every receipt undergoes duplicate-key-rejecting JSON parsing, strict schema validation, run identity check, contract SHA-256 verification, `findings.json` status agreement, and complete bidirectional CRLF-normalized SHA-256 inventory validation.
2. **Automatic seal-commit resolution:** Shared-directory `recovery-s01`, `reconstruction-s01`, and `reference-s01` are detected as `live_tree_superseded=True` when the live directory contains `s02` findings, automatically resolved to their single Git seal commit (`ec5bcec`), and verified against that immutable Git tree.
3. **Artifact integrity vs Git provenance:** Both booleans are reported separately (`artifact_integrity_pass` vs `git_provenance_pass`). In both the live repo and clean `--no-local` clones (where `0dbd8ae` is absent from `.git/objects`), `panel-s01` passes artifact integrity (`True`), flags `git_provenance_pass=False`, and validates `PROVENANCE_ATTESTATION.json`. Passing `--strict-provenance` exits non-zero on any provenance gap.
4. **Reconstruction reporting accuracy:** Across all 20 locally reconstructed samples, `Y`, `X`, `row_id`, `tile_coords`, `tile_totals`, and discrete registration peaks `(dx_um, dy_um)` are exact (`20/20`). Only floating-point registration correlation diagnostics differ slightly (`0/20` bitwise identical; `reg_max_abs_diff` in `[9.685e-10, 3.391e-9]`, well below `1e-6`).

## Utilities and tests

- `phase2/production/integrity/unified_verifier.py`: CLI and Python API (`verify_single_receipt`, `verify_all_receipts`, `discover_s03_runs`, `check_panel_s01_attestation`).
- `phase2/production/integrity/reconstruction_addendum.py`: `classify_array_comparison(a, b, atol=1e-6)` and `summarize_reconstruction_discrepancy(panel_dir)`.
- `phase2/production/integrity/test_integrity_s03.py`: `9` stdlib `unittest` cases passing with `-W error`.
- Historical receipts, reports, attestations, and audit directories were kept strictly read-only.

## Unresolved dependencies

- `panel-s01` retains its documented unreachable `base_commit` (`0dbd8ae`) provenance gap; do not rewrite Git history or edit sealed receipts.
- Coordinator sealing of the `10` `s03` receipts is pending completion of Waves 1–3; `--require-s03-count 10` will verify the complete set once sealed.
- Four Other-ILD samples (`B06`, `B12`, `B23`, `B24`) remain unresolved due to missing raw local files.

## Recommendation

Adopt `.\run.ps1 python -m phase2.production.integrity.unified_verifier --require-s03-count 10` as the final Phase 2 sealing gate (omitting `--strict-provenance` only for the attested `panel-s01` gap, or inspecting `summary.provenance_gaps == ["panel-s01"]` explicitly), and use `classify_array_comparison` for all future array-equality reporting claims.
