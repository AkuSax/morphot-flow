# Brief: provenance (`provenance-s02`)

Read `AGENTS.md`, `phase2/validity/CONTRACT_S02.md`, `phase2/validity/handoff.py`, `phase2/b1/receipt_audit.py`, `phase2/validity/receipts/`, and this brief. Own `phase2/validity/provenance/provenance-s02/` and ignored `local/phase2/provenance-s02/`. Do not edit shared files, rewrite Git history, amend commits, or modify original receipts. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Independently reproduce the Git history & `panel-s01` receipt ancestry discrepancy**:
   - Verify whether `panel-s01.json` references `0dbd8ae`, whether `0dbd8ae` is an ancestor of `5439ba6`, what differs between `0dbd8ae` and `5439ba6`, and establish the exact root cause.
2. **Audit all 6 validity receipts (`*-s01.json`) and all 6 feasibility receipts**.
3. **Develop a backward-compatible verification module** under `phase2/validity/provenance/provenance-s02/` that checks:
   - Run identity, receipt schema and version
   - Recorded status against validated `findings.json`
   - Complete file inventory, file hashes, contract hash
   - Base commit existence and ancestry where applicable
   - Receipt history and subsequent modifications
   - Missing and unexpected files, line-ending normalization, invalid paths, duplicate entries
4. **Clean-clone / unreachable-commit testing**:
   - Test verification in an isolated temporary Git clone where unreachable/dangling commits (like `0dbd8ae`) are unavailable.
   - Explicitly distinguish **artifact integrity** (current files match sealed hashes) from **historical provenance** (`base_commit` ancestry in reachable Git history).
5. **Supplementary provenance attestation**:
   - Create `PROVENANCE_ATTESTATION.json` (or `.md`) in `phase2/validity/provenance/provenance-s02/` documenting the historical discrepancy for `panel-s01` and providing a reproducible verification path without altering `phase2/validity/receipts/panel-s01.json`.
6. **Regression tests** (`test_*.py`) for tampered receipts, altered contracts, missing/unreachable commits, invalid statuses, and modified evidence files.

## Deliverables

- `phase2/validity/provenance/provenance-s02/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}` plus verifier and attestation.
- Ensure tests pass under `.\run.ps1 python -W error -m tools.suite phase2`.
- Validate with `.\run.ps1 python -m phase2.validity.handoff_s02 check provenance-s02`.
