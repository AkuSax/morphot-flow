# provenance-s02 Report

## Question

Does `phase2/validity/receipts/panel-s01.json` contain an unreachable `base_commit` (`0dbd8ae`), what is the exact root cause, do all 6 validity s01 receipts and 6 feasibility receipts pass artifact integrity and historical provenance checks, and can a backward-compatible verifier separate artifact integrity from reachable Git provenance without rewriting history or modifying sealed receipts?

## Evidence inventory

- **Validity s01 receipts** (6 files, read-only): `phase2/validity/receipts/{alignment,design,encoder,external,panel,provenance}-s01.json`.
- **Feasibility receipts** (6 files, read-only): `phase2/feasibility/receipts/{recovery,reconstruction,reference}-{s01,s02}.json`.
- **Existing auditors** (read-only): `phase2/validity/handoff.py`, `phase2/validity/handoff_s02.py`, `phase2/b1/receipt_audit.py`.
- **Git objects and reflog** (read-only): `3bfc975`, `0dbd8ae`, `5439ba6`, `ec5bcec`, `e0b91f1`, and `5f6378d` (`HEAD`).
- **Scratch audit outputs** (ignored): `local/phase2/provenance-s02/audit_results.json` and `local/phase2/provenance-s02/clean_clone_check.json`.
- **Supplementary attestation** (committed): `phase2/validity/provenance/provenance-s02/PROVENANCE_ATTESTATION.json`.

No private donor or sample identifiers were read into or written to any committed file. Original receipts, sealed s01 directories, and Git history were left untouched.

## Assessment

1. **Measured root cause of the `panel-s01` discrepancy**:
   - `panel-s01.json` records `base_commit = 0dbd8ae20c98c31b8f94dac31aef3d8815471fc9` and `utc = 2026-12-18T22:10:49.589163+00:00`.
   - The other five s01 validity receipts record `base_commit = 3bfc975d3be7e17e4fe074f22bcf2ac97cf5ba00` and timestamps between `22:09:43.177909Z` and `22:09:45.230817Z`.
   - `git merge-base --is-ancestor 0dbd8ae 5439ba6` exits `1` (not an ancestor); `git merge-base --is-ancestor 3bfc975 5439ba6` exits `0` (ancestor).
   - Both `0dbd8ae` and `5439ba6` share parent `3bfc975`, the same author date (`2026-12-18T22:10:42Z`), and the same commit message. Local reflog confirms `5439ba6` was created by `commit (amend)` at `22:11:02Z` (13 seconds after `panel-s01` was re-sealed against `0dbd8ae`).
   - `git diff 0dbd8ae 5439ba6` touches only `phase2/validity/receipts/panel-s01.json` (5 insertions, 5 deletions: `utc`, `base_commit`, and updated SHA-256 hashes for `findings.json`, `REPORT.md`, and `SUMMARY.md`). All `panel-s01` artifact files are byte-identical between `0dbd8ae` and `5439ba6`.
   - No branch or tag contains `0dbd8ae`. It survives only in the local reflog/object store.
2. **Measured 12-receipt audit**:
   - **Validity s01 (6/6 at live tree)**: 6/6 pass artifact integrity; 5/6 pass full historical provenance (`full_pass`); `panel-s01` is `artifact_intact_provenance_gap` (`base_commit_exists=True` locally, `base_commit_reachable_from_ref=False`).
   - **Feasibility s01 (3/3 at seal commit `ec5bcec`)**: Because `phase2/feasibility/{role}/` is shared with s02, live-tree verification reports superseded files (`integrity_failure`), whereas `verify_receipt_at_commit(..., "ec5bcec")` returns `full_pass` for all 3 (`recovery-s01`, `reconstruction-s01`, `reference-s01`), matching `phase2/b1/receipt_audit.py`.
   - **Feasibility s02 (3/3 at live tree)**: 3/3 return `full_pass`.
3. **Measured clean-clone check (`git clone --no-local`)**:
   - For `panel-s01`: `artifact_integrity_pass=True`, `historical_provenance_pass=False`, `base_commit_exists=False`, `base_commit_reachable_from_ref=False`, `classification="artifact_intact_provenance_gap"`.
   - For `alignment-s01` (control): `full_pass` (`base_commit_exists=True`, `base_commit_reachable_from_ref=True`).
4. **Inferred consequence**: `panel-s01` artifact contents are intact and unaltered since `5439ba6`, so no scientific re-run of `panel-s01` is required solely for this provenance gap. However, a strict ancestry verifier run on a clean clone will reject `panel-s01` unless it distinguishes artifact integrity from reachable historical provenance or consults `PROVENANCE_ATTESTATION.json`.

## Utilities and tests

- `verifier.py`: Offline, read-only verifier checking receipt schema v1, duplicate JSON keys, path safety, case collisions, run identity, status agreement with `findings.json`, CRLF-normalized SHA-256 hashes, missing/unexpected files, contract hash, `base_commit` existence and reachability, receipt seal commit, and subsequent receipt modifications. Includes `verify_receipt_at_commit` for superseded shared-directory runs (feasibility s01).
- `PROVENANCE_ATTESTATION.json`: Supplementary attestation documenting the `0dbd8ae` -> `5439ba6` amend sequence and reproducible verification commands without modifying `panel-s01.json`.
- `test_provenance_s02.py`: 11 stdlib `unittest` tests covering valid full-pass fixtures, CRLF normalization, tampered evidence files, missing/unexpected files, altered contracts, invalid statuses and `findings.json` mismatches, post-seal receipt tampering, subsequent receipt commits, amended-away commits in both local and clean `--no-local` clones, duplicate JSON keys/invalid paths, and schema version/case-collision errors. All 11 pass with `-W error`.

## Unresolved dependencies

- Non-blocking (`owner: coordinator`): `panel-s01`'s recorded `base_commit` (`0dbd8ae`) remains permanently unreachable in clean clones because preserving sealed history prohibits amending `5439ba6` or editing `panel-s01.json`. Future sealing procedures should never amend a commit after running `seal`.

## Recommendation

Accept all 12 sealed receipts on artifact integrity (12/12 pass) and retain `PROVENANCE_ATTESTATION.json` alongside the immutable `panel-s01.json` receipt. Adopt `verifier.py`'s explicit split between `artifact_integrity_pass` and `historical_provenance_pass` for downstream audits and avoid running `git commit --amend` after sealing any `-s02` receipt.
