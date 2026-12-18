# provenance-s02 Summary

- **Status**: complete
- **Headline**: Independently reproduced the `panel-s01` provenance discrepancy (`0dbd8ae` amended away by `5439ba6` 13s after re-seal); 12/12 sealed receipts pass artifact integrity, 11/12 pass historical provenance, and only `panel-s01` shows `artifact_intact_provenance_gap` (missing `0dbd8ae` in clean `--no-local` clones).
- **Test count**: 11 passed, 0 failed (`-W error`).
- **Main blocker**: None blocking; `0dbd8ae` remains permanently unreachable in clean clones because original receipts and Git history must not be rewritten.
- **Next action**: Retain `PROVENANCE_ATTESTATION.json` alongside immutable `panel-s01.json`, use `verifier.py` to distinguish artifact integrity from reachable Git provenance, and never run `git commit --amend` after sealing `-s02` receipts.
