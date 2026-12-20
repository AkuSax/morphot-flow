# Unified Phase 2 Receipt Integrity and Provenance Report (`s04`)

- **Sealing base commit (`s04`):** `1ece3a63248d3df4f90ed9a3e4099a6ae9acb584` (`1ece3a6`)
- **Verifier command:** `.\run.ps1 python -m phase2.production.integrity.unified_verifier --require-s03-count 10 --require-s04-count 8`
- **Scope:** All **36** Phase 2 receipts across five generations (`6` feasibility + `6` validity `s01` + `6` validity `s02` + `10` production `s03` + `8` qualification `s04`).

## Generation Summary

| Generation | Receipts | Artifact Integrity Passed | Git Provenance Passed | Superseded Live Tree Resolved at Historical Seal Commit | Notes |
|---|---:|---:|---:|---:|---|
| `feasibility` (`s01`/`s02`) | `6` | `6 / 6` | `6 / 6` | `3` (`recovery/reconstruction/reference-s01` at `ec5bcec`) | All historical files & receipts intact |
| `validity_s01` | `6` | `6 / 6` | `5 / 6` | `0` | Historical `panel-s01` `base_commit` gap attested in `PROVENANCE_ATTESTATION.json` |
| `validity_s02` | `6` | `6 / 6` | `6 / 6` | `0` | All 6 `s02` receipts full pass |
| `s03` | `10` | `10 / 10` | `10 / 10` | `6` (`schedule`, `controls`, `registration`, `features`, `integrity`, `challenge` verified at `ac21b07` while live `phase2/s03/reports/*` & `CONTRACT_S03.md` remain 100% untouched) | `4` untouched `s03` production modules (`draws`, `transforms`, `atlas`, `isolation`) verified live; all `10/10` `s03` reports & receipts 100% unmodified |
| `s04` | `8` | `8 / 8` | `8 / 8` | `0` | Sealed against reachable commit `1ece3a6` (`schedule-s04`, `evidence-s04`, `qualification-s04`, `adapters-s04`, `review-ui-s04`, `encoder-pilot-s04`, `composition-s04`, `challenge-s04`) |
| **Total** | **`36`** | **`36 / 36`** | **`35 / 36`** | **`9`** | `overall_pass = True` (`panel-s01` provenance gap preserved & attested) |

## Preservation Verification

- Zero historical sealed receipts, contracts, or report directories were modified (`feasibility/`, `validity/`, `s03/`).
- Every `s04` receipt binds its exclusive production files + `phase2/s04/reports/<run>/` against `phase2/s04/CONTRACT_S04.md` with zero private identifier leaks.
