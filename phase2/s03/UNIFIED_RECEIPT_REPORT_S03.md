# Unified Receipt Verification Report (`s03`)

Single documented verification command:

```powershell
.\run.ps1 python -m phase2.production.integrity.unified_verifier --require-s03-count 10
```

## 1. Consolidated 28-Receipt Verification Summary

| Receipt Generation | Receipt Count | Verification Target | Artifact Integrity Pass | Git Provenance Pass | Notes |
|---|---:|---|---:|---:|---|
| **Feasibility (`s01` + `s02`)** | `6` | `*-s01` auto-resolved at seal commit `ec5bcec`; `*-s02` at live tree (`e0b91f1`) | **`6 / 6`** | **`6 / 6`** | Resolves shared-directory supersession automatically via Git history (`live_tree_superseded=True` for `recovery-s01`, `reconstruction-s01`, `reference-s01`) |
| **Original Validity (`s01`)** | `6` | Live tree (`phase2/validity/*/*-s01/`, `CONTRACT.md`) | **`6 / 6`** | **`5 / 6`** | `panel-s01` references amended-away `base_commit` `0dbd8ae`; preserved untouched as `artifact_intact_provenance_gap` with verified `PROVENANCE_ATTESTATION.json` |
| **Corrective Validity (`s02`)** | `6` | Live tree (`phase2/validity/*/*-s02/`, `CONTRACT_S02.md`, `base_commit=5f6378d`) | **`6 / 6`** | **`6 / 6`** | Deep bidirectional inventory, duplicate-key, contract SHA-256, and `findings.json` status verification |
| **Production Readiness (`s03`)** | `10` | Dual-directory live tree (`phase2/production/<role>/` + `phase2/s03/reports/<run>/`, `CONTRACT_S03.md`, `base_commit=a3a77d1`) | **`10 / 10`** | **`10 / 10`** | Sealed against reachable ancestor commit `a3a77d1` (never amended) across `87` hashed production & report files |
| **Total Across All Generations** | **`28`** | Historical seal trees + live working tree | **`28 / 28`** | **`27 / 28`** *(+ `1` attested)* | Clean `--no-local` clone compatible |

## 2. Additive Reconstruction Precision Summary (`integrity-s03`)

See [RECONSTRUCTION_REPORTING_ADDENDUM.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s03/reports/integrity-s03/RECONSTRUCTION_REPORTING_ADDENDUM.md) (sealed historical reports left untouched):
- **`20 / 20` exact (`exact_value_equal`, `max_abs_diff = 0.0`):** RNA count matrices `Y` (`19` `exact_v1` + `B19` `v1_plus_zero_VPREB3`), image feature matrices `X`, `row_id` ordering, `tile_coords`, per-tile totals, and discrete registration grid peak coordinates `(dx_um, dy_um)`.
- **`0 / 20` bitwise (`within_float_tolerance`, `max_abs_diff = 3.39096e-09 <= 1e-6`):** Floating-point registration correlation diagnostics (`r_peak`, `r_zero`).
- **`4 / 24` unresolved (`Requires unavailable data`):** Descriptive `Other ILD` samples `B06`, `B12`, `B23`, `B24` (absent local raw GEO files; `15/15` primary `IPF+Control` samples are `100%` verified).
