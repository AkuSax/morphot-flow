# Additive Reconstruction Reporting Addendum (`integrity-s03`)

This addendum clarifies the floating-point precision wording in sealed historical reports
(`phase2/validity/panel/panel-s02/REPORT.md` and `phase2/validity/REPORT_S02.md`) without modifying
any historical report, receipt, or evidence file.

## Independent Verification Across 20 Reconstructed Samples

Re-aggregating `local/phase2/panel-s02/existing_s01_verification.json` (`B08`, `B19`, `B20`) and
`local/phase2/panel-s02/comparisons.json` (17 remaining locally reconstructed samples):

| Metric | Exact Match Count | Classification | Measured Range / Note |
|---|---:|---|---|
| RNA counts `Y` | 20 / 20 | `exact_value_equal` | 19 `exact_v1`, 1 `v1_plus_zero_VPREB3` (`B19`); `Y_max_abs_diff = 0.0` |
| Image features `X` | 20 / 20 | `exact_value_equal` | `X_max_abs_diff = 0.0` |
| `row_id` ordering | 20 / 20 | `exact_value_equal` | All row IDs and ordering exact |
| `tile_coords` | 20 / 20 | `exact_value_equal` | All tile coordinates exact |
| `tile_totals` | 20 / 20 | `exact_value_equal` | All per-tile RNA totals exact |
| Discrete registration peak `(dx_um, dy_um)` | 20 / 20 | `exact_value_equal` | Peak grid shifts identical across all 20 samples |
| Floating-point registration correlation diagnostics | 0 / 20 bitwise | `within_float_tolerance` | `reg_bitwise_exact=False` on 20/20; `reg_max_abs_diff` in `[9.685e-10, 3.391e-9] <= 1e-6` |

## Correction Statement

The historical `panel-s02` table column `Reg exact = yes` and prose phrases describing all 20
reconstructed samples as "bit-for-bit" identical across all checks conflate:

1. **Exact data arrays and discrete coordinates** (`Y`, `X`, `row_id`, `tile_coords`,
   `tile_totals`, and `(dx_um, dy_um)`), which are indeed exact (`20/20`, `max_abs_diff = 0.0`); and
2. **Floating-point registration correlation diagnostics**, which are **not** bitwise identical
   (`0/20` `reg_bitwise_exact`), but agree well within numerical tolerance (`max_abs_diff =
   3.390961872407061e-09 <= 1e-6`).

This finding does **not** invalidate any reconstructed `X` or `Y` array, nor any discrete
registration peak shift. Going forward, `phase2.production.integrity.classify_array_comparison`
enforces four strict reporting tiers: `bitwise_identical`, `exact_value_equal`,
`within_float_tolerance`, and `exceeds_tolerance`.

The 4 Other-ILD samples lacking raw local files (`B06`, `B12`, `B23`, `B24`) remain unresolved.
