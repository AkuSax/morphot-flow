# Baseline stream summary (EXP-001, P0, development only)

**Status: complete for the assigned baseline stage.** Exploratory bowel data: 12 slides, 8 study groups (2 healthy, 6 tumour). Donors are labelled for 5 slides (4 donors) and unknown for 7, so donor-balanced analysis is not possible.

## Power (lead result, conservative)
Image-block proxy: per-study delta fractions_patch_z minus fractions_z, exploratory pilot data, seven groups. Mean -0.024, SD 0.037. Smallest detectable gain at 80% power, two-sided 0.05: 3 groups 0.122, 4 groups 0.079, 6 groups 0.054, 8 groups 0.043, 12 groups 0.033. Kidney has 4 eligible groups (3 with two or more slides), so 0.03 is not resolvable there. Comparator-level SD (all28 minus fractions, 0.020) is optimistic: shared nuclear features.

## Headlines (equal-group mean PCC, 100-gene panel, leave-one-study-out)
- Pilot regression reproduced from local/data: seven-group 0.218622, TENX70 0.410269; max per-slide difference 5e-8.
- Density alone 0.080. Fractions (inner-tuned) 0.2548; fixed alpha 100 0.2485.
- Primary on development: all28 0.2588, optimistic. Nested fair number 0.2532.
- Comparator choice is unstable: all28 was picked in 5 of 8 nested folds.
- Paired gains over fractions are within ±0.004 and change sign across sensitivities (healthy-only, tumour-only, equal-slide weighting).

## Caveats
- Large tuned penalties hit the grid top; fixed-alpha plateau checked post hoc (alpha_plateau.csv).
- Comparator SD is only a proxy for embedding-delta SD.

## Files
results/baseline/{scores.csv, group_scores.csv, paired_deltas.csv, nested_selection.csv, sensitivity.csv, power.csv, patch_proxy_delta.csv, fold_settings.csv, pilot_regression.csv, alpha_plateau.csv, run_manifest.json}; code streams/baseline/.
