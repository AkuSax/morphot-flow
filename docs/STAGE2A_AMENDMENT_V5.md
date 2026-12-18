# EXP-003 Stage 2a · amendment v5 · autofluorescence correction · 2026-12-18

Amends `config/lock-exp003-stage2a-orion-v4.json`. **Written before any CellViT output or embedding was joined**, on the user's instruction of 2026-12-17 to re-stream with AF1 and try to keep all three classes. The original locked analysis is preserved unchanged in results/STAGE2A_MARKER_PROBLEM.md, which records what the locked rule does on uncorrected tables.

## Why

The published Orion single-cell tables are **not** autofluorescence-corrected. Across our 12 regions each marker still correlates with the AF1 channel, worst in exactly the markers that were failing: CD20 0.44, CD31 0.35, SMA 0.34, CD163 0.23, CD3e 0.18. Correction collapses those correlations to about zero (CD20 -0.014, CD31 0.008, CD3e -0.061, SMA 0.169).

## What changes

1. **Cell-level autofluorescence correction**, using the constants published with MIPHEI-ViT (`preprocessings/mif_cleaning/lambda_settings/orion.json`, Sanofi-Public/MIPHEI-ViT, read 2026-12-17): `corrected = max(raw - lambda * AF1 + bias, 0)` per marker, with their per-channel lambda and bias.
   - **Transfer to cell level.** Their pipeline corrects pixels, then quantifies cells. The transform is affine, so it commutes with the mean: our per-cell corrected mean equals theirs **before** the clip at zero. Only the clip does not commute, and it acts on cells whose pixels straddle zero, that is on negatives, where it makes our value a mild overestimate. The transfer is therefore conservative for calling a cell positive. This is an approximation and is reported as one.
   - Tables were re-streamed keeping AF1 and Hoechst, filtered to the **regions already chosen**. Region selection is untouched.
2. **All three classes are kept.** The stromal panel is now available in every patient: SMA passes in 12 of 12 and CD31 in 11 of 12, so the patient-level union is 12 of 12.
3. **The locked gating rule stays primary.** The mixture-plus-valley rule now passes 9 to 12 markers of 11 per patient, because correction leaves a true gap between background-clipped cells and positives. Otsu is retained as the prespecified sensitivity; the two agree closely (median stromal 0.082 against 0.080, ambiguous 0.040 against 0.032).
4. **Patients.** 10 of 12 are usable. CRC23 and CRC39 lose the whole epithelial panel (Pan-CK and E-cadherin refused) and are **excluded** under the locked rule. They are **not replaced**, because replacement would need another inference run and the user ruled further GPU inference out; the loss of power is reported instead. CRC29 is flagged for an ambiguous share of 0.33 and results are reported with and without it.
5. **Fractions are reported twice**: over assigned cells, and over **all cells in the region**, so the unassigned share cannot hide. Median unassigned is 0.10 to 0.12 after correction.

## What does not change

Regions, tiles, checkpoints, the registration rule, the decision bounds, the three simulation modes, the per-checkpoint weighting and its sensitivities, and the ban on reporting an attributable share.

## Standing limits

Stromal confounding is **not** resolved: the class rests on SMA and CD31, which mark smooth muscle and endothelium rather than fibroblasts, so a CellViT Connective nucleus that is a fibroblast has no protein counterpart here. Orion still carries no plasma-cell or goblet marker and cannot separate tumour from normal epithelium, and it has no RNA, so H2 stays INCONCLUSIVE. Evidence from this stage remains partial.
