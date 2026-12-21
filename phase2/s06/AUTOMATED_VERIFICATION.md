# s06 automated full-field registration verification

Worker B (geometry). Baseline 6bef603. This check reads existing images and coordinates and leaves every transform unchanged. It filters technical controls and retains no gene identities, no expression outcomes and no training. It made no uploads, used no cloud and made no Git changes. Codes only. Private outputs stay in the ignored `local/phase2/s06/geometry/`.

**Status: complete for 30 of 30 samples. Automated proxies only. Human review is not replaced.**

## Headline

- **Global median offsets are small.** The median tile vector is at most 2.4 µm in every sample. The affine part of each field is negligible: scale under 0.26% and rotation under 0.08°.
- **Local residuals are not fine in most B1 samples.** Two estimators agree: P2 uses detected nuclei and P3 uses stain density without detection. Per sample their medians match, and per window they agree to 0.1–1.1 µm, at the median.
  - Tile median magnitudes are 0.9–6.9 µm in B1 and 0.6–1.8 µm in TMA5.
  - A smooth spatial model fitted on half of the tiles predicts the other half. It reduces the median residual to 0.4–3.7 µm, which supports spatial structure. It cannot establish the cause.
- **Prespecified flags:**
  - Pass 9: B04, B18, B20, B23, extra0, extra1, extra2, extra3 and extra5.
  - Fail 16.
  - Insufficient + fail 5: B03, B05, B11, B14 and B15. In these five the +3 µm injection was not recovered within 0.5 µm (vote Δdx −1.6 to −2.5 µm). These are the samples with large offsets, where the 10–12 µm search range saturates.
  - Primary B1 IPF + control samples: 3 of 15 pass (B04, B18, B20). All 7 B1 control samples fail.
- **By slide**, tiles above 5 µm are: TMA4 12%, TMA2 30%, TMA1 46%, TMA3 53% and TMA5 1%. Slide confounds disease: the controls sit mostly on TMA1–3.
- **TMA5 holdout.** Five of six samples meet the local p95 criterion outside the fit region. extra4 has p95 6.25 µm in 104 holdout windows. Holdout tile medians are 0.63–1.83 µm against 0.56–1.63 µm inside it.
  - extra2 carries a global offset of +1.61 µm in x (spatial − H&E), the same size as the 1.7 µm s05 residual grid step.
  - extra4 (control, 164 tiles) fails on p95 only.
- **P1 pair distances cannot certify ≤5 µm by themselves.** After shifting the Xenium nuclei 30 µm, chance pairs still fall within 5 µm at 53–73%, against 64–100% observed.

These are TRE proxies, not landmark TREs. P2 and P3 share one possible confounder, a systematic offset between the nuclear-transcript centroid and the haematoxylin centroid. They cannot rule it out. B04, B18, B23 and five TMA5 samples measure about 1 µm with the same pipeline, which argues against a large global confounder.

## Scope

| Cohort | Samples | Inputs used | Transform applied (unchanged) |
|---|---|---|---|
| B1 (TMA1–4) | 24 | GEO registered H&E (`*.tif.gz`) and `transcripts.csv.gz` | pixel = x µm / 0.2125 (protocol origin 0, 0). The images are the study's nonlinearly registered crops |
| TMA5 expansion | 6 (4 IPF, 2 control) | s05 cached H&E crops and `nuclear.npz` (nuclear transcripts, anonymous cell groups) | pixel = (x − frozen s05 origin) / 0.2125 |

Every input file is SHA-256 hashed while it streams. B1 hashes are compared with `b1-s01/fetch.jsonl`, falling back to `vm/fetch.jsonl` for the restored supplements. TMA5 hashes are compared with `s05/coord_probe/provenance.json`. The transform records (`candidate_translations.json`, `provenance.json`, and `single_sample.py`, which holds the B1 protocol) are hashed before and after each sample.

Xenium nuclei are cells with ≥ 8 nuclear-overlap transcripts at qv ≥ 20 with technical controls removed, located at the centroid of those transcripts. No feature names are retained.

## Estimators: three TRE proxies, none a landmark TRE

The sign convention follows the contract: vectors are spatial − H&E in µm. Magnitudes do not depend on the sign. The per-sample JSON stores H&E − spatial.

- **P1, nucleus pairs.** H&E nuclei are LoG maxima of haematoxylin at 0.425 µm per pixel, σ 2.5 µm. Candidates on tissue are thresholded per image by Otsu on the log response, an image-only rule. Pairs are one-to-one mutual nearest neighbours within 10 µm. The distance includes detection error, transcript-centroid error and staining differences, and it is truncated at 10 µm, so the maximum is at most 10 by construction. A **null control** shifts the Xenium nuclei 30 µm in four directions to measure chance matches. A count-matched threshold is reported as a sensitivity check.
- **P2, local tile offset (primary).** For each 100 µm tile with ≥ 15 Xenium nuclei, P2 takes the smoothed mode of all H&E − Xenium vectors within 12 µm. A tile is confident at peak/mean contrast ≥ 3. P2 also reports:
  - a split-half check, with nuclei alternated into two halves;
  - 8-neighbour local variation;
  - a **+3 µm injection** that shifts the Xenium points to test recovery;
  - a secondary "agreed" view, in which both halves are confident and agree within 2 µm.
- **P2nn (diagnostic).** The tile median of the P1 pair vectors. Re-matching attenuates it, so it is not used for flags.
- **P3, window cross-correlation.** Haematoxylin is correlated with nuclear-transcript density on a 1 µm grid in 200 µm windows, over ±12 µm. It uses no nucleus detection. It uses the same signal type as the B1 global 4 µm check, so it is not independent of that check. It has its own +3 µm injection.

Border pairs are those within 50 µm of the tissue-core outline or the image edge. Coverage reports three fractions: Xenium nuclei inside the image, confident tiles among tiles with ≥ 15 nuclei, and unmatched nuclei in Xenium and in H&E.

## Holdout and circularity

- No transform is fitted, refined or written. Nothing measured here feeds back into a transform.
- B1: the study fitted the registration, and its fitting data are unknown. Our H&E nucleus detection (P1/P2) is a different signal from the density correlation behind the earlier B1 4 µm grid. P3 shares that signal type.
- TMA5: s05 fitted the origins with stain-density correlation on the first 8 MiB of each coordinate file. Tiles inside the bounding box of those fit points, expanded by 50 µm, are reported separately. The remaining tiles are the holdout.
- All parameters and flags were fixed before the first sample. Changes after the B07 pilot are logged in [geometry/stress.json](geometry/stress.json). None of them changed a criterion.

## Prespecified sample flags (P2)

A sample fails if any of the following holds:
- the median confident-tile magnitude is > 2 µm;
- p95 is > 5 µm;
- fewer than 90% of confident tiles are ≤ 5 µm.

A sample is insufficient if any of the following holds:
- tile coverage is < 50%;
- the +3 µm injection is not recovered within 0.5 µm;
- an input hash does not match.

These are automated screens. They do not replace the 12-mark human criterion.

## Results (coded)

The vector sign follows the contract: spatial − H&E. P1 maxima are at most 10 µm by construction. "Insufficient" counts in the slide and disease tables include the five insufficient + fail samples, which also count as failures.

### P1 nucleus pairs (um; mutual NN within 10 um)

| Code | Slide | Group | Pairs | Mean | Median | p90 | p95 | Max | ≤2 | ≤4 | ≤5 | ≤10 | Null ≤2 | Null ≤5 | Unmatched Xe | Unmatched HE | Border pairs | Interior / border median |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| B01 | TMA1 | Control | 6690 | 3.53 | 3.37 | 5.80 | 6.66 | 9.96 | 19% | 64% | 81% | 100% | 15% | 70% | 48% | 15% | 26% | 3.37 / 3.38 |
| B02 | TMA1 | Control | 17513 | 3.20 | 3.02 | 5.26 | 6.10 | 9.96 | 24% | 72% | 88% | 100% | 15% | 73% | 42% | 13% | 5% | 2.99 / 3.86 |
| B03 | TMA1 | IPF | 15598 | 4.35 | 4.16 | 7.33 | 8.25 | 10.00 | 14% | 47% | 64% | 100% | 10% | 54% | 43% | 26% | 2% | 4.16 / 4.30 |
| B04 | TMA1 | IPF | 50020 | 1.42 | 1.26 | 2.55 | 3.00 | 9.53 | 78% | 99% | 100% | 100% | 15% | 72% | 30% | 3% | 0% | 1.26 / 1.23 |
| B05 | TMA1 | Other ILD | 31044 | 4.07 | 3.83 | 6.97 | 7.98 | 10.00 | 16% | 53% | 70% | 100% | 14% | 67% | 47% | 25% | 0% | 3.83 / 4.19 |
| B06 | TMA1 | Other ILD | 25468 | 3.92 | 3.74 | 6.46 | 7.40 | 9.99 | 16% | 55% | 73% | 100% | 13% | 63% | 44% | 21% | 2% | 3.74 / 4.21 |
| B07 | TMA2 | Control | 11452 | 2.99 | 2.73 | 5.23 | 6.27 | 9.93 | 31% | 77% | 88% | 100% | 14% | 66% | 45% | 26% | 7% | 2.75 / 2.46 |
| B08 | TMA2 | Control | 6358 | 2.62 | 2.35 | 4.78 | 5.52 | 9.94 | 41% | 82% | 92% | 100% | 15% | 70% | 47% | 10% | 10% | 2.41 / 1.91 |
| B09 | TMA2 | Control | 6725 | 3.38 | 3.19 | 5.76 | 6.65 | 9.99 | 24% | 67% | 83% | 100% | 12% | 59% | 50% | 20% | 62% | 3.26 / 3.13 |
| B10 | TMA2 | IPF | 20600 | 3.23 | 2.89 | 5.94 | 6.98 | 9.98 | 31% | 70% | 82% | 100% | 14% | 67% | 45% | 19% | 3% | 2.92 / 1.97 |
| B11 | TMA2 | IPF | 12729 | 3.43 | 3.13 | 6.13 | 7.11 | 10.00 | 26% | 66% | 80% | 100% | 14% | 64% | 42% | 43% | 2% | 3.14 / 2.62 |
| B12 | TMA2 | Other ILD | 18572 | 2.40 | 2.17 | 4.29 | 5.12 | 9.99 | 45% | 87% | 94% | 100% | 13% | 64% | 42% | 9% | 3% | 2.18 / 1.65 |
| B13 | TMA3 | Control | 40290 | 2.75 | 2.51 | 4.88 | 5.71 | 9.99 | 36% | 81% | 91% | 100% | 15% | 70% | 44% | 10% | 5% | 2.55 / 1.71 |
| B14 | TMA3 | IPF | 75210 | 4.04 | 3.81 | 6.85 | 7.79 | 10.00 | 16% | 54% | 71% | 100% | 13% | 64% | 43% | 29% | 1% | 3.81 / 3.53 |
| B15 | TMA3 | Other ILD | 67258 | 3.77 | 3.55 | 6.37 | 7.32 | 10.00 | 18% | 59% | 76% | 100% | 15% | 71% | 48% | 27% | 1% | 3.56 / 2.76 |
| B16 | TMA3 | Other ILD | 61784 | 3.55 | 3.30 | 6.15 | 7.10 | 9.99 | 22% | 64% | 79% | 100% | 14% | 67% | 39% | 23% | 1% | 3.31 / 2.56 |
| B17 | TMA4 | Control | 15440 | 2.93 | 2.69 | 5.11 | 5.94 | 9.91 | 32% | 77% | 89% | 100% | 15% | 70% | 45% | 24% | 8% | 2.74 / 2.09 |
| B18 | TMA4 | IPF | 22029 | 2.00 | 1.78 | 3.59 | 4.33 | 9.95 | 58% | 93% | 97% | 100% | 15% | 67% | 41% | 11% | 3% | 1.78 / 1.68 |
| B19 | TMA4 | IPF | 18008 | 2.19 | 1.80 | 4.27 | 5.35 | 9.99 | 56% | 88% | 94% | 100% | 10% | 54% | 30% | 16% | 2% | 1.80 / 1.90 |
| B20 | TMA4 | IPF | 10499 | 2.14 | 1.86 | 3.95 | 4.89 | 10.00 | 55% | 90% | 95% | 100% | 10% | 53% | 34% | 11% | 5% | 1.86 / 1.80 |
| B21 | TMA4 | Other ILD | 33250 | 2.33 | 2.01 | 4.36 | 5.28 | 9.98 | 50% | 87% | 94% | 100% | 13% | 63% | 35% | 9% | 2% | 2.01 / 1.88 |
| B22 | TMA4 | Other ILD | 23215 | 2.79 | 2.54 | 5.11 | 5.95 | 9.96 | 37% | 78% | 89% | 100% | 14% | 65% | 40% | 15% | 2% | 2.56 / 1.82 |
| B23 | TMA4 | Other ILD | 26870 | 1.93 | 1.68 | 3.49 | 4.24 | 9.90 | 61% | 94% | 97% | 100% | 14% | 69% | 34% | 12% | 2% | 1.68 / 1.58 |
| B24 | TMA4 | Other ILD | 17503 | 2.84 | 2.57 | 5.17 | 6.07 | 9.99 | 36% | 78% | 89% | 100% | 13% | 66% | 40% | 28% | 2% | 2.58 / 2.21 |
| extra0 | TMA5 | IPF | 21928 | 1.48 | 1.23 | 2.71 | 3.45 | 9.98 | 78% | 97% | 98% | 100% | 11% | 58% | 29% | 24% | 2% | 1.23 / 1.20 |
| extra1 | TMA5 | IPF | 20300 | 1.46 | 1.14 | 2.76 | 3.73 | 10.00 | 80% | 96% | 97% | 100% | 10% | 54% | 22% | 52% | 1% | 1.14 / 1.32 |
| extra2 | TMA5 | IPF | 19857 | 2.12 | 1.98 | 3.29 | 3.93 | 9.93 | 51% | 95% | 98% | 100% | 10% | 56% | 22% | 54% | 2% | 1.97 / 2.23 |
| extra3 | TMA5 | IPF | 38934 | 1.32 | 1.08 | 2.40 | 3.14 | 9.97 | 84% | 97% | 99% | 100% | 14% | 69% | 29% | 18% | 0% | 1.08 / 1.30 |
| extra4 | TMA5 | Control | 4555 | 2.59 | 2.10 | 5.13 | 6.52 | 10.00 | 47% | 82% | 89% | 100% | 10% | 54% | 29% | 55% | 18% | 2.09 / 2.20 |
| extra5 | TMA5 | Control | 12986 | 1.33 | 1.07 | 2.39 | 3.12 | 9.78 | 84% | 97% | 98% | 100% | 11% | 55% | 28% | 36% | 3% | 1.07 / 1.08 |

### P2 local tile offsets (vote mode per 100 um tile) and P3 window cross-correlation

| Code | Tiles (cov.) | Mean | Median | p90 | p95 | Max | ≤2 | ≤4 | ≤5 | ≤10 | Median tile vector, spatial − H&E (dx, dy) | Split-half med / p90 | Neighbour var med / p95 | Agreed tiles: n, median, p95 | Inject +3 → Δdx (vote / NN / P3) | P3 windows, median, p95, r | P3 vs P2 median | Status |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---|---:|---|
| B01 | 297 (99%) | 5.31 | 5.26 | 8.73 | 9.51 | 10.85 | 10% | 34% | 47% | 97% | -1.68, -0.58 | 0.86 / 2.92 | 1.98 / 6.70 | 139, 4.79, 9.04 | -2.98 / -0.73 / -3.04 | 35, 5.87, 9.33, 0.42 | 0.95 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B02 | 508 (99%) | 4.77 | 4.39 | 8.44 | 9.91 | 11.41 | 14% | 44% | 59% | 95% | -0.32, -0.69 | 0.54 / 1.87 | 1.24 / 5.20 | 352, 3.82, 9.10 | -2.79 / -0.62 / -2.81 | 112, 4.15, 10.34, 0.49 | 0.50 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B03 | 696 (93%) | 6.16 | 6.11 | 10.08 | 10.50 | 11.84 | 7% | 26% | 38% | 90% | 0.50, 0.02 | 0.94 / 9.93 | 1.87 / 11.46 | 291, 5.49, 10.22 | -1.60 / -0.43 / -2.57 | 157, 5.40, 11.12, 0.48 | 0.66 | insufficient+fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90, injection_not_recovered |
| B04 | 1096 (100%) | 1.07 | 0.93 | 1.96 | 2.37 | 5.24 | 90% | 100% | 100% | 100% | 0.13, -0.35 | 0.21 / 0.46 | 0.26 / 0.74 | 896, 0.95, 2.47 | -3.00 / -2.81 / -3.00 | 263, 0.87, 2.33, 0.74 | 0.11 | pass: — |
| B05 | 939 (87%) | 6.75 | 6.90 | 10.26 | 10.86 | 11.69 | 6% | 17% | 28% | 87% | -2.29, -0.79 | 0.78 / 8.40 | 1.49 / 10.10 | 497, 6.72, 10.35 | -1.72 / -0.06 / -2.47 | 217, 7.26, 11.31, 0.56 | 0.57 | insufficient+fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90, injection_not_recovered |
| B06 | 862 (95%) | 6.02 | 5.76 | 9.96 | 10.71 | 11.81 | 7% | 25% | 38% | 90% | -1.02, -2.41 | 0.57 / 4.13 | 1.22 / 8.52 | 566, 5.48, 10.43 | -2.56 / -0.57 / -2.80 | 198, 5.64, 11.39, 0.57 | 0.56 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B07 | 417 (98%) | 3.88 | 3.08 | 7.98 | 9.53 | 11.66 | 28% | 63% | 71% | 96% | -0.25, -0.50 | 1.29 / 8.80 | 1.37 / 8.59 | 180, 2.26, 7.21 | -2.96 / -1.49 / -2.98 | 102, 2.63, 7.57, 0.39 | 0.70 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B08 | 221 (100%) | 3.23 | 2.42 | 7.32 | 9.00 | 10.96 | 46% | 70% | 81% | 97% | -0.27, -0.55 | 0.91 / 5.19 | 1.45 / 7.39 | 131, 1.97, 6.46 | -2.93 / -1.62 / -3.02 | 43, 2.65, 7.48, 0.44 | 0.63 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B09 | 389 (99%) | 4.54 | 4.25 | 8.64 | 9.79 | 11.52 | 18% | 47% | 60% | 96% | -0.25, -0.88 | 2.14 / 10.94 | 2.03 / 10.14 | 66, 3.78, 6.83 | -2.92 / -1.19 / -2.90 | 12, 4.58, 7.96, 0.22 | 1.11 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B10 | 584 (92%) | 4.51 | 3.73 | 9.51 | 10.10 | 11.53 | 30% | 52% | 62% | 94% | 0.50, 0.88 | 0.78 / 8.41 | 1.13 / 9.51 | 375, 3.21, 9.90 | -2.73 / -1.21 / -2.81 | 116, 3.82, 11.36, 0.47 | 0.46 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B11 | 430 (98%) | 4.73 | 4.45 | 9.10 | 9.77 | 11.26 | 23% | 46% | 55% | 97% | 0.33, 0.02 | 0.68 / 3.94 | 1.31 / 7.14 | 227, 4.03, 9.29 | -2.50 / -1.18 / -2.76 | 112, 4.51, 9.16, 0.36 | 0.60 | insufficient+fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90, injection_not_recovered |
| B12 | 571 (93%) | 2.41 | 1.90 | 5.01 | 6.68 | 11.11 | 53% | 85% | 90% | 99% | -0.17, -0.25 | 0.58 / 1.89 | 0.75 / 3.73 | 410, 1.94, 5.78 | -2.99 / -2.22 / -2.94 | 149, 1.75, 6.62, 0.54 | 0.33 | fail: tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B13 | 1053 (100%) | 3.19 | 2.47 | 7.00 | 8.25 | 10.50 | 42% | 70% | 79% | 100% | -0.69, 0.64 | 0.80 / 2.13 | 0.76 / 2.74 | 832, 2.51, 8.25 | -2.99 / -1.82 / -2.97 | 224, 2.50, 8.12, 0.48 | 0.37 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B14 | 2162 (92%) | 6.25 | 6.42 | 10.00 | 10.76 | 11.82 | 8% | 26% | 36% | 90% | 0.62, 1.00 | 0.90 / 11.86 | 1.17 / 12.31 | 1211, 5.54, 10.09 | -2.10 / -0.22 / -2.78 | 441, 6.18, 11.64, 0.49 | 0.45 | insufficient+fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90, injection_not_recovered |
| B15 | 1827 (89%) | 6.32 | 6.50 | 10.29 | 10.80 | 11.62 | 11% | 26% | 36% | 87% | -0.27, -0.10 | 2.15 / 13.13 | 2.76 / 12.01 | 718, 5.74, 10.87 | -1.96 / -0.13 / -2.02 | 334, 6.71, 12.86, 0.34 | 0.92 | insufficient+fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90, injection_not_recovered |
| B16 | 1718 (95%) | 5.01 | 4.56 | 9.55 | 10.50 | 11.72 | 19% | 43% | 54% | 93% | -0.40, -0.70 | 0.78 / 8.22 | 0.92 / 9.13 | 1050, 4.33, 10.28 | -2.80 / -0.89 / -2.92 | 405, 4.19, 11.65, 0.44 | 0.44 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B17 | 527 (98%) | 3.80 | 2.89 | 8.26 | 9.73 | 11.59 | 35% | 62% | 71% | 96% | -0.21, 0.05 | 1.67 / 9.87 | 1.78 / 8.90 | 218, 2.27, 7.96 | -2.82 / -1.30 / -2.94 | 135, 2.75, 10.20, 0.31 | 0.92 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B18 | 661 (100%) | 1.80 | 1.50 | 3.40 | 4.27 | 9.69 | 66% | 94% | 96% | 100% | -0.21, -0.48 | 0.47 / 1.64 | 0.60 / 2.55 | 437, 1.34, 3.47 | -3.00 / -2.48 / -3.01 | 174, 1.35, 3.57, 0.60 | 0.29 | pass: — |
| B19 | 666 (99%) | 2.07 | 1.35 | 4.82 | 6.90 | 11.35 | 70% | 88% | 91% | 98% | -0.20, -0.12 | 0.64 / 2.68 | 0.75 / 5.55 | 329, 1.16, 3.29 | -2.96 / -2.62 / -3.01 | 163, 1.11, 5.62, 0.54 | 0.33 | fail: tile_p95_gt_5um |
| B20 | 482 (100%) | 1.77 | 1.47 | 3.41 | 4.53 | 10.68 | 70% | 93% | 97% | 100% | -0.22, -0.51 | 0.70 / 1.73 | 0.79 / 3.22 | 155, 1.35, 3.43 | -3.00 / -2.69 / -3.00 | 136, 1.21, 3.13, 0.54 | 0.42 | pass: — |
| B21 | 932 (98%) | 2.34 | 1.66 | 5.18 | 7.32 | 11.19 | 59% | 84% | 89% | 99% | 0.26, -0.37 | 0.42 / 1.43 | 0.52 / 2.99 | 726, 1.61, 6.41 | -2.95 / -2.42 / -2.97 | 222, 1.46, 7.30, 0.64 | 0.27 | fail: tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B22 | 705 (98%) | 3.23 | 2.53 | 7.10 | 8.50 | 11.47 | 41% | 69% | 78% | 98% | 0.03, -0.55 | 0.56 / 2.17 | 0.86 / 5.01 | 485, 2.67, 8.05 | -2.97 / -1.94 / -3.00 | 176, 2.53, 8.75, 0.52 | 0.36 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| B23 | 676 (100%) | 1.57 | 1.14 | 3.12 | 4.24 | 10.98 | 77% | 94% | 96% | 100% | -0.19, -0.16 | 0.50 / 1.35 | 0.55 / 2.58 | 560, 1.10, 3.57 | -3.00 / -2.61 / -3.01 | 164, 1.01, 3.92, 0.55 | 0.25 | pass: — |
| B24 | 523 (99%) | 3.17 | 2.51 | 6.90 | 8.26 | 11.69 | 40% | 72% | 80% | 98% | -0.29, -0.19 | 1.03 / 5.06 | 1.29 / 4.76 | 294, 2.10, 7.20 | -2.99 / -1.83 / -3.02 | 138, 2.22, 7.93, 0.31 | 0.64 | fail: tile_median_gt_2um, tile_p95_gt_5um, tile_frac_le5_lt_0.90 |
| extra0 | 752 (100%) | 0.95 | 0.78 | 1.84 | 2.22 | 6.46 | 93% | 100% | 100% | 100% | -0.17, -0.24 | 0.34 / 0.81 | 0.38 / 1.32 | 515, 0.71, 1.98 | -3.00 / -2.81 / -3.01 | 199, 0.72, 1.92, 0.67 | 0.39 | pass: — |
| extra1 | 778 (100%) | 0.86 | 0.69 | 1.39 | 1.86 | 11.48 | 96% | 98% | 99% | 100% | -0.16, -0.17 | 0.35 / 0.75 | 0.34 / 1.01 | 341, 0.66, 1.48 | -3.00 / -2.82 / -2.99 | 241, 0.60, 1.68, 0.64 | 0.26 | pass: — |
| extra2 | 705 (100%) | 1.87 | 1.82 | 2.55 | 2.83 | 5.65 | 62% | 99% | 100% | 100% | 1.61, -0.21 | 0.30 / 0.60 | 0.34 / 0.90 | 370, 1.82, 2.71 | -3.00 / -2.57 / -3.01 | 204, 1.83, 2.78, 0.67 | 0.24 | pass: — |
| extra3 | 945 (100%) | 0.95 | 0.70 | 1.63 | 2.22 | 11.22 | 94% | 99% | 99% | 100% | -0.16, -0.22 | 0.23 / 0.54 | 0.28 / 0.89 | 773, 0.71, 1.96 | -3.00 / -2.87 / -3.00 | 242, 0.64, 1.95, 0.73 | 0.42 | pass: — |
| extra4 | 164 (98%) | 2.02 | 1.42 | 4.47 | 6.10 | 8.98 | 70% | 88% | 91% | 100% | -0.30, -0.08 | 0.92 / 4.09 | 1.00 / 4.06 | 36, 1.14, 2.75 | -3.00 / -2.49 / -2.99 | 55, 1.17, 5.27, 0.35 | 0.94 | fail: tile_p95_gt_5um |
| extra5 | 484 (100%) | 0.72 | 0.62 | 1.28 | 1.67 | 3.35 | 98% | 100% | 100% | 100% | -0.18, -0.19 | 0.35 / 0.73 | 0.37 / 0.96 | 267, 0.64, 1.57 | -3.00 / -2.89 / -3.01 | 166, 0.50, 1.54, 0.61 | 0.17 | pass: — |

### TMA5 holdout (tiles outside the s05 fit-prefix bounding box + 50 um)

| Code | Fit-region tiles, median | Holdout tiles, median, p95 |
|---|---|---|
| extra0 | 85, 0.98 | 667, 0.75, 2.25 |
| extra1 | 34, 0.56 | 744, 0.70, 1.93 |
| extra2 | 40, 1.63 | 665, 1.83, 2.83 |
| extra3 | 43, 0.81 | 902, 0.70, 1.98 |
| extra4 | 60, 1.50 | 104, 1.36, 6.25 |
| extra5 | 65, 0.57 | 419, 0.63, 1.73 |

### By slide

| Key | Samples | Pass | Fail | Insufficient | Confident tiles | Tiles > 5 um | Median of sample tile medians |
|---|---:|---:|---:|---:|---:|---:|---:|
| TMA1 | 6 | 1 | 5 | 2 | 4398 | 2010 (46%) | 5.51 |
| TMA2 | 6 | 0 | 6 | 1 | 2612 | 792 (30%) | 3.40 |
| TMA3 | 4 | 0 | 4 | 2 | 6760 | 3579 (53%) | 5.49 |
| TMA4 | 8 | 3 | 5 | 0 | 5172 | 637 (12%) | 1.58 |
| TMA5 | 6 | 5 | 1 | 0 | 3828 | 36 (1%) | 0.74 |

### By disease group

| Key | Samples | Pass | Fail | Insufficient | Confident tiles | Tiles > 5 um | Median of sample tile medians |
|---|---:|---:|---:|---:|---:|---:|---:|
| Control | 9 | 1 | 8 | 0 | 4060 | 1073 (26%) | 2.89 |
| IPF | 12 | 7 | 5 | 3 | 9957 | 2367 (24%) | 1.49 |
| Other ILD | 9 | 1 | 8 | 2 | 8753 | 3614 (41%) | 2.53 |

### Field model (post-hoc diagnostic, nothing applied)

Fitted on one checkerboard half of the tiles and scored on the other. Median held-out residual in µm, in the order raw → affine → smooth (150 µm Gaussian).

- B01 5.26 → 4.81 → 2.57; B02 4.39 → 3.98 → 1.79; B03 6.11 → 5.73 → 2.84; B04 0.93 → 0.90 → 0.38
- B05 6.90 → 6.25 → 2.31; B06 5.76 → 5.03 → 2.03; B07 3.08 → 3.08 → 1.95; B08 2.42 → 2.40 → 1.67
- B09 4.25 → 4.01 → 2.31; B10 3.73 → 3.76 → 1.55; B11 4.45 → 4.15 → 1.80; B12 1.90 → 1.84 → 0.95
- B13 2.47 → 2.45 → 0.99; B14 6.42 → 5.44 → 1.72; B15 6.50 → 6.37 → 3.68; B16 4.56 → 4.48 → 1.34
- B17 2.89 → 2.84 → 1.99; B18 1.50 → 1.36 → 0.78; B19 1.35 → 1.30 → 0.91; B20 1.47 → 1.32 → 0.92
- B21 1.66 → 1.63 → 0.71; B22 2.53 → 2.48 → 1.12; B23 1.14 → 1.15 → 0.66; B24 2.51 → 2.41 → 1.51
- extra0 0.78 → 0.77 → 0.46; extra1 0.69 → 0.65 → 0.41; extra2 1.82 → 0.74 → 0.44
- extra3 0.70 → 0.68 → 0.38; extra4 1.42 → 1.49 → 1.21; extra5 0.62 → 0.57 → 0.39

The affine scale is under 0.26% and the rotation under 0.08° in every sample.

## Provenance and run record

- Inputs: 30 of 30 matched their recorded SHA-256, hashed while streaming. B1 B06, B12, B23 and B24 used the coordinator-restored supplements, checked against `vm/fetch.jsonl`.
- TMA5 fit-point files: 6 of 6 hashes match.
- Transform records: one hash set, the same before and after all 30 samples.
- Compute: one thread per process, one job and later two (gated on free memory). Peak was 1.38 GB, on B14. The total was 60 process-minutes on the local CPU. No network, cloud or uploads.
- Code change during the batch: band height and stain lookup, after B13. B13 was re-run under the final code. Its JSON (excluding compute timing), tiles and pairs are bit-identical to the first run, whose copies are kept in `local/.../consistency/`.
- Estimator changes after the B07 pilot, and the null and injection stress per sample, are in [geometry/stress.json](geometry/stress.json). That file is separate from `s06/stress.json`, which `s06/stress.py` regenerates.
- Private outputs: `local/phase2/s06/geometry/samples/<code>.{json,tiles.npz,pairs.npz}`, `summary.{md,json}`, `field_model.json`, `run.jsonl` and `logs/`.

## Reproduction

```
.\run.ps1 python -B -W error -m unittest phase2.s06.geometry.test_detect phase2.s06.geometry.test_fields
.\run.ps1 python -B -m phase2.s06.geometry.run inventory
.\run.ps1 python -B -m phase2.s06.geometry.run all --jobs 1
.\run.ps1 python -B -m phase2.s06.geometry.run summarize
.\run.ps1 python -B -m phase2.s06.geometry.stress
.\run.ps1 python -B -m phase2.s06.geometry.field_model
```

The code is in [geometry/core.py](geometry/core.py), [run.py](geometry/run.py), [summarize.py](geometry/summarize.py), [stress.py](geometry/stress.py) and [field_model.py](geometry/field_model.py). Tests are in [test_detect.py](geometry/test_detect.py) (18, one expected failure) and [test_fields.py](geometry/test_fields.py) (30). Haiku 5.5 workers at medium effort wrote them as two disjoint files. The coordinator re-ran them: 47 passed. One showed the expected failure.

The expected failure records a known limitation. When a neighbour lies about 10 µm away, the sub-pixel centre can be pulled by up to 0.14 µm.

Limits: one CPU thread per process, with a 2.8 GB memory guard per process.

## Scope gaps

- These are proxies. There is no ground-truth landmark TRE, and all 360 human marks are still blank.
- The B1 study's own warp and fitting data are unknown. P3 shares its signal type with the earlier B1 4 µm check.
- The 10 µm and 12 µm search ranges saturate in the samples with the largest offsets. Their p95 values and injection recovery are censored, which is why five samples are insufficient.
- Thresholds were fixed before the run. The "agreed" view and the field model were added after the pilot, are descriptive, and do not affect the flags.
- Slide and disease are confounded. The analysis makes no causal attribution.


## Independent checks after review

The two methods share images, spatial geometry and staining artifacts. Agreement cannot establish true landmark error. P2 limits each axis to about 10 µm and searches within 12 µm. Treat p95 above 10 µm as a warning that the search can saturate. Keep the computed values for reproducibility. Do not treat a smooth fit as a correction. In the independent review, neighboring vectors increased reciprocal-pair residuals in B05 and B15. No correction entered a transform.

The P2 negative control in pair_null.py reconstructs image coordinates from saved reciprocal pairs. It uses four 30 µm shifts. This control selects points that matched initially. It cannot test all detected nuclei. Contrast passed for 73,880 of 73,989 returned shifted windows. Of these, 15,295 still gave a magnitude within 5 µm. Native windows gave 16,347 within 5 µm out of 20,381. Contrast is a weak filter. It cannot serve as calibrated confidence. The initial flags remain descriptive.

B1 and TMA5 use different processing and different origins. Do not pool their disease groups for inference. The seven original control samples all triggered local flags. Three of eight original IPF samples met the diagnostic criteria. Array and disease vary together. Excluding flagged samples would remove the control group.

The post hoc spatial check in coherence.py links adjacent 100 µm windows if both vectors exceed 5 µm and differ by at most 2 µm. It permutes vectors within each sample 199 times with seed 606. In 14 of 15 primary samples the link count exceeds every shuffle. This supports spatial dependence. It cannot identify physical motion. For a locally constant translation, the overlap fraction of a 54.4 µm square is the product of the remaining width and height fractions. Across primary samples the median of the sample p95 area losses is 22.08%. This is a geometric scenario. No expression or prediction error enters it.
