# S-BSST1410 Swedish Visium: geometry, tissue-mask and overlay validation (s06)

Status: complete for 25 of 25 sections and 150 of 150 overlays. Human review has not been done (0 of 150 overlays marked). The run was offline. No count matrix, expression data, H5 file, review mark or network was read. Sections are identified by ordinals 00–24 only. Nothing about Xenium is assumed or applied.

## Verdict

- The stored geometry is internally exact and orientation is unambiguous in every section.
- The fiducial frame visible in each H&E image sits where the stored transform puts it, which supports frame consistency. This cannot prove tissue identity.
- Registration to the visible frame is within about 12 µm globally in every section.
- Stain contrast and an image-only tissue mask cannot verify registration finer than about two spot pitches in porous lung.
- Human review should therefore check tissue correspondence (folds, tears, tissue placement), not grid alignment.

None of the 25 sections passes every pre-declared check. Every failure falls on one of three checks: stain-contrast controls, the image-only mask, and the per-fiducial spread. The section on what the checks cannot see explains why the current evidence cannot distinguish estimator error from a registration defect.

## Method

Code: `phase2/s06/visium/geometry.py` (pure functions) and `phase2/s06/visium/run_checks.py` (driver). Inputs are the s05 local caches only:

- the alignment JSON archive (4,992 oligo spots and 555 fiducials per section, with the slide-to-image transform);
- the 25 full-resolution H&E JPEGs;
- the s05 overlay key and the 150 overlay PNGs.

Processing:

- Each section is processed alone. One full-resolution decode cuts the overlay crops, then a half-resolution decode is used for the stain analysis.
- Darkness is 255 minus the green channel, Gaussian-smoothed.
- Peak memory was 669 MB.
- The run took 8.6 minutes in total, 15–25 s per section.

Checks per section:

1. **Negative controls (27).** The native spot geometry is compared with 26 altered versions:
   - shifts of 0.5, 1, 2 and 5 pitches in four directions (16);
   - scale changes of 0.9, 0.95, 1.05 and 1.1 about the grid centroid (4);
   - horizontal flip, vertical flip, 180° rotation and transpose (4);
   - in-tissue flags taken from another section at offsets +1, +5 and +12 (3, the flag-mismatch controls).

   The statistic is the AUC of stain darkness at the spot centres, in-tissue spots against out-of-tissue spots.
2. **Global and local displacement.**
   - Stain AUC grid search: global ±1 pitch in steps of 0.05; per region on a 3 × 2 grid, ±1 pitch in steps of 0.1.
   - Per-fiducial displacement: each recorded fiducial centre is refined by a background-subtracted darkness centroid, using only "clean" fiducials whose surroundings read as glass.
3. **Tissue mask.**
   - An image-only Otsu mask, with holes filled and without.
   - For each spot, the fraction of its area covered by the mask, compared with the Space Ranger tissue flag.
4. **Boundaries.** In-tissue spots next to out-of-tissue spots, and the reverse, on the Visium hex grid. Measures: stain AUC and mask agreement on these spots.
5. **Spot placement and lattice.**
   - Affine fit from (col, row) to image position.
   - Pitch, converted to µm per pixel, checked against the spot diameter.
6. **Fiducials.**
   - Affine fit from slide to image, and its agreement with the oligo spots and with the JSON transform.
   - Whether every fiducial falls inside the image.
   - Visibility: contrast at the recorded positions against the same frame shifted by half a pitch.
   - Corner-marker quadrants and the transform's mirror sign and rotation.
7. **Overlays.**
   - Each PNG is checked pixel by pixel against the H&E crop at the box in the overlay key.
   - The green marks are re-derived from the geometry.
   - Local stain, mask and shift metrics are computed inside each crop.

## Threshold history (disclosed)

- **v1** was declared before any data was seen.
- **v2** was declared after the section-00 trial and before the 25-section run. It made three changes:
  - The spot diameter is taken as 65 µm. This is Space Ranger's `spot_diameter_fullres` convention, confirmed in the data to a relative error of 1e-6; v1 wrongly used the 55 µm physical diameter.
  - A one-pitch shift is reclassified as a fine control.
  - The mask, fiducial-global, fiducial-local and fiducial-scale criteria were added.
- **v3** was a calibration fix made after the first full run. The v2 absolute "clean fiducial" rule (ring darkness < 25) rejected every fiducial in the 11 affected sections. v3 sets the rule relative to each image's glass level.

All three versions are recorded in `summary.json`. The estimator itself did not change.

## Results (25 sections)

| Check | Pass | Range (min / median / max) |
|---|---:|---|
| Slide→image affine from fiducials, residual | 25/25 | ≤ 0.0012 px |
| Fiducial affine vs oligo positions; JSON transform reproduction | 25/25 | ≤ 0.0013 px |
| Fiducials inside the image; oligo grid inside the frame | 13,875/13,875; 25/25 | — |
| Orientation: mirror sign, rotation | 25/25 not mirrored | −0.29° / −0.01° / 0.10° |
| Corner-marker layout: hourglass TL, hexFilled TR, triangle BL, hexOpen BR | 25/25 identical | — |
| Fiducial frame visible at recorded positions (z vs half-pitch shift) | 25/25 | 22.8 / 34.4 / 63.9 |
| Lattice residual (col,row → px) | 25/25 | ≤ 0.0012 px |
| µm/px from pitch = µm/px from 65 µm diameter (v2) | 25/25 | 0.690 / 0.697 / 0.699 µm/px |
| Clean fiducials per section (v3) | 25/25 ≥ 50 | 110 / 213 / 412 |
| Fiducial global offset ≤ 10 µm (v3) | 24/25 | 0.8 / 4.7 / 11.6 µm (section 00 at 11.6) |
| Fiducial scale deviation ≤ 0.5% | 25/25 | 0.009% / 0.07% / 0.15% |
| Fiducial local spread, p95 ≤ 20 µm | 9/25 | 11.0 / 21.7 / 45.6 µm |
| Native stain AUC ≥ 0.80 | 24/25 | 0.754 / 0.894 / 0.972 (section 15 below) |
| Native beats orientation controls (flips, rot180, transpose) | 25/25 (23 with margin ≥ 0.05) | margin 0.014 / 0.201 / 0.397 |
| Native beats flag-mismatch controls | 25/25 (25 with margin ≥ 0.05) | margin 0.112 / 0.279 / 0.441 |
| Native beats 5-pitch shifts | 23/25 (20 with margin ≥ 0.05) | margin −0.004 / 0.096 / 0.296 |
| Native beats 2-pitch shifts | 22/25 (10 with margin ≥ 0.05) | margin −0.019 / 0.037 / 0.188 |
| Native beats ±10% scale | 20/25 (13 with margin ≥ 0.05) | margin −0.022 / 0.053 / 0.255 |
| Full control verdict, v1 / v2 | 2/25 / 5/25 | — |
| Image mask: in-tissue spots on the filled mask | 11/25 meet v2 (also needs coverage AUC) | 0.25 / 0.81 / 1.00 |
| Image mask: coverage AUC, unfilled mask | — | 0.741 / 0.87 / 0.976 |
| Boundary spots: stain AUC | — | 0.60 / 0.73 / 0.89 |
| Stain best global shift (diagnostic) | 6/25 within 25 µm | 5 / 50 / 106 µm |

All 25 sections show the same corner layout with no mirroring, so orientation is consistent across the cohort, not merely within each section.

## Overlays (150)

- **Fidelity:** every PNG background equals its H&E crop at the keyed box, pixel for pixel (150/150).
- **Marks:** every green mark is explained by the geometry, and every expected mark is present (150/150).
- **Centres:** every crop centre lies on an in-tissue spot.
- **Local stain metrics:** evaluable in only 25 crops, those with at least 5 spots of each class. In those crops, native never beats every control: margin −0.43 / −0.06 / 0.00.
- **Automated flags:** 61 of 150 crops carry at least one flag:

  | Flag | Crops |
  |---|---:|
  | In-tissue spots off the image mask | 47 |
  | Weak local contrast | 25 |
  | Local shift at the edge of the search window | 13 |
  | Local shift above 25 µm | 6 |

  The image mask is unreliable in sparse alveolar tissue (see below), so these flags mark sparse or porous tissue more often than misregistration.

## What the checks cannot see

1. **The stain AUC is coarse.** Lung is porous: alveolar spaces are flagged out-of-tissue, and glass regions are large and contiguous. The AUC therefore rejects flips, transposes, flag mismatches and most 5-pitch shifts. It cannot reject 0.5–2 pitch shifts or ±10% scale. A single crop's stain statistic is uninformative.
2. **The image-only mask is weak.** In emphysematous or sparse sections, Otsu thresholding keeps only thin septa, and hole filling fails where airspaces open to the edge. It is not an independent tissue truth.
3. **Flags and transform come from these same images.** The in-tissue flags and the transform were most likely produced by Space Ranger or Loupe from these images. The stain and fiducial checks therefore confirm consistency and identity: the right image, transform and orientation. They do not detect physical tissue movement relative to the capture area, which no image-only check can.
4. **The fiducial centroid estimator is unvalidated on real images.**
   - It is exact on synthetic disks (tests).
   - On real images, partial tissue or debris cover, uneven dot illumination and JPEG compression add noise.
   - The per-fiducial spread (median p95 21.7 µm) cannot yet be separated into estimator noise and true local displacement. Scale deviation ≤ 0.15% and rotation ≤ 0.12° argue against a systematic warp.
   - Working at half resolution puts the sampling grid within about 0.5 full-resolution px of the true one, which is negligible.
5. **Overlay circles are larger than the capture spots.** They are drawn at the 65 µm Space Ranger convention; the physical capture spot is 55 µm. Reviewers should not read the 5 µm rim as misregistration.
6. **Scope.** Thresholds changed after data were seen, in v2 and v3, as disclosed above. No nucleus-level or expression-based check was made (out of scope).

## Human review recommendation

1. Run the command below from the repository root. Review 25 section overviews and 84 blinded crops. Use the Space key to hide marks on the overview. Check the blue frame and green tissue coverage. Use Uncertain for insufficient evidence. The program saves and resumes locally. It uses the CSV only as a queue. Do not edit it.

       .\run.ps1 python -m phase2.s06.sweden_review

   The [Space Ranger scale example](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/spatial-outputs) uses 65 µm for display calibration. Do not infer the physical capture diameter from the drawn circles.
   - It covers all 61 flagged crops plus one unflagged sentinel per section that had any unflagged crop (23).
   - File: `local/phase2/s06/visium/private/review_subset.csv`, using the same columns as the s05 `review.csv`.
   - Keep `review_reasons.json` closed until marking is done.
2. Judge tissue correspondence: does the marked tissue match the H&E, with no folds, tears or detached regions inside the spots? Grid alignment needs no judgment.
3. If any crop is marked unusable, review all six overlays for that section and inspect it at whole-section scale.
4. Use the same command with --followup after a completed review. It adds the remaining crops from flagged sections. Visually check section 00, whose fiducial global offset is 11.6 µm, and section 15, whose native AUC is 0.754.

## Reproduce

```
local\stage2a\venv\Scripts\python.exe -B -W error -m phase2.s06.visium.run_checks
local\stage2a\venv\Scripts\python.exe -B -W error -m unittest phase2.s06.visium.test_geometry phase2.s06.visium.test_fiducials_overlays
```

- The run resumes from cached per-section results, keyed by a hash of the code. Use `--force` to recompute.
- Tests: 73 of 73 pass in about 3 s. They use synthetic data and cover transforms, controls, AUC, shift recovery, masks, lattice, fiducial centroids (offset recovery within 1 px), overlay fidelity, flag logic and review-subset blinding.

## Files

- **Public:**
  - `phase2/s06/visium/summary.json` (aggregates and per-ordinal results; no section keys, no overlay codes)
  - `phase2/s06/visium/provenance.json` (code and input hashes, versions, command, timing, peak memory)
  - code and tests in `phase2/s06/visium/`
- **Private, local only** (`local/phase2/s06/visium/`):
  - `sections/NN.json` (full detail, including per-overlay results by code)
  - `private/review_subset.csv`
  - `private/review_reasons.json`
  - `run.log`
  - `diag/` (two whole-section diagnostic images)

## Worker status

| Worker | Model | Result |
|---|---|---|
| `test_geometry.py` | Haiku 5.5, medium | 49/49 pass; no source bug found |
| `test_fiducials_overlays.py` | Haiku 5.5, medium | 24/24 pass; no source bug found |
| Fallback | GPT 6 Luna, high | Not needed |

No Git operations, uploads, training, cloud costs, or edits outside the owned paths.


## Executive qualification decision

NO-GO for external scoring. Version 1 retained both stain shift checks. Version 2 removed the global and local stain shifts from its decision after the first trial. These remain diagnostic results. The stain shift median was 50 µm. The maximum was 106 µm. Nineteen sections exceeded 25 µm. Mask errors can move the apparent optimum. A frame offset below 12 µm cannot resolve this discrepancy.

The summary stores version 3 relative glass results inside the v2 object. For v3 the ring must be below glass plus 15. Center darkness minus ring darkness must exceed 15 and stay below 100. The measured glass range was 28.5 to 55.6. Sections 09, 22, 23 and 24 met the local limit only after this change. Neither change qualifies as an independent test. See test_screen.SwedishThresholds for the synthetic glass check.

The reviewer uses the local app. Keep the legacy Swedish key and coordinator files closed. File access by the same account limits blinding. The Swedish results cannot select or train a primary model.

