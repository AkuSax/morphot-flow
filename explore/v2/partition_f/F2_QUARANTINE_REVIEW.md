# F2 image review for GSE268014

**Release both Visium2 sections after one transpose. Retain GSM8283912 with a mandatory sensitivity analysis.**
The primary set contains 23 donors on seven slides.
The minimum two-sided slide sign-flip p is 0.015625.
This review establishes image eligibility only.
F2 retains the provenance status `NO_MATCHING_IDENTIFIER_FOUND`.

| Section | Donor | Slide | Image transform | Decision | Label 1 | tf ≥ 0.50 | tf ≥ 0.95 |
|---|---|---|---|---|---:|---:|---:|
| [GSM8283917](quarantine_overlays/GSM8283917.png) | P5456 | Visium2 | transpose_once | release_to_eligible | 3,050 | 2,975 | 2,352 |
| [GSM8283919](quarantine_overlays/GSM8283919.png) | P5418 | Visium2 | transpose_once | release_to_eligible | 3,213 | 3,036 | 1,709 |
| [GSM8283912](quarantine_overlays/GSM8283912.png) | P5659 | Visium6 | identity | release_with_mandatory_sensitivity_exclusion | 4,423 | 2,064 | 71 |

Label 1 means `in_tissue=1`.
Each section has 4,992 spot coordinates.
All label 1 spots have a complete 112 µm square patch.
The frozen G3 rule requires at least 99.9% of the patch inside the image.
The tissue fraction (tf) measures the mask coverage of this patch.
Keep tf ≥ 0.50 for the primary analysis.
The 0.95 column shows the effect of a stricter threshold.

## Visium2 geometry

The review swapped the two spatial axes of each full-resolution RGB image once.
It kept the original coordinates, scale and pitch.
It used no shift or additional rotation.
All dimensions use width × height in pixels.

| Measure | GSM8283917 | GSM8283919 |
|---|---:|---:|
| Original TIFF | 20745 × 20218 | 22775 × 23999 |
| TIFF after transpose | 20218 × 20745 | 23999 × 22775 |
| Hires PNG | 1949 × 2000 | 2000 × 1898 |
| tissue_hires_scalef | 0.09640877 | 0.08333681 |
| Hires dimensions divided by scale | 20216.003171 × 20745.000688 | 23998.998762 × 22775.049825 |
| Original maximum relative error | 0.02616723122113916 | 0.05374083413593252 |
| Maximum relative error after transpose | 9.877468445368047e-5 | 2.1876975764328054e-6 |
| Axis ratio | 1.0045894969279046 | 1.0045894180456225 |
| Lattice pitch in pixels | 234.24753881378723 | 234.27487311010756 |
| mpp_pitch in µm/px | 0.42689882893281544 | 0.4268490200099295 |
| Hires NCC after transpose | 0.9995936155319214 | 0.999738335609436 |
| Next highest NCC | antitranspose 0.6132829785346985 | rot270 0.534233033657074 |
| Margin over the other seven orientations | 0.3863106369972229 | 0.46550530195236206 |
| Mask Dice | 0.9832420773187324 | 0.9631299307679922 |

Both dimension errors fall below 0.001.
Both axis ratios fall within [0.98, 1.02].
The frozen lattice fit uses the geometric mean of the two principal pixel scales.
Divide 100 µm by the fitted pitch in pixels.
Both values fall within [0.4263, 0.4274] µm/px.
Do not use the spot diameter to estimate scale.

The gate compares the 4 µm/px grayscale image with the hires PNG.
The script reports all eight D4 orientations relative to the original TIFF.
Both corrected images exceed 0.90 NCC.
The review uses a margin of 0.05 over the next highest score as a separation check.
The new NCC values differ from the original best scores by less than 0.000001.

### Corner and overlay checks

The review used the bounding box of all spot centers.
The yellow crosses mark its corners.
The bottom row shows the TIFF and PNG crops in pairs.
Each crop extends 200 hires pixels from the corner in each direction.
The image boundary limits each crop.
The review compared the two grayscale crops without a shift.
It checked each corner for NCC ≥ 0.90 and a scale residual below one hires pixel.
The residual compares the supplied scale with the separate width and height ratios.
It measures rounding error in the projection.
It does not measure a fiducial center offset.

| Section | Full-resolution x bounds | Full-resolution y bounds | Top left NCC | Top right NCC | Bottom left NCC | Bottom right NCC | Maximum residual in hires pixels |
|---|---|---|---:|---:|---:|---:|---:|
| GSM8283917 | 2579–17723 | 2016–17968 | 0.999568 | 0.998120 | 0.998963 | 0.999061 | 0.168755 |
| GSM8283919 | 4614–19760 | 3334–19287 | 0.998953 | 0.999449 | 0.999297 | 0.998826 | 0.003517 |

All eight corners fall inside both images.
The paired crops show matching fiducial rows and tissue edges.
The overlays show the same inferior tissue projections on both images.
Most mask disagreements occur near tissue edges and gaps.
Cyan marks mask positives inside label 1.
Orange marks mask negatives inside label 1.
Red marks mask positives outside label 1.

## GSM8283912 mask exception

The original gate reported `drop` because Dice fell below 0.70.
The review reproduced Dice 0.6678700361010831.
The TIFF measures 19525 × 20520 pixels.
The PNG measures 1903 × 2000 pixels.
The scale is 0.09746589.
The maximum relative dimension error is 1.129913294795627e-5.
Identity gives NCC 0.9960912466049194.
The next highest NCC is 0.36358919739723206.
All four corner NCC values exceed 0.997.
The original shift and scale search increased Dice only to 0.6706533114067873.
Keep identity and the original spot coordinates.

The NCC measures agreement between images.
Dice measures agreement between the G2 mask and the supplied spot labels.
G2 requires mask coverage ≥ 0.50 in a 55 µm square.
More than half of that square must lie inside the image.

| Reference | Mask positive | Mask negative | Mismatch rate |
|---|---:|---:|---:|
| Label 1 | 2,220 | 2,203 | False negatives 2,203/4,423 = 49.8078% |
| Label 0 | 5 | 564 | False positives 5/569 = 0.8787% |

**The mask misses pale, fragmented staining throughout the tissue.**
The white point was RGB (181, 181, 180).
The frozen rule computes M = 1 − min(R,G,B)/255 after white balance.
The Otsu threshold of 0.201171875 missed 1,371 label 1 spots before cleanup.
The 3 × 3 opening and removal of components below 2,000 µm² removed another 832 spots.
Only five of the 2,203 missed spots had zero pixels above the threshold.

The median spot mean M was 0.316106 for true positives.
It was 0.204572 for false negatives and 0.012641 for label 0.
Of 2,203 false negatives, 2,040 (92.60%) exceeded the label 0 95th percentile of 0.134481.
The overlay shows misses throughout the interior.
Full-resolution 178 × 178 pixel crops showed pink and purple structures in pale regions.
The review sampled the 5th, 25th, 50th, 75th and 95th percentiles of false-negative mean M.
The crop centers were (5560,8153), (14279,11351), (9014,11467), (7109,13470) and (6968,14893).
These checks support a mask exception.
They cannot establish the tissue type or verify every spot label.

Keep the frozen threshold and cleanup.
G3 retains 2,064 spots at tf ≥ 0.50.
These include 237 G2 false negatives because G3 uses a larger patch.
Only 71 spots reach tf ≥ 0.95.
This selection can favor darker tissue.

## Mandatory sensitivity analysis

Keep GSM8283916 and GSM8283918 out of both analyses.
Keep the original GSM8283904 shrink exception.
Use the [V2 register](eligibility_amendment_v2.json) for the primary analysis.
Nest donors within slides.
Use one sign per slide for all donors on that slide.
Never use spots as independent replicates.

Repeat the complete analysis after removing GSM8283912 and donor P5659.
Keep all other eligibility rules, transforms, thresholds, model settings and seeds fixed.
Recompute the Visium6 estimate with P5766, P5764 and P5707.
Recompute the aggregate estimate and the two-sided sign-flip test.
Enumerate all 128 slide sign assignments.
Report both estimates, their difference, both p values and any change in effect direction.
This image review calculated eligibility and the minimum possible p only.

| Set | Visium2 | Visium3 | Visium4 | Visium5 | Visium6 | Visium7 | Visium8 | Donors | Slides | Minimum two-sided p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary | 2 | 4 | 3 | 2 | 4 | 4 | 4 | 23 | 7 | 2/128 = 0.015625 |
| Without GSM8283912 | 2 | 4 | 3 | 2 | 3 | 4 | 4 | 22 | 7 | 2/128 = 0.015625 |

## Audit and reproduction

The review used 12 files from the F2 staging prefix.
Each section supplied a TIFF, a hires PNG, a positions CSV and a scale JSON file.
The script checks the gate filename filter and the exact object path before each download.
It checks the size and SHA-256 digest before decompression.
The review accessed zero RNA files.
It preserved V1 and both original gate records.
The [review JSON](f2_quarantine_review.json) contains all input digests and exact measurements.

Run these commands from the Partition F directory in PowerShell.
Set `$scratch` to the designated scratch directory.
The first command downloads missing inputs.
The second command runs offline.

```powershell
python verify_f2_quarantine.py --scratch $scratch --download
python -m pytest -p no:dash -v test_f2_quarantine_review.py
```

