# Existing registration audit

Commit 6bef603 contains the December 20 decisions and s05 work. The initial working tree was clean. The December decisions adopt B1, protocol v2 and Midnight-12k. They leave the 13-donor split tentative. The s05 data resolution and coordinator verification supersede the early TMA5 and Sweden notes. No approved change removes the human gate.

## Verified inventory

- The adapter metadata identify 15 primary samples. Counting unique coded donors gives 7 IPF and 6 controls. The v2 row counts sum to 28,517. The measured panel contains 343 columns. The atlas shares 336. B19 keeps its structural zero. We used metadata only.
- The original review covers 24 samples. Nine samples have other ILD. They remain in registration review. They do not increase the primary donor count. The production scorer found 288 blank records.
- The corrected TMA5 release map contains six additional candidate donors. Four have IPF. Two are controls. The transform provenance check verified six records and 72 PNGs. All 72 records were blank. The combined candidate population has 11 IPF and 8 control donors. The split would use the same four training controls in each balanced eight-donor draw after two balanced four-donor evaluation sets.
- The Swedish metadata contain 25 sections and 124,800 spots. The s05 feature audit found 336 shared IDs and symbols in every section. The alignment tables agree within 0.5135 pixels. Table agreement does not test image identity. See the separate Swedish report for pixel checks.

## Coordinates and independence

The source images use registered crops. The source study describes nonlinear alignment. We cannot reconstruct its local warp from these crops. For B1 the protocol uses zero origin. For TMA5 subtract the fixed crop origin in µm before division by 0.2125 µm per pixel. Positive x points right. Positive y points down. The B1 grid reports the shift applied to points. The dominant-blob screen reports spatial minus image. Reverse one sign before comparing the vectors.

The s05 fit used the first 8 MiB of each coordinate file. Two later windows per file gave nine zero and three 1.7 µm maximum axis differences. A compressed file offset does not ensure spatial separation. The whole-image check reused fitting points. It counted 9,456,501 nuclear transcript locations. These are not independent nuclei. Five peaks were zero. One x peak was −1.7 µm. The same stain and correlation algorithm supplied the fit and the check.

The original grid searched ±40 µm at 2 µm intervals. We read all 24 saved correlation surfaces. B01 and B05 peak at (2,2). B06 peaks at (2,4). The other 21 peak at zero. A tile spans 54.4 µm at 256 pixels. A 5 µm translation equals 9.2% of its width. It can change cell assignment at a boundary.

## Selection and rendering

The candidate generator first filters nuclear point counts. Then it tests separation among retained cells. Weak neighbors can remain. The selection favors isolated, well sampled nuclei away from edges. Even spacing in the candidate list does not guarantee spatial coverage. The H&E crop starts on an integer pixel. The spatial frame starts at a continuous coordinate. For the 30 µm window the difference is 0.0875 to less than 0.30 µm per axis before display rounding.

The spatial centroid defines the window center. The H&E nucleus can lie elsewhere. Two clicks at (15,15) give zero distance on all 360 pairs regardless of content. The original scorer checks distances and completeness. It cannot detect this shortcut. We preserved the original files. We require a separate audit of reviewer performance.

The release and state records support donor grouping. They do not prove atlas independence. No review can resolve unknown donor overlap from images alone.
