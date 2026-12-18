# Stage 2a Step 0 retest · result · 2026-12-17

**Both gate slides reproduce exactly, with different models.** Rules: docs/STAGE2A_RETEST.md, locks `config/lock-exp003-stage2a-retest-v1*.json`, written before inference. The first run's FAIL (results/STAGE2A_STEP0.md) stays on record.

| Slide | HEST release | Checkpoint | F1 | Class agreement |
|---|---|---|---|---|
| **TENX152 (gate)** | v1.1.0 | **CellViT-256-x40** | **1.000** | **1.000** |
| TENX152 | | SAM-H-x40, x20 (earlier, our own tiles) | 0.63, 0.60 | 0.69, 0.60 |
| **TENX29** | v1.0.0 | **CellViT-SAM-H-x40** | **1.000** | **1.000** |
| TENX29 | | CellViT-256-x40 | 0.53 | 0.56 |
| TENX29 | | SAM-H-x20 / 256-x20 | 0.34 / 0.14 | 0.44 / 0.38 |

## Why the two differ

HEST's repository gained CellViT code on 2024-07-30. From its first commit the name `CellViT-SAM-H-x40.pth` pointed at the Google Drive file that is **CellViT-256-x40** (179 MB), and HEST renamed the entry in January 2026. Dataset release v1.0.0 (June 2024) predates that code, so its slides were labelled elsewhere with the genuine SAM-H-x40. Our results match that history exactly: the June slide reproduces with SAM-H-x40, the later slide with CellViT-256-x40.

## What was ruled out first

- **Filtering:** re-running the saved TENX29 maps at the 20x post-processing setting changes little (F1 0.48 against 0.50).
- **Tiling:** HEST's own cell numbering groups into 960-pixel tiles on both slides, so the tile grid is the same.
- **Resolution and resizing:** both slides sit on the same 0.25 um grid; the image guard passed (median 1.9 and 2.3 grey levels from our stored patches).

## Not verified

Only one slide per release was tested. The other 7 release-1.0 slides and 2 release-1.1 slides are assumed, not shown, to follow the same split. A second early-release slide could not be obtained: the 10x pages for TENX49 and TENX70 require submitting personal details, the ZEN slides are 1 GB Hamamatsu files that our partial reader cannot open, and the Mendeley listings for the MEND slides did not resolve.

**So our 12 slides carry composition features from two different models.** Validating one of them on Orion would cover only part of the cohort.

## HEST release and Stage 1 (post hoc)

| Group | Slides | Phikon gain | ImageNet gain |
|---|---|---|---|
| v1.0.0 (SAM-H-x40) | 9 | +0.034 | **-0.019** |
| v1.1.0 (256-x40) | 3 | +0.109 | **+0.086** |

Permutation tests (200,000 draws): Phikon p 0.077, ImageNet p 0.023, and **Phikon minus ImageNet p 0.333**.

The association is at least as strong for the ImageNet control as for Phikon, and disappears entirely in the difference between them. So these three slides are simply more predictable from any image model; this is not evidence that label provenance inflates Phikon's gain. It does mean Stage 1's positive result rests disproportionately on the release-1.1 slides, which are also the only ones whose labels we have verified. Within v1.1 the spread is wide (MISC42 +0.004, TENX152 +0.176), and n is 3.

## Runs

`unico-cpu-20261021`, two sessions: 22:20-22:42 and 02:11-02:37 UTC, both TERMINATED and confirmed, job folders removed. About 49 minutes in total, roughly $2.00 to $2.30 at an unverified $2.50 to $2.80 per hour. One earlier start aborted after about a minute on an SSH retry bug, since fixed. Checkpoint CellViT-256-x20 SHA256 `457d25ec…`; the other three match the hashes already recorded.

## How much does the checkpoint change composition? (TENX29, free check)

Same tiles, same pixels, only the checkpoint differs. Spot fractions were rebuilt at the project's 35 and 150 um radii for the 179 spots whose neighbourhoods lie inside the scored squares.

| Radius | Mean squared correlation between the two models | Largest shifts in mean fraction |
|---|---|---|
| 35 um | **0.17** | Inflammatory 0.18 to 0.06; Connective 0.23 to 0.44 |
| 150 um | **0.40** | Epithelial 0.19 to 0.31 |

In the language of `streams/methods/correlated_noise.py`, a checkpoint swap alone puts the fraction reliability at 0.17 to 0.40, **below the lowest value simulated there (0.50)**, where region-level error produced false gains up to +0.030. Neither model is truth, so this bounds how model-dependent our composition features are, not how wrong they are. It is one slide, and the coarsest one (0.73 um per pixel, upsampled), so it is probably a worst case; the equivalent clean comparison on TENX152 has not been run.
