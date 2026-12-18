# Stage 2a retest preparation · 2026-12-17

No images downloaded, no VM started. Only file headers and block indexes were read: 1,134 plus 279,042 bytes, no picture data. All checks below ran on the laptop using data already here.

## 1. What HEST ran

- **Settings, confirmed:** every outline vertex on all 12 slides (100%) lies on the grid `cellvit-light` predicts: 0.25 um target, resize factor rounded to 1/32 using HEST's own pixel-size estimate, tiles of 1024 px every 960 px. Neighbouring grids fit only 2 to 10% of vertices.
- **Model, likely but unproven:** from 2024-07-30 to at least 2024-11-23, HEST's code mapped the name `CellViT-SAM-H-x40.pth` to the Google Drive file that is **`CellViT-256-x40.pth`** (179 MB). On 2026-01-07 HEST renamed the entry `CellViT-256-x40.pth`. Both slides entered HEST in 2024. Our first run never tried this model.
- **Software:** `cellvit-light`, not the authors' code. Its model and watershed code are identical to the authors'. It differs in stitching, coordinate scaling and duplicate cleaning at tile edges.

## 2. Could tiles, resizing or post-processing explain the first fail?

| Test, TENX152 unless stated | F1 | Class agreement |
|---|---|---|
| Same model, same tissue, two of our overlapping windows | 0.82 (TENX29 0.68) | 0.81 (0.79) |
| Lanczos instead of bicubic enlargement, 6 windows | 0.97 | 0.98 |
| Extra loss of detail like 0.274 to 0.5 um, 6 windows | 0.83 | 0.87 |
| Post-processing at the 20x instead of 40x setting | 0.99 (TENX29 0.89) | not measured |

- Tile placement alone drops agreement to about 0.8, so any retest must copy HEST's tiles exactly.
- Lost detail costs about as much. Resizing method and post-processing setting cost little.
- Mismatches are only slightly worse near HEST's tile seams (56% matched within 8 um against 64% beyond 50 um). Seams are not the main cause.
- Each of these alone could push a correct model below the gate, so the first fail does not show the model was wrong.

## 3. Cost of the retest

| Item | Size or time |
|---|---|
| CellViT-256-x40 checkpoint | 179 MB, authors' Google Drive, same licence as before |
| TENX152 scan, needed blocks only | 847 MB of 11.2 GB, 113 ranges, public 10x Genomics file |
| TENX29 scan, needed rows only | 239 MB of 533 MB |
| Inference on `unico`, both models, 378 tiles each | about 50 minutes, plus about 10 for setup and transfer: roughly $2.50 to $2.80 at an unverified $2.50 to $2.80 per hour. The 100-minute timer caps it near $5 |
| Laptop alternative, CellViT-256 only | 38 s per tile: about 3 hours for TENX152, 4 for both |

## 4. Stage 1 without TENX152 (post hoc, requested by the user)

| Analysis | Phikon gain | Studies positive | p | ImageNet gain | Difference |
|---|---|---|---|---|---|
| Frozen, all 8 studies | +0.054 | 7/8 | 0.016 | +0.004 | +0.050 |
| TENX152 dropped from scoring only | +0.037 | 6/7 | 0.031 | -0.015 | +0.051 |
| **TENX152 removed and models refitted** | **+0.022** (0.009 to 0.035) | 7/7 | 0.016 | +0.004 | +0.019 (6/7) |

- Refitted without TENX152, the mean gain falls **below the frozen 0.03 bar**. It shrank in 5 of the 7 remaining studies (all but CRC_2020 and ZEN_CMS), so training on TENX152 helps Phikon in other studies too.
- The gain stays positive in all 7 studies and beats the ImageNet network, but its size no longer meets the Stage 1 rule.
- Kernel baselines only (primary in every fold); trees were not refitted. Post hoc, so it cannot change the frozen Stage 1 outcome. It weakens confidence in it.

Files: `results/methods/exp003_stage1/without_tenx152_refit.json`, retest code `streams/vision/cellvit/retest.py`, `infer2.py`, `ceiling.py`, tests `streams/vision/tests/test_cellvit_retest.py`.
