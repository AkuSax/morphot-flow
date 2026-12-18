# Stage 2a feasibility checks · 2026-12-17

**Outcome:** the planned human-labelled datasets are a poor choice. Orion is better. No dataset or model was downloaded. The only data bytes read were one table header with a few of its rows, and the first 2 MB of one H&E file, both from the public Orion bucket.

| | Lizard / CoNSeP | Orion CRC |
|---|---|---|
| Truth | Human-checked nucleus labels | 19-channel image, 17 protein markers, same section |
| Access | Warwick lists both as "Temporarily not available"; their pages require sign-in | Public bucket, no account |
| Licence | Non-commercial Creative Commons. Lizard reported as CC BY-NC-SA 4.0 by a secondary source; CoNSeP unconfirmed | CC BY 4.0 for open HTAN imaging. The bucket itself carries no licence text |
| Overlap with CellViT training (PanNuke) | **Yes or possible.** See below | None found. PanNuke used TCGA and a UK hospital; Orion is from Boston. Not proven slide by slide |
| Area | Small tiles, about 0.5 mm across | Whole sections, so region-level error is measurable |
| Patients | CoNSeP reported as 16; Lizard not checked | 40 |

## Why Lizard would flatter CellViT

- CellViT was trained on PanNuke. Lizard includes PanNuke colon images directly.
- Lizard's labels were started by a model trained on PanNuke colon, then refined. Shared mistakes would count as agreement.
- GlaS, CRAG and CoNSeP come from the same UK hospital as part of PanNuke. Only DigestPath, 168,510 of 495,179 nuclei (34%), comes from hospitals outside PanNuke's sources.
- It merges tumour and normal epithelium.

## What Orion lacks

No plasma-cell, goblet or fibroblast marker, no tumour-normal split, one hospital. The H&E was stained after the fluorescence imaging, so its look may differ from ordinary slides. Protein calls depend on thresholds.

## CellViT

- HEST says it used CellViT trained on PanNuke. Its library defaults to the SAM-H x20 checkpoint, but the version behind the published files is **unconfirmed**. Step 0 tests this.
- Checkpoints: 2.6 GB each on Google Drive, linked from the authors' GitHub. SAM-derived weights are Apache 2.0. The authors' code is Apache 2.0 with a Commons Clause that bars selling or commercial exploitation.

## Cost

| Item | Size or time | Basis |
|---|---|---|
| Two CellViT checkpoints | 5.2 GB | Google Drive listing |
| Orion, 12 patients, only the needed parts | about 1 to 2 GB | estimate; tables are sorted by position, so partial reads work |
| Orion, 12 patients, full files | 22.1 GB (11.4 H&E, 10.7 tables) | bucket listing. The 4.1 TB of raw protein images are not needed |
| CellViT on about 300 tiles | several hours, unmeasured | no GPU on this laptop; Step 0 times it |

## Sources

Warwick data page (warwick.ac.uk/fac/cross_fac/tia/data), Lizard arXiv:2108.11195, CoNIC arXiv:2111.14485, PanNuke arXiv:2003.10778, HoVer-Net arXiv:1812.06499, CellViT arXiv:2306.15350 and github.com/TIO-IKIM/CellViT, HEST arXiv:2406.16192 and github.com/mahmoodlab/HEST, Orion doi:10.1038/s43018-023-00576-1 and github.com/labsyspharm/orion-crc, humantumoratlas.org/data-access, zenodo.org/records/10636591 (Lizard licence, read as a search summary).

## Step 0 is feasible with data already here

Stored TENX152 patches rebuild into continuous tissue: about 98 non-overlapping 1024-pixel tiles are fully covered. Overlapping patches differ by 2.6 grey levels on average, against 34.7 for unrelated patches.
