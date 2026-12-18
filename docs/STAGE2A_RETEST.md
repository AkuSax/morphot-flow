# Stage 2a Step 0 retest · reproduce the HEST labels exactly · v1, 2026-12-17

Status: prepared and locked by `config/lock-exp003-stage2a-retest-v1.json`. **Not started.** The downloads and the VM need the user's approval. The first run (`results/STAGE2A_STEP0.md`, FAIL) stays on record unchanged. Orion stays on hold.

**Question.** With HEST's own model, tiles and settings, do we reproduce its stored nuclei and classes?

## What HEST ran (evidence: results/STAGE2A_RETEST_PREP.md)

| Setting | HEST, 2024 | First run |
|---|---|---|
| Software | `cellvit-light` 0.0.3 to 0.0.5, a repackaging of the authors' code | authors' code |
| Model | file named `CellViT-SAM-H-x40`, but the link fetched **`CellViT-256-x40`** (179 MB) | SAM-H x20 and x40 |
| Pixel size | 0.25 um, resize factor rounded to 1/32 | 0.25 or 0.5 um |
| Source | full-resolution scan, Lanczos resize | 0.5 um stored patches, bicubic |
| Tiles | 1024 px every 960 px from the slide origin | our own squares |
| Post-processing | 40x setting, then HEST's cleaning of tile-edge duplicates | 40x or 20x, no cleaning |

## Design

- **Same squares:** the 40 TENX152 squares of the first run; the 12 TENX29 squares stay diagnostic only.
- **Images:** the public 10x Genomics scans, byte ranges only (847 MB for TENX152, 239 MB for TENX29), cut on HEST's tile grid (286 and 92 tiles).
- **Models:** CellViT-256-x40, the primary candidate; CellViT-SAM-H-x40, the comparison. Both on identical tiles.
- **Image guard:** before inference, scan pixels must match the stored patches (median grey-level difference at most 6). Otherwise stop: wrong scan.
- **Metric and gate unchanged:** F1 at least 0.85 (one-to-one within 6 um) and class agreement at least 0.90 on the same nuclei, scored by the locked `step0.agreement`.

## Reading the result, fixed now

| Result on TENX152 | Reading | Next |
|---|---|---|
| CellViT-256-x40 passes | HEST's labels came from it, and we can reproduce them | Ask to resume Stage 2a with it |
| Only SAM-H-x40 passes | The HEST name was right after all | Same, with SAM-H-x40 |
| Neither passes | The HEST labels cannot be rebuilt from public parts | Stop validating these labels; rethink composition |

If both pass, the higher F1 times class agreement is used.

## Checks already done without images

Redrawing HEST's own outlines as perfect model output and running the whole pipeline gives F1 0.99 and class agreement 1.00 on both slides, so the pipeline itself can clear the gate.
