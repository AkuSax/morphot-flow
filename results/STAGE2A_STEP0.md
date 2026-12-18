# Stage 2a Step 0 · can we reproduce the HEST CellViT labels? · 2026-12-17

**Outcome: FAIL. Stage 2a stops here.** No Orion data was downloaded. Rules, code and inputs were frozen first in `config/lock-exp003-stage2a-step0-v1.json`.

Gate slide TENX152, 40 random 480 um squares, 8,094 stored nuclei. Pass needed F1 of at least 0.85 and class agreement of at least 0.90.

| Checkpoint, input | F1 | Class agreement | Kappa |
|---|---|---|---|
| **x40, 0.25 um (best)** | **0.63** | **0.69** | 0.52 |
| x20, 0.25 um | 0.60 | 0.60 | 0.25 |
| x20, 0.5 um | 0.57 | 0.62 | 0.34 |
| x40, 0.5 um | 0.30 | 0.62 | 0.40 |

Diagnostic slide TENX29, 12 squares: x40 at 0.25 um is again best, F1 0.67, class agreement 0.77.

## What this does and does not show

- **Checkpoint correspondence is not established.** x40 at 0.25 um scores highest on both slides, and stored outlines on all 12 slides sit on a 0.25 um grid. That is consistent with x40 but not proof.
- **Likely cause for TENX152, untested:** lost detail. Stored patches are 0.5 um; the scan was 0.274 um.
- **That may not be the whole story.** TENX29 was scanned more coarsely than our patches, so little detail should be lost, and it fails too. Other candidates: a different CellViT model (HEST's library also lists two smaller ones), different resampling, or a different software version.
- **No placement fault found.** Tiles align with stored nuclei, matched centroids differ by a median 0.3 um, and errors are even across tile quadrants.
- **This is not an accuracy result.** It compares two CellViT runs. It does not say which is right.
- **Observation, not a result:** in one of two TENX152 and TENX29 tiles viewed, the stored labels contain few nuclei inside a large gland. TENX152 supplies 41% of the Stage 1 gain, so how well its glands are labelled matters. Not measured.

## Compute

- **GPU not used.** `cpgpt-a100-40-20261021` could not start: no A100 capacity in us-central1-f. The user then chose `unico-cpu-20261021`, 80 vCPU. **There is no A100 benchmark.**
- 520 windows of 1024 px in 2,672 s with ten processes: 0.19 windows per second, including model loading. The laptop took 65 to 71 s for one window.
- Orion at 0.25 um, twelve 4 mm2 regions, about 1,000 windows: about 1.4 hours on this VM.
- VM on 50 minutes, 20:28 to 21:18 UTC, TERMINATED confirmed, job folder removed. About $2.1 to $2.3 at an unverified $2.50 to $2.80 per hour.

## Kept locally

- Checkpoints in `local/vision/weights/cellvit/`: x20 SHA256 `5d1bf9c7…eaf22c`, x40 `b324c10f…b278cf`, 2.80 GB each. Full hashes are in the lock.
- Authors' code at commit `05097e18`, image tiles, and raw maps for every window (`local/stage2a/runs/`).
- Scores: `results/vision/cellvit_step0/`.
