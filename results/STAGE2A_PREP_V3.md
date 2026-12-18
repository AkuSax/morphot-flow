# Stage 2a v3 preparation · audit, reproduction and implementation · 2026-12-17

No downloads, no VM, no inference. Everything below ran on the laptop from data already here.

## 1. Audit: the error simulation does not match Stage 1

`streams/methods/correlated_noise.py` scores through `phikon_eval.run_variant` with methods `C` and `NEST`, the **EXP-002 linear pipeline**, and its image block is the **clean composition itself**, not Phikon. Stage 1 used a kernel or tree baseline chosen per fold with a ridge image arm on out-of-fold residuals, and a 768-dimensional Phikon block. Its published figures (false gain up to +0.030 at reliability 0.50, correlation length 500 to 1000 um) therefore cannot be compared with Stage 1's +0.054. Protocol v3 reruns the simulation through `nonlinear_eval` before any claim is made, and keeps the old numbers labelled as the EXP-002 version.

**Sensitivity is not attribution.** The simulation says how large a gain error of a given size and shape *could* produce. Only an independent measurement of composition can say whether our gain *is* that artefact, and Orion can do so only for the classes its markers resolve.

## 2. Mixed checkpoints under the real weighting

No study mixes checkpoints, so with equal weight per study:

| Checkpoint | Studies | Weight | Slides | Share of the +0.054 gain |
|---|---|---|---|---|
| SAM-H-x40 (release 1.0.0) | 6 | 75% | 9 | 42% (mean gain +0.030) |
| CellViT-256-x40 (release 1.1.0) | 2 | 25% | 3 | 58% (mean gain +0.126) |

The implied false gain will be computed per checkpoint and combined as 0.75 and 0.25, and a scenario grid will show which reliability pairs push the upper bound past 0.054.

## 3. Reproduction of the refit without TENX152

Recomputed from the stored per-slide scores with independent arithmetic: mean **+0.0224**, 95% t interval 0.0094 to 0.0353, positive in 7 of 7 studies, sign-flip p 0.0156, lowest leave-one-out mean +0.0189. Identical to the stored summary. The kernel family was primary in every fold. Per study: CRC11MM +0.011, CRC_2020 +0.001, INTESTINE +0.022, COLONMAP +0.043, DEGRADED +0.021, ILEUM +0.036, ZEN_CMS +0.023.

## 4. Implementation, tested locally

| Module | What it does | Tests |
|---|---|---|
| `streams/vision/orion/reader.py` | Partial reader for JPEG-tiled BigTIFF and uncompressed TIFF: fetches only the tiles covering a region, hashes every range, refuses a region it did not fetch | 5, on synthetic files of both kinds |
| `streams/methods/orion_eval.py` | Protein classes with explicit `none` and `ambiguous` groups, virtual spots, fractions, agreement, error range, one-to-one registration with shifted controls, confidence bounds, weighted mixed-checkpoint scenarios, and the P1 endpoint through the Stage 1 machinery | 10, on synthetic data |

The P1 endpoint was checked end to end on synthetic patients: when the image block carries information the composition lacks it recovers +0.144 (lower bound 0.138, positive in 10 of 10 patients); when it carries nothing, and for shuffled and random controls, every mean sits within 0.001 of zero. One probe of the real Orion file (4.8 KB of headers plus one tile) confirmed the format: BigTIFF, JPEG tiles of 1024 px, 0.325 um per pixel, and the tile decoded.
