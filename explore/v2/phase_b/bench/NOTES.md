# Bench notes | 24 December 2026

Readings of SPEC that were ambiguous. Each was fixed from the text or from older code, before any score of the new arms was looked at.
Options live in `run.DEFAULT` and are stored in every result file.

| Point | Reading used | Alternative |
|---|---|---|
| Fixed ridge, gene mask | every nominal gene is corrected, as in A2 and H22 | `fixed_mask=True`: the 1% mask of the tuned arms |
| Fixed ridge, failure | no folds, so it fails only if the final fit fails (no cells, features that do not vary) | - |
| Valid folds | at least two for every tuned arm; `calibrator.py` alone accepts one | `need_folds` |
| Side of acquisition | all eligible cells beyond the guard band, not clipped to the tile box | - |
| Strips of `side` | along the longer axis of the section, which is the split axis | `strip_axis="side"`: longer axis of the side itself |
| Top ten components of `two` | leading ten of the thinned co-expression of the training cells of that fold (`calibrator.spectrum`); the final fit computes them from all training cells | - |
| Which strength comes first | `two`: [outside, inside] | - |
| Equal counts, arms | all window arms, five subsamples each | `equal_arms`, `reps` |
| Equal counts, draw | `rng.choice(union, m, replace=False)`; cells then stay in window order, ascending row | - |
| Training thinning | `default_rng([seed, 0])` on the training cells in window order, so it depends on the row order of the section | `--old-order` restores the order of the old cache for the NE08 check |
| Density | uses the same `allowed` look-ahead as the other rules, so four windows always fit | - |
| S2-omics file | `s2omics/ID.json`: {"0": [[x, y] x 4], "1": ...}, lower corners in um; disjoint 300 um squares outside the guard band | `PB_EXT` for another folder |
| Tile truth | cells inside the H&E crop of the tile (pixel frame, half-open), summed, then thinned with `[seed, 1]` | - |
| Tile arms | public and all window arms with all cells; no `side`, no equal counts | - |
| Components | tissue components with at least one `in_assay` tile; recorded as an assay-derived link | - |
| Nominal panel | genes in the section's file that the head covers. The list comes from all eligible cells of the section | - |
| Blocked direction | too few candidates or targets: no records, and the gate is `blocked` | - |
| Reproduction (condition 4) | `--verified` JSON with at least two sections at 1e-6 or better | - |

Other facts

- The old NE08 cache has no nuclei per tile and no LoRA tile features. There: no density design, m without density, tile aggregates for frozen only,
  and the assay tiles stand in for the `wide` tiles, so its replay is trivially identical. This tests code, not input availability.
- The permutation edge of `calibrator.spectrum` is not computed. `cap800` and `two` do not use it.
- With fewer training cells than 0.8 x 512, features are rotated into the span of the training cells. This is exact.
- When the H&E was made relative to the assay is not known to this code. It belongs to the audit.
- Artefacts: `art/ID.PREDICTOR.HALF.npz`, prediction = Z W_public + (Z - center) D, for V-optimal, every random draw, density, S2-omics and side.
