# s07 Workstream F: empirical geometric sensitivity protocol

Status: FROZEN before any real-data run. The freeze record is `phase2/s07/geometry/FREEZE.json`, which holds the SHA-256 of this file and the UTC time. Any later change is listed under Amendments with its reason, and the frozen text is not edited.
Date: 2026-12-21. Owner: engineering coordinator F (s07). Scope: geometry only.

## 1. Question

If the H&E-to-Xenium correspondence is wrong by a given amount and in a given form, how much of each production tile's paired content changes?

The analysis is descriptive. It sets no gate, it changes no gate, and it neither selects nor refits any transform.

## 2. Inputs (allowed and forbidden)

Allowed inputs are technical geometry only:
- the production transform as already recorded, applied unchanged:
  - B1: GEO registered image, origin (0, 0).
  - TMA5: s05 candidate translation.
  - Pixel size 0.2125 µm in both.
- H&E pixels, used only through the production tissue rule (`single_sample.tissue_mask`).
- Pooled transcript coordinates (x, y, qv), with no feature name read.
- Xenium nucleus centroids, built from nuclear-transcript coordinates grouped by cell id.
- The s06 per-sample vector fields (`local/phase2/s06/geometry/samples/*.tiles.npz`).
- Slide and diagnosis labels already present in the s06 records, used for stratification.
- Donor identity, used only to cluster the bootstrap and to report between-donor spread. It is never printed per code.

Forbidden inputs: gene identities, per-gene counts, expression, outcomes, model scores, encoder features, human review keys, and any private reviewer material.

Two consequences follow from the ban on feature names:
- The production exclusion of control probes cannot be applied. Control probes are a small fraction of transcripts and are included in the pooled coordinates. This is a declared deviation.
- For TMA5 only the nuclear-transcript coordinates exist locally (`s05/coord_probe/*.nuclear.npz`). TMA5 pooled coordinates are therefore nuclear transcripts. B1 reports both all-transcript (primary) and nuclear-transcript pooled coordinates, so that the cohorts can be compared like for like.

## 3. Cohorts (analysed separately and never pooled)

- **Original primary (15):** the s06 `primary` group, B01 B02 B03 B04 B07 B08 B09 B10 B11 B13 B14 B17 B18 B19 B20.
- **TMA5 (6):** extra0 to extra5.
- **B1 other (9):** B05 B06 B12 B15 B16 B21 B22 B23 B24. These are supplementary and run last.

## 4. Production geometry (reproduced, not modified)

Tiles are 256 × 256 px (54.4 µm) on a lattice from image pixel (0, 0). Only full tiles are used, and a tile is kept when its tissue fraction is at least 0.5 under `tissue_mask`.

The Xenium position of image pixel edge coordinate (c, r) is origin + 0.2125·(c, r).

Check C0: for B1, the recomputed per-tile tissue fraction must equal `b1-s01/run1/<GSM>/tile_tissue_fraction.npy` exactly. If it does not, the sample is reported as a fidelity failure and is excluded.

## 5. Perturbation model

The convention is the s06 one: u(q) = (H&E position) − (Xenium position), in µm, in the Xenium frame.

- **Transcripts and nuclei.** In production, a point x is paired with tile a(x) = tile(x). Under the perturbation u, its true tile is b(x) = tile(x + u(x)).
- **Area lattice.** Uniform random points (density 1 per µm², seed 20261221) are drawn within 60 µm of kept tiles, and use the same a and b. This gives the geometric IoU of each tile, the "ideal uniform-density" reference.
- **Image side.** H&E bins are 16 × 16 px (3.4 µm), with an exact tissue pixel count and a total pixel count. An image bin p belongs to the region truly matching Xenium tile T when tile(p − u(p)) = T. This uses the first-order inverse, which is exact for translations.

## 6. Perturbation families

The magnitude grid is m ∈ {0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 25, 30, 50} µm.

| family | definition | variants per m |
|---|---|---|
| axis | constant (±m, 0) and (0, ±m) | 4 |
| diagonal | constant (±m/√2, ±m/√2) | 4 |
| rotation | rotation about the kept-tile centroid c, with θ set so that the median \|u\| over kept-tile centres equals m | ±θ, 2 |
| scale | u = s·(q − c), with s = ±m / median\|q − c\| over kept-tile centres | 2 |
| smooth | Gaussian random field of white noise smoothed with σ = 100 µm on a 10 µm grid, independent x and y, rescaled so the median \|u\| over kept-tile centres equals m | seeds 1–4 |
| correlated | as smooth, but with σ = 400 µm (core-scale correlated warp) | seeds 1–4 |
| s06shape | the per-sample s06 confident vote field, interpolated (Gaussian kernel with 100 µm bandwidth, Nadaraya–Watson) and rescaled so the median \|u\| over kept-tile centres equals m | 1 |

The field shapes are fixed per sample and seed, and only the amplitude changes across m. At m = 0 every family is the identity.

**s06 fields as estimated, not rescaled:**
- the vote field at ×0.5, ×1 and ×2;
- the vote field at ×−1, a sign-flip control;
- the nearest-neighbour (NN) median field at ×1.

**Gross controls:**
- translation (100, 0) and (200, 0);
- half tile (27.2, 0);
- full tile (54.4, 0) and (54.4, 54.4);
- rotation by 90° and 180° about c;
- mirror in x about c;
- a random permutation of kept-tile identities (seed 0), applied to b.

For gross controls, the area-lattice IoU is truncated at the 60 µm margin. It is reported with that caveat. For the permutation control it is not computed.

## 7. Metrics (per kept tile T, per perturbation)

| metric | definition |
|---|---|
| area IoU | \|A∩B\| / \|A∪B\| on the area lattice, where A = {a = T} and B = {b = T} |
| retention (pooled coords) | \|A∩B\| / \|A\| |
| loss | 1 − retention |
| newcomers | \|B \ A\| / \|B\| |
| Jaccard (pooled coords) | \|A∩B\| / \|A∪B\| |
| nucleus retention and Jaccard | the same, on Xenium nucleus centroids |
| mask coverage | Σtissue[a = T, b⁻ = T] / Σtissue[a = T] on image bins, where b⁻ = tile(p − u(p)) |
| perturbed tissue fraction | Σtissue[b⁻ = T] / Σpixels[b⁻ = T] |
| eligibility flip-out | a kept tile whose perturbed fraction is below 0.5 |
| eligibility flip-in | over all full non-kept tiles, a tile whose perturbed fraction is at least 0.5 |
| ideal | analytic translation IoU (L − \|dx\|)(L − \|dy\|) / (2L² − (L − \|dx\|)(L − \|dy\|)), with L = 54.4 and clipped at 0 (axis and diagonal families). For every family, the area IoU is the uniform-density ideal; empirical minus ideal is reported. |

## 8. Strata

All metrics are reported within each of these strata:
- all kept tiles;
- **boundary:** edge tiles (any of the 8 neighbours is not kept or lies off the lattice) versus interior tiles;
- **density:** tertiles of Xenium nuclei per kept tile, with cut-points fixed per cohort from the unperturbed tiles;
- **tissue:** tissue fraction in [0.5, 0.75), [0.75, 0.95) and [0.95, 1].

## 9. Summaries and uncertainty

**Per sample, perturbation and stratum:** mean, median, p10 and p5, and the worst value (minimum) of each overlap metric. For loss and newcomers the corresponding summaries are p90, p95 and maximum. Flip counts and rates are also reported.

**Per cohort, family and m** (averaged over directions or seeds, and also the worst direction):
- the median of the sample medians;
- the pooled-tile mean, median, p90, p95 and worst;
- a donor-cluster bootstrap 95% CI for the pooled-tile mean Jaccard and mean loss (2000 resamples, seed 20261221);
- between-donor and between-slide spread (SD and range of sample-level medians);
- the empirical minus ideal value.

Seed-to-seed spread for the smooth and correlated families is reported as within-cell uncertainty.

**Descriptive breakpoints (not gates).** For each cohort and family, these are reported by linear interpolation over the m grid:
- the smallest m at which the cohort median pooled-coordinate Jaccard falls below 0.90, 0.80 and 0.50;
- the smallest m at which the pooled-tile p5 Jaccard falls below 0.80.

## 10. Sanity checks (must hold, or the run is reported as failing)

| check | requirement |
|---|---|
| C0 | production tissue fraction is reproduced exactly (B1) |
| C1 | at m = 0, every metric equals 1 and every flip count is 0 |
| C2 | the axis-translation area IoU is within 0.01 of the analytic value, as a median over tiles, for m ≤ 30 |
| C3 | the rotation, scale and field calibrations reproduce median \|u\| = m within 1% |
| C4 | the permutation control has pooled Jaccard at most 0.05 (mean) |
| C5 | input hashes match the s06 records (H&E, coordinates and tiles npz) |

The unit tests in `phase2/s07/geometry/test_geometry.py` cover C1 to C4 on synthetic data.

## 11. Execution

- One process at a time, single thread, with a memory guard of 2.5 GB.
- Order: primary, then TMA5, then other.
- Outputs go to `local/phase2/s07/geometry/` (ignored).
- Aggregate tables keyed by code, and figures, go to `phase2/s07/geometry/results/`.
- Logs are kept per sample.
- Nothing is uploaded or committed.

## Amendments

(none at freeze)
