# Pooled coordinates and matched centroids

This supplement followed the first pilot. It implements the [point protocol](POINT_PROTOCOL.md) and [centroid protocol](PAIR_PROTOCOL.md). It changes no gate. The [interactive figure](sensitivity.html) shows translation curves.

We sampled 120,000 points without replacement per sample and point type. We used random priorities within chunks and retained the lowest priorities globally. We evaluated 308 perturbations on 15 primary samples and six candidates. B1 uses pooled quality-filtered positions, including controls. A second B1 draw uses nuclear positions. TMA5 uses only cached nuclear positions. These sets do not reproduce the complete production gene filter. We used 28,517 original and 16,238 candidate tissue tiles. We averaged directions within sample, samples within donor and donors equally. Bootstrap intervals use 2,000 donor resamples. They condition on the observed slides and point sample. They do not quantify displacement uncertainty.

| Scenario | Original pooled retention | Original nuclear retention | TMA5 nuclear retention |
|---|---:|---:|---:|
| 5 µm axis | 91.2% | 91.2% | 91.0% |
| 5 µm diagonal | 87.9% | 88.0% | 87.8% |
| 5 µm rotation | 89.4% | 89.5% | 90.1% |
| 5 µm scale | 89.5% | 89.6% | 90.0% |
| 5 µm smooth field | 88.4% | 88.4% | 88.4% |
| 5 µm correlated field | 88.4% | 88.5% | 88.7% |
| 10 µm axis | 82.1% | 82.2% | 81.9% |
| 10 µm diagonal | 76.5% | 76.6% | 76.2% |
| s06 vote field ×1 | 94.0% | 94.1% | 97.9% |

At 5 µm the 95% intervals for original pooled retention are 91.0–91.3% along an axis and 87.7–88.2% diagonally. Ideal area retention is 90.81% and 87.42%. Direction matters. Rotation, scale and field magnitudes refer to the median displacement at eligible tile centers. Local displacement can be higher. The interpolated s06 vote scenario gives 96.9%, 94.0% and 88.1% for half, nominal and double amplitude. Reversing the sign gives 93.8%. The nominal donor range is 90.1–97.8%. Interpolation smooths displacement peaks. These scenarios do not estimate real error.

**Matched centroids.** At 5 µm the original matched subset retains 91.22% along an axis and 88.06% diagonally. TMA5 retains 91.03% and 87.79%. Under unsmoothed s06 vectors, with uncovered points excluded, retention is 92.13% and 97.36%. Selection favors identifiable matches. Nuclear transcript centroids approximate nuclei.

**Boundary analysis.** The exploratory [stratum table](strata_summary.csv) pools sampled points across slides. Each eligible tile contributes equally to the mask bounds. Sparse and dense refer to cohort thirds of reciprocal pair counts. Density depends on matching. With a 5 µm diagonal shift, original sparse and dense regions retain 87.30% and 87.96% of points. TMA5 gives 83.54% and 88.12%. These figures use different weights from the donor table.

A tile with tissue fraction f can contribute between max(0, f + a − 1) and min(f, a) tissue area to an intersecting rectangle of fractional area a. Sum over intersected tiles. Treat unknown margins as unconstrained. This bounds mask eligibility without assuming uniform tissue. At 5 µm diagonally, at most 12.78% of original tiles and 9.67% of candidate tiles could drop below 50% tissue. The original edge bound is 28.05%. The interior bound is 2.39%. These are upper bounds. They are not observed flip rates. Production keeps image eligibility fixed when only coordinates move.

**Reproduction.** Run each module from the root with the existing environment. Use fresh ignored caches for a new analysis. Review the exact scripts before changing inputs.

    .\run.ps1 python -m phase2.s07.pair_check
    .\run.ps1 python -m phase2.s07.pool_cache
    .\run.ps1 python -m phase2.s07.point_check
    .\run.ps1 python -m phase2.s07.strata
    .\run.ps1 python -m phase2.s07.figure

[Point counts](point_samples.csv) use intersection divided by original count for retention. Jaccard divides by the union. Newcomers divide new positions by the perturbed count. [Donor summaries](point_donors.csv) include tails of donor loss. [Centroid counts](pair_samples.csv), [donor means](pair_donors.csv) and [sample strata](strata.csv) support independent checks. Floating-point boundary rounding left a maximum retained fraction of 0.00000854 under a full-tile control in the first run. Version 2 shifts integer indices for that control. We reran all point scenarios. The intervention does not change the 5 µm scenarios.
