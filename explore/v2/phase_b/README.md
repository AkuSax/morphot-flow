# SlideCal Phase B | historical development

Read PLAN.md and REVIEW.md first. See WINDOWS.md for the input audit.
No command below opens a fresh study. Run PowerShell at the repository root.

```powershell
./run.ps1 python -m unittest explore.v2.phase_b.test_acquired explore.v2.phase_b.test_windows explore.v2.review.test_review explore.v2.a3_calibration.test_phase_b explore.v2.a3_calibration.test_calibrator
./run.ps1 python -m explore.v2.phase_b.check_acquired
./run.ps1 python -m explore.v2.phase_b.windows preflight
./run.ps1 python -m explore.v2.phase_b.pilot local/review/ne08-repeat
./run.ps1 python -m explore.v2.phase_b.receipt local/review/ne08-b1
```

The paired preflight returns 1 for incomplete coverage. The pilot permits only
the complete NE08 section. Choose a new output directory for each pilot.
The receipt checks draw counts, yields, fallback scores and arithmetic.
Its hashes identify current files. It does not independently refit the models.

## Implementation

The pilot uses the original count matrix. It bypasses the A2 filtered cache
and the A3 section-wide RNA split. It uses all eligible cached NE08 cells.
The public head defines the nominal gene panel before any evaluation.
Normalization uses the full count total for each row.
The training and scoring streams use separate seeds for each direction.
CV holds out one window at a time. Each training fold computes its gene mask.
The pilot fits ridge for every placement. It averages the two correlations
against split count halves for each gene. The raw result includes the nominal panel.
The corrected result divides each eligible gene score by its square root of reliability.
It requires reliability ≥0.10. An empty scoring panel gives an unknown result.

The calibrator omits a fold with any nonfinite loss from all strength comparisons.
The current argmin rule permits one valid fold. Review that minimum before a freeze.
The pilot records failed folds. A failed fit keeps the public prediction.
A valid zero correction has a separate status. Recheck old non-ridge fits with
10 to 20 training cells and more than twice as many eligible genes as cells.
The old solver could return incorrect expression components in that range.

## Limits

The RNA replacement check uses 300 historical cells in simulated regions
and 128 target rows per section. It uses frozen features on NB01 and NE01.
It tests preprocessing and prediction after geometry selection.
The physical window pilot uses historical assay bounds. It cannot establish
prospective input availability. It does not test matching, density, local-only
ridge, released S2-omics, biology or a platform-specific confirmation.
Do not extrapolate the NE08 result to other studies.
