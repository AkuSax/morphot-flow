# IA: Is the 5 µm, 10-of-12 gate the right gate?

Scope: s06 files only. I did not open audit responses, keys, seeds, outcomes or downloads. "Mine" marks my own calculation.

## 1. Core argument

- The model target is a 256 px tile, 54.4 µm wide. The gate tests single nuclei at 5 µm. Scale mismatch is the main point. (EXISTING_REGISTRATION_AUDIT.md:18)
- A 5 µm shift moves 9.2% of a tile width. It can change cell assignment at a boundary. (EXISTING_REGISTRATION_AUDIT.md:18)
- Mine: 5/54.4 = 9.19%. A diagonal 5 µm shift (3.54 µm per axis) keeps 87.4% of the tile and loses 12.6%.
- Nucleus-level 5 µm matching is close to chance in the failing samples. Observed ≤5 µm versus the 30 µm null:
  - B01 81% vs 70% (AUTOMATED_VERIFICATION.md:81)
  - B05 70% vs 67% (AUTOMATED_VERIFICATION.md:85)
  - B14 71% vs 64% (AUTOMATED_VERIFICATION.md:94)
  - B04 100% vs 72% (AUTOMATED_VERIFICATION.md:84)
- Mine: the margin over null is 3 to 11 points in the failing samples. In a within-sample test, 1,978 of 3,461 unrelated pairs fall within 5 µm (57%). (LOCAL_TESTS.md:21)
- Global offsets are small. Median tile vectors are at most 2.4 µm. (AUTOMATED_VERIFICATION.md:9) The problem is local.

## 2. Alternatives

**(a) Provenance only.**
- Argument: the source study registered H&E to DAPI with BigWarp, about 200 landmarks, thin-plate spline. Our gate re-measures a warp we did not make, with a weaker signal. (LITERATURE_REVIEW.md:11; EXISTING_REGISTRATION_AUDIT.md:14)
- Precedent: Vannan 2025 (verified). It reports visual review only. (LITERATURE_REVIEW.md:29)
- Strongest objection: if the crops are already warped, B1 residuals of 5 to 7 µm median per tile should not exist. (AUTOMATED_VERIFICATION.md:116-118) I cannot answer this. Whether the GEO H&E is pre-warped is unknown. (LITERATURE_REVIEW.md:151)

**(b) Resolution-aware automation.**
- Argument: gate on expected tile reassignment, not nucleus error at 5 µm.
- Support: the 9.2% scale figure above (EXISTING_REGISTRATION_AUDIT.md:18). The smooth field halves residuals in most samples. (AUTOMATED_VERIFICATION.md:12)
- Precedent: Tsang 2026 uses 2, 3 and 5 µm tiers for nucleus-to-cell matching (verified). It measures correspondence, not registration error. (LITERATURE_REVIEW.md:14)
- Strongest objection: the field is not validated. The P1 and P2 signals share one stain and one nucleus signal. (ADVERSARIAL_REVIEW.md:28-34; AUTOMATED_VERIFICATION.md:24) A reassignment number built on it inherits that error. A 9 to 13% area shift is also a bias, not noise.

**(c) Uncertainty sensitivity.**
- Argument: keep samples. Perturb registration within plausible residuals. Report how tile labels or results change.
- Support: the area-loss scenario, with a median sample p95 loss of 22.08%. (AUTOMATED_VERIFICATION.md:235) Excluding flagged samples removes all seven controls. (AUTOMATED_VERIFICATION.md:233)
- Precedent: Luo 2020 finds only a weak-to-moderate correlation between uncertainty and error (verified abstract). (LITERATURE_REVIEW.md:90)
- Strongest objection: perturbation sizes come from the same estimator, and P2 saturates at 10 µm. (AUTOMATED_VERIFICATION.md:222)

**(d) Coarser resolution or aggregation.**
- Argument: at 108.8 µm (512 px), a 5 µm shift is 4.6% of width (mine). Tile count per area falls to one quarter (mine).
- Support: the B01 tile median is 5.26 µm. (AUTOMATED_VERIFICATION.md:116) Coarser tiles dilute it.
- Precedent: Tsang 2026 tiers (verified). (LITERATURE_REVIEW.md:14)
- Strongest objection: the error is hidden, not removed. Fewer tiles reduce power. The 19-donor expansion is already at risk. (REGISTRATION_DECISION.md:9)

**Objection to all four: post hoc choice.** Every control fails the current gate. (AUTOMATED_VERIFICATION.md:17) Changing the gate now, after seeing that, looks like tuning. The choice must be preregistered, and the decision record must say so. (REGISTRATION_DECISION.md:24)

## 3. Preferred alternative: (b)

Define pass as expected tile reassignment from measured landmark residuals, below a threshold fixed before data. I give no threshold. It should come from downstream sensitivity, which is (c).

Smallest prospective check:
1. Compute the P2 30 µm null. It is missing now. (ADVERSARIAL_REVIEW.md:52-57)
2. Place 12 landmarks on each of three samples: B04 (pass), B01 (fail), B05 (saturating). Use two annotators. Report inter-annotator error against 0.57 µm. (LITERATURE_REVIEW.md:15) Mine: 3 × 12 × 2 = 72 placements.
3. Pre-register whether P2 tile vectors predict landmark residuals, and the threshold. Report the result whatever it shows.

## Weakest points of this case

- Provenance is unverified. If the crops are pre-warped, the residuals conflict with (a). (LITERATURE_REVIEW.md:151)
- The P2 null does not exist yet. The (b) baseline is therefore unknown. (ADVERSARIAL_REVIEW.md:56-57)
- The 9.2% and 12.6% figures are my geometry. No expression or model error is measured. (AUTOMATED_VERIFICATION.md:235)
- No published µm error exists for H&E-to-Xenium registration. (LITERATURE_REVIEW.md:10) A reviewer may reject any gate without it.
- Post hoc risk, as above. (AUTOMATED_VERIFICATION.md:233)
- Censoring at 10 to 12 µm in the worst samples. (AUTOMATED_VERIFICATION.md:222)
- Nucleus matching is near chance in the failing samples. That argues against the 5 µm gate, and also against any P1-based metric.
- P2 and P3 share a possible centroid offset. They cannot rule it out. (AUTOMATED_VERIFICATION.md:24)
