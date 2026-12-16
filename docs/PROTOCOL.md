# Draft protocol P0

## Estimand

Within each organ, estimate the study-average improvement in spatial RNA prediction from adding frozen image embeddings to H&E-derived composition. Both predictors come from the same image. Any gain could reflect measurement error in the composition proxy. Avoid conclusions about cellular states without independent evidence.

## Cohorts and lock

1. Bowel is development. All previously examined slides, including TENX70, remain exploratory. Kidney and Brain are separate replication organs. Train and test within organ. Do not tune on replication outcomes.
2. Audit publication, specimen, donor, adjacent sections and reused images. Merge connected groups across sources. Namespace donor IDs by source unless identities are verified across sources. Unknown identities are unresolved. Report conservative exclusions and sensitivity. Require at least three credible independent groups for the primary evaluation of an organ. Designate smaller sets descriptive.
3. Freeze eligible IDs, groups, exclusions, assay intersection, transforms, candidate encoder and weight revision, controls, program gene sets, hyperparameters, uncertainty and decision rules in a hashed lock before replication. Record departures as exploratory. Reject duplicate barcodes and inconsistent physical coordinates. Use identical evaluation support across methods. Record missing slides and spots by method.

## Primary evaluation

- Hold one whole source group out. Normalize counts over the locked shared assay genes to 10,000 per spot and log1p. Rank genes by mean within-slide variance across training slides only. Take 100, using sorted gene ID for ties. In nested tuning repeat selection inside each inner fold. A fixed external program panel is separate.
- Baseline C is the per-slide standardized 10 predicted nuclear fractions at 35 and 150 micrometer radii, with training RNA centered within each slide and ridge alpha 100. Also report stronger controls using counts, density, shape, nonlinear composition effects and nested tuning. Choose the strongest comparator using development or inner training folds. Never choose by the outer test scores.
- Compare C, image-only E, C+E and shuffled E within composition strata. Use the same rows and tuning budget. Fit projection, PCA, penalties, residual learners and reference distributions on training folds. Image-only normalization on one complete test slide is permitted and labeled transductive. No test RNA, including slide means, enters prediction. Score test RNA only after saving predictions.
- Compute one Pearson correlation across spots per gene per slide. Assign zero for a constant vector and report degenerate counts. Average genes, then slides per source, then sources equally. Report paired deltas per source, signs, leave-one-source-out sensitivity of the mean, and descriptive 95% intervals resampling whole source groups with seed 48317. Overlapping fits and few groups limit formal inference. Do not resample spots as independent replicates. Report a donor-balanced sensitivity where possible.
- Include label-free mismatch checks and a spatially blocked negative control. Prespecify an endpoint with a biological interpretation, such as localizing an epithelial–immune interface beyond the fractions model. Distinguish RNA-derived validation from independent histology or protein annotations.

## Provisional feasibility thresholds

Freeze or revise before replication based on detectable effect sizes. A strong result requires a paired mean gain of at least 0.03 over the locked strong composition comparator in each replication organ, a majority of positive groups in each, positive means after dropping any one group, clean controls and supportive uncertainty. A 0.01–0.03 gain or a replicated prespecified program gain merits a targeted follow-up. A precise failure to reach 0.01 in both argues for stopping this embedding claim. Missing evidence, weak power, contaminated splits or unstable uncertainty warrant INCONCLUSIVE. Document whether the smallest useful effect can be resolved.

## Optional extensions

Only test alignment against simple normalization when there is a reproducible transfer deficit on comparable slides. Compare balanced OT, UOT and biological anchors under known composition shifts. Assess distortion and negative transfer. Test spatial context against cheap smoothing and blocked shuffles. Consider generative training only for an explicit distributional endpoint with a competitive deterministic control. Neither extension is required to finish the primary decision.
