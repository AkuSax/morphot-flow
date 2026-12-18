# Phase 2 evaluation proposal

## Primary comparison

Freeze the protocol before access to real outcomes.
Use four paired training patients for the primary comparison.
Compare an atlas-assisted predictor with the same predictor without atlas data.
Keep the image features, prediction architecture, paired supervision and training seeds identical.
Specify both training procedures before evaluation.
The current synthetic tests do not evaluate atlas assistance.

For each test patient, subtract the control PCC from the atlas-assisted PCC for each matched draw.
Average these differences across distinct draws for that patient.
Give each test patient equal weight in the final mean difference.
A positive value favors atlas assistance.
If four paired patients are unavailable, report the primary comparison as infeasible.
Treat other budgets, MSE and disease subgroups as secondary analyses.
A gain at four patients alone cannot establish a reduction in the required patient count.

## Splits and label budget

Assign all samples from one patient to one split.
Check for patient overlap across the atlas, paired data and external cohort.
Exclude overlapping test patients from all fitting data.
Freeze the gene panel, evaluation scale and hyperparameters before the first test.
Fit any learned preprocessing on permitted training data only.
Keep test labels out of feature selection, tuning, stopping and checkpoint selection.

Count every paired patient used for fitting or validation toward the budget.
Use fixed settings and a fixed training duration at all budgets by default.
If tuning is necessary, use inner patient folds within the selected k patients.
Exclude each inner validation patient from its training fold.
Refit on the selected k patients after tuning.
At k = 1, use fixed settings.
At k = 0, allow no paired labels.
Mark methods that require paired labels as unavailable at zero.

## Draws

Hold out all test patients and any reserved patients before each draw.
Use budgets 0, 1, 2, 4, 8 and all eligible patients.
Skip infeasible budgets and document the reason.
Use successive integer seeds from 0.
For each seed, use the same patient order across budgets and methods.
Alternate between the two shuffled disease groups until one group runs out.
This gives nested selections for each seed.

Freeze the list of selections before fitting.
At each budget retain the first five distinct patient sets where possible.
At k = 1, apply this rule separately to healthy and fibrotic patients.
Report these two results separately.
For small pools, count possible sets for each feasible group split using combinations.
Use all possible sets if fewer than five exist.
The zero and full budgets each have one set.
Reuse the same sets for every applicable method.

## Metrics and uncertainty

Calculate each gene PCC within each sample.
Exclude constant truth from PCC.
Assign zero to constant predictions for variable truth.
Count each gene and sample pair with either constant input once.
Average defined gene PCCs within each sample.
Average defined sample PCCs within each patient.
Return `None` when no PCC exists.
Report undefined cases and degeneracy counts.
Calculate MSE across all entries in each sample.
Average sample MSEs equally within each patient.
Reject missing observations and inconsistent sample ownership.

Use only test patients with defined PCC for both methods for the primary difference.
Report the eligible and excluded patient counts.
Do not drop failed fits or incomplete draws silently.
Resample paired patient differences with replacement 10,000 times with seed 0.
Report the 2.5th and 97.5th percentiles of the resampled means.
This interval is conditional on the fitted models and selected training patients.
Report draw variability separately.
Repeated draws never increase the test patient count.
If fewer than two test patients qualify, omit the interval.
Flag uncertainty from small patient counts.

## External cohort

Reserve a separate cohort with no shared patients before model selection.
Lock the source models and shared gene panel before external scoring.
Apply the source models without refitting or recalibration.
Repeat the paired analysis on external patients.
Report cohort results separately.
If no independent cohort is available, mark this test as pending.
