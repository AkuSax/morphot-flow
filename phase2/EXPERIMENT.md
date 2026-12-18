# January 20 decision experiment

This is an exploratory proposal. No real outcomes have been evaluated.
Keep the final test cohort closed during development.
Use the [evaluation proposal](design/PLAN.md) for metrics and patient weighting.
Reserve formal protocol review for confirmation.

## Feasibility

1. Verify the [release and donor records](data/README.md).
   Check the ordered panel and the [local crosswalk](integration/README.md).
   Verify the image encoder checkpoint and patch extraction.
   Exclude duplicate donors, unresolved links and incompatible diagnoses.
   Check that the spatial labels permit a comparison with IPF and healthy donors.
   Exclude COPD from the healthy group.
2. Reserve a final patient set before any model selection.
   Select a separate development evaluation set with both disease groups.
   Aim for at least two evaluation patients per group.
   Keep every sample from each patient together.
   Keep every evaluation patient out of all training sources.
   Report infeasible splits when the verified patient counts cannot support them.
3. Use five distinct balanced training draws of four patients where possible.
   Use the same draws and seeds for every method.
   Set hyperparameters in advance or tune only inside the four patients.
   Count all patients with paired labels used for selection.
   Measure performance on development patients only.

## Minimal test of atlas supervision

Use one frozen image encoder and the same image-to-RNA MLP in both arms.
Normalize each niche to 10,000 counts on the shared panel.
Apply log1p. Report zero-total niches separately.
Use RNA only for training targets and scoring.
Use the same gene order, training means and loss weights in both arms.

- **Paired only.** Fit a rank-16 principal component basis to paired training RNA.
  Predict the component scores from the image features.
  Reconstruct gene expression with the fixed basis and training mean.
- **Atlas assisted.** Add RNA mixtures from independent donors to the basis fit.
  Sample 100 cells per mixture within one donor and sum raw panel counts.
  Use the same normalization as for spatial RNA.
  Balance donors within each disease group.
  Give each assay half the total weight after centering each assay separately.
  Keep the paired mean for reconstruction. Use the same MLP and paired training rows.
- **Negative control.** Permute gene identities once in the atlas mixtures and repeat the fit.
  Keep mixture membership fixed. Check whether gene alignment matters.

Use a common feasible rank if either matrix has rank below 16.
Treat mixture size and cross-assay scaling as assumptions.
The mixtures lack measured spatial neighborhoods.
Do not assign cells to test images using RNA.
Use direct ridge, direct MLP and retrieval from paired training images as benchmarks.
For retrieval, average RNA from the five closest training patches by cosine similarity.
Check tuned paired baselines before claiming an improvement.
Defer composition retrieval until an image-only fraction estimator is available.

## Decision

Compute the atlas-minus-paired difference in within-sample gene PCC.
Average samples within patient and matched draws within patient.
Report each patient difference, draw variability, MSE and degeneracy counts.
Use 10,000 paired patient bootstrap resamples for a conditional 95% interval.
Treat small patient counts as a limit on precision.

Advance to the budget curve if gains survive the shuffled control and competitive baselines.
Investigate assay shift if gains disappear. Report uncertain results as inconclusive.
A gain at four patients alone cannot measure label savings.
Compare four atlas-assisted patients with eight paired-only patients on matched nested draws.
For confirmation, specify an acceptable loss margin before opening final outcomes.
Estimate the smallest budget that meets the same accuracy target for each method.
Evaluate an independent cohort separately.
Test spatial context before optimal transport. Defer flow matching until simpler methods justify it.
