# Submit to ICML 2027? | 23 December 2026

**Yes.** The main result held up in a test that could have failed, the method held up in two more, and another AI system reproduced the gap and both parts of the method from the raw counts. I found no published paper with the main result. My estimate of acceptance is about one in three. The average at ICML is about one in four, so this is a fair chance and not a safe one.

## Why yes

- **The gap is real.** 1.44 times on 39 new sections from 8 studies, same direction in all 8 (p = 0.004, the smallest value that 8 studies allow). Rules were fixed before.
- **Obvious objections were tested.** Stain normalization, feature alignment, a fine-tuned encoder, a small network and two other encoders all leave the gap in place.
- **There is a method, not only a measurement.** 300 cells from four regions chosen on the H&E image close 84% of the gap. Random regions with the usual correction close 55%. Two other encoders give the same picture (81 against 43%, 84 against 52%).
- **One finding is new to me and useful in practice.** RNA from one other slide of the study closes the gap in kidney, marrow and skin, and almost nothing of it in four cancer studies. The split was noticed after the test and needs a second look in new data.
- **The paper is honest about what failed.** All frozen tests are listed, including the failed ones.

## What reviewers will attack

1. **Novelty of the parts.** Learned ridge priors and V-optimal design are known. New are the object (the shift of a slide), how its covariance is estimated without noise, and the prospective test. RSC (2026) already showed that a model from the same section wins against other patients.
2. **Size.** Eight new studies, one assay (Xenium). Without one of three studies, the p value of the learned prior rises to 0.055.
3. **Simple models.** The method corrects a linear model on frozen features. Fine-tuning gives higher scores overall.
4. **Fit.** Some reviewers will see an application paper. "Application-driven" as contribution type helps.
5. **AI use.** The disclosure is long because it is true. Some reviewers may dislike it.

## What would change my mind before 14 January

- A paper with the same main result, for example among the ICLR 2027 submissions that I could not read.
- An error that you or a co-author finds in the method or the data.

## If it is rejected

The paper then fits a journal such as Nature Machine Intelligence or a computational pathology venue. A second assay (Visium HD) and a prior on fine-tuned features would be the first additions.
