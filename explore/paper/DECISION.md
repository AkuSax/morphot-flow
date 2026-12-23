# Submit to ICML 2027? | 23 December 2026

**Yes, submit.** The main result held in a test that could have failed. The choice of regions held in every variant I tried. I found no published paper with the main result. My guess for acceptance is about one in four, close to the ICML average. That is a judgment and not a calculation. It is a fair try and not a safe one.

## Why yes

- **The gap is real.** On 39 new sections from 8 studies, the section's own model scores 1.44 times as high as the public one on average, and it is better in all 8 (p = 0.004, the smallest value that 8 studies allow). The rules were fixed before, and another AI system got the same numbers from its own code.
- **Better public models do not remove it.** The strongest one, an encoder fine-tuned on all 60 public sections, leaves 89% of the gap on the new studies.
- **Choosing regions works.** 300 cells from four chosen regions close 84% of the gap, from random regions 62% (8 of 8 studies). It also works when the candidates and their ranking come from image tiles alone (78 against 62%), with two other encoders, and with the fine-tuned encoder.
- **The paper reports what failed.** Seven of the fourteen frozen tests failed, and all are listed.

## What is weak

1. **The correction (shift prior) helps only on frozen features.** There it beats ridge (78 against 67%, p = 0.027). On the fine-tuned encoder it adds nothing. The abstract says so.
2. **The last frozen test, H24, failed** on one of five criteria: 300 cells closed 54% of the fine-tuned model's gap, but p was 0.051 and not below 0.05. A likely reason, not proven, is that the correction was too strong for a better model. When the labeled cells choose the strength, it closes 71%, in 8 of 8 studies. That fix came after the test, so it is exploratory.
3. **Eight studies are few.** With Holm's correction over all five claims on new studies, the gap and the regions stay at 0.020, and the correction, labels from another section and H24 rise to 0.082.
4. **Labels from another section.** That test passed (53%), but kidney gives half of the gain and some sections share a glass slide. I had told you that cancer behaves differently here. That claim was too strong and is out of the paper.
5. **One assay** (Xenium), and simple models at the core.
6. **Novelty of the parts.** Learned priors and optimal design are known. New are the controlled measurement, how the prior is learned from separate cells so that noise averages out, and the frozen tests. RSC (2026) already showed that a model from the same section beats other patients.

## What the hostile reviews said

Two AI reviewers read the last draft and both said reject as written. Their main points were claims stronger than the data, missing comparisons, regions that depended on RNA positions, and no strong model on new data. Each led to a change in the text or a new analysis. Neither has scored the current version. A third check of this version found no wrong number and two imprecise descriptions of the procedure, now corrected.

## What would change my mind before 14 January

- A paper with the same main result, for example among the ICLR 2027 submissions that I could not read.
- An error that you or a co-author finds in the method or the data.

## If it is rejected

The paper then fits a journal such as Nature Machine Intelligence or a computational pathology venue. First additions: a second assay (Visium HD), a prior learned on fine-tuned features, and a frozen test of the automatic strength on new studies.
