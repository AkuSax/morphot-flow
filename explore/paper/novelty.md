# Novelty check | 22 December 2026

## Verdict: PARTLY

No paper we found has both halves of our result. Each half has a published neighbour.

**Most dangerous: [RSC](https://doi.org/10.64898/2026.11.24.768840)** (Ouyang et al., bioRxiv, 24 Nov 2026). It trains the same ridge on frozen features inside a section and on other patients, scores both on the same blocks, and corrects for noise with split-half counts. Within-section training wins: fine-scale score "rose from 0.152 to 0.219" (p. 6, Fig. 3f; 45 patients), a gain of 0.067 (95% CI 0.047 to 0.088; p. 24). It has no all-public model, no few-cell correction and no image alignment. Its main text does not mention equal training sizes.

**Second: [STPath](https://doi.org/10.1038/s41746-025-02020-3) and [DeepSpot-M](https://doi.org/10.64898/2026.06.19.26356060).** Both improve a multi-study model with RNA from the target slide.

These sentences can no longer be called new:

1. "Training in the test section beats training on other patients, after noise correction." (RSC)
2. "No paper puts both on one scale with a noise ceiling." (H11 card; false since RSC)
3. "A little local RNA improves a public model." (STPath, GHIST+, DeepSpot-M)
4. "We correct scores with split-half counts." (RSC, Octave, Vert)
5. "Where the measured cells lie matters as much as how many." (GraphPathology, for interpolation)
6. "We price local data in external slides." (DeepSpot-M: one target sample matches "about eight external Xenium samples")

## Comparison

Read: **F** = main text in full, **S** = relevant sections. "Same cells" means both models are scored on the same test cells or spots.

| Paper | Data and split | Within section vs other studies | Equal training size | Few local cells | Noise ceiling | Alignment vs RNA; study curve |
|---|---|---|---|---|---|---|
| [RSC](https://doi.org/10.64898/2026.11.24.768840) F | HEST-Benchmark, 70 samples, 9 tasks; 4 blocks, 224 µm gap (pp. 15–16) | Yes, same blocks. Other patients of the same task only | Not reported | No | Yes, split-half (p. 11) | No; no |
| [Vert](https://doi.org/10.64898/2026.12.11.773232) F | 23 prostate Visium slides, 2 patients; 3 slides within-slide | One shared slide: "training on the same tissue helps little there" (p. 15) | No | No | Yes, Poisson and count split | No; no |
| [STPath](https://doi.org/10.1038/s41746-025-02020-3) S | 983 slides, 17 organs; HEST-Benchmark held out | No section-only model | – | Yes: 5% of spots, liver 0.104 to 0.179 (Fig. 2g). One growing patch | No | No; no |
| [GHIST+](https://doi.org/10.64898/2026.06.09.731252) S | Xenium cells; trained on 5 breast slides, tested on 1 | Within 0.744, other slides 0.653 (Fig. 3); test areas differ | No | Yes: 0.5 to 3.5 mm² cores, +14.5% (p. 5) | No | No; no |
| [DeepSpot-M](https://doi.org/10.64898/2026.06.19.26356060) S | 15 Visium datasets, one left out; Xenium lung, 3 test patients | No | – | Whole target slide, to predict unmeasured **genes**: 0.19 to 0.44 (§2.4) | No | No; yes, 1 to 17 slides |
| [HiFusion](https://arxiv.org/abs/2511.12969) S | Two breast spot datasets, serial slides per patient | Same test slides: training on one slide of the same patient 0.75, other patients 0.49 (Table 7) | No | No | No | No; no |
| [VOICE](https://arxiv.org/abs/2608.08366) S | 23M Xenium cells; 5 bands on 3 slides | Same cells, DeepSpot-M: 0.069 to 0.421 after tuning on the slide (Table 1, breast). Platform also changes | No | No | No | No; 7M vs 23M cells |
| [STP-BENCH](https://arxiv.org/abs/2609.05956) S | 24 models, 7 cancers | No. Other institution costs "0.000 PCC" on average (p. 15), different test slides | No | No | No | No; yes, other-institution slides add little (p. 16) |
| [CellPlex](https://arxiv.org/abs/2611.02506) S | Proteins, 42 cohort pairs | Same cells: 0.22 transferred, 0.52 own cohort (p. 6) | No | No | Called unknown | No; no |
| [GraphPathology](https://arxiv.org/abs/2611.34999) S | 22 breast patients, 50 genes | No | Equal anchor count | 20% of spots; excluding a central region costs 0.154 (p. 13) | No | No; no |
| [iSCALE](https://doi.org/10.1038/s41592-025-02770-8) S | Xenium stomach, one pair | Same slide: other subject "lower" (Fig. 4c) | 8 vs 10 captures | No | No | No; no |
| [Loki](https://doi.org/10.1038/s41592-025-02707-1) S | Breast tumour, cell-type maps | Similarity: tuned 0.30, public only 0.13, local only 0.0007 | No | A quarter of the slide | No | No; no |

Also read, less close: [Octave](https://doi.org/10.64898/2026.09.25.754484) (within-section only, split-half ceiling), [active spot selection](https://arxiv.org/abs/2609.27208) (random spots are hard to beat; no public model), [C2L-ST](https://arxiv.org/abs/2603.26827), SCR2-ST, STRATA, S2-omics, RECON, HESCAPE, SEAL, CELLO, MISO.

## What remains new

We found no paper that does any of these:

1. **The ladder.** Same section, same patient, same study, same organ and all public data, with equal training cells, one encoder and one noise-corrected score, on the same test cells, in up to 31 studies. RSC has two rungs: the same section, and other patients of the same task.
2. **All public data against the section itself.** RSC's rival is a few patients of the same task. Ours is every other public study, which is the reviewer's natural question.
3. **RNA against image alignment, head to head.** Five image-only corrections and 300 local cells, applied to the same public model and scored on the same cells. Our searches found no such comparison for expression.
4. **The share of the loss that local RNA buys back.** STPath and GHIST+ report gains, but give no section-trained score on the same cells, so the share is unknown.

A sentence we can defend, if the confirmation holds:

> Same-section training is known to beat training on other patients, and local spots are known to help a pretrained model. We measure both on one noise-corrected scale with equal training cells, and find that 300 spread cells recover more of the loss than five image-only feature alignments.

**Objections to answer in the paper**

- STP-BENCH finds no average cost of changing institution, with pairs from −0.17 to +0.16. Its internal and external test slides differ, so it does not measure our gap.
- DeepSpot-M without tuning beat four models trained on the target cohort (§2.2). Large pretraining may shrink our gap. This makes W3 essential.
- Vert (p. 16) and RSC (p. 10) warn that technical effects shared inside a slide can look like signal. Our same-section lead may include some.
- The title is close to DeepSpot-M's pricing and to "How many data points is a prompt worth?". The second needs a citation.

**Corrections to our own files.** The H11 prior is out of date (RSC). The H15 prior cites LIMIT, but the paper we found under that description ([2610.17233](https://arxiv.org/abs/2610.17233)) aligns slides with text. The scaling law in HEST-1k concerns encoder pretraining, not more expression studies.

## What we must cite

BibTeX for all is in [refs.bib](refs.bib), with a `readlevel` field for each entry.

- **In the introduction:** RSC, STPath, DeepSpot-M, GHIST+, HiFusion, STP-BENCH, HEST-1k.
- **For the noise correction:** Spearman 1904, count splitting, data thinning, MISO (a Poisson ceiling, 2025), Octave, Vert, RSC.
- **For placement:** GraphPathology, active spot selection, S2-omics, RECON.
- **For alignment:** CORAL, Macenko, Reinhard, and [Kömen et al.](https://arxiv.org/abs/2411.05489), where stain normalization reduced but did not remove site signals.
- **General ML:**
  - [Hanneke and Kpotufe](https://arxiv.org/abs/2002.04747): value of target against source samples
  - [Kuzborskij and Orabona](https://arxiv.org/abs/1412.1619): correcting a source model with few target points, the form of our 300-cell step
  - [Zhang and Li](https://arxiv.org/abs/2306.15915): ridge transfer with random coefficients, closest to W5
  - [Guan et al.](https://arxiv.org/abs/1905.07382): random study effects, merging or ensembling
  - Li, Cai and Li: transfer for linear regression
  - Bernau et al.: cross-study validation
  - Le Scao and Rush: pricing a method in data points
  - Prediction-powered inference

## Limits of this check

- RSC's supplement was not available. It holds five more within-section settings, so ask for it or read it before submission.
- Abstract only: ACT-ST and [Wen et al.](https://arxiv.org/abs/2611.31536) (scanner calibration). The general ML papers were read as abstracts, plus the introduction for four.
- bioRxiv blocked downloads, so those papers were read as public alphaXiv copies.
- Searched arXiv, Europe PMC, bioRxiv and the web. OpenReview asked for a browser check, so ICLR 2027 submissions are unchecked. Repeat the search in the week of 14 January.
