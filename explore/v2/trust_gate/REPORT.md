# Trust gate: which predicted gene maps to keep before any RNA is measured | 24 December 2026

**Verdict: a pre-RNA score ranks gene maps well enough to make a shortlist, not well enough to certify a map. Slide-specific H&E signal beats the historical gene ranking in 8 of 8 studies, but by a small margin.**

- **Shortlist: yes.** Keeping the top 10% of maps raises mean raw r from 0.060 to 0.199, and corrected r from 0.170 to 0.406.
- **Most of that needs no slide.** The mean HEST r of each gene already gives 0.174 (corrected 0.367). It captures 60% of the gain a perfect ranking would give; the combined score captures 70%.
- **Certification: no.** Of the maps with predicted raw r of 0.15 or more, only 59% reach 0.15 (bone marrow 31%, kidney 35%).
- **Which genes need local RNA: weak.** H&E adds nothing there over the historical gap of each gene.

Exploratory, not a confirmation: average scores of these 8 studies were known from H19 to H24. [PLAN.md](PLAN.md) fixed the features, the primary metric and the three primary tests before any score was computed here. It was not registered elsewhere. The gap models, calibration and LoRA tables are secondary.

## Setup

- **Training:** HEST only, 60 sections, 15 merged units, 61,368 maps. Histories, distances and ensembles leave the target's unit out (two units out for the history).
- **Test:** 39 external sections, 8 studies, 26 donor/glass-slide blocks, 124,874 maps. 37,868 have reliability of 0.10 or more in a half and enter the corrected score.
- **Maps:** the frozen public ridge on UNI2-h. Genes that HEST never measured cannot be predicted and are left out.
- **Averages:** genes ranked inside a section, then sections, blocks, studies with equal weight.
- **Model choice, HEST only:** ridge (0.1923) over boosted trees (0.1919). This is a tie in practice, and the external results are nearly the same.
- **AUAC** is mean accuracy over coverage 5% to 100%. AURC = 1 - AUAC. **Oracle** ranks by the true r. **p** is an exact one-sided sign flip over 8 studies; its lowest possible value is 0.0039, and it is not corrected for the many secondary comparisons.

## Accuracy against coverage, raw r

| Method | 10% | 20% | 30% | 50% | 75% | 100% | AUAC | AURC | Spearman | Share of oracle gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| random | 0.060 | 0.060 | 0.060 | 0.060 | 0.060 | 0.060 | 0.060 | 0.940 | 0.00 | 0% |
| coverage only (units) | 0.091 | 0.085 | 0.079 | 0.070 | 0.063 | 0.060 | 0.072 | 0.928 | 0.18 | 16% |
| historical mean only | 0.174 | 0.141 | 0.121 | 0.095 | 0.074 | 0.060 | 0.104 | 0.896 | 0.51 | 60% |
| gene-level model (no slide) | 0.172 | 0.139 | 0.120 | 0.094 | 0.075 | 0.060 | 0.103 | 0.897 | 0.51 | 59% |
| ensemble agreement only | 0.185 | 0.145 | 0.123 | 0.095 | 0.074 | 0.060 | 0.106 | 0.894 | 0.53 | 62% |
| predicted SD only | 0.192 | 0.151 | 0.127 | 0.098 | 0.075 | 0.060 | 0.109 | 0.891 | 0.54 | 67% |
| combined | 0.199 | 0.156 | 0.130 | 0.099 | 0.075 | 0.060 | 0.111 | 0.889 | 0.55 | 70% |
| combined, trees | 0.197 | 0.155 | 0.130 | 0.098 | 0.075 | 0.060 | 0.110 | 0.890 | 0.54 | 68% |
| combined, wrong slide | 0.159 | 0.132 | 0.114 | 0.091 | 0.072 | 0.060 | 0.099 | 0.901 | 0.42 | 52% |
| oracle | 0.257 | 0.195 | 0.159 | 0.116 | 0.084 | 0.060 | 0.134 | 0.866 | 1.00 | 100% |

| Comparison (AUAC) | Gain (95% interval) | Studies up | p |
| --- | --- | --- | --- |
| combined vs random | +0.0512 (+0.0321 to +0.0744) | 8/8 | 0.0039 |
| combined vs coverage only (units) | +0.0395 (+0.0222 to +0.0632) | 8/8 | 0.0039 |
| combined vs historical mean only | +0.0074 (+0.0028 to +0.0136) | 8/8 | 0.0039 |
| combined vs ensemble agreement only | +0.0054 (+0.0014 to +0.0110) | 8/8 | 0.0039 |
| combined vs gene-level model (no slide) | +0.0082 (+0.0033 to +0.0147) | 8/8 | 0.0039 |
| combined vs combined, wrong slide | +0.0129 (+0.0081 to +0.0186) | 8/8 | 0.0039 |
| gene-level model (no slide) vs historical mean only | -0.0008 (-0.0015 to -0.0002) | 1/8 | 0.9922 |
| ensemble agreement only vs historical mean only | +0.0019 (+0.0003 to +0.0038) | 6/8 | 0.0352 |
| predicted SD only vs historical mean only | +0.0052 (+0.0009 to +0.0113) | 7/8 | 0.0078 |

The three planned comparisons (coverage, history, no slide) all pass. Holm-corrected p is 0.012 for each.

## Accuracy against coverage, corrected r

| Method | 10% | 20% | 30% | 50% | 75% | 100% | AUAC | AURC | Spearman | Share of oracle gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| random | 0.170 | 0.170 | 0.170 | 0.170 | 0.170 | 0.170 | 0.170 | 0.830 | 0.00 | 0% |
| coverage only (units) | 0.224 | 0.213 | 0.206 | 0.187 | 0.177 | 0.170 | 0.192 | 0.808 | 0.16 | 14% |
| historical mean only | 0.367 | 0.318 | 0.291 | 0.245 | 0.204 | 0.170 | 0.253 | 0.747 | 0.52 | 55% |
| gene-level model (no slide) | 0.357 | 0.313 | 0.285 | 0.243 | 0.204 | 0.170 | 0.251 | 0.749 | 0.51 | 53% |
| ensemble agreement only | 0.389 | 0.333 | 0.296 | 0.248 | 0.203 | 0.170 | 0.260 | 0.740 | 0.55 | 59% |
| predicted SD only | 0.392 | 0.340 | 0.306 | 0.255 | 0.209 | 0.170 | 0.265 | 0.735 | 0.58 | 62% |
| combined | 0.406 | 0.355 | 0.316 | 0.259 | 0.208 | 0.170 | 0.271 | 0.729 | 0.60 | 66% |
| combined, trees | 0.402 | 0.352 | 0.312 | 0.258 | 0.208 | 0.170 | 0.269 | 0.731 | 0.59 | 65% |
| combined, wrong slide | 0.344 | 0.305 | 0.277 | 0.235 | 0.198 | 0.170 | 0.244 | 0.756 | 0.45 | 48% |
| oracle | 0.526 | 0.445 | 0.387 | 0.305 | 0.232 | 0.170 | 0.323 | 0.677 | 1.00 | 100% |

| Comparison (AUAC) | Gain (95% interval) | Studies up | p |
| --- | --- | --- | --- |
| combined vs random | +0.1006 (+0.0789 to +0.1227) | 8/8 | 0.0039 |
| combined vs coverage only (units) | +0.0789 (+0.0570 to +0.1061) | 8/8 | 0.0039 |
| combined vs historical mean only | +0.0172 (+0.0079 to +0.0281) | 8/8 | 0.0039 |
| combined vs ensemble agreement only | +0.0112 (+0.0043 to +0.0187) | 7/8 | 0.0117 |
| combined vs gene-level model (no slide) | +0.0195 (+0.0098 to +0.0304) | 8/8 | 0.0039 |
| combined vs combined, wrong slide | +0.0271 (+0.0186 to +0.0362) | 8/8 | 0.0039 |
| gene-level model (no slide) vs historical mean only | -0.0022 (-0.0034 to -0.0011) | 1/8 | 0.9922 |
| ensemble agreement only vs historical mean only | +0.0060 (-0.0011 to +0.0134) | 6/8 | 0.0820 |
| predicted SD only vs historical mean only | +0.0116 (+0.0030 to +0.0220) | 7/8 | 0.0117 |

## By study

Raw r. Columns "All maps" to "Oracle" are AUAC.

| Study (blocks) | All maps | Coverage | History | Agreement | Combined | Oracle | Combined, top 10% | Top 10% with raw r ≥ 0.15 | Spearman, history → combined | AUROC r ≥ 0.15 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE300147 head and neck (3) | 0.051 | 0.056 | 0.091 | 0.095 | 0.097 | 0.127 | 0.167 | 51% | 0.44 → 0.47 | 0.87 |
| GSE311609 lung and breast (2) | 0.039 | 0.050 | 0.072 | 0.071 | 0.074 | 0.084 | 0.136 | 36% | 0.64 → 0.66 | 0.95 |
| GSE312932 systemic sclerosis skin (2) | 0.056 | 0.068 | 0.095 | 0.097 | 0.106 | 0.124 | 0.199 | 58% | 0.55 → 0.59 | 0.94 |
| GSE335962 bone marrow (3) | 0.017 | 0.023 | 0.031 | 0.033 | 0.034 | 0.046 | 0.070 | 10% | 0.38 → 0.39 | 0.95 |
| GSE349917 brain tumours (8) | 0.104 | 0.134 | 0.173 | 0.179 | 0.181 | 0.224 | 0.291 | 77% | 0.54 → 0.56 | 0.84 |
| GSE351850 breast atlas (6) | 0.051 | 0.068 | 0.097 | 0.095 | 0.098 | 0.113 | 0.176 | 52% | 0.66 → 0.68 | 0.93 |
| Zenodo 15789780 kidney (1) | 0.021 | 0.029 | 0.040 | 0.040 | 0.041 | 0.059 | 0.082 | 19% | 0.36 → 0.34 | 0.92 |
| Zenodo 17508360 diabetic skin (1) | 0.143 | 0.148 | 0.234 | 0.238 | 0.261 | 0.291 | 0.476 | 93% | 0.52 → 0.67 | 0.90 |

Corrected r, combined score at each coverage:

| Study | 10% | 20% | 30% | 50% | 75% | 100% | AUAC: history | AUAC: combined | Top 10% with corrected r ≥ 0.30 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE300147 head and neck | 0.261 | 0.223 | 0.191 | 0.159 | 0.131 | 0.108 | 0.159 | 0.169 | 50% |
| GSE311609 lung and breast | 0.380 | 0.344 | 0.314 | 0.263 | 0.206 | 0.163 | 0.260 | 0.265 | 67% |
| GSE312932 systemic sclerosis skin | 0.480 | 0.410 | 0.359 | 0.287 | 0.225 | 0.182 | 0.269 | 0.304 | 81% |
| GSE335962 bone marrow | 0.206 | 0.161 | 0.131 | 0.096 | 0.072 | 0.058 | 0.102 | 0.110 | 25% |
| GSE349917 brain tumours | 0.445 | 0.388 | 0.360 | 0.312 | 0.259 | 0.217 | 0.304 | 0.319 | 79% |
| GSE351850 breast atlas | 0.452 | 0.405 | 0.366 | 0.305 | 0.247 | 0.198 | 0.312 | 0.314 | 82% |
| Zenodo 15789780 kidney | 0.339 | 0.283 | 0.240 | 0.183 | 0.139 | 0.110 | 0.185 | 0.201 | 59% |
| Zenodo 17508360 diabetic skin | 0.682 | 0.630 | 0.563 | 0.468 | 0.388 | 0.326 | 0.436 | 0.482 | 99% |

The combined score beats random in every study, but the same 10% cut means different things. In diabetic skin nearly every kept map passes; in bone marrow few do, on either score.

## Does the slide matter, or only the gene?

The plan required p < 0.05 and 7 of 8 studies against the same model without slide features, and a loss with a wrong slide. **Both hold.** The wrong slide drops AUAC to 0.099, below history.

That control uses other tissues, so two harder ones were added after the first reading (post hoc):

| Slide features come from | Raw AUAC | The slide itself (same studies) | Gain of the slide itself | Studies up | p |
| --- | --- | --- | --- | --- | --- |
| mean over one slide of each of the 7 other studies | 0.105 | 0.111 | +0.0061 (+0.0027 to +0.0101) | 8/8 | 0.0039 |
| another donor/glass-slide block of the same study | 0.094 | 0.098 | +0.0040 (+0.0013 to +0.0075) | 6/6 | 0.0156 |

- With a sibling slide the score no longer beats history (3 of 6 studies, +0.0010). The gain needs the slide itself, not only its tissue. Six studies have more than one block.
- The effect is small: +0.0074 AUAC over history, about 7%. At 10% coverage the share of maps with corrected r of 0.30 or more goes from 61% to 68%.

## Ablation

| Features | Raw AUAC | Raw Spearman | Raw top 20% | Corrected AUAC | Raw gain over no slide | Studies up | p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| coverage family | 0.096 | 0.43 | 0.120 | 0.226 | -0.0074 | 0/8 | 1.000 |
| stability family | 0.104 | 0.51 | 0.141 | 0.253 | +0.0007 | 7/8 | 0.012 |
| coverage + stability (no slide) | 0.103 | 0.51 | 0.139 | 0.251 | reference |  |  |
| shift family | 0.063 | -0.05 | 0.071 | 0.177 | -0.0407 | 0/8 | 1.000 |
| ensemble family | 0.111 | 0.54 | 0.156 | 0.270 | +0.0078 | 8/8 | 0.004 |
| matched history family | 0.104 | 0.51 | 0.141 | 0.253 | +0.0003 | 6/8 | 0.203 |
| all slide families | 0.111 | 0.53 | 0.156 | 0.270 | +0.0075 | 8/8 | 0.004 |
| no slide + shift | 0.103 | 0.51 | 0.138 | 0.251 | +0.0001 | 5/8 | 0.262 |
| no slide + ensemble | 0.112 | 0.56 | 0.157 | 0.271 | +0.0084 | 8/8 | 0.004 |
| no slide + matched | 0.103 | 0.51 | 0.138 | 0.251 | -0.0001 | 4/8 | 0.625 |
| all minus coverage | 0.111 | 0.53 | 0.156 | 0.270 | +0.0076 | 8/8 | 0.004 |
| all minus stability | 0.111 | 0.54 | 0.156 | 0.271 | +0.0080 | 8/8 | 0.004 |
| all | 0.111 | 0.55 | 0.156 | 0.271 | +0.0082 | 8/8 | 0.004 |

- **The ensemble family drives the lift.** Alone it equals the full model. Its strongest member is the spatial spread (SD) of the public model's own prediction on the slide: alone it has raw AUAC 0.109, against 0.111 for all features (8 of 8 studies favor all).
- **Agreement between single-unit models** is only slightly better than history on raw r (6 of 8, +0.0019), and not reliably so on corrected r (p = 0.08).
- **Distance to the HEST slides is useless** for ranking genes inside a slide. Weighting history by that distance does not help either.
- **Coverage is a poor guide:** most genes come from the same 5K panel and tie.
- Adding coverage and the other stability numbers to the historical mean does not improve it.

## Classification and calibration

| Label | Base rate | Coverage: AUROC / AUPRC | History: AUROC / AUPRC | Agreement: AUROC / AUPRC | Predicted SD: AUROC / AUPRC | Combined: AUROC / AUPRC |
| --- | --- | --- | --- | --- | --- | --- |
| raw r >= 0.15 | 12% | 0.61 / 0.17 | 0.86 / 0.47 | 0.86 / 0.50 | 0.90 / 0.53 | 0.91 / 0.57 |
| corrected r >= 0.30 | 23% | 0.57 / 0.27 | 0.81 / 0.55 | 0.82 / 0.60 | 0.85 / 0.60 | 0.87 / 0.64 |
| LoRA raw r >= 0.15 | 15% | 0.60 / 0.21 | 0.84 / 0.50 | 0.85 / 0.54 | 0.88 / 0.54 | 0.89 / 0.58 |

- Predicted against observed raw r: bias -0.009, mean error 0.048, slope 0.77. Without slide features the bias is +0.025 and the error 0.061.
- Rule "keep if predicted r is at least 0.15": keeps 9% of maps, precision 59% (base rate 12%); without slide features 43%. By study 31% to 77%.
- A boosted-tree probability of raw r ≥ 0.15 has calibration error 0.055 and Brier score 0.069 (constant HEST rate: 0.192 and 0.137).

## LoRA predictions

Per-gene LoRA scores existed only for reliable genes, so all genes were rescored from the cached LoRA features and head. The gate was not refitted.

| | All maps | History, top 10% | Combined, top 10% | Gain in AUAC over history | Studies up | p |
|---|---|---|---|---|---|---|
| Raw r | 0.072 | 0.196 | 0.221 | +0.0074 (+0.0025 to +0.0144) | 8/8 | 0.0039 |
| Corrected r | 0.204 | 0.420 | 0.453 | +0.0164 (+0.0067 to +0.0281) | 7/8 | 0.0078 |

The ranking carries over to a second model, but the two share their encoder family and training data.

## Which genes need local measurement?

Gain in raw r of the in-section model over the public one, for the genes ranked first:

| Ranking | Top 10% | Top 20% | Top 50% | All | AUAC | Spearman | AUROC, high gap | AUROC, fixable among failing |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| random | 0.030 | 0.030 | 0.030 | 0.030 | 0.030 | 0.00 | 0.50 | 0.50 |
| coverage only (fewest units first) | 0.041 | 0.035 | 0.033 | 0.030 | 0.034 | 0.07 | 0.56 | 0.54 |
| historical mean gap | 0.057 | 0.048 | 0.038 | 0.030 | 0.041 | 0.18 | 0.64 | 0.64 |
| low trust score | 0.024 | 0.027 | 0.028 | 0.030 | 0.028 | -0.01 | 0.54 | 0.37 |
| gap model, no slide | 0.056 | 0.049 | 0.038 | 0.030 | 0.040 | 0.17 | 0.63 | 0.60 |
| gap model, all | 0.053 | 0.046 | 0.039 | 0.030 | 0.040 | 0.19 | 0.64 | 0.59 |

Gain in raw r from 300 local cells:

| Ranking | Top 10% | Top 20% | Top 50% | All | AUAC | Spearman | AUROC, high gap | AUROC, fixable among failing |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| random | 0.016 | 0.016 | 0.016 | 0.016 | 0.016 | 0.00 | 0.50 | 0.50 |
| coverage only (fewest units first) | 0.023 | 0.020 | 0.018 | 0.016 | 0.019 | 0.01 | 0.56 | 0.54 |
| historical mean gap | 0.030 | 0.026 | 0.021 | 0.016 | 0.022 | 0.19 | 0.62 | 0.65 |
| low trust score | 0.014 | 0.016 | 0.016 | 0.016 | 0.016 | -0.07 | 0.54 | 0.37 |
| gap model, no slide | 0.030 | 0.025 | 0.020 | 0.016 | 0.021 | 0.12 | 0.61 | 0.59 |
| gap model, all | 0.029 | 0.024 | 0.021 | 0.016 | 0.021 | 0.12 | 0.63 | 0.59 |

- The rankings beat chance, but AUROC for a high gap (corrected gap of 0.10 or more) is at most 0.64.
- "Fixable among failing" separates maps with corrected public r below 0.30 whose in-section model reaches 0.30 from those that fail either way. The best ranking is the simple historical gap.
- A low trust score does **not** mean "measure this gene". It is worse than chance at finding fixable genes: many low-trust genes fail with local RNA too.

## Leakage checks

- Counts, totals and nuclear counts of three external slides were replaced by noise on disk. Features, scores and rankings are bit-identical. On the slide where this was measured (NI03), the same noise takes accuracy to about 0.
- The feature code also runs with the count file absent, and no count file is opened.
- The history of a HEST unit is always empty for that unit. One nested history was refitted directly and agrees.
- Outcomes repeat the frozen H19 rows (public, in-section, 300 cells) in all 39 sections, and the cached LoRA scores gene by gene.

## Limits

- **Eight studies, 26 blocks.** Kidney and diabetic skin are one block each. Donor IDs are missing for 12 sections, so blocks there rest on the glass slide.
- **"Before RNA" is emulated.** Cell positions come from Xenium segmentation and include only cells with transcripts. A real H&E-only user needs an H&E nucleus detector; this was not tested.
- **Genes on the panel only.** Panels are chosen by experts and measure expressed genes. For other genes the gate is untested.
- **Corrected r uses target RNA to choose genes** (reliability of 0.10 or more). It describes maps that could be checked, not a rule a user could apply. Raw r punishes weakly expressed genes, so part of the ranking is a ranking of expression level.
- **Corrected public mean is 0.170, not the 0.1905 of the paper.** Same scores, other averages: see the note below.
- The feature basis (512 components) was fitted on all HEST slides, images only. The HEST choice of penalty and model is slightly optimistic, because histories of training units contain the held-out unit. Neither touches the external studies.
- One platform (Xenium), one encoder family, single-cell targets.

**Average.** The paper averages the reliable genes of each half and weighs donors equally. Here a gene is one map, averaged over the halves where it is reliable, and donors on one glass slide form one block. With the paper's averages the stored scores give 0.1905.

## Files

- [core.py](core.py) features, [build.py](build.py) caches, [evaluate.py](evaluate.py) models and tables, [report.py](report.py) this file, [run.sh](run.sh) everything in order
- [test_trust_gate.py](test_trust_gate.py) tests, [results.json](results.json) all numbers by study
- `cache/` can be rebuilt (0.5 GB) and is ignored by Git. Every step of `run.sh` was run, but separately, not as one script
