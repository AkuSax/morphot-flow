# Controlled panel-normalization experiment | 24 December 2026

Exploratory and post hoc: the external sections had already been scored (H19). No new data, no sealed cohort, nothing outside this folder edited. All numbers are in [results.json](results.json). r is the noise-corrected Pearson correlation (mean of the two count halves over root reliability, genes with reliability ≥ 0.10) unless stated.

## Verdict

**The per-panel denominator is not what drives the transfer gap or its correlation with panel size.**

- On the real transfer (60 HEST sections → 39 external sections, 8 studies), the denominator variants move the gap from 0.084 to between 0.082 and 0.090. Removing the denominator altogether (`raw`, `sqrt`) gives 0.077–0.078.
- Scored against the unchanged repository targets, public models trained with shared-gene denominators gain 0.003–0.004, about **4–5% of the gap**.
- On the same slide, changing only the denominator costs at most 0.014 (mean, worst category). That is about one sixth of the real gap. It is a scale comparison on other sections, not a decomposition.
- The correlation of gap with panel size stays at ρ = −0.72 (−0.717 to −0.725) under every normalization.
- The rest of the gap is **not explained by the denominator**. This experiment does not show that it is true biological or cross-study shift.
- Replacing per-panel normalization does **not** materially help D → E.

## Data check

All 99 sections cache raw integer counts (`counts.npz`, int32), so none was restricted. Cell area is not cached, and only 2 genes are in all 99 sections, so no area or housekeeping normalization was possible.

The baseline repeats H19 on all 78 section halves (largest difference 5×10⁻⁷, the rounding of the cache): same genes, same within, public and 300-cell values. Penalties chosen on HEST for the baseline equal H19's (within 4, public 5, 300 cells 4).

## Experiment 1: same slide, only the denominator changes

33 sections with more than 1,000 genes (9 HEST, 24 external), 13 studies. A ridge on one spatial half, scored on the other. "Matched": training and test targets use the test panel's denominator. "Mismatch": training targets use another panel's. Cells, image features, scored genes and halves are identical. Study means.

**Design A**: 100 widely measured genes are forced into every panel (about 58 reliable); only the other genes of the denominator differ. Small panels have 350 genes (random, immune-, epithelial- or stromal-skewed) or are a real catalog panel plus those 100.

| Train → test panel | Matched | Mismatch | Gap | +300 cells | Share closed |
|---|---:|---:|---:|---:|---:|
| full → random 350 | 0.2862 | 0.2779 | 0.0083 | 0.2759 | −24% |
| full → lineage 350 | 0.2863 | 0.2777 | 0.0086 | 0.2759 | −21% |
| full → real | 0.2866 | 0.2769 | 0.0097 | 0.2757 | −12% |
| random 350 → full | 0.2740 | 0.2756 | −0.0016 | 0.2723 | n/a |
| lineage 350 → full | 0.2740 | 0.2751 | −0.0011 | 0.2719 | n/a |
| real → full | 0.2740 | 0.2744 | −0.0004 | 0.2716 | n/a |
| lineage ↔ lineage | 0.2863 | 0.2853 | 0.0011 | 0.2814 | n/a |
| random ↔ random | 0.2866 | 0.2865 | 0.0001 | 0.2823 | n/a |

**Design B**: real panels as they are, scored on their own genes (median 105 reliable for full ↔ real).

| Train → test panel | Matched | Mismatch | Gap | +300 cells | Share closed |
|---|---:|---:|---:|---:|---:|
| full → real | 0.2928 | 0.2786 | 0.0141 | 0.2793 | 5% |
| real → full | 0.2721 | 0.2714 | 0.0007 | 0.2692 | n/a |
| real → real | 0.2908 | 0.2899 | 0.0009 | 0.2860 | n/a |

- Across section-panel pairs of full → real (design B), the median gap is 0.013, the 95th percentile 0.028 and the largest 0.046.
- Raw r gives the same picture (full → real: gap 0.0060 in design B, 0.0043 in A). With donor + slide blocks the gaps change by at most 0.0001.
- **300-cell calibration does not close the artificial gap** (−24% to +5%). It also lowers the matched score slightly, because the starting model was already trained on this slide. This says little about calibrating a public model.
- With `raw` counts or the intersection denominator the artificial gap is zero by construction.
- The panel also changes the target itself: the same genes score 0.286 matched under a small panel and 0.274 under the full panel.

## Experiment 2: the real transfer D → E

Public ridge from the 60 HEST sections, 300-cell residual ridge, same-section reference. Penalties chosen on HEST separately for each normalization.

| Normalization | Within | Public | +300 cells | Gap [95% CI] | Within / public | 300 cells close | ρ(gap, genes) |
|---|---:|---:|---:|---|---:|---:|---:|
| `std` (baseline) | 0.2745 | 0.1905 | 0.2430 | 0.0841 [0.044, 0.125] | 1.44 | 63% | −0.720 |
| `inter` (shared with target) | 0.2754 | 0.1938 | 0.2436 | 0.0816 [0.043, 0.121] | 1.42 | 61% | −0.717 |
| `core10` | 0.2960 | 0.2081 | 0.2628 | 0.0879 [0.047, 0.130] | 1.42 | 62% | −0.723 |
| `core20` | 0.3043 | 0.2148 | 0.2701 | 0.0895 [0.048, 0.132] | 1.42 | 62% | −0.717 |
| `med` (median total) | 0.2733 | 0.1909 | 0.2420 | 0.0824 [0.042, 0.123] | 1.43 | 62% | −0.720 |
| `raw` log1p(c) | 0.3191 | 0.2422 | 0.2832 | 0.0769 [0.033, 0.123] | 1.32 | 53% | −0.723 |
| `sqrt` | 0.3223 | 0.2445 | 0.2862 | 0.0778 [0.033, 0.124] | 1.32 | 54% | −0.725 |

The same-section model beats the public one in all 8 studies under every row (sign-flip p = 0.004). Targets differ between rows, so absolute r is not comparable across them. `raw` and `sqrt` keep each cell's total count in the target, which raises both models; that is the likely reason their ratio falls.

**Same targets for every row** (public model trained under each normalization, scored on the baseline targets and genes):

| Trained with | Public r | Change | Share of 0.084 gap | Studies up | p (up) |
|---|---:|---:|---:|---:|---:|
| `std` | 0.1905 | — | — | — | — |
| `core20` | 0.1943 | +0.0038 | 4.6% | 7/8 | 0.008 |
| `core10` | 0.1938 | +0.0034 | 4.0% | 7/8 | 0.008 |
| `inter` | 0.1935 | +0.0030 | 3.6% | 6/8 | 0.078 |
| `med` | 0.1924 | +0.0019 | 2.3% | 7/8 | 0.012 |
| `raw` | 0.1866 | −0.0038 | −4.5% | 3/8 | 0.91 |
| `sqrt` | 0.1865 | −0.0039 | −4.6% | 3/8 | 0.91 |

### Gene sets and metrics

Gap (within − public), study means.

| Normalization | Raw r, reliable | Raw r, baseline-reliable genes | Raw r, all nominal genes | MSE within / public | R² within / public |
|---|---:|---:|---:|---|---|
| `std` | 0.0414 | 0.0414 | 0.0238 | 0.0595 / 0.0627 | 0.011 / 0.007 |
| `inter` | 0.0402 | 0.0401 | 0.0229 | 0.0669 / 0.0704 | 0.012 / 0.007 |
| `core10` | 0.0432 | 0.0426 | 0.0243 | 0.1430 / 0.1502 | 0.014 / 0.007 |
| `core20` | 0.0439 | 0.0432 | 0.0247 | 0.2506 / 0.2623 | 0.017 / 0.008 |
| `med` | 0.0406 | 0.0404 | 0.0233 | 0.0425 / 0.0447 | 0.003 / −0.000 |
| `raw` | 0.0433 | 0.0469 | 0.0243 | 0.0467 / 0.0503 | 0.006 / 0.011 |
| `sqrt` | 0.0433 | 0.0467 | 0.0241 | 0.0855 / 0.0920 | 0.007 / 0.012 |

MSE and R² use one affine map per gene, fitted on train-half cells with one count half and scored on test cells with the other. MSE is in target units and cannot be compared across rows. R² is near zero everywhere and its sign of within − public flips for `raw` and `sqrt`; do not read a conclusion from it.

### Grouping (baseline)

| Grouping | Units | Gap | Within / public | 300 cells close |
|---|---:|---:|---:|---:|
| Historical (study → patient → section) | 8 studies | 0.0841 | 1.44 | 63% |
| Donor + slide blocks inside studies | 8 studies | 0.0846 | 1.45 | 62% |
| Blocks as units | 26 blocks | 0.0892 | 1.46 | 60% |

Grouping changes no conclusion.

### Gap by study, and the panel-size correlation

| External study | Panel genes | `std` | `inter` | `core20` | `raw` |
|---|---:|---:|---:|---:|---:|
| Brain tumours | 366 | 0.153 | 0.146 | 0.157 | 0.133 |
| Head and neck | 471 | 0.133 | 0.131 | 0.134 | 0.158 |
| Diabetic skin | 480 | 0.125 | 0.112 | 0.128 | 0.102 |
| Kidney | 4,849 | 0.157 | 0.158 | 0.175 | 0.164 |
| Lung and breast | 4,995 | 0.015 | 0.015 | 0.021 | 0.010 |
| Systemic sclerosis skin | 5,024 | 0.017 | 0.017 | 0.021 | 0.004 |
| Breast atlas | 5,094 | 0.041 | 0.041 | 0.044 | 0.015 |
| Bone marrow | 5,098 | 0.033 | 0.032 | 0.037 | 0.030 |

- ρ = −0.72 is over 39 sections that are not independent (p = 2×10⁻⁷ there). Over the 8 studies it is −0.64 (p = 0.09).
- On HEST leaving each study out (31 study-title units, 60 sections) there is **no such correlation** (ρ = −0.04).
- Panel size is fully confounded with study. The kidney study has a 4,849-gene panel and one of the largest gaps.
- Under the baseline it is mostly the same-section score that falls with panel size (ρ = −0.64), not the public one (−0.15). Under `raw` this splits differently (−0.28 and +0.23) while the gap correlation stays.

The same pattern holds on HEST leave-study-out: gap 0.058 (`std`), 0.057 (`inter`), 0.060 (`core20`), 0.050 (`raw`).

## Limits

- Experiment 1 starts from a same-slide model, not a pooled public one.
- Its small panels are subsets of wide-panel counts. It does not reproduce the chemistry, sensitivity or segmentation of a real small-panel run.
- `inter` renormalizes each source to the genes shared with the target, while the target keeps the genes that any source has. `core10` and `core20` leave denominators unequal where a section lacks core genes. Only `raw`, `sqrt` and Experiment 1 control the denominator exactly, and the first two keep total counts instead.
- Gene composition differs between panels and studies; this was not separated from panel size.
- Alternative normalizations had their penalties chosen on HEST after the external results were known. Read the small p-values as descriptive.
- 8,000 sampled cells per section. HEST glass slides are unknown, so blocks use donors only there.

## Checks and reproduction

- `python -B -m unittest test_panel_norm`: **26 tests pass** (denominator and intersection math, count-split independence, no test labels in the affine fit, empty cells, loaders identical to the repository's, integer counts and no sealed study in all 99 sections).
- [numpy_check.py](numpy_check.py): Experiment 1 and the `std`, `raw`, `core10` and `inter` public models rebuilt in NumPy for one external section (NB01, 25 genes) agree to 10⁻¹⁵.

```
cd explore/v2/panel_norm
bash run_all.sh            # 64 cores, 250 GB; about 75 minutes
python -B numpy_check.py   # loads all 60 HEST sections densely; run on the large machine
python -B report.py        # cache/ -> results.json
```

The run used one `n2d-standard-64` (`morphot-pn-cpu`, project `agrosbio`), deleted afterwards. Per-section outputs and logs are in `cache/`.
