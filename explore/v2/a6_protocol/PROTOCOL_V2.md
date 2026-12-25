# Phase B protocol, version 2 (draft of 23 December 2026)

This is the text to freeze before any score is computed on a fresh cohort. Fields in `<<...>>` are filled from Phase A and from quality control, never from a fresh score. Power figures come from [power.json](power.json), rebuilt by [power_analysis.py](power_analysis.py). Study supply comes from [visium_supply.json](visium_supply.json).

## 1. What the power analysis allows

The unit is the study. The difference is the noise-corrected correlation of one rule minus that of its rival, with the same cells, genes and calibration.

### 1.1 The effects we have

Differences on the eight external studies, with regions that may not overlap (`followup.json`). This is the simulated design closest to a physical one.

| V-optimal against | Mean difference | SD between studies | Mean / SD | Studies above 0 | Points of the gap | Exact p, two-sided |
|---|---|---|---|---|---|---|
| Random regions | 0.0169 | 0.0092 | 1.84 | 8 of 8 | 20 | 0.008 |
| S2-omics score (one of its three terms) | 0.0056 | 0.0036 | 1.52 | 7 of 8 | 7 | 0.016 |
| Cluster mix matched to the target half | 0.0068 | 0.0055 | 1.25 | 7 of 8 | 8 | 0.016 |
| The same, on 15 HEST units | 0.0030 | 0.0069 | 0.43 | 11 of 15 | 4 | 0.12 |

The margin over random is large and steady. The margin over a cluster rule that knows the target tissue is small, and on HEST it is not distinguishable from zero.

H22, H24, `grid.json` and `followup.json` score the same eight studies. They are repeated looks and not replications, so they are never pooled to raise K.

### 1.2 Attenuation has to shrink the mean and not the spread

If dense physical regions multiply every difference by 0.7, the mean and the spread shrink together and no test against zero changes. Power computed that way looks reassuring and says nothing. All figures below shrink the mean by 0.7 or 0.5 and keep the spread between studies.

### 1.3 Power of the exact two-sided sign-flip test

In per cent, averaged over the uncertainty of a mean and SD estimated from eight studies. First number: the claim is tested alone at 0.05. Second: it has to pass the first Holm step of three claims, 0.05/3. Simulation error is about one point.

| V-optimal against | Mean kept | K = 6 | 8 | 10 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|
| Random | 1.0 | 72 / 0 | 91 / 80 | 94 / 88 | 95 / 91 | 98 / 96 | 99 / 97 |
| Random | 0.7 | 49 / 0 | 76 / 57 | **84** / 70 | 87 / 78 | 93 / **88** | 96 / 92 |
| Random | 0.5 | 29 / 0 | 55 / 36 | 65 / 46 | 71 / 57 | **82** / 72 | 88 / 80 |
| S2-omics score | 1.0 | 58 / 0 | 84 / 70 | 88 / 79 | 91 / 84 | 95 / 92 | 96 / 92 |
| S2-omics score | 0.7 | 37 / 0 | 66 / 44 | 74 / 57 | 79 / 68 | **87** / 79 | 89 / **84** |
| S2-omics score | 0.5 | 23 / 0 | 43 / 24 | 54 / 34 | 62 / 44 | 71 / 55 | 77 / 66 |
| Target-matched mix | 0.7 | 29 / 0 | 50 / 32 | 62 / 43 | 67 / 53 | 79 / 68 | **82** / 74 |
| Both rivals at once | 0.7 | 13 / 0 | 29 / 13 | 37 / 21 | 46 / 32 | 59 / 44 | 63 / 49 |

What follows:

- **Six studies cannot pass a Holm step.** The smallest two-sided p is 2/2^K: 0.0625 for K = 5, 0.031 for 6 and 0.016 for 7. With six studies a single claim passes only if all six agree in sign. With five or fewer no study-level claim is possible.
- **V-optimal against random:** plan for 10 studies per claim if physical regions keep 70% of the effect, and 16 if they keep half.
- **V-optimal against S2-omics:** 16 studies at 70%. At half, not even 20 suffice.
- **V-optimal against both rivals:** not reachable. If the HEST effect against the target-matched mix is the true one, a t test needs about 45 studies without any attenuation. We do not make this claim. We report the estimate with its interval.

### 1.4 Which test

At K = 8, for V-optimal against S2-omics with 70% of the mean and studies drawn from the observed eight. "False positives" is the rate, in per cent, when the true mean is zero and errors are normal, at K = 6 and 8, for the random contrast.

| Test, two-sided 0.05 | Power | False positives, K = 6 | K = 8 |
|---|---|---|---|
| Sign flip of the mean, exact | 72 | 2.9 | 5.0 |
| Wilcoxon signed rank, exact | 67 | 2.9 | 4.4 |
| Sign test, exact | 36 | 2.9 | 1.1 |
| Student t | 77 | 4.6 | 5.2 |
| Bootstrap over studies, interval above 0 | 92 | **6.2** | **6.3** |

The one-sided bootstrap rejects a true null in 8.9% of cases at K = 6 and in 9.2% at K = 8, where 5% is allowed. Its extra power is partly an inflated error rate. The bootstrap gives the intervals in figures and decides nothing. The sign flip decides.

The sign flip is exact if each difference is symmetric around zero under the null. With the skew seen in our data, its two-sided false-positive rate is 7% at K = 6 and 5% from K = 8. This assumption goes into the paper.

### 1.5 Why shares of the gap are not tested

The share is a ratio with the gap of the study in its denominator. In lung and sclerosis skin that gap is 0.015 and 0.017. The same contrast then gives 173 points for sclerosis and 12 to 37 points elsewhere, and mean over SD falls from 1.84 to 0.71. The share stays in the paper as a ratio of means over studies, next to the raw scores.

### 1.6 More studies, not more sections

For V-optimal against random the SD is 0.0108 between sections of a study and 0.0082 between studies. The SD of a study mean is 0.0136 with one section, 0.0098 with four, 0.0090 with eight and 0.0086 with sixteen. Process at most eight sections per study, drawn at random with a frozen seed and spread over donors, and spend the rest on more studies.

### 1.7 Supply decides the design

- **Xenium.** A1 found one open deposit with several donors and post-Xenium H&E (Zenodo 15838935, small intestine) and one small deposit (Zenodo 15367950). Three studies in our own manifest were excluded by the H19 gate and never scored: GSE319940 (breast, 5 donors, 0.73 µm pixels, registration passed), S-BIAD2339 (liver, 2 sections, 0.75 µm) and S-BIAD1600 (meninges, 8 donors, no published segmentation). A new pixel limit or our own segmentation could admit them if the rule is frozen first. That makes about five, and five cannot support a study-level claim on Xenium alone.
- **Visium.** The local HEST v1.3 table lists 30 human studies (388 sections) that are neither vendor data nor development data. 20 of them have pixels up to 0.55 µm, and 17 of those have at least three such sections. These are upper bounds before quality control. A1 treats this table as locked behind a licence, but it is on this machine.
- **Visium HD.** HEST has 16 human titles, all from the vendor. Visium HD is a descriptive demonstration and carries no claim.

Assurance of one claim over all fresh studies of both platforms, equal weight per study, two-sided. First number alone at 0.05, second at 0.05/2:

| Fresh studies | Xenium keeps 0.7, Visium 0.7 | 0.7 and 0.5 | 0.5 and 0.5 |
|---|---|---|---|
| 2 Xenium + 4 Visium | 49 / 0 | 35 / 0 | 30 / 0 |
| 4 Xenium + 6 Visium | 84 / 74 | 71 / 59 | 62 / 49 |
| 3 Xenium + 10 Visium | 91 / 85 | 79 / 70 | 74 / 64 |
| **3 Xenium + 12 Visium** | **92 / 90** | **83 / 75** | **79 / 71** |
| 5 Xenium + 12 Visium | 96 / 94 | 90 / 85 | 86 / 79 |

No Visium study has been scored, so the Visium effect is borrowed from Xenium. The simulation also draws the uncertainty of the two platforms independently, which makes this table slightly optimistic.

**Target: at least 3 Xenium and 12 Visium studies after quality control.**

## 2. Data partitions

| Partition | Content | Allowed use | What the paper may call it |
|---|---|---|---|
| D, development | 60 HEST Xenium sections, 15 units | Everything | Development |
| E, historical | 39 external sections, 8 studies. H19, H21, H22 and H23 were frozen tests on them, H24 failed | The frozen verdicts stand as published history. Every new analysis (physical regions, new calibrator, biology) is exploratory | "Frozen test of 22 December" for the old verdicts, "exploratory" for all else |
| FX, fresh Xenium | `<<list with checksums>>` | Locked. One run | Confirmatory |
| FV, fresh Visium | `<<list with checksums>>`; HD samples listed apart | Locked. One run | Confirmatory for Visium, descriptive for HD |

- **GSE250346 is excluded for good**, including its 20 samples in HEST. Every loader refuses the accession, the title and the HEST identifiers. No partition, pretraining list or figure may contain it.
- A study belongs to one partition. A fresh study must share no donor, block or accession with D or E. Vendor data never enter FX or FV.
- Opening fresh images, metadata and count totals for quality control is allowed. Computing any prediction score on them before the freeze moves the study to partition E.
- A pretrained rival (STPath, DeepSpot-M) that saw a fresh study is dropped for that study, and the paper says so.

## 3. Units and grouping

1. **Block.** Two sections belong to one block if they share a donor, a tissue block or a glass slide (the same H&E file). Blocks are connected components. If donors are not stated, every section on one slide is one block, and sections on different slides are different blocks with the flag `donor_unknown`.
2. **Study.** Same accession, same first deposit or same laboratory and cohort. Two accessions that share a donor are one study.
3. **Averages.** Genes, then halves, sections, blocks, studies. Each study has the same weight.
4. At most eight sections per study, drawn as in 1.6.

On partition E this rule makes diabetic skin and kidney one block each and sclerosis skin two blocks.

## 4. Fixed parts of the experiment

### 4.1 Evaluation mask from the image only

1. Find tissue tiles of 56 µm on a regular grid of the H&E image (`grid.py`: at least half of the 7 × 7 blocks of a tile have a colour range above 15).
2. Cut at the median tile position of the longer axis. A 200 µm guard band around the cut belongs to neither side.
3. One side is for acquisition and the other for evaluation, then the two are swapped.
4. The mask is all tissue tiles of the evaluation side. Hash and store it before any RNA is opened.
5. Everything measured in the mask is scored. **All selectors, calibrators and rivals share the same mask, cells or spots, and genes.** No arm can remove a cell, a gene or a tile.

RNA enters only after the mask is fixed, through two rules that do not depend on the arm. A cell needs 20 transcripts and a spot `<<n>>`. A gene needs a split-half correlation of at least 0.10 in the evaluation side, and presence in at least one public training study. The paper reports the share of cells and genes that each rule removes. If the assay area or the registration needed RNA, the paper says that too.

### 4.2 Acquisition budget

- Four non-overlapping windows of `<<side from A2>>` µm, all inside tissue tiles of the acquisition side, from one candidate list that all selectors share.
- The budget is area. All cells or spots in a window are labeled, and nothing is thinned. Report cells, transcripts and mm² per arm.
- Secondary budget: `<<second size>>`. Only the first budget is primary.
- Visium: windows of `<<side>>` that hold at least `<<n>>` spots.
- If a half cannot hold four windows, use the most that fit, the same number for every arm. A half with fewer than two is left out for all arms before scores.

### 4.3 Arms

| Role | Arm |
|---|---|
| Selector under test | V-optimal with Γ = I, from image tiles only, version `<<commit>>` |
| Reference selector | Random windows, mean of 20 draws with frozen seeds |
| Rival 1 | S2-omics, released code, default weights, all three terms. The number in H22 is our one-term version and is not reused |
| Rival 2, reported only | Cluster mix matched to the evaluation side |
| Calibration | `<<calibrator from A3, commit>>`, identical for every selector, tuned inside the labeled windows of the target section |
| Anchors | Public model without labels; in-section model on the whole acquisition side |

Γ = I is the primary choice because the learned Γ added 0.0006 on the external studies (two-sided p = 0.47). The learned version is an ablation.

## 5. Endpoints and claims

**Primary endpoint.** For each study, the difference in noise-corrected correlation between two selectors, at the primary budget, under the same calibration:

> Δ_study = r(V-optimal windows, calibrated) − r(rival windows, calibrated)

The estimate is the mean of Δ over studies.

**Always beside it.** The three raw scores (public model, calibrated model, in-section model), the raw score of the rival, and the share of the gap as a ratio of means over studies. A share never appears without the raw scores.

**Primary claims, tested with Holm at a family-wise level of 0.05, exact two-sided sign flip over studies:**

- **P1.** V-optimal windows beat random windows over all fresh studies, FX and FV together, each study with weight one.
- **P2.** V-optimal windows beat S2-omics over all fresh studies.

A claim holds if its Holm-adjusted p is at most 0.05 and its mean is positive. The family is fixed at the freeze, when K is known. A claim that cannot reach its threshold at that K is removed from the family before the freeze and becomes an estimate.

**What each platform may say.** "On both platforms" needs P1, a positive mean on each platform, and an exact two-sided p of at most 0.05 on each platform with six or more studies. A platform with fewer studies is described as "in the same direction in k of K studies".

**Secondary, with intervals and without claims.** V-optimal against the target-matched mix; the calibrator against fixed ridge and against no calibration; the size of the gap; the second budget; fine-tuned encoder; the biology endpoints of A4; Visium HD. The biology tests form their own Holm family and are labeled secondary.

**Intervals.** 95% bootstrap over studies, 10,000 draws, with every study shown as a point. Leave-one-study-out ranges for P1 and P2.

### 5.1 What to claim at each number of studies

K counts studies after quality control and before scores.

| Fresh studies K | Family | Wording |
|---|---|---|
| 15 or more, with 3 or more Xenium | P1 and P2 | As above |
| 10 to 14 | P1 only. P2 becomes an estimate | "V-optimal windows beat random windows on K untouched studies" |
| 6 to 9 | P1 only, called underpowered in the freeze (49 to 76% at a factor of 0.7) | The same if it passes. If not: "K studies were too few to decide", with the interval |
| 5 or fewer | No study-level claim. Go to the donor rule | See 5.2 |

If only one platform reaches six studies, P1 still uses all fresh studies, and the other platform is described in words.

### 5.2 Donor rule when fewer than six studies exist

1. Flip signs of blocks and not of studies. The statistic remains the mean of study means with equal weights.
2. At least six blocks in total, at least two studies, and no study with only one block may supply more than half of the estimate.
3. Two-sided p of at most 0.05, a positive mean in every study, and the leave-one-study-out range above zero.
4. The only permitted wording is "in the donors of these K studies". Words such as "new laboratories", "generalizes" or "across studies" are not allowed.

The restriction has a measured reason. With the variances of our data, a donor-level test read as a statement about new studies gives false positives in 17 to 19% of cases with four donors per study, and in 33% with two studies of eight donors. Read as a statement about these studies it keeps its 5%. Its power for V-optimal against random at a factor of 0.7 is 73% with three studies of four donors, and 83% with four.

## 6. Weak, failed and missing studies

| Case | Rule |
|---|---|
| Quality control fails (rules of `gate.py`, with the changes listed at the freeze) | Excluded before scores, with number and reason in the paper |
| Gap of the study is small or negative | Stays in every primary mean. Its own share is printed as "not defined" below a gap of 0.02 |
| Fewer than 15 eligible genes in a half | The half is left out for all arms. A study with no half left counts as a failed quality control |
| The calibrator does not converge or selects strength zero | The public prediction is the result. The study stays |
| S2-omics fails on a section | One rerun with the logged error fixed. If it still fails, the section leaves P2 for both arms. More than one study lost means that P2 is withdrawn |
| A bug is found after the scores are read | Fix it, rerun everything, publish both results, and call the second one "corrected after unblinding", as with H11 |
| A study has the opposite sign | It is shown and named in the text. No study is removed after scores |

No sequential looks. Fresh studies that arrive after the freeze go to the journal cohort.

## 7. Phase A to Phase B gate

Each gate has one owner, one JSON file and one answer. The thresholds use partitions D and E only. The coordinator signs the freeze when all four are green.

**A1, data**
- [ ] FX and FV lists frozen with accession, licence, donor, slide, block, pixel size, checksums, and K per platform
- [ ] Overlap with D, E and the HEST v1.3 table checked by title, accession and donor. GSE250346 absent by an automatic test
- [ ] Changes to the H19 gate (pixel limit, own segmentation) written down, with the reason, before any score
- [ ] K gives a row of table 5.1, and that row is written into the freeze

**A2, physical regions and rivals**
- [ ] The selector reads tiles only. A test shows that permuted RNA gives the same windows
- [ ] All cells in the windows are used, windows do not overlap, and all arms share the mask by hash
- [ ] The gain over random on E, with physical windows, is at least 0.0085 (half of 0.0169) and positive in at least 7 of 8 studies. At 0.0118 or more, plan with the 0.7 rows, otherwise with the 0.5 rows. **Below 0.0085: do not freeze P1. Change the budget on D or narrow the paper**
- [ ] S2-omics runs from its released code on at least three sections of E

**A3, calibration**
- [ ] No argument, mask, scale or gene list of the calibrator sees an evaluation cell. Checked by replacing the evaluation RNA with noise
- [ ] On E, with frozen and with fine-tuned features, the mean is at least that of fixed ridge, and no study falls more than 0.005 below the public model
- [ ] One default setting, frozen, with no choice per cohort

**A4, biology**
- [ ] Gene sets, compartments, genes to show and slides to show are chosen by written rules that do not use the accuracy of any arm
- [ ] Marker genes that define a compartment are not scored in it. A shuffled control gives zero
- [ ] At least one biological endpoint has a gap whose interval excludes zero on E. Otherwise biology moves to the appendix

**Freeze**
- [ ] `freeze.json`: hashes of code, weights, masks, candidate windows and seeds, K, family, budgets. Commit, tag, and an OpenTimestamps or OSF record. A public registration must not name the ICML submission or reveal the authors to reviewers
- [ ] Two sections of E are reproduced by a separate NumPy implementation to 1e-6
- [ ] One dry run on E, end to end, with the script that writes the verdict

## 8. Template of the freeze

```yaml
id: P-V2
frozen_at: <<UTC time>>
commit: <<sha>>
data: {FX: <<manifest sha>>, FV: <<manifest sha>>, K_xenium: <<n>>, K_visium: <<n>>, excluded: [GSE250346]}
row_of_table_5_1: <<15+ | 10-14 | 6-9 | donor>>
mask: {tile_um: 56, guard_um: 200, tissue_share: 0.5, sha: <<sha>>}
budget: {windows: 4, side_um: <<A2>>, secondary_side_um: <<A2>>, overlap: false}
selector: {name: v-optimal, gamma: identity, inputs: image tiles, commit: <<sha>>}
rivals: [{name: random, draws: 20, seed: <<n>>}, {name: s2-omics, commit: <<sha>>, weights: default}]
calibration: {name: <<A3>>, commit: <<sha>>, same_for_all_selectors: true}
endpoint: mean over studies of the difference in noise-corrected correlation
test: exact two-sided sign flip over studies
family: {claims: [P1, P2], correction: holm, alpha: 0.05}
planned_power: {factor_xenium: <<0.7 or 0.5>>, factor_visium: 0.5, P1: <<%>>, P2: <<%>>}
runs: 1
```

## 9. Result files for the figures

`make_v2.py` draws every figure and prints every number from files in this format and from nothing else. Phase C writes no number by hand.

- One file per experiment in `explore/v2/results/`. Numbers are correlations and not per cent. Rounding happens in `make_v2.py`.
- `records` is long: one row per study, arm and metric, plus optional rows per block. No rows per cell, no counts and no features.
- `status` is one of `confirmatory`, `frozen_history`, `exploratory`. The figure code prints an open marker for every exploratory value.
- A share is never stored alone. `make_v2.py` computes it from the three raw scores and stops if one is missing.
- `inputs` holds the hash of the freeze. The code refuses a `confirmatory` file whose hash differs from `freeze.json`.

```json
{
  "$schema": "https://json-schema.org/draft/2020-12/schema",
  "$id": "slidecal.result.v2",
  "type": "object",
  "additionalProperties": false,
  "required": ["schema", "id", "status", "created", "commit", "inputs", "records", "contrasts"],
  "properties": {
    "schema": {"const": "slidecal.result.v2"},
    "id": {"type": "string"},
    "figure": {"type": "string", "enum": ["fig1", "fig2", "fig3", "fig4", "table", "appendix"]},
    "status": {"enum": ["confirmatory", "frozen_history", "exploratory"]},
    "created": {"type": "string"},
    "commit": {"type": "string"},
    "inputs": {
      "type": "object",
      "required": ["manifest_sha", "mask_sha"],
      "properties": {"manifest_sha": {"type": "string"}, "mask_sha": {"type": "string"}, "freeze_sha": {"type": ["string", "null"]}}
    },
    "records": {
      "type": "array",
      "items": {
        "type": "object",
        "additionalProperties": false,
        "required": ["cohort", "platform", "study", "level", "selector", "calibrator", "metric", "value", "n_sections", "n_blocks"],
        "properties": {
          "cohort": {"enum": ["D", "E", "FX", "FV"]},
          "platform": {"enum": ["xenium", "visium", "visium_hd"]},
          "study": {"type": "string"},
          "level": {"enum": ["study", "block"]},
          "block": {"type": ["string", "null"]},
          "encoder": {"type": "string"},
          "selector": {"enum": ["none", "vopt", "vopt_learned", "random", "s2omics", "mix_target", "all"]},
          "calibrator": {"enum": ["public", "ridge", "slidecal", "in_section"]},
          "budget_mm2": {"type": ["number", "null"]},
          "windows": {"type": ["integer", "null"]},
          "cells": {"type": ["number", "null"]},
          "subset": {"type": "string"},
          "metric": {"enum": ["r_corrected", "r_raw", "r_within_compartment", "r_signature", "r_bins", "ari"]},
          "value": {"type": "number"},
          "n_sections": {"type": "integer"},
          "n_blocks": {"type": "integer"},
          "n_genes": {"type": ["number", "null"]}
        }
      }
    },
    "contrasts": {
      "type": "array",
      "items": {
        "type": "object",
        "required": ["name", "a", "b", "metric", "unit", "K", "mean", "ci95", "positive", "p_two_sided", "p_holm", "family", "loso"],
        "properties": {
          "name": {"type": "string"},
          "a": {"type": "string"},
          "b": {"type": "string"},
          "metric": {"type": "string"},
          "unit": {"enum": ["study", "block"]},
          "K": {"type": "integer"},
          "mean": {"type": "number"},
          "ci95": {"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2},
          "loso": {"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2},
          "positive": {"type": "integer"},
          "p_two_sided": {"type": "number"},
          "p_holm": {"type": ["number", "null"]},
          "family": {"type": ["string", "null"]}
        }
      }
    },
    "excluded": {"type": "array", "items": {"type": "object", "required": ["study", "reason", "before_scores"]}},
    "notes": {"type": "string"}
  }
}
```

Maps for the example panels go to `explore/v2/results/maps/<id>.npz` with `x_um`, `y_um`, `value`, `kind`. The record that names them holds the rule that picked the slide.

## 10. Limits of this plan

- The planning effects come from eight studies that were seen before these contrasts were picked. The true effects may be smaller. The factors 0.7 and 0.5 are assumptions until A2 measures them on real windows.
- Studies are treated as a random sample. They are public deposits and favor cancer and certain laboratories.
- Fresh Visium studies from HEST can be close to what pathology encoders saw in pretraining. Report which encoder lists TCGA, GTEx or HEST data.
- P1 pools two platforms with different spot sizes. It answers whether the rule helps on an untouched study, and not how large the gain is on either platform.
