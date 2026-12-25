# P2 prospective Visium / Visium HD evaluation: results

Protocol P2-v1.1 + R1, freeze commit `a4dd1cd`. Run 24 December 2026. All numbers come from `results.json` / `tables.md`. Donor-weighted means with 95% donor-bootstrap intervals. Cohorts are never pooled.

**Conditional inference (applies to every p-value and interval here).** The donor-level sign-flip test assumes donors are exchangeable under the null with symmetric paired differences. Donors share physical slides and processing batches, so independence is an assumption that cannot be verified from metadata.

## 1. Bottom line

- **H1–H4 are all rejected by Holm in L (11 donors) and in B-V (8 donors), with the same sign: all four count as replicated.**
- **B-V caveat:** it sits at the minimum of 8 donors and needs every one of them. Every hypothesis here is replicated only with B-V at that minimum.
- **The effects are small**, and several shrink on interior tissue.
- **H4 depends on scoring within each half.** Under a concatenated-halves sensitivity it reverses in L (section 4).

## 2. Confirmatory H1–H4

| | cohort | estimate | 95% CI | donors > 0 | exact p | Holm |
|---|---|---|---|---|---|---|
| H1 wrong-gene keeps > half (`r_shuffle − 0.5 r_correct`) | L | 0.0347 | [0.019, 0.052] | 10/11 | 0.0020 | reject |
| | B-V | 0.0673 | [0.040, 0.093] | 7/8 | 0.0156 | reject |
| H2 total r, raw − CP10K | L | 0.0903 | [0.069, 0.111] | 11/11 | 0.0010 | reject |
| | B-V | 0.1345 | [0.078, 0.189] | 8/8 | 0.0078 | reject |
| H3 expression-matched gene identity, beyond H&E density | L | 0.0414 | [0.034, 0.050] | 11/11 | 0.0010 | reject |
| | B-V | 0.0312 | [0.020, 0.044] | 8/8 | 0.0078 | reject |
| H4 same-section ridge − MoLF, residual | L | 0.0689 | [0.049, 0.094] | 11/11 | 0.0010 | reject |
| | B-V | 0.0915 | [0.050, 0.133] | 8/8 | 0.0078 | reject |

What this means:
- **H1.** Predictions for the wrong gene keep 70% of MoLF's per-gene correlation in L (0.123 of 0.177) and 80% in B-V (0.181 of 0.227). Most of the measured correlation is not specific to the gene.
- **H2.** MoLF's total r drops from 0.177 to 0.087 (L) and from 0.227 to 0.093 (B-V) after CP10K.
- **H3.** A gene-specific signal exists beyond H&E density and expression class, but it is 0.03–0.04 in r.
- **H4.** A ridge trained on the other half of the same section beats the released model.

## 3. Density: a result against the precedent

- **MoLF beats H&E density clearly in lung.** A1 (nuclear count) − A3 is −0.117 [−0.145, −0.091] in L. A1' (haematoxylin OD) − A3 is −0.101.
- **In breast the gap is small.** B-V A1 − A3 is −0.036 [−0.071, 0.001] and A1' − A3 is +0.015 [−0.029, 0.055]. B-HD A1 − A3 is −0.039, A1' −0.028.
- The Priority 1 pattern (density about level with MoLF) therefore does **not** hold in L. These contrasts are exploratory.
- **Weak lung density is partly a measurement limit.** Nuclear count correlates weakly with total RNA in several lung sections, and many spots have zero nuclei (one B-V section, GSM10279693, has a median of 0). Visual inspection of one overlay showed StarDist missing many nuclei in dense lymphoid clusters. "Density-shared" in this report means shared with *this* density estimate.
- **Measured total RNA is a different covariate.** With T, MoLF's shared part is 0.130 of 0.177 in L and 0.200 of 0.227 in B-V. With H&E density D it is only 0.030 and 0.089. MoLF tracks library size far more than our nucleus counts do.

Total r on E_full, raw target:

| arm | L | B-V | B-HD | H |
|---|---|---|---|---|
| A1 nuclear count | 0.060 | 0.192 | 0.273 | −0.007 |
| A1' haematoxylin OD | 0.076 | 0.242 | 0.284 | 0.026 |
| A2 `log1p(T − c_g)` (uses measured RNA; not an image predictor) | 0.376 | 0.382 | 0.340 | 0.271 |
| A3 MoLF ensemble | 0.177 | 0.227 | 0.312 | 0.054 |

A2 beats MoLF in all four cohorts.

## 4. H4: two checks added or pre-coded that a reader needs

**Concatenated halves (sensitivity).** The primary estimate scores each half separately and averages, as the protocol's "predict B, and the reverse, average" was read before unsealing. Scoring the two halves' predictions as one vector gives:

| cohort | H4 primary | H4 concatenated |
|---|---|---|
| L | +0.069 | **−0.047** [−0.133, 0.022] |
| B-V | +0.092 | +0.045 [−0.022, 0.104] |

In L, MoLF's total r is 0.182 concatenated and the ridge's is 0.129. The likely cause is that each half is predicted by a different ridge, so the two halves carry different level offsets (a known cross-validation artefact). This explanation was not tested. **H4 is therefore a claim about spatial ranking within a half-section.** It does not show that a local ridge gets the level right across the split. B-HD and H barely move (ridge still ahead).

**Unequal gene sets (added after unsealing).** The frozen veto rule lets an arm whose constant predictions remove > 1% of genes be scored on a smaller set. This happened to A4 in two primary L sections (GSM8427438, 14 genes; GSM8427443, 17 genes) and in no B-V primary section. Restricting both arms to the same genes gives H4 = 0.0688 in L; scoring the undefined A4 maps as 0 gives 0.0687. No effect on the conclusion. These use per-gene values already averaged over halves.

H4 with a linear covariate (0.070 L, 0.094 B-V) and 20-bin smoother (0.068, 0.091) matches the primary.

## 5. Interior controls (A3, raw)

| cohort | set | donors | H1 | H2 | H3 | H4 (donors) |
|---|---|---|---|---|---|---|
| L | tissue ≥ 0.50 | 11 | 0.035 | 0.090 | 0.041 | 0.069 (11) |
| L | ≥ 0.90 | 11 | 0.022 | 0.064 | 0.033 | 0.072 (9) |
| L | ≥ 0.95 | 8 | 0.008 [−0.007, 0.024] | 0.034 | 0.025 | 0.069 (6) |
| L | eroded interior | 0 | not scorable | – | – | – |
| B-V | ≥ 0.90 | 8 | 0.093 | 0.174 | 0.020 | 0.081 (5) |
| B-V | ≥ 0.95 | 5 | 0.057 [−0.039, 0.157] | 0.125 | 0.016 | 0.066 (3) |
| B-V | eroded | 2 | 0.054 | 0.059 | 0.011 | 0.153 (1) |

- **H1 is not established on dense lung interior:** at ≥ 0.95 the interval includes zero, and H2 falls by almost two thirds. Part of the headline H1 and H2 comes from tissue-edge contrast.
- **H3 stays positive on every scorable set** but shrinks to about 60% (L) and 50% (B-V).
- The interior sets are **underpowered**, as the protocol warned. The protocol's headline interior claim names the eroded interior, which L cannot score at all.

## 6. Descriptive cohorts (no tests; `descriptive_donors.png`)

| cohort | set | H1 | H2 | H3 | H4 |
|---|---|---|---|---|---|
| B-HD (2 donors) | E_full | 0.037 | 0.163 | 0.078 | 0.065 |
| B-HD | ≥ 0.95 | 0.043 | 0.131 | 0.061 | 0.051 |
| B-HD | eroded | 0.034 | 0.090 | 0.044 | 0.040 |
| H (3 donors) | E_full | −0.001 | 0.036 | 0.022 | 0.154 |
| H | ≥ 0.95 | 0.000 | 0.030 | 0.016 | 0.144 |
| H | eroded (2 donors, H4 1) | −0.013 | 0.003 | 0.011 | 0.203 |

- **B-HD** agrees in sign with L and B-V on all four.
- **H** does not show H1 (about zero on every well-populated set). MoLF is very weak in liver (total r 0.054), so there is little correlation to lose. H4 is large there.
- **HD-S1** (complete 144/144 tiles) equals the primary.
- **HD-S2** (central 48 µm) roughly halves H1, H2 and H4 and lowers H3 (B-HD 0.021 / 0.077 / 0.061 / 0.038; H −0.002 / 0.017 / 0.017 / 0.091).

## 7. Sensitivities

| set | H1 | H2 | H3 | H4 |
|---|---|---|---|---|
| S1 L with LM_SD_6 (12) | 0.032 | 0.083 | 0.038 | 0.065 |
| S2 B-V, leave each snRNA block out | 0.059–0.079 | 0.112–0.155 | 0.023–0.035 | 0.078–0.104 |
| S3 L, slide components left out / alone | 0.011–0.042 | 0.048–0.105 | 0.034–0.044 | 0.056–0.120 |
| S4 H with M2 from M6_M2 | 0.005 | 0.041 | 0.018 | 0.161 |
| S5 L with mask-limited sections (14) | 0.029 | 0.075 | 0.036 | 0.060 |
| S5 B-V (9) | 0.068 | 0.140 | 0.036 | 0.092 |
| S5 B-HD (3) | 0.024 | 0.119 | 0.071 | 0.094 |

Every slide-specific direction is positive. The smallest S3 values come from a 2-donor slide.

Other secondaries: both checkpoints give the same signs for H1–H4. The "Unknown" oncotree label, zero-scoring and density tertiles do not change the picture for L and B-V (A3 raw r falls slightly from the lowest to the highest tertile).

## 8. Trust gate (§7, single checkpoint, frozen gates)

AUAC contrasts, secondary Holm family of four per cohort:

| contrast | cohort, ckpt | estimate | 95% CI | donors > 0 | Holm |
|---|---|---|---|---|---|
| G-iv′ − G-iv (adds predicted mean, prevalence) | L c0 | **−0.0030** | [−0.0047, −0.0015] | 1/11 | reject (harmful) |
| | L c1 | −0.0020 | [−0.0071, 0.0031] | 6/11 | ns |
| | B-V c0 | +0.0057 | [0.0036, 0.0077] | 8/8 | reject |
| | B-V c1 | +0.0006 | [−0.0040, 0.0041] | 5/8 | ns |
| G-iv − G-i (adds predicted spread to history) | L c0 | +0.0095 | [0.0053, 0.0140] | 11/11 | reject |
| | L c1 | +0.0128 | [0.0059, 0.0199] | 10/11 | reject |
| | B-V c0 | +0.0174 | [0.0102, 0.0242] | 8/8 | reject |
| | B-V c1 | +0.0178 | [0.0104, 0.0244] | 8/8 | reject |

- **Batique control 1:** the predicted mean's own contribution does not transfer consistently (negative, null, positive, null).
- **Predicted spatial spread adds to gene history** in all four tests. The gain is about 0.01–0.02 on an AUAC of 0.20–0.29.
- **G-ii** (predicted mean and prevalence alone) passed its validity check.

**Calibration of G-vi.** No calibration failure by the frozen definition in any cell.

| cohort, ckpt | τ | coverage | precision pooled | precision donor-weighted | mean p accepted | absolute precision transfers |
|---|---|---|---|---|---|---|
| L c0 | 0.8 | 0.45 | 0.67 | 0.67 | 0.88 | **no** |
| L c0 | 0.9 | 0.17 | 0.76 | 0.76 | 0.93 | **no** |
| L c1 | 0.8 | 0.61 | 0.55 | 0.55 | 0.90 | **no** |
| L c1 | 0.9 | 0.34 | 0.65 | 0.66 | 0.94 | **no** |
| B-V c0 | 0.8 | 0.55 | 0.79 | 0.68 | 0.92 | yes |
| B-V c0 | 0.9 | 0.41 | 0.87 | 0.74 | 0.95 | yes |
| B-V c1 | 0.8 | 0.54 | 0.80 | 0.70 | 0.90 | yes |
| B-V c1 | 0.9 | 0.29 | 0.91 | 0.80 | 0.94 | yes |

- **In lung the classifier is badly overconfident** (shortfall 0.16–0.35). Per-donor precision goes as low as 0.16.
- **The B-V "yes" is fragile.** It holds under the frozen pooled rule; donor-weighted it would fail at both τ. patient9 has precision 0.05–0.26.
- **Exploratory G-v** (ensemble disagreement, leave-one-donor-out) adds nothing over G-iv′ (−0.002 L, −0.0006 B-V).

## 9. Deviations, failures and choices

- **Frozen files:** none edited. All 36 freeze entries and the sanity checks passed before the first VM was created (17:26:55Z vs 17:35:48Z), and data and model hashes matched on the VM.
- **Sealed data:** `GSE250346` and `archive/phase2_lung_sealed/` were not used.
- **Unit counts** matched the frozen gate counts for every section that has one.
- **Choices fixed before counts were opened** (listed in `common.py`): spline projector primary; ridge halves scored separately then averaged; standardised ridge features with mean-Pearson CV; five quantile strips with a 200 µm gap; fixed Macenko matrix; spot sets under 20 units not scored; raster order for the MoLF sequence.
- **StarDist environment** failed to build twice (no `ensurepip`, then no `pkg_resources`); fixed with `virtualenv` and `setuptools<70`.
- **Three Spot preemptions** (after 22, 27 and 29 of 33 sections). The fourth VM finished all 33; finished sections were resumed from GCS.
- **Partial results seen early:** `analyze.py` was run once on the first 22 sections. No confirmatory code or choice changed afterwards.
- **Changed after unsealing:** added descriptive summaries (A1' − A3, shuffled and correct r, H4 on matched genes, the per-donor plot). No confirmatory quantity changed.
- **One test was wrong and was fixed:** the common-mask test ignored the frozen veto rule. It now requires every mask difference to be explained by that rule.

## 10. Runtime, cost, cleanup, reproduction

- About 2.9 VM-hours on Spot `a2-highgpu-1g`. **Estimated** cost $4–7; this is from an assumed hourly rate, not from billing.
- Cleanup checked on 24 December: no `morphot-p2run-*` instances or disks. No non-`morphot` VM was touched.
- Tests: `test_p2_run.py` 14 pass, 0 skips. Frozen suites `test_provenance.py` (52) and `test_p2_e2e.py` (37) passed with system Python; under the `run.ps1` environment two e2e tests error for lack of `cv2`.
- Stages and per-section outputs: `gs://agrosbio-morphot-data/experiments/visium_prospective/run/`.
- Rebuild tables: `python run/analyze.py`; plot: `python run/plots.py`; tests: `python -m unittest discover -s run -p test_p2_run.py`.
- No Git commit was made.
