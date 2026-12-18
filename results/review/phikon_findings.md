# EXP-002-PHIKON · independent review findings

Scope: development evidence only, 12 cached bowel slides, 8 study groups. Kidney and brain slide data were not opened. `cohort.csv` metadata was read by the check code (it lists kidney and brain rows as counts only). Frozen Phikon controls (composition-matched shuffle, Gaussian block) are PENDING; their folders exist under `local/methods/phikon_dev/phikon/controls/` and were not opened. The handcrafted paired difference is PENDING (not in the read set).

Evidence files: `streams/review/phikon_scores_check.py`, `phikon_fold_check.py`, `phikon_refit_check.py`, `phikon_panel_check.py`, `phikon_marker_check.py`, `phikon_evidence.py`; outputs in `results/review/phikon_*.json`; compact summary `results/review/phikon_evidence.json`.

## What survives

- **A (arithmetic and leakage).** Recomputed from `scores_combined.csv` with my own code: mean +0.0640, 7 of 8 positive, exact sign-flip two-sided p = 0.0234, leave-one-study-out [+0.0429, +0.0745], t95 [+0.0053, +0.1227]. Rebuilding the pipeline from `local/data` and `local/vision/phikon` reproduces every frozen per-slide NEST and C value for all 8 folds to 2.2e-16 (`phikon_refit_check.json`, validation). For the TENX152 fold, the 100-gene panel hash, row hash and training split all match the manifest (`phikon_fold_check.json`). An adversarial mismatch on the saved TENX152 NEST predictions drops pcc from 0.568 to -0.005 (row roll), -0.008 (row permutation) and +0.003 (gene order reversed). Alignment, panels and splits show no leakage. The effect size and its robustness are a separate question (H-2, H-3).
- **E (fragility of p).** Arithmetic reproduces: +0.0587, 6 of 8, p 0.1016 (`penalty_grid.txt`; `phikon_scores_check.json`). My independent fixed-penalty grid reproduces the same pattern at uC=2.0, uE=1.0 (+0.059, 6 of 8, p 0.094).
- **Within-fold penalty choice for TENX152.** Its composition penalty is 0.25 (inner CV), but the outer C at uC=2.0 is 0.380 vs 0.356, and the gain is 0.2149 vs 0.2116. The gain is not an artefact of that baseline choice (`phikon_fold_check.json`).

## Findings by severity

### High

**H-1. The C+markers baseline uses held-out slide RNA, so it cannot show composition.** `streams/integration/marker_controls.py:12` builds signatures from each slide's own counts, and `:24` feeds them as baseline features for the held-out slide. `stress.py:36-37` does the same for the non-marker analysis. Adding them lifts the fixed-penalty baseline from 0.230 to 0.404 (`phikon_marker_check.json`, C52 vs C62 at uC=-1). The TENX152 gain falls from +0.174 to +0.024 on the same change. A drop from +0.051 to +0.012 therefore shows only that the image block adds less once RNA is in the model. It does not show that the gain was finer composition. Claim C's attribution does not survive. The RNA-marker signatures also raise plasma/T/B-cell prediction (plasma r 0.34 for Phikon vs 0.08 for nuclear composition, `marker_controls.txt`), which is consistent with immune composition but not specific to it.
- Repair (falsifiable): replace the RNA signatures with an image-only composition measure from a second nuclear classifier on the same spots. Prediction under the composition reading: the Phikon gain over that baseline falls to about 0.01 with at least 6 of 8 positive. A residual of 0.03 or more with at least 6 of 8 positive would contradict the composition reading.

**H-2. The size of the gain depends strongly on the image penalty.** The fixed-penalty refit (`phikon_refit_check.json`, no inner tuning, same features) gives:
- uE=1.0: gain +0.059 to +0.069 across uC from -1 to 2.
- uE=2.0: gain +0.019 to +0.066.
- uE=3.0: gain +0.002 to +0.027.

The frozen folds chose uE between +1.0 and +2.0 (manifest choices), so the reported +0.064 sits on the steep part of the surface. The composition penalty saturates at the grid edge (`indep.py:10`, grid to 2.0) in 6 of 8 outer folds (manifest choices). Pearson is invariant to prediction scale, so at large penalty the composition predictor approaches the marginal-covariance predictor. The fixed-penalty plateau (uC 2 to 6, C = 0.2605 to 0.2606, `penalty_grid.txt`) sits above the tuned C (0.2570). The strongest composition baseline was therefore never tested. A stronger composition learner could absorb part of the gain.
- Repair: pre-register a penalty band for the image block and report the envelope. Add a nonlinear composition baseline (for example, boosted trees or kNN on the same 52 features). Prediction: if NEST minus the nonlinear baseline stays at or above 0.03 with at least 6 of 8 positive, the baseline-weakness explanation is rejected.

**H-3. The "7 of 8" count rests on near-zero studies and one large study.** Per-study deltas (`phikon_scores_check.json`): CRC_2020 (TENX29) -0.009, ZEN +0.006, COLONMAP +0.077, ILEUM +0.107, TENX152 +0.212. TENX152 is 41% of the study-level sum. CRC_2020 is at or below +0.001 in all 8 fixed-penalty configurations with uE in {1, 2} (`phikon_refit_check.json`). ZEN is positive in 7 of those 8. Dropping TENX152 gives +0.043 (6 of 7 positive). Dropping TENX152 and ILEUM gives +0.032 (5 of 6), where the smallest attainable sign-flip p is 0.031. Slide-level weighting gives +0.061 with 9 of 12 slides positive, p 0.019, so the study-level count is not the issue. The concentration in two slides is.
- Repair: add independent studies or slides before counting studies. Prediction: if TENX152 and ILEUM are excluded from a new set and the mean stays at or above 0.03 with at least 6 of 8 positive, H1 is supported in the size sense. If not, the gain is concentrated.

### Medium

**M-1. Marker list incomplete; the "non-marker" panels still contain cell-type and quality genes.** Across the 8 outer folds, 35 to 39 of the 100 panel genes are on the post hoc marker list (`phikon_panel_check.json`). The union of non-marker panel genes contains 93 names, including stromal and ECM (FN1, SPARC, BGN, TIMP1-3, IGFBP4-7), epithelial (CLDN3/4/7, ELF3, PHGR1, OLFM4, CEACAM5), immune (IL32, CCL21, C1R, C1S, C3, LAPTM5), immediate-early and stress (FOS, IER3, ZFP36, MYC) and oxidative-phosphorylation or metallothionein genes (COX7A2, COX8A, ATP5F1B, MT2A, MT1G). The mitochondrial count of zero is an artefact of the `^MT-` pattern. The residual +0.012 is therefore not clean non-composition.
- Repair: rerun the marker-excluded analysis with an expanded list covering stroma, epithelium, immune, OXPHOS, immediate-early and metallothionein genes. Prediction: the residual stays at or above 0.01 with at least 6 of 8 positive, or it does not.

**M-2. The untrained control does not isolate pathology pretraining (claim B).** Only random initialisation was tested (`recompute.txt`, untrained gain +0.0020, 5 of 8). Random features are weak (untrained E alone 0.180 vs Phikon 0.315), so the contrast says little about pretraining domain. No ImageNet-pretrained ViT of the same shape was run, so "needs pathology pretraining" is unsupported. The protocol's handcrafted reference is pending.
- Repair: run an ImageNet ViT-B/16 comparator through the same pipeline (needs approved weights). Prediction: if Phikon minus that comparator is at or above 0.02 with at least 6 of 8 positive, pathology pretraining is supported over generic pretraining.

**M-3. Study independence is not established.** The only known shared donor is ILEUM (MEND33 and MEND36, `cohort.csv`, "Patient 1"), so that study is effectively one donor. Seven of the 12 cached slides have blank donor IDs, and all eight study groups have only one or two cached slides. The equal-study sign test treats each study as an independent unit without donor evidence.
- Repair: cluster by donor where IDs are available and report the sign test at donor level. Prediction: at donor level the count is 6 or more of 8 positive, or the claim is weakened.

**M-4. The composition reading and a state or quality reading are not separated.** Region-correlated measurement error gives +0.016 at reliability 0.74 and +0.030 at 0.50 (`correlated_noise.csv`, region_500 rows, 8 of 8 at 0.50). Independent error gives about zero. So plausible region-level error reproduces part of the magnitude. The residual panel also contains stress and quality genes (see M-1). The depth adjustment (`stress.py:17`) addresses depth only. The frozen composition-matched shuffle is the decisive test and is PENDING.
- Repair: when the composition-matched shuffle results arrive, prediction under the composition reading: the gain falls to about zero within composition strata. A gain that persists within strata argues against composition.

**M-5. Pre-lock H2 values do not match the current independent-noise run.** `docs/PHIKON_DEV.md:58` cites -0.0005, +0.0015 and +0.0065 at reliability 0.92, 0.74 and 0.50. The current `correlated_noise.csv` independent rows give -0.0002, -0.0010 and -0.0005 (seed SD 0.0003 to 0.0005). The 0.50 difference (about 0.007) is far outside seed noise. The source of the pre-lock values should be reconciled before any H2 wording is written. I did not edit the protocol.

**M-6. The residual in claim C is penalty-sensitive.** With RNA signatures in the baseline (`phikon_marker_check.json`), the residual is +0.0125 (8 of 8, p 0.008) at uC=-1, uE=1, but +0.0036 at uE=2. It is +0.0109 (6 of 8) at uC=0, uE=1, and -0.016 to +0.010 at uC=2. The reported "+0.010 to +0.012" holds only in some configurations. The "specific to Phikon" wording rests on one untrained run (-0.0002, `marker_controls.txt`), which I did not replicate.

### Low

- **L-1.** `streams/integration/indep.py:20` takes the gene list from `S[0]` without asserting it matches the other slides. My checks found all 12 identical, so there is no current effect.
- **L-2.** `indep.py:46` silently scores degenerate genes as 0. Counts match between C and NEST (`n_degenerate` equal in all three score files), so there is no differential bias.
- **L-3.** `streams/integration/recompute.py:2` prints truncated fold labels (for example `10X_CRC11MM_`). These are cosmetic but can be misread as study IDs.
- **L-4.** `penalty_grid.py:3` uses a single-row leverage column as the "E" block. It has no effect on C (the `ue=inf` path ignores it, `indep.py:54`), but the construct is confusing.
- **L-5.** Phikon was pretrained on TCGA tissue (Phikon model card, huggingface.co/owkin/phikon; Filiot et al. 2023, medRxiv 10.1101/2023.07.21.23292757). Colon appearance overlap is plausible. This is not an RNA leak and its effect is unknown.

## Strongest alternative explanation

Phikon sees immune, plasma and stromal composition, and tissue-layer or quality structure, that the 5-class nuclear counts at 35 and 150 micrometres miss. This is consistent with H1 being true and H2 being false. The RNA-marker test does not exclude it because the markers come from the same RNA, are incomplete (M-1), and the residual remains penalty-dependent (M-6). The composition-matched shuffle (pending) would test it. Quality or dissociation signal is a second alternative, which is not excluded because no quality covariate was tested beyond depth.

## Recommendations

- **H1 (predictive, development): TARGETED.** Detection survives the arithmetic and the leakage audit, but the size and robustness do not yet support a label. The PROMISING label is blocked by PENDING items (controls, handcrafted paired difference) and by H-2 and H-3. Required before any replication: finish the frozen controls and handcrafted comparison, add the ImageNet comparator (M-2), run a nonlinear composition baseline (H-2), and report a donor-level and penalty-band summary (H-2, H-3, M-3). Do not describe the gain as biology.
- **H2 (attribution): UNRESOLVED.** Claim D's composition-versus-biology reading is not established, because the baseline uses test-slide RNA (H-1) and region-level error reproduces part of the magnitude (M-4). Resolving it needs an independent composition measurement on the same tissue and the reconciled H2 curve (M-5).
- **H3 (adaptation): STOP for alignment.** The frozen gate (`results/methods/summary.md`, not recomputed) is 2 of 4 pairs above 0.03 against the required 3. The size-matched arm is post hoc and cannot rescue the gate.
- **Overall: TARGETED.** No GO. Spend only on the named tests above. Replication should wait for them.
