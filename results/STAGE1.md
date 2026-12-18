# EXP-003 Stage 1 · nonlinear composition baselines · 2026-12-17

**Outcome: CONTINUE.** All four frozen checks pass. H1 stays **TARGETED**: these 12 slides gave the earlier result too, so this is not replication. H2 and H3 are unchanged. Protocol docs/STAGE1_PROTOCOL.md.

| Check | Result |
|---|---|
| Mean gain at least 0.03 | pass, 0.054 |
| At least 6 of 8 studies positive | pass, 7 |
| Positive without any one study | pass, lowest 0.037 |
| Beats the ImageNet network on average | pass, 0.054 against 0.004 |

## Gains over composition alone

| Composition model | Alone | Phikon gain (95% interval) | ImageNet gain (95% interval) | Phikon minus ImageNet |
|---|---|---|---|---|
| **Kernel (primary in all 8 folds)** | 0.265 | **+0.054** (0.005 to 0.103), 7/8, p 0.016 | +0.004 (-0.058 to 0.065), 4/8 | **+0.050** (0.013 to 0.088), 8/8, p 0.008 |
| Ridge | 0.257 | +0.053 (-0.009 to 0.115), 6/8, p 0.10 | +0.011 (-0.053 to 0.074), 4/8 | +0.042 (-0.005 to 0.089), 6/8, p 0.047 |
| Boosted trees | 0.255 | +0.051 (0.006 to 0.095), 7/8, p 0.016 | +0.036 (0.004 to 0.067), 8/8, p 0.008 | +0.016 (-0.001 to 0.032), 6/8, p 0.070 |

**References, primary baseline:** untrained +0.001, handcrafted +0.005. Phikon minus each: +0.053 and +0.049, both 7/8.
**Controls:** largest mean 0.0037 (composition-matched shuffle, trees), under the 0.01 warning line.
**Phikon sensitivities:** without TENX152 +0.037 (6/7); without ILEUM +0.050 (6/7); without MISC52 +0.045 (7/8, interval -0.005 to 0.095).
**Phikon minus ImageNet:** without TENX152 +0.051 (7/7); without ILEUM +0.046 (7/7); without MISC52 +0.047 (7/8).

## Limits

- **The size of the pathology advantage is uncertain.** With trees, the ImageNet network recovers about 70% of Phikon's gain and the gap is +0.016. In the primary comparison its average is pulled down by studies where it hurts (INTESTINE -0.104, CRC_2020 -0.067), where tuning chose a weak penalty. So part of the gap is poorer transfer, not absent signal.
- The networks differ in training method (DINO, iBOT) as well as images.
- Nonlinear learners barely improved on ridge (+0.009 at best), so this composition estimate holds little extra nonlinear signal. That says nothing about finer or true composition (H2).
- TENX152 supplies 41% of Phikon's summed gain. CRC_2020 is negative.
- Baseline settings often sit at the edge of the frozen grid: ridge in 6 of 8 folds, kernel in 5 of 8, trees in 7 of 8. More smoothing might strengthen them. The grid was not widened after seeing results.

## HEST release (post hoc, 2026-12-17)

The 3 slides from HEST release 1.1.0 gain far more than the 9 from release 1.0.0 (+0.109 against +0.034). The ImageNet control shows the same pattern, so this looks like slide-level image predictability rather than label provenance. See results/STAGE2A_RETEST.md.

## Verification

Separate code with its own solver and scoring reproduced the TENX152 ridge and kernel scores for both networks, using the saved settings. Six refitted tree models matched the cache. Composition scores are identical in the two runs. The weight-name mapping reproduced saved Phikon embeddings to 6e-6. Not recalculated separately: the other folds, the setting search, and the tree image arm. Locked hashes match (159 Stage 1, 79 EXP-002). An unexpected shutdown on 2026-12-16 interrupted embedding; saved files were checked before resuming.
