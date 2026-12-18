# B1 donor-level split plan · draft, December 18, 2026

Status: **proposed**. Nothing here has been run on outcomes. The user decides on December 23.
Counts come from `python -m phase2.b1.splits 7 6` and are covered by `phase2/b1/test_b1.py`.

## Cohort

The B1 cohort is 24 documented TMA1–4 samples from 19 donors: 7 IPF, 6 control and 6 other ILD
(measured). Only IPF and control donors enter the comparison. The other-ILD donors stay
descriptive and are never used for training or selection. Every sample of a donor stays in
that donor's partition.

## Schemes compared

| Scheme | Evaluation donors | Training pool (IPF/control) | Balanced 4-donor sets | 8-donor sets | Matched 4 ⊂ 8 pairs | Tuning on evaluation donors |
|---|---|---|---|---|---|---|
| Original: 2 final + 2 development per group | 8 (4 sealed) | 3 / 2 | 3 | 0 | 0 | Development donors |
| 1 final + 1 development per group | 4 (2 sealed) | 5 / 4 | 60 | 5 | 180 | Development donors |
| Nested donor-level CV, inner development pair | 13, each once | 5 / 4 per fold | 60 per fold | 5 per fold | 180 per fold | None |
| Nested CV, tuning only inside training donors | 13, each once | 6 / 5 per fold | 150 per fold | 75 per fold | 2,700 per fold | None |
| 1 + 1 sealed, then nested CV on the rest | 2 sealed + 11 by CV | 4 / 3 per fold | 18 per fold | 0 | 0 | None |

- **Original.** Five distinct balanced four-donor draws and the 4-versus-8 comparison are both
  infeasible.
- **1 + 1.** Feasible, but two sealed donors give a test of one IPF and one control. Development
  selection uses two more donors.
- **Nested CV.** Seven outer folds each test one IPF and one control donor. The six controls
  cycle, so one control is tested twice. Its two scores are each weighted 1/2, so every donor
  carries weight 1. Hyperparameters are fixed in advance or selected on the inner pair, which
  comes from the fold's training donors only.
- **Sealed pair plus CV.** Keeps a closed pair but removes the eight-donor arm.

## Proposed default

Use **nested donor-level CV with an inner development pair**. It is the only scheme that keeps
the 4-versus-8 matched comparison, tests every documented donor and never tunes on an evaluation
donor. Its cost is the lack of a sealed final cohort. EXPERIMENT.md asks for one, so this
needs an explicit user decision. If a sealed cohort is required, use 1 + 1 and accept that
the final test has one donor per group.

## Rules

- Every partition is disjoint by donor. `splits.assemble` returns test rows only as `X_query`.
  Test RNA is for scoring only.
- Use five pre-registered seeds per fold for the four-donor draws. The same draws and seeds
  apply to every method. Each four-donor draw is nested in its matched eight-donor draw.
- Repeated draws reuse donors. Precision is limited by 13 donors, not by the number of draws.
  Bootstrap over donors, never over draws.
- Atlas arms use the 336 exact-symbol genes. CCN2↔CTGF (alias), the 54 genes below 1% atlas
  detection and lineage-stratified mixtures are separate sensitivity checks.
- GSE136831 donor independence is `unknown`. GSE135893 is excluded.
