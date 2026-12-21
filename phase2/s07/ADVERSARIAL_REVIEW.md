# Independent challenges and executive response

Read the [pathology critique](review_pathology.md) and [microscopy critique](review_microscopy.md). The reviewers assessed the draft and the geometry protocol. They did not design them. They did not certify the final analysis. Both reject release on current evidence.

## Confirmed problems

- A different slide mix can change technical risk. [Enumeration](DESIGN_STRESS.md) confirms the imbalance. Mean signed symmetry applies to subsets of a fixed eight. It says nothing about the change from 13 to 19 donors. The protocol must retain the original cohort analysis and separately show TMA5 exposure. Add a fixed tile-count sensitivity analysis. Report slide overlap. Do not claim exact slide matching where a slide occurs in one arm only.
- The same training errors can harm the paired-only model more than the atlas model. Freeze the change in the atlas-minus-paired contrast under perturbation as the primary sensitivity estimand. Also report the change in the paired eight-minus-four gap. Include the gene-shuffled atlas control. The control cannot rule out every smoothing effect.
- The 100 µm vote grid has gaps. The initial human linkage used the nearest available window. The source loader did not enforce the stored contrast rule. We applied the rule, checked counts against each s06 record and reran the analysis and 17 tests. Five of six failures lie in qualifying high-displacement windows. One lacks a local measurement. Nearest-window substitution raises this to six. Prefer the five.
- [Coverage](coverage.json) intersects all 28,517 B1 primary rectangles with the confident grid. No interpolation enters this check. It finds 23,670 fully covered tiles and 1,147 with no coverage. The remaining 3,700 have partial coverage. The grid covers 91.11% of tile area. Windows above 5 µm cover 31.32% of tile area. This does not mean 31.32% of tissue moved. The remaining area includes unknown locations. Do not use interpolated fields as measured local truth.
- A first-order inverse can fail for large rotations and steep nonlinear fields. Do not use approximate mask changes for certification. Use exact translations for direct mask interpretation. A thin septum can cross a tile edge despite high area overlap. Even perfect overlap of broad tissue masks can hide a cell mismatch.
- The original thresholds, alternative budgets and selection of a preferred summary all predate outcomes. Only the geometry protocol predates its own experiment. All interpretation remains exploratory. Keep all scenarios. The main descriptive comparison uses all eligible tiles and common physical displacement. It has no pass threshold.

## Disagreements

The pathology reviewer favors excluding the suspect TMA5 control. Its 6.25 µm diagnostic is a reason to withhold clearance. It cannot establish that the origin is wrong. Excluding this control makes the planned expanded split impossible. The investigator must not change the threshold to retain it. We also reject the premise that the enumeration selected donors. It enumerated every nested pair.

The alternatives review proposes 18 windows. That experiment tests whether a strong local signal replicates. It cannot validate every donor. Do not interpret its conditional binomial power as power for label efficiency. For four independent held-out donors the smallest two-sided sign-test probability with no ties is 2/16 = 0.125. Five training draws do not change that denominator. The minimum detectable continuous effect depends on unknown donor variance. Do not infer precision from tile counts.

Reproduce the coverage calculation with `.\run.ps1 python -m phase2.s07.coverage`. The audit report gives the score replay commands.
