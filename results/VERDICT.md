# Verdict · MorphOT feasibility · 2026-12-16

**Update 2026-12-17:** the nonlinear baselines and ImageNet comparator listed as missing below have now run. Stage 1 passed and the decisions are unchanged. See results/STAGE1.md.

**Update 2026-12-18, Stage 2a complete (results/STAGE2A.md, D041).** Composition was validated against protein on 12 Orion CRC regions. The decisions below stand, but H1 is **restated** and the estimand changes.

| Hypothesis | Decision after Stage 2a |
|---|---|
| H1: embeddings improve prediction beyond *estimated* composition | **TARGETED, restated.** Supported as *pathology-pretraining-specific information over a composition baseline* (paired Phikon-minus-ImageNet, stable at +0.0165 to +0.0217 across all three forced baseline families). **Not** supported as *information beyond composition*: the single-arm gain moves with baseline capacity (+0.0230 to +0.0359) and is smallest under the best-fitting baseline |
| H2: the gain is biology beyond *true* composition | **INCONCLUSIVE, unchanged.** True composition still never measured. Orion bounds nothing here: the idealized mode restores the *measured* CellViT composition, and registration failed its pre-registered check (1 of 12 patients) |
| H3: cross-study alignment is needed | **STOP for now, unchanged.** Untouched by Stage 2a |

Stage 2a's own findings, in order of weight: the composition baseline is CellViT-checkpoint-dependent (r2 0.21 to 0.41 for the same pixels) and our cohort mixes two checkpoints 6/8 and 2/8 by study weight; its agreement with protein is 0.424 and 0.289 by checkpoint, worst in immune and stromal, error correlated to 300 um; under one error model that error is arm-blind, giving a paired difference of about -0.001 in 5 of 5 seeds at matched difficulty; and the CRC37 outlier in the Orion endpoint was a baseline-fitting artefact. **One error model has been tested, not measurement error in general.**

**Overall: TARGETED.** Next: pre-register the paired contrast as primary, define registration against a density-matched null, remove the checkpoint confound, and test a class-confusion error model. No GO, large training, OT, flow or GPU work. Replication stays closed.

## Frozen evidence (12 bowel slides, 8 studies, 27,923 spots)

Score: within-slide gene correlation on a 100-gene panel, leave-one-study-out, studies weighted equally.

| Image features added to composition (0.257) | Gain | Studies positive | p |
|---|---|---|---|
| Phikon | **+0.064** (95% interval 0.005 to 0.123) | 7/8 | 0.023 |
| Handcrafted | +0.007 | 7/8 | 0.023 |
| Untrained network | +0.002 | 5/8 | 0.66 |

- Phikon beats handcrafted by 0.057 (6/8) and untrained by 0.062 (8/8).
- Against two other composition definitions, Phikon gains 0.063 and 0.069.
- Every negative control is within 0.004 of zero.
- A coordinator recomputation and an independent Haiku reviewer's refit both matched. The reviewer found no leakage.

## Strongest contrary evidence

- **Concentration.** TENX152 supplies 41% of the summed gain. Without it: +0.043, 6/7. Without MISC52, where composition tracks markers poorly: +0.054, 6/8, p 0.055.
- **Fragility (post hoc).** A wider composition penalty grid gives +0.059, 6/8, p 0.10.
- **Weak baseline.** Only linear composition models were tested.
- **Finer composition may explain it (post hoc).** On non-marker genes, adding RNA cell-type signatures cuts the gain from 0.051 to 0.012. Those signatures use the test slide's own RNA, and random gene sets also cut it by about 42%, so this is suggestive only.
- **Measurement error.** Simulated region-level composition error creates gains up to 0.030 at reliability 0.50. No tested setting reached 0.064, but the simulation omits cell types CellViT cannot name.
- **Pathology pretraining is unproven.** No ImageNet-trained network was compared.

## Adaptation

Cross-study loss exceeded 0.03 in 2 of 4 Phikon pairs; 3 were required. A size-matched version, not in the protocol, passes with 3 of 4. Pairs also differ in tissue, disease and donor. Alignment itself was not tested.

## Data and effective sample size

| Organ | Eligible slides | Studies | Slide-weighted effective studies |
|---|---|---|---|
| Bowel | 72 | 9 | 2.7 |
| Kidney | 55 | 4 | 2.6 |
| Brain | 39 | 6 | 3.8 |

The unit of evidence is the study, not the spot. Seven of the 12 slides lack donor IDs. Exclusions: organoids, targeted panels, a probable duplicate and identity conflicts. Kidney, brain and 60 eligible bowel slides remain unopened.

## Utility and novelty

- **Utility:** none demonstrated. The best candidate is mapping tissue programs on archived slides without RNA, which needs protein validation.
- **Novelty:** not established. None of seven papers read, some partly, reported a composition-only control. H&Enium, the closest, could not be opened. The defensible contribution is the control design, not a model.
- **Remaining risks:** possible TCGA overlap in Phikon's pretraining, public HEST cohorts reused by other papers, and Phikon's non-commercial licence.

## Recommended approach

Regularised regression on frozen embeddings, nested over a strong composition model. No evidence was found that OT, graph networks or flows beat regression under composition control.

## Next experiment

[EXP-003](../docs/EXP-003_DESIGN.md), a draft, not locked or authorised:

1. **Nonlinear baselines and an ImageNet network, on the same slides.** Continue only if the gain is at least 0.03, at least 6/8 studies are positive, no single study is essential, and Phikon beats the ImageNet network.
2. **Independent composition validation.** Labelled nuclei first. Protein imaging decides H2.
3. **Untouched replication.** Nine kidney and brain studies, one pooled test. Power is about 66% for a true gain of 0.064 but 19% for 0.03.

## Compute

Used: one 80-core VM for 41 minutes, about $2 (price unverified), confirmed terminated. Stage 1 takes CPU hours. Replication needs up to 42.5 GiB and about $10 to $15 of CPU time. No GPU.

Evidence: `results/methods/phikon_dev/`, `results/integration/` (post hoc), `results/review/`, `docs/PHIKON_DEV.md`.
