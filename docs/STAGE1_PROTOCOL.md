# EXP-003 Stage 1 protocol · nonlinear composition baselines · v1, 2026-12-16

Status: frozen by `config/lock-exp003-stage1-v1.json`. Approved by the user on 2026-12-16 ("Start stage 1"). Written before any nonlinear score was seen. The 12 bowel slides and their linear results were already known, so this is development evidence and cannot confirm H1.

**Question.** Does Phikon still improve prediction when the same estimated composition gets a strong nonlinear learner?

## Fixed inputs

Same 12 slides, 8 studies, 27,923 spots, RNA processing, 100-gene panel rule, 52 `combined` columns and saved embeddings as EXP-002-PHIKON. Kidney, brain and the other 60 eligible bowel slides stay closed.

## Baselines, composition only

| Family | Settings tuned |
|---|---|
| Ridge | 41 penalties, 1e-4 to 1e6 per training row |
| Gaussian kernel ridge, 1,500 random Fourier features | 4 length scales by 15 penalties |
| Gradient-boosted trees, one model per gene | 8 or 31 leaves, by 25, 50, 100 or 200 rounds; rate 0.1; at least 50 spots per leaf; half the columns per split |

Settings are chosen by inner leave-one-study-out. In each outer fold, the **primary baseline** is the family with the best inner score.

## Image arm

Ridge from the image block to the baseline's residuals. Each residual comes from a model that never saw that study. The image penalty is tuned on the EXP-002 grid, where infinity drops the image block. The baseline setting stays fixed, so any change comes from the image block. Fitting residuals in two steps can understate a gain shared between image and composition, so it leans against Phikon. The ridge family shows how much this matters next to the earlier +0.064.

Arms: Phikon, untrained ViT-B/16, 42 handcrafted features, and an ImageNet ViT-B/16. Controls on Phikon: full shuffle and composition-matched shuffle (3 seeds each) and torus shift.

**ImageNet network:** `facebook/dino-vitb16`, revision f205d5d8e640a89a2b8ef0369670dfc37cc07fc2, Apache-2.0, self-supervised on ImageNet-1k, same architecture as Phikon. File `pytorch_model.bin`, 343,268,597 bytes, SHA256 a064e36c67289caaa5c949c0b3f7f31a0fcbcba5721f5fa12419933ec1f4fe6e. Same 224-pixel input, ImageNet normalisation and CLS token. Not downloaded yet: it needs the user's approval and is only needed if the first three checks below pass. It differs from Phikon in training method (DINO, not iBOT) as well as training images.

## Primary contrast and stop rule

Primary baseline plus Phikon, minus primary baseline, averaged equally over studies.

**Continue** only if all four hold:
1. Mean gain at least 0.03.
2. At least 6 of 8 studies positive.
3. Mean stays positive after dropping any one study.
4. Phikon's mean gain exceeds the ImageNet network's.

**Otherwise stop** and keep replication data closed. If the first three pass and the fourth has not run, the result is PENDING_IMAGENET.

The rule guides spending and is not a significance test. A pass does not bear on H2.

## Also reported

Every study; each family separately; 95% t interval and exact sign-flip p; results without BOW_TENX152, without BOW_ILEUM and without slide MISC52; paired differences against each reference arm. Any control mean beyond 0.01 from zero is a warning that must be explained before using the result.

## Departures

Any change after the lock needs a new version, a reason and the label post hoc.
