# EXP-003 Stage 2a protocol · validating the CellViT composition on Orion · v4 DRAFT, 2026-12-17

Status: **draft for final review. Not locked. Nothing downloaded, no inference run.** Supersedes v3 after the user's review, which found a bug: the class assignment never read SMA or CD31 and could never return Stromal. Fixed and covered by tests. Step 0 is finished: results/STAGE2A_STEP0.md (first attempt, FAIL) and results/STAGE2A_RETEST.md (retest, both gate slides reproduce exactly). Code is written and tested on synthetic data (15 tests, `streams/vision/orion/tests/test_reader.py`, `streams/methods/tests/test_orion_eval.py`). Replication stays closed.

## What Step 0 forces on this design

Our 12 slides carry composition from **two checkpoints**: SAM-H-x40 for the 9 slides of HEST release 1.0.0, CellViT-256-x40 for the 3 of release 1.1.0. No study mixes the two, so under the project's equal weight per study the split is **6/8 (75%) SAM-H-x40 and 2/8 (25%) CellViT-256-x40**. The 25% carries 58% of the Stage 1 gain.

A checkpoint swap alone moved TENX29 spot fractions to a squared correlation of 0.17 (35 um) and 0.40 (150 um). Composition is therefore strongly model-dependent, which is why every measure below is made for **each checkpoint and for both jointly**.

## Two primary endpoints

**P1. Does Phikon predict protein-derived composition beyond CellViT composition?**
Leave-one-patient-out, scored through the Stage 1 machinery itself (`streams.methods.nonlinear_eval` via `orion_eval.increment`), so families, grids, image arm and tuning match Stage 1 exactly, with patients in place of studies.

- Target: protein class fractions at 35 and 150 um (3 classes x 2 radii), plus T, B, macrophage, endothelial and smooth-muscle fractions as a secondary target set.
- Baseline block: **both checkpoints' composition columns together** (primary), and each checkpoint alone (secondary).
- Baseline families: ridge, Gaussian kernel ridge by random features, and per-target boosted trees, on the Stage 1 grids, chosen per fold by inner leave-one-patient-out.
- Image arms and their different jobs:
  - **Phikon**, the arm under test.
  - **ImageNet (`facebook/dino-vitb16`), an active comparator, not a control.** It is expected to carry real signal. Its own gain is reported, and the contrast is the **paired Phikon minus ImageNet difference per patient**, with bounds. Nothing in this protocol requires ImageNet to fail, and a positive ImageNet gain does not weaken a Phikon result.
  - **Phikon shuffled within patient, the negative control.** It must stay within 0.01 of zero; if it does not, the run is reported as broken rather than interpreted.
- Decision: Phikon carries composition information that CellViT misses if its **lower 95% bound over patients exceeds 0** and its mean is at least 0.02, with the shuffled control near zero. Whether that information is specific to pathology training is a separate question, answered by the paired difference from ImageNet and its lower bound.

**P2. How reliable is the CellViT composition, and could its error produce the Stage 1 gain?**

- Agreement: within-region squared correlation between CellViT and protein fractions, averaged over classes and radii, per checkpoint; patient is the unit.
- Error range: distance at which the correlation of the composition error falls below 1/e.
- The measured reliability and range then drive **three separate simulations**, all run through the Stage 1 pipeline (`streams/methods/orion_sim.py`). They answer different questions and are never merged into one number:

| Mode | Image block | RNA | What it bounds |
|---|---|---|---|
| **A, idealized recovery** | the clean composition itself | real | the most that a perfectly composition-shaped image block could gain from a degraded baseline. An upper bound on a world unlike ours |
| **B, incremental sensitivity** | **real Phikon** | real | how the observed +0.054 moves when the composition baseline is degraded by a measured amount |
| **C, composition-only null** | **real Phikon** | synthetic, generated from clean composition alone | what this pipeline reports with real embeddings in a world where nothing lies beyond composition |

In every mode the error is injected **per checkpoint** (its own level for the 9 release-1.0 slides and the 3 release-1.1 slides) and then **all 8 studies are refitted together**, so the equal weight per study applies of its own accord instead of being imposed on the results afterwards.

## Audit of the existing measurement-error simulation

`streams/methods/correlated_noise.py` does **not** match the Stage 1 pipeline. Three mismatches, all material:

| | The simulation | Stage 1 |
|---|---|---|
| Scoring pipeline | EXP-002 linear NEST (`phikon_eval.run_variant`, methods C and NEST) | kernel or tree baseline chosen per fold, image arm a ridge on out-of-fold residuals |
| Image block | the **clean composition itself** (52 columns) | Phikon, 768 dimensions |
| Gain it was compared against | EXP-002's +0.0045 | Stage 1's +0.054 |

So its published numbers (false gain up to +0.030 at reliability 0.50) cannot be read directly against +0.054. Before P2 is reported, the simulation is rerun through `nonlinear_eval` with Phikon as the image block, at the measured reliability and range. The old numbers are kept and labelled as the EXP-002 version.

**Simulated sensitivity is not attribution, and no simulated gain is a fraction of ours.** The modes answer "how large a gain could error of this size and shape produce in this pipeline". None of them decomposes the observed +0.054 into an artefact part and a real part, and no ratio of a simulated gain to +0.054 will be reported as an attributable share. Attribution needs an independent measurement of composition, which is what P1 and the agreement measure supply, and even they reach only the classes Orion's markers resolve.

## Decision rule, fixed now (upper-confidence-bound form)

Judged on bounds over patients, not on significance.

| Quantity | Rule |
|---|---|
| Implied false gain, both checkpoints combined at 6/8 and 2/8 | **UCB >= 0.054**: error of the measured size and shape could produce a gain as large as Stage 1's. **UCB < 0.03**: it could not. Between the two: report the bound itself. **No share of the +0.054 is attributed in any case** |
| Phikon increment (P1) | **LCB > 0 and mean >= 0.02**, shuffled control within 0.01 of zero: Phikon carries composition that CellViT misses |
| Phikon against the comparator | the paired Phikon minus ImageNet difference, with its lower bound. Reported whatever ImageNet scores; never a pass or fail for ImageNet |
| Mixed-checkpoint scenarios | A grid over the two checkpoints' reliabilities, combined with the real weights; report which combinations put the UCB above 0.054 |

H2 stays INCONCLUSIVE whatever happens: Orion has no RNA, and its markers cannot resolve plasma, goblet or fibroblast cells, nor separate tumour from normal epithelium. Stage 3 is not blocked by this result and needs its own lock.

## Data and regions

- **Patients:** the 12 drawn before any image was opened (seed 48317): CRC02, 08, 17, 22, 23, 27, 29, 31, 35, 37, 38, 39. Replaced only on a failed registration check, using the next draw.
- **Region:** one 2 x 2 mm square per patient, drawn at random among squares whose cell density in the protein table is at least 70% of the slide median. Tissue is judged from the protein table, never from CellViT output.
- **Images:** Orion H&E, JPEG tiles of 1024 px in a BigTIFF at 0.325 um. Only the overlapping tiles are fetched and hashed (`streams/vision/orion/reader.py`), about 12 MB per patient.
- **Protein:** the published single-cell table, streamed once per patient and filtered to the region; full tables are not kept.
- **CellViT input:** tiles of 1024 px every 960 px, resampled to 0.25 um with Lanczos, exactly as HEST ran it.

## Registration validation

One-to-one matching, closest pair first, within 6 um, plus **spatially shifted controls** at (+20, 0), (0, +20), (-20, 0), (0, -20) and (+60, +60) um. A patient passes if at least 70% of CellViT nuclei match a protein cell **and** the matched share exceeds the best shifted control by at least 0.40.

**Across checkpoints.** The two checkpoints produce different nuclei, so each is registered against the protein table on its own and both sets of numbers are reported. A patient enters the primary analysis only when **both** pass, so the two arms are always compared on the same cells; a patient that passes for one checkpoint only is reported and excluded, never averaged in. Failures are replaced from the draw.

## Protein classes, fixed before any CellViT output is joined

| Class | Rule | CellViT counterpart |
|---|---|---|
| Epithelial | Pan-CK or E-cadherin positive, not immune | Neoplastic + Epithelial |
| Immune | CD45, CD3e, CD4, CD8a, CD20, CD68 or CD163 positive, not epithelial | Inflammatory |
| Stromal | marker-negative for both panels **and** positive for SMA or CD31 | Connective |

Positivity: two-component Gaussian mixture on log intensity, per slide and marker. **A fit is refused** when it does not converge, when the bright component holds under 0.1% or over 99.9% of cells, or when the fitted density has no valley between the two means: a two-component fit splits unimodal data happily, and a split is not a threshold. A refused marker calls every cell negative for that marker, is listed in `markers_refused`, and never produces a silent positive.

**An unavailable class never becomes an all-zero target.** `classify` reports `panels_lost` (every marker of a class refused) and `classes_absent` (no cell carries the class), and a patient is `usable` only when neither is true. Before any scoring, `check_targets` refuses a target block containing a constant or all-zero column. The consequences are fixed here: a patient with a lost panel or an absent class is **excluded and replaced from the draw**, for both checkpoints together; if the same class is lost or absent in more than three patients, that class is **dropped from the primary target set for every patient**, the analysis is rerun on the remaining classes, and the drop is reported. The scorer treats a degenerate column as a correlation of zero, so an unnoticed empty class would quietly pull every mean down; that is exactly what these guards exist to prevent.

**Marker-negative and ambiguous cells are named, not hidden.** Cells positive for both panels are `ambiguous`; cells positive for neither are `none`. Both are excluded from the primary analysis and their shares are reported per patient. Two prespecified sensitivities: `none` counted as stromal, and `ambiguous` counted as epithelial. If `none` plus `ambiguous` exceeds 25% of cells in a patient, that patient's agreement is reported but flagged, and a sensitivity drops those patients. CellViT "Dead" nuclei are dropped. Quality check: fewer than 5% of cells positive for both CD3e and Pan-CK.

## The checkpoint assignment is partly inferred

Only one slide per release was reproduced: TENX152 for CellViT-256-x40 and TENX29 for SAM-H-x40. The **other 10 of our 12 slides** are assigned **by release date, not by test**. Everything is therefore reported per checkpoint as well as combined, so a reader can reweight, and the combination carries two prespecified sensitivities: the weights moved to 5/8 and 3/8, and to 7/8 and 1/8. If a conclusion changes under either, it is reported as resting on the inferred assignment. Nothing in this protocol treats the 9 inferred slides as verified.

## Also run: checkpoint comparison on a fine-resolution slide

SAM-H-x40 on the 286 TENX152 retest tiles, so the checkpoint-sensitivity measure (0.17 and 0.40 on TENX29) is repeated where resolution is not a handicap. Uses tiles already on disk.

## Cost

| Item | Size or time |
|---|---|
| Orion H&E tiles, 12 regions | about 140 MB |
| Protein tables, streamed and filtered | about 11.5 GB transferred, under 100 MB kept |
| Inference, both checkpoints, about 970 windows each | about 2.4 hours on `unico` |
| TENX152 SAM-H-x40, 286 tiles | about 0.5 hours |
| Total | about 2.9 hours, roughly $7 to $8 at an unverified $2.50 to $2.80 per hour |

Trees on 12 patients add roughly an hour of laptop time in scoring; ridge and kernel alone are the fallback if that proves worse than useless.

## Implementation notes fixed here

- **Tree caches are keyed by the whole specification.** `orion_sim.spec_tag` hashes mode, seed, noise level, panel size, families, arms and **every slide's noise kind and parameter** into the cache key; `orion_eval.tree_cache` turns that into a folder and refuses one that another run has claimed. A regression test varies the noise level, a second slide's parameter, the correlation length, the mode, the seed, the arms, the families, the panel and the noise, and requires a different key each time, because an earlier version keyed on one slide's noise kind alone and would have reused another run's trees.
- Protein classes, spots, fractions, agreement, error range, registration, bounds, weighted scenarios and the P1 endpoint live in `streams/methods/orion_eval.py`; the three simulation modes in `streams/methods/orion_sim.py`; the partial image reader in `streams/vision/orion/reader.py`.

## Before the lock

Region selection and the measures run on the fetched tables and tiles with no CellViT output present; then code, patient list, region rule, class rules and thresholds are locked. No Orion marker value is compared with CellViT output before that.
