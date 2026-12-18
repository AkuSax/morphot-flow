# EXP-003 Stage 2a results · validating the CellViT composition on Orion · 2026-12-18

Protocol: docs/STAGE2A_PROTOCOL.md (v4, locked as `config/lock-exp003-stage2a-orion-v4.json`) with
docs/STAGE2A_AMENDMENT_V5.md (autofluorescence correction, written before any prediction was joined).
Inference: `unico-cpu-20261021`, 250 jobs, all finished; outputs verified file by file against a
SHA-256 manifest taken on the VM. **Status: PARTIAL.** Two pre-registered rules failed in ways that
are reported rather than repaired, and both are stated before any result below.

## Two pre-registration failures, stated first

**1. The registration rule is unsatisfiable at this cell density.** One patient of twelve passes it
(CRC35). The rule asks for a matched share at 6 um of at least 0.70 **and** an excess over the best
shifted control of at least 0.40. Our regions hold 2,447 to 12,704 cells per mm2, so a 20 to 60 um
shift still finds a partner within 6 um for 25% to 84% of nuclei; the excess therefore measures
density, not alignment, and correlates with it at r = -0.49 across patients.

Alignment itself is sound, by two checks the rule does not make:

| Matching radius | Real matched share | Best shifted control | Excess |
|---|---|---|---|
| 2 um | 0.31 to 0.68 | 0.04 to 0.29 | 0.22 to 0.61 |
| 3 um | 0.47 to 0.84 | 0.08 to 0.58 | 0.26 to 0.63 |
| 6 um (locked) | 0.64 to 0.91 | 0.25 to 0.84 | 0.07 to 0.47 |

and a scan over candidate global offsets peaks exactly at (0, 0) and falls off by 4 um in every
direction. The threshold was set without knowing Orion's density; it demanded a matched share of
about 0.87 between two modalities with different segmenters, which is not attainable.

**Consequence, stated as a deviation and not as an amendment.** The protocol would replace failing
patients from the draw, which needs another inference run that the user ruled out. The primary
analysis therefore runs on the ten patients the class guard keeps, and the stricter subset
(matched >= 0.70 at 6 um for both checkpoints, six patients) is reported as a sensitivity. The
endpoint depends on neighbourhood fractions at 35 and 150 um, not on one-to-one cell matching, and
the join is verified at that scale directly: agreement with the protein fractions falls
monotonically as the spots are displaced (CRC02, SAM-H-x40: 0.613 at 0 um, 0.581 at 20, 0.493 at 50,
0.302 at 150, 0.038 at 400). One patient inverts this, CRC37, whose agreement is near zero at every
displacement; it is flagged throughout.

**2. Two patients lose the epithelial panel** (CRC23 and CRC39: Pan-CK and E-cadherin both refused).
They are excluded and **not** replaced, for the same reason. Ten patients, 3,240 spots, carry the
primary analysis; CRC29 is additionally flagged (ambiguous share 0.378) and CRC38 fails the
prespecified quality check (8.6% of cells positive for both CD3e and Pan-CK, against a 5% ceiling).

## What was measured

| Patient | Protein cells | Cells/mm2 | Epithelial | Immune | Stromal | ambiguous | none | Markers refused | Usable |
|---|---|---|---|---|---|---|---|---|---|
| CRC02 | 27,671 | 6,918 | 0.615 | 0.142 | 0.133 | 0.032 | 0.077 | 0 | yes |
| CRC08 | 26,324 | 6,581 | 0.510 | 0.241 | 0.096 | 0.033 | 0.119 | 0 | yes |
| CRC17 | 31,577 | 7,894 | 0.234 | 0.492 | 0.126 | 0.006 | 0.141 | 0 | yes |
| CRC22 | 22,031 | 5,508 | 0.262 | 0.319 | 0.069 | 0.046 | 0.304 | 0 | yes |
| CRC23 | 10,881 | 2,720 | 0.000 | 0.697 | 0.200 | 0.000 | 0.102 | 2 | **no** |
| CRC27 | 50,818 | 12,704 | 0.666 | 0.162 | 0.003 | 0.144 | 0.025 | 1 | yes |
| CRC29 | 40,658 | 10,164 | 0.447 | 0.148 | 0.008 | 0.378 | 0.018 | 0 | flagged |
| CRC31 | 17,760 | 4,440 | 0.200 | 0.310 | 0.155 | 0.078 | 0.257 | 0 | yes |
| CRC35 | 16,963 | 4,241 | 0.126 | 0.527 | 0.059 | 0.192 | 0.097 | 0 | yes |
| CRC37 | 12,115 | 3,029 | 0.003 | 0.258 | 0.439 | 0.002 | 0.298 | 1 | flagged |
| CRC38 | 9,789 | 2,447 | 0.399 | 0.302 | 0.003 | 0.250 | 0.046 | 0 | flagged |
| CRC39 | 24,963 | 6,241 | 0.000 | 0.954 | 0.014 | 0.000 | 0.032 | 3 | **no** |

Shares are over all cells in the region. CellViT found 7,007 to 42,592 nuclei per region per
checkpoint. **The spread of the epithelial share, 0.003 to 0.67 in colorectal cancer regions, is not
credible as biology**: per-slide mixture gating is not comparable across patients, so the protein
classes are themselves a noisy reference. Every agreement number below therefore bounds the quality
of CellViT **and** of the gating jointly; it does not isolate CellViT's error.

## P2a. How reliable is the CellViT composition? (10 patients)

Mean squared correlation with the protein fractions, averaged over three classes and two radii,
patient as the unit:

| Checkpoint | Mean r2 | 95% CI | Epithelial 35/150 | Immune 35/150 | Stromal 35/150 |
|---|---|---|---|---|---|
| CellViT-SAM-H-x40 (9 of our 12 slides) | **0.424** | 0.297 to 0.551 | 0.63 / 0.69 | 0.23 / 0.44 | 0.20 / 0.36 |
| CellViT-256-x40 (3 of our 12 slides) | **0.289** | 0.161 to 0.417 | 0.50 / 0.56 | 0.10 / 0.24 | 0.11 / 0.22 |

- Under the project's equal weight per study (6/8 and 2/8) the reliability is **0.39**; 0.373 and
  0.407 under the prespecified 5/8-3/8 and 7/8-1/8 sensitivities.
- **SAM-H-x40 is the better model** by a paired 0.135 per patient (95% CI 0.077 to 0.194, 10 of 10).
  The three slides that use the weaker checkpoint are exactly the release-1.1 slides carrying 58% of
  the Stage 1 gain.
- Epithelial content is recovered moderately; **immune and stromal content poorly**, which are the
  classes a composition baseline most needs to get right.
- The composition error stays correlated out to a median **300 um**, beyond the 150 um neighbourhood,
  so it is the spatially structured kind of error, not independent noise.

All of this sits **below the lowest reliability `streams/methods/correlated_noise.py` ever simulated
(0.50)**, where region-level error already produced false gains of +0.030 on the much smaller
EXP-002 effect.

## P2b. The checkpoint alone changes the composition this much

Same tiles, same pixels, only the checkpoint differs:

| Slide | Scan | r2 at 35 um | r2 at 150 um |
|---|---|---|---|
| TENX29 (coarsest, 0.73 um/px) | release 1.0 | 0.19 | 0.41 |
| **TENX152 (finest, 0.25 um/px)** | release 1.1 | **0.21** | **0.31** |

The earlier TENX29 figure was suspected to be a worst case from upsampling. It is not: on the finest
slide in the cohort the two checkpoints agree no better. This measure needs no protein reference, so
it is independent of the gating problem above. **Our composition features are strongly
model-dependent, and our cohort mixes two models across slides.**

## P1. The primary endpoint: does Phikon predict protein composition beyond CellViT composition?

Ten usable patients, 3,240 spots, leave-one-patient-out through the Stage 1 machinery. Target is the
protein-derived composition over assigned cells (3 classes x 2 radii = 6 columns); baseline is the
CellViT composition from both checkpoints (20 columns). Families ridge + kernel.

| Arm | Mean | 95% LCB | 95% UCB | Patients positive |
|---|---|---|---|---|
| **Phikon** | **+0.0349** | **+0.0107** | +0.0591 | 8/10 |
| ImageNet (active comparator) | +0.0133 | +0.0019 | +0.0246 | - |
| Phikon shuffled (negative control) | -0.0000 | -0.0000 | +0.0000 | - |
| Phikon - ImageNet (paired) | +0.0217 | +0.0017 | +0.0416 | - |

This **passes the locked P1 rule**: lower bound above zero, mean at least 0.02, control at zero, and
the paired advantage over ImageNet positive without requiring ImageNet to fail. ImageNet itself is
not null, so part of what Phikon adds is generic texture rather than pathology pretraining.

### What P1 actually licenses, and what it does not

P1 asked whether Phikon predicts a *protein* measurement of composition beyond our *CellViT*
measurement of composition. It does. That is evidence the CellViT baseline is an **incomplete
measurement of composition** - not evidence that Phikon carries information beyond composition.
Read with P2a, it points the other way from the Stage 1 headline: part of Stage 1's +0.054 is
plausibly composition information the baseline failed to capture.

### Sensitivities (all pre-specified except the jackknife)

| Variant | n | Phikon mean | LCB | Verdict |
|---|---|---|---|---|
| Primary, both checkpoints | 10 | +0.0349 | +0.0107 | passes |
| Drop CRC29 (ambiguous 0.378) | 9 | +0.0448 | +0.0086 | passes |
| Matched share >= 0.70 | 6 | +0.0160 | -0.0053 | **fails** |
| Baseline = 256-x40 only (reliability 0.289) | 10 | **+0.0614** | +0.0226 | passes |
| Baseline = SAM-H-x40 only (reliability 0.424) | 10 | **+0.0279** | +0.0096 | passes |
| Target over all cells, not assigned cells | 10 | +0.0274 | +0.0004 | passes, barely |

Two of these matter more than the headline.

**The gain tracks how bad the baseline is.** Holding everything else fixed and swapping only which
checkpoint supplies the baseline, the Phikon increment is +0.0614 against the baseline whose
composition reliability is 0.289 and +0.0279 against the one at 0.424. The direction is the whole
question. No slope is extrapolated from this: two points say nothing about what happens between
0.424 and a perfect measurement, and the step from our baseline to true composition is unmeasured.
What the pair establishes is that the increment is not invariant to baseline quality over the range
we can actually observe.

**One patient supplies 37% of the gain.** Leave-one-patient-out on the primary moves the mean from
+0.0349 to +0.0245 when CRC37 is dropped (every other patient moves it by at most 0.007). CRC37 is
also the patient whose neighbourhood agreement *inverts* with displacement and whose epithelial
share is 0.003 - the two diagnostics already flagged above. The endpoint survives dropping it, but
the largest single contribution comes from the least trustworthy patient.

The `matched >= 0.70` failure and the CRC37 dependence looked at this point like the same problem
seen twice: registration quality and effect size not independent. The forced-family comparison below
revises that for CRC37 specifically - its +0.1285 falls to +0.0240 once the strongest baseline is
used on that fold, so the anomaly was baseline fitting, not registration. The `matched >= 0.70`
failure stands.

## P2c. What one error model does and does not do to Stage 1's +0.054

All modes run the **actual Stage 1 pipeline** (`nonlinear_eval` through `orion_eval.increment`:
12 slides, 8 studies, 27,923 spots, 199 genes, ridge + kernel), with region noise injected into the
composition block at correlation length 300 um.

### The headline, stated at the width it earns

**The tested error model did not reproduce the paired gain.** In the null mode - synthetic RNA built
from clean composition alone, real embeddings, noise injected into the baseline - Phikon appears to
add +0.0069 and ImageNet +0.0077, so **Phikon minus ImageNet is -0.0008** (UCB +0.0011) against
Stage 1's observed +0.050. One error model, at one correlation length, calibrated one way, produced
no Phikon-specific advantage.

That is not the same as excluding measurement error. It is one model of it: spatially smooth
multiplicative perturbation of class counts at a single correlation length, isotropic, with no
class-confusion structure and no dependence on tissue type. Systematic errors of other shapes -
CellViT confusing one class for another in a tissue-dependent way, errors aligned with morphology
that Phikon can see - are untested and would not behave like this one.

### The null across three reliability levels

| Target (fractions) | Achieved, 52-col | Phikon | ImageNet | **Phikon - ImageNet** | UCB of paired |
|---|---|---|---|---|---|
| 0.60 / 0.60 | 0.681 | +0.0025 | +0.0038 | **-0.0012** | -0.0006 |
| 0.424 / 0.289 (measured) | 0.469 | +0.0069 | +0.0077 | **-0.0008** | +0.0011 |
| 0.30 / 0.20 (bound-limited) | 0.367 | +0.0115 | +0.0128 | **-0.0013** | +0.0010 |

Degrading the baseline raises both single-arm figures as expected, but the paired difference stays
at about -0.001 throughout. Under this error model the mechanism is close to arm-blind: it does not
distinguish Phikon from ImageNet at any reliability it can express. That is the one robust
statement the simulations support, and it is a statement about this model, not about measurement
error.

### Achieved reliability, per checkpoint, on both column sets

Measured on the injected error itself, by mirroring `orion_sim.inject` rather than redrawing:

| Run | Checkpoint | Target (fractions) | **Achieved, 10 fraction columns** | Achieved, 52-col block |
|---|---|---|---|---|
| Primary | SAM-H-x40 | 0.424 | **0.428** | 0.492 |
| Primary | 256-x40 | 0.289 | **0.329** | 0.401 |
| Primary | pooled | - | **0.403** | 0.469 |
| Stress | SAM-H-x40 | 0.30 | - | 0.368 |
| Stress | 256-x40 | 0.20 | - | 0.364 |
| Optimistic | SAM-H-x40 | 0.60 | - | 0.659 |
| Optimistic | 256-x40 | 0.60 | - | 0.749 |

On the columns the bisection actually optimises, the injection lands at **0.428 against a target of
0.424 for SAM-H-x40** - essentially exact - and **0.329 against 0.289 for 256-x40**, which is 0.04
too kind. So the apparent gap in the 52-column figures is almost entirely the column-set artefact
below, not a failure of the calibration; the residual 0.04 on 256-x40 is the field-redraw effect.

### The calibration gap

The achieved figures do not equal the targets, for four separate reasons, and they compound:

1. **Different column sets.** `correlated_noise.calibrate_kind` bisects the noise parameter against
   reliability on the **10 class-fraction columns only** (`slice(0, 10)`), pooled over slides. The
   `achieved_reliability` that `orion_sim.run` reports is measured on the **52-column z-scored
   combined block**, which also carries log-counts and density - quantities the perturbation
   preserves far better than class fractions. So the reported 0.469 is systematically kinder than
   the 0.424 / 0.289 that were asked for. Measured on the fraction columns instead, the injection
   lands at 0.403 pooled - this accounts for essentially the whole gap, and it means every
   `achieved_reliability` figure quoted from `orion_sim.run`, here and in the stress rows above,
   overstates how degraded the block the model actually sees is.
2. **A different noise field than the one solved for.** The bisection draws its smooth field from
   `default_rng([48317, 0, ell])`; `orion_sim.inject` draws from
   `default_rng([nl.SEED, 21, seed, kind_code])`. The parameter is therefore solved on one
   realization and applied to another, so even on the fraction columns the achieved value is a
   resampled quantity, not the solved one. This is what leaves 256-x40 at 0.329 instead of 0.289:
   the injected error on that group is milder than the parameter was solved for, so the weaker
   checkpoint is simulated as less bad than Orion measured it to be.
3. **The parameter range binds.** Asking for 0.20 on 256-x40 drove the parameter to the bisection's
   upper bound of 4.0 and still landed at 0.364. **The region model at ell = 300 um cannot be pushed
   below roughly 0.36**, so the stress run is not as harsh as its label, and reliabilities in the
   0.2 range are outside what this error model can express at all.
4. **A transplanted quantity, which is the deepest gap.** The targets 0.424 and 0.289 were measured
   on **Orion CRC**, as agreement between CellViT and *protein* gating. The simulation's reliability
   is agreement between *clean and noised CellViT* on **HEST bowel slides**. Those are different
   comparisons on different cohorts. The simulation reproduces a number; nothing establishes that it
   reproduces the error's structure, and point 1 above means it does not even reproduce the number
   on the block it scores.

### Mode A: what it actually is

Handing the clean composition back as the image arm gives +0.0095 (stress run, reliability 0.37:
+0.0149). **This cannot bound unmeasured composition.** Mode A's "clean" arm is the *measured*
CellViT composition, so it quantifies only how much of the *injected* perturbation is recoverable.
True biological composition is not in this experiment at any point. An earlier draft of this
document used +0.0095 as a ceiling on the compositional part of Stage 1's +0.054; that was wrong and
has been removed. Nothing here bounds what a better composition measurement would add.

### Mode B: what it actually is

Adding noise on top of the already-noisy baseline lifts Phikon from +0.054 to +0.0660 and ImageNet
from +0.004 to +0.0488, collapsing the paired difference to +0.0172. **This shows what added noise
did. It does not establish that Stage 1 is conservative.** Mode B moves the baseline *further* from
truth; the direction and size of the step between our baseline and truth is unmeasured, and there is
no warrant for extrapolating the slope backwards through it. An earlier draft claimed the real
paired result was therefore conservative; that claim is withdrawn.

What mode B does support, narrowly: under this error model, baseline degradation inflates the
generic arm far more than the paired contrast, so the two arms respond to it differently.

### The null at matched target difficulty, across seeds

The null's synthetic target is easier than real RNA: composition-driven RNA is predicted at
**0.498** by the composition baseline, against **0.265** on real RNA (mode A and B, on real RNA with
the noised baseline, sit at 0.221). Less residual variance is left for any image arm to claim, so a
single run at noise = 1.0 understates the mechanism by an unknown amount, and one seed says nothing
about run-to-run spread.

The null was therefore rerun with the synthetic-RNA noise bisected until the composition baseline
scored what it scores on real RNA (matched at noise = 2.56, baseline 0.258 against the real 0.265),
then repeated over five seeds. Injection and synthetic RNA both reseed, so each seed is an
independent realization of the whole mechanism.

| Seed | Baseline | Phikon | ImageNet | **Phikon - ImageNet** | UCB of paired |
|---|---|---|---|---|---|
| 1 | 0.258 | +0.0031 | +0.0042 | **-0.0010** | -0.0002 |
| 2 | 0.253 | +0.0028 | +0.0046 | **-0.0018** | -0.0002 |
| 3 | 0.254 | +0.0022 | +0.0035 | **-0.0013** | -0.0004 |
| 4 | 0.252 | +0.0032 | +0.0048 | **-0.0015** | -0.0005 |
| 5 | 0.251 | +0.0030 | +0.0042 | **-0.0012** | -0.0002 |
| **mean** | 0.254 | **+0.0029** | +0.0042 | **-0.0014** | max over seeds **-0.0002** |

The paired difference is negative in **5 of 5 seeds**, and its upper confidence bound is below zero
in all five. Run-to-run spread is small: Phikon's apparent gain ranges +0.0022 to +0.0032, the paired
difference -0.0018 to -0.0010. At the difficulty real RNA presents, this error model does not
produce a Phikon-specific advantage in any replicate.

**A correction to the scaling argument in the previous draft.** That draft argued the easier target
suppressed the false gain, and scaled +0.0069 up by residual room to about +0.010. That was wrong in
direction. Matching the difficulty *reduced* the false gain, from +0.0069 to +0.0029, and the probe
is monotone in the same direction (baseline 0.288 gave +0.0035, 0.233 gave +0.0028, 0.195 gave
+0.0022): a harder target compresses what every arm can claim, including the spurious part. The
residual-room scaling had no empirical basis and has been replaced by the measurement.

## P1 with the third family, and a problem with family selection

The protocol specifies three baseline families with the family chosen per fold by inner
leave-one-patient-out. Adding trees barely moves the headline, and trees were genuinely competitive:
**chosen in 7 of 10 folds**.

| Arm | ridge + kernel | **ridge + kernel + trees** |
|---|---|---|
| Phikon | +0.0349 (LCB +0.0107) | **+0.0351 (LCB +0.0081)** |
| ImageNet | +0.0133 (LCB +0.0019) | +0.0099 (LCB -0.0084) |
| Phikon - ImageNet | +0.0217 (LCB +0.0017) | **+0.0252 (LCB +0.0060)** |
| Phikon shuffled | -0.0000 | -0.0000 |

This is unlike Stage 1, where adding trees cut the Phikon-minus-ImageNet difference to +0.016. Here
it slightly strengthens it, and ImageNet's own lower bound crosses zero.

### Inner selection picked the weakest baseline on the most influential patient

On **CRC37** - the patient supplying 37% of the primary gain - inner selection chose kernel over
trees by an inner-score margin of **0.0045**, and the held-out baseline under kernel was **0.205
against trees' 0.296**. The procedure spent a near-tie in the inner fold to pick, on the outer fold,
the baseline that leaves the most room for the image arm, on the one patient that matters most.

Forcing a single family on every fold instead:

| Forced family | Mean baseline | Phikon | 95% LCB | Phikon - ImageNet | 95% CI | CRC37's gain | Mean dropping CRC37 |
|---|---|---|---|---|---|---|---|
| ridge | 0.6293 | +0.0359 | +0.0034 | +0.0212 | +0.0021 to +0.0403 | +0.1594 | +0.0222 |
| kernel | 0.6296 | +0.0349 | +0.0107 | +0.0217 | +0.0017 to +0.0416 | +0.1285 | +0.0245 |
| **trees** | **0.6470** | **+0.0230** | **+0.0047** | **+0.0165** | **+0.0094 to +0.0235** | **+0.0240** | +0.0229 |

Three things come out of this, and they are the most useful result in the P1 family.

1. **The CRC37 anomaly was a baseline artefact.** Under the trees baseline its gain collapses from
   +0.1285 to +0.0240 and it stops being an outlier at all: forced trees gives +0.0230 overall and
   +0.0229 with CRC37 removed. The patient whose registration diagnostics invert was not carrying a
   real effect; a weak baseline on that patient was.
2. **The single-arm Phikon gain is not robust to baseline choice.** It ranges +0.0230 to +0.0359
   across forced families - a 56% spread - and trees, which fits the best baseline of the three
   (0.6470), gives the smallest number. The pre-registered "mean at least 0.02" is still met under
   every family, but only just under the best one.
3. **The paired Phikon-minus-ImageNet difference is the stable quantity.** It sits at +0.0212,
   +0.0217 and +0.0165 across the three families, and forced trees gives it the **tightest interval
   of the three** (+0.0094 to +0.0235) with a lower bound well clear of zero. This is the same
   asymmetry the simulations found from the other direction: the composition error model was
   arm-blind, so the paired contrast is what it could not touch.

The forced-family comparison is post hoc. It was prompted by the CRC37 influence diagnostic, not
pre-registered, and no decision in this document rests on it alone.

## Stage 2a verdict

Stage 2a asked whether Stage 1's +0.054 survives scrutiny of the composition baseline it was
measured against. The answer splits, and the split is the result.

**What does not survive: the strong "beyond composition" reading.** Stage 1's headline was a
single-arm gain over a composition baseline. Stage 2a shows that baseline is a poor and
model-dependent measurement of composition (agreement with protein 0.424 and 0.289 by checkpoint;
immune and stromal 0.10 to 0.44; the checkpoint alone moves spot fractions to r2 0.21 to 0.41), and
that the single-arm gain is not robust to how the baseline is
fitted (+0.0230 to +0.0359 across forced families, smallest under the best-fitting one). Nothing in
Stage 2a bounds how much of +0.054 is composition the baseline mismeasured - mode A cannot do that,
and no measurement of true biological composition exists in this study. **That question is open.**

**What does survive: the paired Phikon-minus-ImageNet contrast.** It holds at +0.0212, +0.0217 and
+0.0165 across all three forced baseline families, with its tightest interval under the strongest
baseline (+0.0094 to +0.0235). The one error model tested - the mechanism most likely to fake it -
inflated both single-arm figures while leaving the contrast at about -0.001, in 5 of 5 seeds at
matched target difficulty and at every reliability the model can express. Shuffled Phikon is zero
everywhere. On present evidence the contrast is the defensible estimand and the single-arm gain is
not.

| Hypothesis | Stage 1 | **Stage 2a** | Why |
|---|---|---|---|
| **H1 predictive** | TARGETED | **TARGETED, restated** | Supported as *pathology-pretraining-specific information over a composition baseline*, not as *information beyond composition*. The paired contrast is robust; the single-arm claim is not. |
| **H2 attribution** | INCONCLUSIVE | **INCONCLUSIVE, unchanged** | No attributable fraction is computable. Mode A restores measured, not true, composition. Registration failed its pre-registered check, so the protein reference cannot be trusted at cell level. |
| **H3 adaptation** | STOP | **STOP, unchanged** | Untouched. Nothing in Stage 2a bears on it. |

### What Stage 2a established, ranked by how much weight it will bear

1. The composition baseline is model-dependent, and our cohort mixes two CellViT checkpoints across
   slides, 6/8 and 2/8 by study weight (P2b, needs no protein reference).
2. The baseline's agreement with protein gating is **0.424 and 0.289** by checkpoint, worst in
   immune and stromal, with error correlated out to 300 um (P2a). These are the measured values;
   0.428 and 0.329 elsewhere in this document are the *simulation's achieved injection*, a different
   quantity that happens to sit nearby by construction.
3. Under one error model, that error is arm-blind: it does not distinguish Phikon from ImageNet at
   any reliability the model expresses (P2c, 5 seeds).
4. Phikon predicts protein composition beyond CellViT composition by +0.0349 (P1), but the subset
   with acceptable registration fails and the effect tracks baseline quality.
5. The CRC37 anomaly was a baseline-fitting artefact, not a real effect (forced-family comparison,
   post hoc).

### Standing limits, carried forward unresolved

- **Registration was never validated.** The locked criterion was met by 1 of 12 patients and was
  unsatisfiable as written. Every protein-referenced number in this document inherits that.
- **Stromal confounding is unresolved**, as amendment v5 stated it would be.
- **One error model has been tested.** Class-confusion structure and morphology-aligned error are
  untested, and the reliability targets were transplanted from an Orion CellViT-versus-protein
  comparison onto a HEST clean-versus-noised-CellViT one.
- **Two patients were excluded** for losing the epithelial panel, and the protein gating itself is
  not credible as biology (epithelial share 0.003 to 0.666 across patients).
- **Everything is development data.** Replication cohorts stay closed.
- **The forced-family comparison and the CRC37 jackknife are post hoc**, prompted by diagnostics
  rather than pre-registered.

### What the next experiment needs

In the order Stage 2a says it matters:

1. **Pre-register the paired contrast as primary**, not the single-arm gain. Stage 2a shows the
   single-arm gain moves with baseline capacity and the contrast does not.
2. **A registration metric defined against a density-matched null.** The locked rule failed because
   chance matching at 6 um is itself 0.25 to 0.84 and scales with cell density.
3. **Fix the checkpoint confound** before any further composition work: one checkpoint across all
   slides, or the comparison repeated under both.
4. **An error model with class-confusion and morphology-aligned structure**, since the arm-blindness
   result is specific to the smooth model tested.
5. **Untouched replication**, still closed, now with a primary endpoint worth replicating.
