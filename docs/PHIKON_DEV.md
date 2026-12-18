# Phikon development protocol · EXP-002-PHIKON · v1, frozen 2026-12-16

Status: frozen. `config/lock-phikon-dev-v1.json` records its SHA256. No pathology embedding existed when this was written. The bowel slides and their composition-only scores had already been inspected, so every result is exploratory development evidence and cannot confirm anything.

## Three hypotheses, decided separately

| | Claim | Estimand | Can this experiment decide it? |
|---|---|---|---|
| H1 predictive | Frozen embeddings E improve prediction beyond estimated composition C_hat | score(C_hat + E) minus score(C_hat) | Yes, as development evidence |
| H2 attribution | The gain reflects biology beyond true composition C* | score(C* + E) minus score(C*) | No. C* is not measured here |
| H3 adaptation | Alignment (OT or similar) reduces a real cross-study transfer deficit | gain over simple per-slide standardisation, given a deficit | Only whether a deficit exists |

H1 can be true while H2 is false: E may simply measure composition better than C_hat does. No H1 result may be described as cell state, activation or biology beyond composition.

## Fixed inputs

- Twelve cached bowel slides, eight study groups, `results/data/cohort.csv`. Spots with a patch, joined by exact barcode. All methods use identical rows.
- E: `owkin/phikon` at the pinned revision, CLS token, 768 dimensions, pinned preprocessing, no fine-tuning, no PCA. Per-slide standardised from image features only (transductive, as in P0).
- RNA: counts over the 17,000 shared genes to 10,000 per spot, log1p, centred per slide. Panel of 100 genes by mean within-slide variance on training slides, reselected in every inner fold.
- Evaluator: `streams/methods/phikon_eval.py`, leave-one-study-out, nested tuning on training studies only, seed 48317.

## Comparisons

- Primary: `NEST` minus C, where C is `combined` (fractions, counts, density, neighbourhood-smoothed). C is tuned alone on 25 penalties. NEST keeps that composition penalty and tunes only the image penalty on {-2.0, -1.5, ..., 4.0, infinity} in log10 units per training row. Infinity drops the image block and reproduces C exactly, so any difference is due to the image block. `combined` was chosen before any embedding existed but after seeing composition-only scores.
- Required sensitivities: C = ten fractions, and C = all 28 nuclear descriptors. The second also removes nuclear size and shape, which are morphology rather than composition.
- Secondary: E alone, single-penalty concatenation, and the earlier coarse-grid two-block model, kept for continuity.
- Display only, never for selection: the outer-fold gain at every fixed image penalty.
- Key secondary: paired per-study difference between Phikon's gain and the gain of each reference image block, the 42 handcrafted patch features and an untrained network with Phikon's architecture. Phikon must beat both for pathology pretraining to matter.

Known before the lock: with NEST the handcrafted features already gain +0.0072 over `combined` (7 of 8 studies, sign-flip p 0.023). A nonzero Phikon gain alone is therefore weak evidence. It must exceed this reference.

NEST replaced the coarse-grid model after independent review (results/review/findings.md F2, F3), before any embedding existed.

## Alignment

Image embeddings carry barcodes from their own source. Composition and RNA share one slide-level barcode file, so the lock also records SHA256 values for those inputs. The coordinator rebuilt both from the original HEST files by barcode before the lock, and all 12 slides matched. The run refuses missing, reordered or row-rolled input, and checks stored content hashes. Review finding F9 showed the earlier run did not enforce this. Its rows were verified as aligned afterwards.

## Controls

Composition-matched shuffle, full shuffle, toroidal shift, Gaussian block of width 768. Five seeds where random. On synthetic data the first and third kept part of a real gain, so a null result from them is supportive, not proof. Scoring sensitivities: without MISC52 (composition does not track marker genes), without TENX152 (drove most of the handcrafted gain), and without TENX29 and TENX49 (images upsampled from about 0.7 um per pixel).

## H1 readout: two separate questions

**Detection: is there any gain?** Exact two-sided sign-flip test over eight studies at 0.05 on the primary contrast. One test; everything else is descriptive, including the reference differences, which are reported with their own intervals and sign-flip p values. Detection shows only that image features add to estimated composition. It does not show that pathology pretraining matters or that the gain is biological. The smallest attainable p is 0.0078. Simulated power with between-study SD 0.021 is 20% at a true gain of 0.01, 61% at 0.02, 92% at 0.03 and 99% at 0.04. The SD is uncertain.

**Size: is it large enough to act on?** Report the equal-study mean, 95% t interval, group bootstrap, per-study deltas, sign count and leave-one-study-out range. The label below guides spending. It is not a test.

- PROMISING: mean at least 0.03, at least 6 of 8 studies positive, positive after dropping any one study, positive against all three C definitions, at least 0.01 at three or more adjacent fixed image penalties, every control mean within 0.01 of zero, and a positive mean paired difference against both reference image blocks.
- WEAK: mean at least 0.01 but not PROMISING.
- NOT SUPPORTED: mean below 0.01.

A true gain of exactly 0.03 earns PROMISING at most about half the time (50% on the first three conditions alone), 0.04 about 91%, and 0.02 about 9%. So WEAK does not mean the true gain is below 0.03. Only an upper 95% limit below 0.03 supports that.

None of these permits a GO. PROMISING justifies planning replication. WEAK justifies one stronger encoder on the same slides. NOT SUPPORTED with an upper limit below 0.03 argues against further spending on H1 in bowel.

## H2 bound

Report the composition reliability at which measurement error alone would produce the observed gain, using a curve computed with NEST and C = `combined`. The earlier curve used fractions and the old tuning, so it is not used. Known before the lock: that curve is about -0.0005, +0.0015 and +0.0065 at reliability 0.92, 0.74 and 0.50. The noise is independent per column, and `combined` holds overlapping columns that average it out, so this probably understates the artefact. The earlier fractions-only curve (+0.003, +0.015, +0.034) is a less redundant case. Before any H2 wording is written, compute a third curve in which noise is added to the nuclear measurements and carried through to every derived column. It cannot change the H1 label. This is a sensitivity analysis, not evidence for H2. H2 stays UNRESOLVED without independent composition measurements on the same tissue.

## H3 gate

Compare within-study and cross-study training on the four study pairs with the same held-out slide, panel and method. Proceed to alignment only if the deficit exceeds 0.03 in at least three of four pairs. MEND33 and MEND36 share a donor and are also reported separately.

## Replication design note

Four kidney studies cannot reach two-sided p below 0.125 in an exact sign-flip test. Brain has six, or five once the study sharing a publication with bowel development is excluded, and five cannot go below 0.0625. Per-organ confirmation at 0.05 is therefore impossible in either organ with that test. A replication lock must either pool organs in one prespecified analysis or add independent studies.

## Departures

Per-slide gene variances are computed once for all slides to bound memory. Every panel still uses training slides only.


Any change after the lock needs a new version, a stated reason and the label post hoc. Kidney, brain and the 60 uncached bowel slides stay unopened.
