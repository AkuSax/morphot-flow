# Stage 2a v4 · readiness report · 2026-12-17

No downloads, no VM, no inference. Protocol: docs/STAGE2A_PROTOCOL.md v4. Replication stays closed.

## The bug the review found

`classify()` never read SMA or CD31, and its four conditions partitioned every cell, so **Stromal could never be assigned**. Any agreement number from v3's code would have compared a CellViT Connective fraction against a protein Stromal fraction that was always zero. Fixed: stromal markers are now read, Stromal means "neither panel positive, but SMA or CD31 positive", and a positive-stromal fixture plus an end-to-end test through spot fractions now guard it. The stale test that asserted `Stromal == 0` has been replaced.

## What else changed

| Point | v3 | v4 |
|---|---|---|
| ImageNet | lumped with shuffled Phikon as a "control" both required to stay near zero | an **active comparator**; its own gain reported and contrasted as a paired per-patient Phikon minus ImageNet difference with bounds. It is never required to fail |
| Negative control | mixed in | shuffled Phikon alone; if it strays from zero the run is called broken, not interpreted |
| P2 | one "implied false gain" | **three separate modes**: idealized recovery (image block = clean composition), incremental sensitivity (real Phikon, real RNA), composition-only null (real Phikon, RNA generated from composition alone) |
| Error injection | one level | **per checkpoint**, then all 8 studies refitted together so the equal study weight applies by itself |
| Attribution | implied | stated plainly: no simulated gain is a fraction of the observed +0.054, and no such ratio will be reported |
| Registration | one pass | **per checkpoint**, both must pass for a patient to enter, both reported |
| Mixtures | assumed to work | refusal on non-convergence, an empty bright component, or **no valley in the fitted density**; refused markers call everything negative and are listed |
| Tree caches | one folder | keyed by run tag, and a folder holding another run's trees is refused |
| Checkpoint assignment | treated as settled | **10 of 12** slides are assigned by release date, not tested; results are reported per checkpoint and the weighting carries 5/8-3/8 and 7/8-1/8 sensitivities |

## Tests

37 tests pass: 10 on the image reader and the region driver, 20 on the measures and the endpoint, 7 on the simulation machinery.

- A marker with no valley (unimodal, wide unimodal, a lognormal tail) is refused; a genuine two-component marker is accepted, including one where only 2% of cells are bright.
- Every protein group is reachable, the shares sum to 1, SMA does not override an epithelial call, and the Stromal column is populated through to spot fractions.
- The P1 endpoint recovers +0.144 (lower bound 0.138, 10 of 10 patients) when the image block holds what composition lacks; the shuffled, null and comparator arms all sit within 0.01 of zero when there is nothing to find; the paired comparator difference is computed on shared patients.
- Checkpoint-specific injection leaves the untouched group at reliability 1.000 and lowers only the targeted group; zero noise reproduces the clean block exactly; more noise lowers reliability.
- In a composition-only world, an unrelated image block gains nothing through the real pipeline.
- Two run tags get separate tree caches, and a cache claimed by another run is refused.

## Final corrections before locking (2026-12-17)

- The decision table no longer reports a "share" of the +0.054 in the middle case; it reports the bound, and attributes no share in any case.
- Tree caches are keyed by a hash of the **whole** simulation specification. The previous key read one slide's noise kind, so two runs differing only in noise level would have shared cached trees. A regression test now varies nine parts of the specification and requires a different key for each.
- An unavailable protein class can no longer become an all-zero target: `classify` reports `panels_lost` and `classes_absent`, `check_targets` refuses constant columns, affected patients are excluded and replaced, and a class lost in more than three patients is dropped from the target set for everyone.
- The inferred checkpoint assignment covers **10** of 12 slides, not 9.

## Still true from earlier work

The refit without TENX152 reproduces at +0.0224 (7 of 7 studies). `correlated_noise.py` runs the EXP-002 linear pipeline with clean composition as the image block, so its published figures do not bear on Stage 1's +0.054 until rerun as mode A or B.

## Cost when approved

About 140 MB of image tiles, 11.5 GB of tables streamed and filtered, about 2.9 hours on `unico` (roughly $7 to $8). The three simulation modes add laptop time only.
