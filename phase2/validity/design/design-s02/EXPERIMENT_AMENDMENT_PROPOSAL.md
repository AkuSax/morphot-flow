# Proposed Amendment to `phase2/EXPERIMENT.md` (Draft — Not Applied)

Status: **proposed**. Requires explicit user approval on December 23, 2026. Do **not** edit `phase2/EXPERIMENT.md` until approved.

## Why an amendment is required

`phase2/EXPERIMENT.md` currently specifies:
1. Reserve `2 IPF + 2 Control` final patients plus `2 IPF + 2 Control` development patients.
2. On the `GSE250346 B1` documented primary cohort (`7 IPF`, `6 Control`), this leaves a `3/2` training pool (`3` balanced 4-donor sets, `0` eight-donor sets, `0` matched `4⊂8` pairs), making both five distinct 4-donor draws and the 4-vs-8 comparison infeasible.
3. Tune on development patients and report a 10,000-resample paired patient bootstrap 95% CI on the final evaluation.

## Proposed replacement for `Feasibility` items 2–3 and `Decision` uncertainty language

2. **Six-stage Option A → Option B schedule (replacing 2+2 final + 2+2 dev):**
   - **Stage 1 (Seal pair):** After explicit user approval, seal **1 IPF + 1 Control** donor before any modeling, preprocessing, or outcome access. Never designate actual sealed donors during design audits.
   - **Stage 2 (Option A development):** Use only the remaining **11 donors (6 IPF, 5 Control)** via 6-fold cyclic outer donor-pair CV (or 30-pair all-pairs sensitivity). Fold training pool is `5/4` (`60` balanced 4-donor sets, `5` eight-donor sets, `180` matched `4⊂8` pairs per fold). Fix hyperparameters in advance or tune strictly inside each selected `k`-donor training set (no second inner dev pair).
   - **Stage 3 (Freeze):** Freeze preprocessing, encoder, model architecture, hyperparameters, weighting (`equal_group_donor_sample` for PCA/loss), panel rule (protocol v2 vs `B19` exclusion), draw seeds, and analysis rules with a canonical SHA-256 digest before unsealing.
   - **Stage 4 (Single sealed evaluation):** Evaluate the frozen pipeline on the sealed `1+1` pair **once**. Report each donor separately with **no CI** (`n=2` is descriptive only; minimum two-sided sign-test `p = 0.5`).
   - **Stage 5 (Option B sensitivity):** Permit **Option B** (7-fold cyclic or 42-pair outer CV on all 13 donors; pool `6/5`, `150` four-donor sets, `75` eight-donor sets, `2,700` matched pairs per fold) **only after** Stage 4 completes, labeled strictly `sensitivity_only`.
   - **Stage 6 (Confirmatory lock):** If the sealed `1+1` result is retained as confirmatory evidence, **prohibit** subsequent pipeline selection based on Option B. Pipeline redesign using Option B requires explicit user approval downgrading the sealed result to `exploratory_only`.

3. **Draws and 8-donor deduplication:**
   - Keep five distinct matched 4-donor draws per fold using seeds `0..4` where feasible.
   - Because Option A's `5/4` fold pool contains only `5` distinct 8-donor sets, raw seeds `0..4` yield `3/5` unique `set8` draws (`2` repeats) in every fold. For the 8-donor arm under Option A, **enumerate all 5 distinct 8-donor sets deterministically** (or explicitly deduplicate `set8`) rather than assuming seeds `0..4` are unique.
   - Keep the same folds, draws, and seeds across paired-only, atlas-assisted, and shuffled-control arms.

4. **Weighting and endpoint:**
   - Apply hierarchical `equal_group_donor_sample` weighting to PCA and training loss (invariant to duplicating all tiles of a sample); run `equal_tile` as a sensitivity check.
   - Preserve the original `PLAN.md` patient-level gene PCC endpoint for evaluation (exclude constant truth; assign `0.0` to constant predictions for variable truth; report zero-total tiles separately).
   - Bootstrap over donors (10,000 resamples, seed `0`) only when `n >= 2`, explicitly noting that overlapping CV folds reduce true independent `n` below the nominal donor count (`n=11` or `n=13`).

## Summary of conflicts resolved vs deferred

- **Resolved in proposal:** Option A vs Option B ordering, premature sealed access, Option B confirmatory leakage, `set8` seed collisions, and `n=2` CI expectations.
- **Still requiring user decision:** Choosing Option A → Option B vs Option B-only vs `reserve11`; designating actual sealed donors; adopting protocol v2 vs excluding `B19`; encoder choice; and verifying `GSE136831` atlas donor independence.
