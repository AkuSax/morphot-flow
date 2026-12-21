# s07 pathology reviewer report

Date: 2026-12-21. Scope: PROPOSED_CONTRACT_AMENDMENT.md, DESIGN_STRESS.md, CONTRACT_S07.md, GEOMETRIC_SENSITIVITY_PROTOCOL.md, REPOSITORY_RECONCILIATION.md, design_check.json, comparable/W1_spot_predictors.md, alternatives IA and IB, and the s06 report, decision, adversarial review and audit records. I read s06 diagnostics and cohort counts. I read no expression, outcome, model score or reviewer key. I wrote no other file.

## Verdict

Not adequate for peer review. Adequate as an internal design memo. The amendment is honest about its status. It defers all claims. Its stress test, its precedent and its audit basis do not yet support the claims a MICCAI reviewer would need. The main risks are donor-pool confounding and post hoc choice of budgets and estimands.

## Findings

Severity: **Critical** = invalidates a planned claim. **Major** = must fix before any analysis is locked. **Minor** = fix in wording or reporting.

### 1. TMA5 confounds slide, pipeline and diagnosis in the 19-donor pool (Critical)

Counterexample from `cohorts.json`:
- TMA5 IPF: extra0 1/752, extra1 8/778, extra2 2/705, extra3 10/945. Burden is near zero.
- TMA5 controls: extra4 15/164 (failed p95 at 6.25 µm), extra5 0/484.
- The 19-donor set adds 4 IPF and 2 controls from one pipeline.

The reported 19-donor extremes (±0.50 for TMA5, median absolute difference 0.125) come from this composition. `design_check.json` shows group means of 0.243 (control) and 0.202 (IPF) in the 19-donor pool, against 0.308 and 0.314 in the 13-donor pool. The statement that "the signed mean is zero by symmetry" hides this. It holds for the pairs, not for the groups.

Remedy:
- Report the 13-donor pool and the 19-donor pool separately, and with and without TMA5.
- Exclude extra4 from any pool until its origin is verified. This is stated in s06.
- Give a slide-by-diagnosis-by-pipeline table for every arm.

### 2. Donor burden uses the failure diagnostic that drives the decision (Major)

The burden is the fraction of s06 P2 windows above 5 µm. That is the same signal behind the failure flags. Counterexample: B04 has 1/1096 windows above 5 µm and passes. B18 has 24/661 and passes. B08 has 43/221 and fails. The burden therefore ranks donors by the same quantity used to judge them. DESIGN_STRESS says the metric "measures a warning, not target registration error". That caveat is correct. It does not stop the metric from shaping the donor pool.

Remedy: Do not use burden to choose or weight donors. Use it only as a descriptive covariate. Preregister donor selection on design rules that do not use s06 diagnostics.

### 3. The 4-versus-8 arms are not matched on what matters (Major)

The design matches the arms on one number, donor-mean burden. It does not match:
- tile count (B14 has 2162 tiles; extra4 has 164);
- slide and pipeline composition;
- control count. The 8-donor arm always holds all controls, and the 4-donor arms do not.

Any gap between 4 and 8 donors therefore mixes donor count, tile count and slide. With four donors per arm, the donor-cluster bootstrap is also unstable.

Remedy:
- Add a tile-matched arm: 4 donors with the 8-donor tile budget, or 8 donors subsampled to 4-donor tile count.
- Add a power statement for a four-versus-four donor contrast.
- Report effective donor counts with and without TMA5.

### 4. Selective reporting through exclusion (Major)

Excluding flagged samples removes all seven B1 controls (`AUTOMATED_VERIFICATION.md:233`). The B1 pass set is 7 IPF, 1 control and 1 other ILD. Restricting to it describes mostly IPF. PROPOSED item 4 starts with "the six apparent failures". Any eligibility rule that depends on flags is a selection rule.

Remedy: Preregister all eligible samples. Treat registration quality as a covariate or as a sensitivity axis. Do not exclude on flags without a prespecified sensitivity analysis.

### 5. Step 2 of the amendment is already violated (Major)

PROPOSED item 2 says to lock the rules before viewing new evidence. DESIGN_STRESS (10:25) and `design_check.json` (10:22) already report results on the s06 diagnostics. The amendment (10:25) was written after both.

Remedy: Record that these analyses are exploratory and post hoc to s06. State which items were locked before the stress test. Do not describe the stress test as confirmatory.

### 6. Post hoc flexibility in perturbation families and budgets (Major)

- The geometry protocol has 7 families, 14 magnitudes, 4 s06 field variants and gross controls. Breakpoints are reported per family.
- PROPOSED item 5 sets a 10% loss budget as "illustration only". Budgets read off the breakpoints would be post hoc.
- The `s06shape` family is built from the vote estimator that s06 did not validate (G1 in the adversarial review). A sign-flip control is included. Its sensitivity result would look realistic without being calibrated.

Remedy:
- Freeze one primary family before any geometry result is read. Use the uniform translation/rotation family for the primary analysis. Use `s06shape` as a secondary family with a caveat.
- Freeze the loss budget from the intended claim, with a written rationale, before the geometry run.
- Report all families, as already planned.

### 7. Atlas arm may gain from perturbation for non-biological reasons (Major)

IA and IB both argue this. An atlas basis is a rank-16 smooth. If the atlas arm loses less under shift, the arm gap widens at misalignment without any biology.

PROPOSED item 7 perturbs mapping consistently across methods. That is correct. It names no estimand for the difference in sensitivity.

Remedy:
- Make the arm-by-perturbation interaction the primary sensitivity estimand.
- Add a negative control: an atlas arm with shuffled donor-to-atlas assignment. It should show no benefit at zero shift.
- State the direction and size you expect before extraction, and report whatever the data show.

### 8. The human audit cannot yet support a bound (Major)

`audit/…/aggregate.json` (copied into `design_check.json`) reports:
- verdict INCONCLUSIVE; reviewer reliability failed;
- repeat disagreement 2 of 4;
- unresolved rate 21.7%;
- of 60 random items: 33 pass, 6 fail, 8 unusable, 13 unresolved.

The decision record still calls the first stage "GO" and quotes a bound of 16/360 under perfect detection. Under these counts, no bound can be formed from the 33 passes. Two reliability rules also failed. Adequacy for review requires a second trained reader and resolved conflicts first.

Remedy: Report the counts as they stand. Do not quote a bound until reliability passes. Note that G2 predicts about 14 B1 failures. The zero-failure branch is therefore unlikely.

### 9. Precedent is absent (Major)

`W1_spot_predictors.md` read 10 studies. No study reported a registration threshold in µm or px. No study reported a misalignment or jitter sensitivity test. ST-Net and HisToGene full texts were not read (paywall and HTTP 429). The cSCC accession conflict (GSE144240 vs GSE144239) is unresolved. Registration fields are mostly NR, which means not reported, not absent.

Remedy: State in the amendment that no precedent sets the loss budget or the donor-count sensitivity. Do not cite the W1 set as a norm. Resolve the accession conflict before any cSCC data are described.

### 10. The donor-count power claim is missing (Major)

Four donors per arm cannot detect a moderate donor-level effect with a clustered bootstrap. The amendment asks for "target precision" but names no number. A reviewer will ask for the minimal detectable difference at four donors.

Remedy: Compute the minimal detectable donor-level difference for 4 versus 4, and for 4 versus 8, under the observed burden variance. Put it in the amendment before any outcome is opened.

### 11. Count and formula consistency (Minor)

- Haiku abstentions: 29 in `REPORT_V2.md:119`, 27 in the score file (V2 of the adversarial review).
- The affine-scale claim "under 0.25%" conflicts with B11 at 0.252% (G5).
- The holdout claim "5 of 6" must name extra4 (G7).
- The diagonal limit `sqrt(2) L (1 − sqrt(1 − b))` is correct. For L = 54.4 and b = 0.10 it gives 3.95 µm. State that it assumes a small shift, a square tile and pooled-coordinate loss.
- `design_check.py` writes the human audit verdict into the design stress JSON. Separate the two outputs.

### 12. Reporting checklist for peer review (Minor, but required)

Before submission, provide:
- a target registration error for the released pairs, in µm, with method and landmarks;
- inter-reader agreement, with a second trained reader;
- a pathologist review of the disputed tissue identities;
- a public data and code statement with hashes;
- an explicit list of exclusions with the reason and the stage at which each was made.

## Counterexamples for the amendment's central claim

- If the 19-donor pool is used, a TMA5-heavy 4-donor arm can show a 50-point TMA5 imbalance (Finding 1). Any four-versus-eight result from that pool reflects slide composition as much as donor count.
- If flagged controls are excluded, the control arm disappears (Finding 4). A diagnosis effect then cannot be separated from a registration effect.
- If the atlas arm is more robust to shift for reasons of smoothing, the 8-versus-4 gap can look like a data-volume benefit (Finding 7).

## Summary of required actions before any outcome is opened

1. Freeze the donor pool. Exclude extra4. Report the TMA5 and pipeline strata.
2. Replace burden-based donor selection with a preregistered rule.
3. Add a tile-matched and slide-matched 8-donor arm.
4. Freeze one primary perturbation family and one loss budget, with rationale.
5. Make the arm-by-perturbation interaction the primary sensitivity estimand. Add the shuffled-atlas negative control.
6. Obtain a second trained reader and resolve the human reliability failures. Quote no bound until then.
7. State that no precedent sets the budget. Compute the minimal detectable donor difference.
