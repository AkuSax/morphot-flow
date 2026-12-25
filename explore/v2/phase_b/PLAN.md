# SlideCal Phase B revision 1 | 24 December 2026

This plan supersedes the pooled P1 and P2 proposal in protocol v2.
It permits historical development only. The 3 January review checks readiness.
No result from the eight historical Xenium studies can confirm a new claim.

## Historical question

Does placement improve spatial correlation at equal area after we account for cell yield?
A2 reports a gain of 0.0238 at 250 µm in five sections from one skin study.
Matching counts reduced the gain to 0.0067. This comparison motivates a control.
A3 used 300 cells in four regions. Its main table does not measure a physical area.
Keep H24 and all seven failed tests out of 14 visible.

## Design

Start with two sections from different historical studies. Verify complete tile coverage.
Measure time and memory before expansion to all 39 sections. Reproduce both sections
with independent code to absolute tolerance 0.000001. Keep incomplete sections in the audit.
Lock masks, split, 200 µm gap, candidates and prediction locations from H&E alone.
Record the image time relative to the assay. Keep assay-defined cells as a retrospective
reference. Predict at fixed image locations before assay matching. Score tile aggregates separately.

For each direction select four disjoint 300 µm squares (0.36 mm² total).
Use V-optimal placement with identity Γ and scale 0.1/tr(C).
Compare against the mean score of 20 fixed random placements. Refit every draw.
Use LoRA with leave-one-window-out CV ridge first. Repeat with frozen features.
Use all eligible cells. Repeat at matched counts. Include an H&E nuclear density selector.
Report area, cells and transcripts. Run released S2-omics at equal area on at least
three sections. Record version, constraints, search budget, runtime and failures.
Keep the pilot implementation separate. A small difference cannot establish equivalence.

Use the same cells, folds and features for local-only ridge. Include public-only,
whole-side and fixed ridge references. Compare cap 800 and separate penalties inside
and outside the top ten expression components as secondary analyses.
Keep all panel genes until scoring. Split acquired counts separately from scoring counts.
Compute each mask within its training fold. Replace evaluation RNA before preprocessing
to test invariance of masks, locations, training halves, fits and predictions.
Reject invalid folds and nonfinite losses. Retain the public prediction on fit failure.
Log the failure separately from a valid zero correction. Never redraw after seeing RNA.

## Decision

Use the original noise-corrected correlation for the historical cell check.
Show raw whole-panel correlation beside it. Average draws within directions.
Average directions within sections. Resolve shared slides, blocks and donors before
study averaging. Flag unknown links for adjudication before aggregation.
Weight studies equally. Report paired differences, intervals and leave-one-study-out means.
Require mean gain ≥0.0085 and at least 7 positive studies out of 8.
Require both feature sets to match or exceed mean fixed ridge.
Reject a loss greater than 0.005 against public in any study.
These thresholds apply only to the original metric. A pass permits planning only.
Repeat E4a and E2 with the mirrored control. Report coverage and a weak result.
Limit interpretation to spatial association. Do not infer cost savings.

## Independent test remains closed

Exclude GSE319940 and S-BIAD2339 from fresh counts. Keep GSE250346 sealed.
Defer S-BIAD1600. Keep the primary Xenium limit at 0.55 µm.
Resolve alternate accessions, model exposure and donor, slide and block overlap.
Audit Visium metadata separately. Reserve development studies before counting fresh studies.
Validate normalization, panel, spot model, window size and fold yield before inclusion.
Choose one platform, one contrast and one two-sided test at 0.05 before scoring.
Set a useful effect first. Check power under zero, smaller effects, missing studies and asymmetry.
Document symmetry before sign flips. Lock exclusions, failures, corrections and unknown donor rules.
Freeze code, weights, masks, candidates, seeds and analysis rules only after independent verification.
Preserve fresh cohorts if feasibility or power fails. Report failed confirmations.
Review claims on 11 January. Narrow placement claims if density ties.
Describe local supervision if local-only ridge ties. Retain ridge if cap 800 ties.
