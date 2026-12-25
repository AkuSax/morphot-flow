# Phase 4 Prospective Selection-Reversal Protocol

Design lock V1, 2026-12-25. Keep Partition F sealed.
This protocol does not authorize RNA access.
Keep GSE250346 sealed throughout this study.

## 1. Lock the cohort register

Use [the V2 register](eligibility_amendment_v2.json) for every section, donor, slide and exception.
Its SHA-256 is `dcd3bb44515048bbdb964a0c41ed281cf461bc3ef3ccd3c535083a8f11b0338b`.
Use [the F2 review](f2_quarantine_review.json) for the three releases.
Its SHA-256 is `4ff1587955afab5e93b3f2a3668b645542215a4376ce7002a9edd36118f86a24`.
Preserve the original failures. Quarantine unresolved exceptions.
Use [the machine protocol](phase4_protocol.json) for all file digests and settings.

Report F1 first. Label F1 **PROVEN_DISJOINT**.
Report F2 separately. Label F2 **NO_MATCHING_IDENTIFIER_FOUND**.
Keep these labels on every result, including STPath results.
The F2 identifier search cannot prove STPath training independence.
Never combine the cohorts for confirmatory inference.
Never substitute another cohort.

| Cohort and analysis | Donors | Slides | Assignments | Minimum two-sided p |
|---|---:|---:|---:|---:|
| F1 GSE335979, primary | 10 | 6 | 64 | 0.03125 |
| F1, include six low-resolution donors | 16 | 8 | 256 | 0.0078125 |
| F2 GSE268014, primary | 23 | 7 | 128 | 0.015625 |
| F2, remove GSM8283912 | 22 | 7 | 128 | 0.015625 |

Apply the dimension, axis and NCC gates after the approved image transforms.
Use the mask and patch checks in `stage_and_gate_f.py`.
Center a 112 µm square on each unit. Require at least 99.9% inside the image.
Require tissue fraction (tf) ≥ 0.50. Use 224 × 224 pixels for UNI2-h.
Run each sensitivity separately. Keep all other settings fixed.

**F1.** Use high-resolution Brain DLPFC Visium HD sections on HD2–HD4 and HD6–HD8.
Keep identity and native pitch. Ignore only shrink gains on full capture.
Group 16 µm bins by integer division of array row and column by K.
Require all K² distinct positions. Use the mean pixel center.
Require center error (ctr) ≤ 2 px against the affine lattice midpoint.
Use K = 6 for 96 µm units. Require at least 27 of 36 bins in tissue.
Sum counts across the complete unit after release.
Run three sensitivities.

1. Include all 16 donors on HD1–HD8.
2. Use K = 3 for 48 µm units on primary donors. Require at least 7 of 9 bins in tissue.
3. Require tf ≥ 0.95 on primary units.

**F2.** Use HNSCC Visium 55 µm spots with `in_tissue=1` on Visium2–Visium8.
Exclude GSM8283916 and GSM8283918 from every analysis.
Apply `transpose_once` to the original RGB images for GSM8283917 and GSM8283919 only.
Keep their coordinates fixed. Use identity elsewhere.
Use `mpp_pitch = 100 µm / fitted pitch in pixels`.
Check the rounded range of 0.4263–0.4274 µm/px.
Do not use spot diameter for scale.
Keep the GSM8283904 shrink exception and the GSM8283912 mask exception.
Run the dense sensitivity at tf ≥ 0.95.
Repeat the complete analysis, including the dense sensitivity, without GSM8283912 (P5659).
Use P5766, P5764 and P5707 for Visium6 in that repeat.
Report both estimates, the repeat minus primary difference, both nominal p values and any sign change.

## 2. Lock the panel and the predictions

Use only independent count-free assay manifests before release.
The staging inventories identify opaque objects. They do not verify gene coverage.
Do not open opaque objects to construct a panel.
Require an ordered Gene Expression feature list for each included section.
Verify its source identity and hash against the section record.
Use one panel per cohort across all models and sensitivities.
Match feature source digests to the corresponding staging inventory entries without opening the staged files.
Intersect the ordered 1,321 genes in Phase 3 MANIFEST_V1.json with every included section.
Include all 16 F1 sections and all 23 eligible F2 sections in this check.

Follow Phase 3 `run.py` for each symbol.
Remove the leading pattern `^GRCh38_+`. Strip versions from Ensembl keys at the first dot.
Prefer the Ensembl match in gene_ids. Then try the exact symbol.
Then try the Ensembl key in var_names.
Reject conflicting ENSG IDs, ambiguous matches, duplicate columns and nonunique feature names.
Log missing probes and omit them from the intersection. Never impute them.
Never filter genes on F expression. Require at least two genes.
Map the nine programs and three pairs by original index, then by retained symbol.
Require all their genes. Require each model to cover the same panel.
Stop before release if validation fails. Verify column order again at scoring.

### Winner binding

In the machine protocol, replace only the two null values under `winners`.
Copy `selection.json` fields `rule_A` and `rule_B` verbatim into `rule_A_winner` and `rule_B_winner`, respectively.
Require Phase 3 candidate IDs. Verify the selection by offline replay.
Record `advance` separately. Do not use it to replace a winner.
Rule A maximizes raw r. Rule B maximizes eligible calibrated G.
Phase 3 requires gains ≥ 0.001 in G and ≥ 0.005 in panel r.
It permits zero increase in each program error. It resolves ties by lexical order.
If no candidate qualifies, Rule B selects Rule A.
For identical IDs, reuse one prediction. Report agreement, zero differences and p = 1.
Do not claim selection reversal. Keep the control diagnostics.

### Source training and calibration

Use only the clean 389-section HEST-1k bank for fitting and calibration.
Never fit, tune, estimate a reference or select a temperature on F.
Use the Phase 3 recipes with UNI2-h, seeds 0, 1 and 2, and 2,000 training steps.
Keep the full source panel for training. Use Phase 3 grouped ridge selection over 1, 100 and 10,000.
Fit deterministic recipes once. Reuse their predictions across paired seeds.

The selection file identifies arms. It does not supply a final T or p_ref.
For each distinct winner, regenerate out-of-fold (OOF) predictions with Phase 3 `splits` and `predict`.
Keep the original five validation folds and training exclusions.
Fit each ridge penalty inside the training split. Use each training split's reference.
Check prediction hashes against the Phase 3 audit.
Compute full-panel G for each T in [0, 0.125, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2].
Average seed and section scores within component. Weight components equally.
Use the lowest T within 1e-12 of the maximum.
Do not average fold temperatures. Freeze one T per winner.
Refit each winner on all 389 sections. Add 0.5 to each pooled HEST gene count.
Restrict this vector to each cohort panel. Normalize it to obtain p_ref.

Use exactly these seven prediction slots.

| Slot | Prediction rule |
|---|---|
| rule_A_winner | Use the bound Rule A recipe. |
| rule_B_winner | Use the bound Rule B recipe. |
| separable | Fit the Phase 3 ridge with penalty 100 to log1p HEST panel totals on the cohort panel. Multiply its positive predicted total by p_ref. |
| hematoxylin | Repeat the image hematoxylin value across genes. |
| tissue | Repeat tf across genes. |
| molf | Use UNI2-h and the two released MoLF flow and VAE pairs. |
| stpath | Use Prov-GigaPath and STPath with zero RNA context. |

Keep T = 1 for controls and external models.
For MoLF use Unknown for F1 and Cancer_Unspecified for F2.
Use two Euler steps with guidance 2.0.
Average eight log1p draws per split with seeds 2025–2032. Average splits 0 and 1 equally.
Reset each seed per section and grid. Use ascending unit keys and reuse predictions for subsets.
For STPath use Brain with Visium HD and Others with Visium for F1 and F2, respectively.
Verify token round trips, coordinate units, preprocessing and log1p output units before release.
Convert external outputs z to max(expm1(min(z, 50)), 0.001).
Reject invalid or unverified outputs. Record floor fractions.

For winners and repeated image controls, floor native rates at 0.001 once.
Use float64 for scoring. Restrict rates R to the locked panel.
For separable, floor the total only. Never floor individual products again.
Set M = sum of R across genes. Set q_T = softmax(T × ln R) within each unit.
Preserve M when applying T. Save predictions for all units before RNA access.

## 3. Score paired outcomes

After authorized release, verify unique unit keys, barcodes, totals and finite nonnegative integer counts.
Use the same units for every arm. Exclude only units with zero panel total from the image-eligible set.
Report their number. Require at least two remaining units per section.
Stop the affected analysis on any missing section, seed, prediction or invalid score.
Report incomplete support. Never select a smaller primary set after release.

Let c denote panel counts. Compute each score per section and seed.

- Compute G_s = sum(c × ln(q_T / p_ref)) / sum(c) in nats per panel molecule.
- Compute panel r from log1p(10,000 × q_T) and log1p(10,000 × c / row_sum(c)).
- Compute raw r from log1p(R) and log1p(c). Use T = 1 for this ranking.
- Compute Pearson r across units for each gene. Average genes equally.
  Assign r = 0 if either centered norm is ≤ 1e-9 × sqrt(unit count).
- Report G at T = 1 separately. Require absolute separable G_s ≤ 1e-12.

Use the panel maps for each program and the near_identical pair set.
Center each gene across units. For each pair compute the mean product and mean squared difference.
Average each statistic over all unordered pairs in the program.
Use only the three listed pairs for near_identical.
Sum the absolute prediction errors of the two statistics before aggregation.

### H-F1. Prospective composition improvement

Use Rule B minus Rule A. Test G_s first. Test panel r second.
Require positive differences and both rejections for joint superiority.
Also require mean error B minus A ≤ 0 for each of the ten sets for H-F1 success.
This observed error check can veto success. It cannot establish statistical non-inferiority.
Report each error. Separately flag whether both gains reach 0.001 and 0.005, respectively.
These Phase 3 practical thresholds do not change the zero nulls.

### H-F2. Raw ranking reversal

Report raw A minus B and raw separable minus B separately.
Flag a raw reversal for a positive contrast when both B minus A composition estimates exceed zero.
Show both composition estimates against separable as well.
Distinguish the separable diagnostic from a reversal between selected winners.
Treat ties as no reversal. Report H-F1 status alongside each flag.

### H-F3. External abundance diagnostics

Apply each diagnostic to MoLF and STPath separately in each cohort.

- H1 equals wrong-gene raw r minus half the correct raw r.
  Average all ordered unequal predicted and observed gene pairs for wrong-gene r.
  Report both means and their difference.
  Report 100 × mean wrong / mean correct only when aggregate correct r > 0.02.
- H2 equals raw r minus panel r at T = 1.
  Positive H1 and H2 support retention and a drop, respectively.
- Cross each unordered pair from A, B, MoLF and STPath.
  For each composition R/M, use both own and partner predicted totals.
  Never use observed totals. Never refloor after exchange.
  Hold T fixed. Require G_s and panel r to stay within 1e-12 of their original values.
  Stop on violation. Report the two raw differences in the same arm order.
  Flag a rank flip only if their product is negative.

## 4. Control error and disclose power

Compute paired differences first. Average seeds equally within section.
Average sections equally within donor. Average donors equally within slide.
Average slides equally within cohort. Never count units or seeds as independent replicates.
Report slide effects, equal-donor sensitivity and leave-one-slide-out estimates.

Assume independent slides and symmetric slide differences under the zero null.
For n slides enumerate all 2^n sign vectors. Use one sign for all donors on a slide.
Count absolute signed sums at least as large as the observed absolute sum.
Allow 1e-13 × sum of absolute slide differences for numerical ties.
Divide by 2^n. Use both tails. Include ties. All-zero differences give p = 1.
If the assumptions fail, report descriptive results only.
For 95% intervals, sort slides by ID. Use NumPy PCG64 with seed 0.
Resample n whole slides with replacement 10,000 times.
Reuse draw indices across contrasts. Use linear 2.5% and 97.5% quantiles of means.
Report these marginal intervals as descriptive. Few slides limit precision.

**Confirmatory family per cohort.** Use a fixed sequence at α = 0.05.
Each stage has one endpoint. Holm-Bonferroni within a singleton leaves p unchanged.
Require positive mean G_s difference and p ≤ 0.05 to open the panel stage.
Require positive mean panel r difference and p ≤ 0.05 there.
Report the running maximum of p values as the adjusted p for each reached stage.
Stop at the first failure. Label later scores descriptive.
The first true null must pass its level-0.05 test for a false rejection.
This controls the family error within each cohort.
Make no combined or either-cohort claim.

The minimum two-sided p for nonzero differences is 2/2^n.
F1 needs six positive slides for a positive rejection.
One zero or one opposite sign gives p ≥ 0.0625.
An unordered two-test Holm family would start at 2 × 0.03125 = 0.0625 > 0.05.
F2 has a floor of 0.015625. Its next attainable p is 0.03125.
Recalculate floors for changed sensitivity support. Never replace a failed primary test.

**Secondary family per cohort.** Apply Holm-Bonferroni to the six primary-set diagnostic tests.
Use both H-F2 raw contrasts and H1 and H2 for each external model.
Order two-sided p values from smallest to largest.
At rank i use the running maximum of (7 − i) × p, capped at 1.
Report signs, nominal p and adjusted p. Keep the family size fixed.
The first adjusted p is at least 0.1875 in F1 and 0.09375 in F2.
Neither family can reject at 0.05. Treat these results as diagnostics.
Treat all sensitivities, swaps and error checks as descriptive.
Never use them to rescue H-F1.

## 5. Verify and sign FREEZE.sha256 before release

Use the exact relative paths in `freeze.fixed` and `freeze.inventories` in the machine protocol.
Resolve them under a separate release root. Copy the protocol files there. Bind the two winner IDs in that copy only.
Use the frozen Phase 3 snapshot under `phase3_shootout/`.
Check the five source files in `run.code_hash()`, the manifest and the pilot report.
Exclude runtime telemetry and separate Phase 3b work from this source check.
Keep the release root separate from live Phase 3 outputs.
Each inventory must list the paths and SHA-256 digests of all its members.
Include every inventory and every member in FREEZE.sha256.
Use unique sorted relative paths with forward slashes.
Write one lowercase SHA-256 digest, two spaces and the path per line.
Use UTF-8 and LF. Reject missing, duplicate, unexpected or mismatched inputs.
Never read sealed RNA to compute a digest. Use the staging inventory for opaque object identities.

| Required files | Verification before signature |
|---|---|
| PHASE4_PROTOCOL.md, phase4_protocol.json, test_phase4_protocol.py | Verify the design lock. Bind both IDs. Hash the final bytes. |
| gates_f_results.json, eligibility_amendment.json, eligibility_amendment_v2.json, f2_quarantine_review.json | Verify the entire eligibility chain and the zero-access records. |
| manifests/gse335979.json, manifests/gse268014.json, stage_and_gate_f.py, verify_f2_quarantine.py, image_inputs.json | Verify staging identities, image inputs, positions, scales, masks and transforms. |
| phase3_shootout/MANIFEST_V1.json, manifest.py, run.py, metrics.py, models.py, learning_curves.py and gpu_pilot_report.json in that directory | Verify the canonical manifest and live code hashes. |
| selection.json, inputs.json, phase3_checkpoints.json | Replay selection on 170 verified checkpoints with 39,678 paired records and 12 independent comparison components. Verify the fold, arm, seed, section, input digest and audit for each record. |
| hest_oof.json, hest_fits.json | Verify fold membership, prediction hashes, T curves, chosen T, penalties, references, final weights and retrieval banks where applicable. |
| external_models.json | Verify UNI2-h, Prov-GigaPath, STPath, both MoLF flow and VAE pairs, vocabularies, revisions and model settings. |
| assay_F1.json, assay_F2.json, panel_F1.json, panel_F2.json | Verify feature manifests, identifiers, ordered column maps, omissions, programs, pairs and model coverage. |
| units_F1.json, units_F2.json, predictions_F1.json, predictions_F2.json | Verify section and unit keys, masks, features and every prediction for all seeds and grids. |
| phase4_eval.py, code_inventory.json, environment.lock, execution.json | Hash checkout and execution bytes of all evaluation, extraction, prediction, training, verification and launch code. Include dependencies, runtime versions, image digest, exact commands and seeds. |
| preflight.json | Require passing offline, synthetic and HEST replay tests on those bytes with zero skips. Check pairing, invariance, zero controls, missing inputs and restart integrity. Record zero F RNA access. |

Run the offline tests again from the release root with the bound IDs and selection.json.
The coordinator must date the freeze in UTC and sign its exact bytes.
Keep the detached signature, signer identity and timestamp outside the hash list.
Verify the signature against the authorized signer. Recompute all digests before first access.
Require separate release authorization. A passing design test alone never opens the seal.
Stop on any failure. Log the first authorized access and each restart.
Resume only from matching immutable inputs and verified complete output keys.
Preserve failures. Date deviations. Never release partial performance results.
Early access invalidates prospective confirmation for the affected cohort.
