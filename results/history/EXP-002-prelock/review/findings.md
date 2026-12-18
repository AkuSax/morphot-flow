# Review findings: methods stage 2 (development Bowel, exploratory)

Scope: adversarial review of the development-only evidence on this machine. No replication data, no pathology encoder weights, no lock. Missing items are environment limits, not defects to repair here. All numbers below were recomputed with own code in `streams/review/recompute.py` unless marked "stream value only".

## Reproduction checks (survive)

| Check | Result | Evidence |
|---|---|---|
| Paired deltas from scores_fractions.csv | E -0.05101, CAT +0.00148, TB +0.00445, RES -0.00167; C equal-study 0.25476 | results/review/deltas_recomputed.json |
| TB bootstrap (seed 48317, 10,000 group resamples) | [-0.0051, 0.0131] by my code, identical to the stream | results/review/deltas_recomputed.json |
| TENX70 fold from raw counts, local/data and cached features | C 0.4373465, E 0.3160595, TB 0.4142208; max abs diff to saved predictions <= 1e-8; saved-file hashes match | results/review/fold_TENX70_recomputed.json |
| Panels (100 genes) from training slides on full 17,000 assay | 8 of 8 outer panels match manifest SHA256 | recompute.load_bowel |
| Test-RNA access log | 70 manifests: training_rna_read subset of train_ids, no test slide read | manifests in local/methods/real/runs |
| Row and panel hashes | rows_sha256 identical across methods for every slide in scores_fractions.csv; one panel_sha256 per slide | scores_fractions.csv |
| Saved control/measurement/planted runs rescored | 0 hash mismatches; TB-C: none +0.0044, comp-shuffle +0.0001, full-shuffle -0.0001, Gaussian -0.0002, torus +0.0001, sigma 1.0 +0.036, planted 0.5 +0.140, planted 8 +0.053 | results/review/rescore_runs.json |
| Unit tests | methods 19/19 OK; repository 22/22 OK; review 7/7 OK | commands below |

Conclusions that survive: the composition-only comparator (about 0.25) and the stream's numerical pipeline. The implementation reproduces exactly.

## Findings

### F1 (fatal for a GO decision). The central question is untested
No pathology embedding was evaluated. The only image block is 42 handcrafted patch statistics (`streams/methods/bowel_data.py`). The gate in results/vision/summary.md is still closed. Every E-result in this review therefore concerns handcrafted features, not frozen foundation embeddings. Repair: run the H0-mini or Phikon extractor after approval, then repeat the primary, penalty sweep and controls below with the same grids.

### F2 (major). The two-block gain is penalty-fragile and sign-unstable
Evidence: results/review/penalty_sweep_tb.json (C penalty fixed per fold at its own choice; E penalty shared):
- raw E: u=-1.0 -0.024 (3/8 positive); u=0.0 -0.007; u=0.5 +0.0004; u=1.0 +0.0078; u=2.0 +0.0055 (7/8); u=2.5 +0.0011; u=3.0 -0.0008; u=4.0 -0.0017.
- E_perp (E with its linear fit on C removed, features only): u=0.5 -0.0007; u=2.0 +0.0036 (7/8); u=3.0 -0.0011.
- CAT across shared penalties (results/review/penalty_profile_cat.json): u=-2.5 -0.034; u=-1.0 -0.007; u=-0.5 +0.0005; u=0 +0.0028 (4/8); u=+1.0 -0.014; u=+2.0 -0.030.
Interpretation: a positive gain occurs only in a narrow band of E shrinkage. Heavy shrinkage makes E behave like a marginal projection onto Y. The inner-tuned TB choice lands in that band. Repair: pre-register a single penalty grid wide enough to show the peak and the fall-off, and report the whole curve rather than the tuned point.

### F3 (major). TB tuning sits on the grid edge, and TB is coarser than C
- E penalty for TB is at the upper edge (u=2.0) in 7 of 8 fractions folds (results/methods/real/primary_fractions/manifest.json, field choices).
- The C comparator's penalty is at the edge in 4 of 8 folds, but the plateau is saturated: extending to u=4 changes PCC by 0.0002 or less (results/review/comparator_boundary_c.json). The C edge is therefore not a bias source.
- TB uses 25 candidates on a 5x5 pair grid, so its C penalty moves in steps of 1.5 log units, while C moves in steps of 0.25. The budget is equal in count, not in resolution. The decomposition below shows this costs TB about 0.002.

### F4 (major). The TB gain depends on one group
Decomposition (results/review/decomposition_fractions.json), averaged over groups:
- TB minus C_chosen = +0.00445 = penalty-grid part (-0.00177) + E part (+0.00622).
- E part is positive in 7 of 8 groups but +0.0284 in TENX152. Without TENX152 the E part is +0.0031, and TB minus C is about +0.001 (stream LOSO minimum: results/methods/real/primary_summary.csv).
- Groups with two slides are weighted as one group, so specimen dependence matters too (F7).
Repair: report group-drop sensitivity for each stated primary contrast before any threshold is applied.

### F5 (major). The pilot's -0.024 is a penalty effect, not a bug and not TENX70
Evidence: results/review/pilot_penalty_cat.json. With the pilot's absolute ridge penalty 100 (about u = -2.3 on the methods scale, since n_train is about 19,000 to 24,000 rows), CAT minus C is -0.0265 over 8 groups, -0.0248 over the seven pilot groups (pilot stream value -0.0243), and -0.0253 when TENX70 is removed from training. The methods' tuned CAT gives +0.0015 because the tuner selects penalties near u = 0 (F2 profile). So tuning, not TENX70 or a bug, explains the gap. Note that the pilot's penalty was not tuned at all, so the pilot is not a competing estimate.
Strongest alternative: the pilot result reflects over-shrinkage of a weak signal rather than a true negative. The profile cannot distinguish these.

### F6 (major). Measurement error produces a gain of the observed size
- The simulation (`streams/methods/bowel_stage2.py`, `measurement_error`) adds iid Gaussian noise with scale sigma to the z-scored composition C, and gives E the clean composition. This is an upper-type null: it assumes the second block is error-free composition.
- Rescored: sigma 1.0 gives TB-C +0.036 (8/8), matching the stream's 0.0363.
- Interpolating the stream's curve (0.3 gives +0.0031; 0.6 gives +0.0147; 1.0 gives +0.0343), the observed +0.0044 corresponds to sigma about 0.33 (reliability about 0.90). A +0.03 gain corresponds to sigma about 0.9.
- Whether this explains the observed gain therefore depends on the true CellViT error level, which is unknown. No ground truth or replicate-section estimate is on this machine. Realistic sigma for rare nuclear classes is likely higher than for the dominant classes, but this is not established here.
- The noise is iid over spots and classes. Real CellViT errors are spatially and class-correlated, so the simulation is not calibrated to that structure.
Repair: estimate CellViT class reliability from an independent segmenter or annotations on the same slides, then run the simulation with correlated errors at that level. Until then, a measurement-error explanation cannot be excluded for any gain below about 0.03.

### F7 (major). Specimen and donor independence are overstated by group counts
From results/data/source_map.csv:
- ILEUM (MEND33, MEND36) is one specimen, V19T26-028, two sections, one patient.
- DEGRADED (MEND91, MEND92) is one specimen, V11M22-349, two sections.
- COLONMAP has two specimens in the local set (8578 and 8270).
- ZEN has two patients (Patient 5 and Patient 3).
- Donor identity is unknown for 7 of 12 local slides, so donor-balanced analysis is impossible.
So the 8 groups contain about 10 specimens, and two groups are single specimens. Within-group dependence was handled by holding out whole groups, but the equal-group average still gives each single-specimen group the same weight as a group of five.
Repair: state effective specimen count in the protocol and report a specimen-weighted sensitivity.

### F8 (major). Cross-organ replication is not independent
study_strata.csv lists BR_DEGRADED_MIRZAZADEH2023 (brain replication, 6 eligible slides) as sharing its publication with BOW_DEGRADED (bowel development). Data stream flag F2 says "not independent across organs", but no protocol action follows. The protocol requires independent replication. Repair: exclude BR_DEGRADED from the brain replication, or show no shared specimen or donor, before lock.

### F9 (major, process). The alignment guard is opt-in and not used by stage 2
- `streams/methods/evaluator.py validate()` compares C and E barcodes only when the caller passes C_barcodes or E_barcodes. `bowel_stage2.slides_for()` passes neither.
- Adversarial test (results/review/adversarial_fold.json): shuffling test-slide C rows gives PCC 0.0003 (from 0.4373). Rolling test-slide C by one row gives 0.0020. Shuffling train and test together gives -0.0013. E-only with a rolled test E gives -0.0025 (from 0.316). So misalignment is catastrophic and easy to detect.
- But the real pipeline accepts a row-rolled composition block (results/review/adversarial_validator.json: 12 of 12 accepted).
So the signal is detectable, but no check in the code detects it.
Repair: pass C_barcodes and E_barcodes in `slides_for()`, and add a unit test in which a rolled array must be rejected.

### F10 (major). Composition alignment holds for 11 of 12 slides, and one slide is discordant
Marker-concordance check (results/review/alignment_marker_check.json): Spearman between epithelial/neoplastic, immune and stromal fractions and EPCAM, KRT8, PTPRC, COL1A2 and DCN. Real alignment gives 0.10 to 0.53 for 11 slides, and shuffled or rolled give about 0. MISC52 is -0.083 (shuffled +0.016), so its composition does not track its markers. MISC52 is in the COLONMAP group, whose C-only mean is 0.028. Repair: exclude or flag MISC52 composition in a sensitivity run.

### F11 (major). Controls are stated more strongly than their calibration allows
`streams/methods/controls.py` says the composition-matched shuffle "rules out spot-level E-RNA alignment within composition strata". The synthetic calibration (results/methods/synthetic/summary.md) shows that this shuffle leaves +0.032 of a +0.204 gain when real signal is present. So a near-zero result on real data does not establish alignment. The torus shift has the same problem (+0.011 on synthetic). Repair: calibrate each control on a scenario with known signal and a known null before the notes are used.

### F12 (minor, process). Test RNA is read before prediction in two places
- `bowel_stage2.prepare()` computes per-slide variances over all 12 slides to build the 199-gene union universe, before any prediction. The panels it implies match the training-only recomputation (8 of 8), so predictions are unaffected, but the protocol's rule is breached.
- `evaluator.validate()` checks finiteness of test Y before fitting. The AccessLog does not record this.
Repair: build the universe from training slides per fold, or document both as departures.

### F13 (minor). Summary wording
- results/baseline/summary.md: "paired gains over fractions are within ±0.004". The all28 gain is +0.0041 with LOSO minimum -0.00005. Acceptable but should say +0.004.
- results/baseline/summary.md and methods: all28 comparator is 0.2588 (baseline) versus 0.2599 (methods). Per-slide differences reach 0.005 (ZEN38 0.2963 versus 0.3015). Not reconciled.
- results/methods/synthetic/summary.md: "barcode mismatch ... refused" holds only when barcode arrays are passed (F9).
- results/data/summary.md: the 72-slide, 9-group development set is reduced to 12 slides and 8 groups locally. BOW_10X_POSTXENIUM_2023 (4 slides) is not on disk. This is stated in STATE.md but not in the data summary.

### F14 (power, major for D). The 0.03 kidney rule depends on the proxy
Evidence: results/review/power_sd_check.json.
- Pilot image-block proxy (SD 0.037 over 7 groups; chi-square 95% CI for SD 0.024 to 0.082): MDE80 at 4 groups is 0.078 (range 0.050 to 0.171). The baseline conclusion "0.03 is not resolvable in kidney" holds for this proxy.
- TB-minus-C proxy (SD 0.014 over 8 groups; CI 0.009 to 0.029): MDE80 at 4 groups is 0.029 (range 0.019 to 0.060). For this contrast, the kidney rule is borderline, not untestable.
- The pilot proxy is not the protocol's contrast (it compares a patch-added model with a fractions model under a fixed penalty, F5). The protocol's rule is a point threshold, so what matters is the standard error of the mean (SD divided by 2 at 4 groups): 0.019 pilot, 0.007 TB-C.
- Exact arithmetic: with 4 groups the sign-flip minimum one-sided p is 0.0625, so significance at 0.05 is impossible regardless of effect. With 6 groups the minimum is 0.0156 (brain), so brain can reach significance and kidney cannot.
Repair: lock the proxy (contrast and SD estimator) before replication, and report the SD confidence interval with the MDE.

### F15 (novelty, not established). Literature positioning
Opened and checked for a composition-only or nuclear-morphology comparator for expression:
- DeepSpot2Cell, bioRxiv 10.1101/2025.09.23.678121 (v3, full text): baselines are a two-layer MLP on PFM features, iStar and scstGCN. No composition-only baseline and no analysis of composition versus features. Cell counts appear only in the dataset description.
- Nature Communications 16:1544 (2025), doi 10.1038/s41467-025-56618-y (PMC11814321): eleven non-foundation-model methods. No PFM baseline and no composition baseline in the text read (first 100,000 of about 130,000 characters).
- arXiv 2507.07013 (abstract): predicts cell-type abundance, not expression. Not a counterexample for expression.
- arXiv 2611.13649 (abstract only): compares with a standard zero-shot PFM baseline. No composition baseline visible in the abstract.
- STORM, arXiv 2604.03630 (abstract only): claims to outperform foundation-model baselines on expression. Composition is not mentioned in the abstract. Full text not read.
- H&Enium, bioRxiv 10.1101/2025.07.22.665986: NOT OPENED (HTTP 429 on all attempts). A search snippet describes a morphology baseline built from segmentation geometry, with embedding gains above 10% for expression. If accurate, this is a near counterexample. Treat it as unverified until the full text is read.
Conclusion: "no paper tests frozen PFM embeddings against composition for expression" is not supported. The gap is plausible but not established, and H&Enium must be opened first.

## What would change the verdict

- GO requires: a pathology embedding that adds at least 0.01 to the locked composition comparator on development, stable across the penalty grid and group drops (F2, F4), measurement-error calibrated (F6), and an independent replication set without shared specimens (F7, F8). None of these is met.
- STOP would require a precise failure to reach 0.01 on development with a pathology embedding, under the wide locked grid. Not reached, since no embedding was tested.
- TARGETED is justified if a pathology embedding clears the grid-wide test at 0.01 or more. Current evidence does not support it.

## Recommendation

**INCONCLUSIVE.** The composition baseline is reproduced and stable. The handcrafted-image gain is not distinguishable from zero, is penalty-dependent, rests on one group, and cannot be separated from composition measurement error at the observed magnitude without CellViT error data. The central pathology question has no evidence.

## Commands run

- `streams/review/recompute.py` sections deltas, power, fold, decomp, sweep, adversarial, align, rescore, boundary.
- `python -m unittest streams.review.tests.test_review` (7 tests OK).
- `python -m unittest streams.methods.tests.test_methods` (19 tests OK).
- `python -m unittest discover -s tests -p 'test_*.py'` (22 tests OK).
- Scratch scripts in local/review/ (not committed; identical results where repeated).

Environment: Python from the cpgpt conda environment (Python 3.12). Peak memory under 1 GB, one slide at a time for counts.
