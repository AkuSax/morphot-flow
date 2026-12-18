# Methods P0 fixture summary (SYNTHETIC ONLY)

Nothing here is evidence about pathology encoders. Data are simulated (7 studies x 2 slides x 400 spots, d=128).

**Implementation.** Leave-one-study-out evaluator (`streams/methods/evaluator.py`) with sufficient-statistic ridge, 25 inner-LOSO candidates per method, panel re-selected inside each inner fold. Methods: C, E, CAT, TB (two-block), RES (cross-fitted residual). Predictions are written before scoring; an access log proves no test RNA is read during fitting.

**Calibration, TB minus C, equal study weight, 5 seeds:**
- (a) E is a noisy function of C: +0.00003 (near zero, as expected).
- (b) C noisy, E sees true composition: +0.018, +0.065, +0.135 at sigma_C 0.3, 0.6, 1.0. Spurious "beyond composition" gain grows with measurement error.
- (c) real E signal: +0.205, 7/7 studies positive in every seed.

**Controls (scenario c):** composition-matched shuffle +0.032 (not null); full shuffle -0.0001; torus shift +0.011 (not null, cause not isolated); Gaussian E -0.00002; smoothed-C comparator leaves +0.196.

**Paired (c, seed 1):** mean 0.204; LOSO range 0.197 to 0.210; descriptive bootstrap 95% [0.187, 0.222] (seed 48317; unreliable with 7 groups); exact sign-flip two-sided p = 0.0156, which is the minimum attainable with 7 groups.

**Leakage checks (all pass):** test RNA replacement leaves panel, penalties, weights and predictions identical; barcode mismatch, duplicate barcode and donor overlap are refused; panel and row hashes are identical across methods.

**Not done:** d=1536 and 25,000-row timing or memory test; real features; frozen baseline comparator (accepted as the C block, with `comparator_id`).

Files: `results/methods/` (calibration, controls, fixture_results.json, scores.csv). Predictions: `local/methods/runs/`.
