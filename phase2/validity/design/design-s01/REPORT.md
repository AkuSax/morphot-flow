# Design Validity Audit (`design-s01`)

Status: **complete**. Pure design and manifest audit; no image-to-RNA model was trained and no Phase 1 outcomes were inspected. All identifiers below are coded (`B01`–`B24`) or pseudonymized (`D00`–`D18`). Real donor and sample identifiers remain in ignored `local/phase2/`.

## Question

Can the documented GSE250346 B1 cohort (24 TMA1–4 samples, 19 donors; 7 IPF and 6 control primary donors) support donor-disjoint, matched 4-vs-8 evaluation without evaluation-RNA leakage, and which split and weighting scheme should be recommended for the December 23 decision?

## Evidence inventory

- **Measured (local recount):** `phase2/runs/b1-s01/evidence.json` joined in memory with ignored `local/phase2/b1-s01/evidence_codes_private.json` and `local/phase2/b1-s01/pseudonym_donor_map.json` via `design_audit.py`. Outputs saved to ignored `local/phase2/design-s01/analysis.json`.
  - Primary cohort: 13 donors, 15 samples, **28,517** kept tiles (81 zero-total tiles).
  - IPF: 7 donors (`D03`, `D08`, `D09`, `D10`, `D11`, `D12`, `D17`), 8 samples, **21,928** kept tiles (60 zero-total tiles). `D17` has two samples (`B19`: 2,042 tiles, 342/343 genes; `B20`: 875 tiles, 343/343 genes).
  - Control: 6 donors (`D00`, `D01`, `D04`, `D05`, `D06`, `D07`), 7 samples, **6,589** kept tiles (21 zero-total tiles). `D07` has two samples (`B01`: 346 tiles, peak `(2, 2)` µm; `B02`: 1,169 tiles).
  - Excluded: Other ILD (6 donors, 9 samples, 28,190 kept tiles), inferred links, and TMA5.
  - Cross-group donors: none. Multi-TMA donors: none (every donor resides on one TMA).
- **Measured (combinatorial enumeration):** `compare_schemes(7, 6)` in `design_audit.py`, matching `python -m phase2.b1.splits 7 6`.
- **Proposed/assumption references:** `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, `phase2/b1/SPLITS.md`, `phase2/validity/CONTRACT.md`.
- **Unknown:** Donor independence between GSE136831 atlas and GSE250346 B1 (`unknown`). Actual final sealed donor IDs (intentionally unassigned until user selection).

## Assessment

### 1. Cohort structure and TMA confounding

Every primary donor resides on exactly one TMA: TMA1 has Control `D07` (`B01`, `B02`) and IPF `D08` (`B03`), `D12` (`B04`); TMA2 has Control `D04` (`B07`), `D05` (`B08`), `D06` (`B09`) and IPF `D09` (`B10`), `D10` (`B11`); TMA3 has Control `D00` (`B13`, 2,773 tiles) and IPF `D11` (`B14`, **8,005** tiles); TMA4 has Control `D01` (`B17`) and IPF `D03` (`B18`), `D17` (`B19`, `B20`). Because the two largest samples in both groups sit on TMA3, tile-count weighting strongly upweights TMA3 relative to other slides (inferred risk of slide confounding).

### 2. Split scheme comparison (`7 IPF / 6 Control`)

| Scheme | Sealed final | Outer folds | Fold pool (IPF/Ctrl) | 4-donor sets / fold | 8-donor sets / fold | 4⊂8 pairs / fold | Repeated test donors | Total fold-donor evals | Amends `EXPERIMENT.md`? |
|---|---|---|---|---|---|---|---|---|---|
| `reserve22` (original) | 2+2 | 1 | 3 / 2 | 3 | 0 | 0 | 0 | 8 (4 sealed + 4 dev) | No |
| `reserve11` | 1+1 | 1 | 5 / 4 | 60 | 5 | 180 | 0 | 4 (2 sealed + 2 dev) | Yes (2+2 → 1+1) |
| `reserve11_final_only_then_cv_inner_dev` | 1+1 | 6 cyclic | 4 / 3 | 18 | 0 | 0 | 1 | 12 (+2 sealed) | Yes (1+1 + CV + inner dev) |
| `nested_cv_inner_dev` | 0+0 | 7 cyclic | 5 / 4 | 60 | 5 | 180 | 1 | 14 | Yes (no sealed cohort) |
| **Option A (cyclic)** | **1+1** | **6 cyclic** | **5 / 4** | **60** | **5** | **180** | **1** | **12 (+2 sealed)** | Yes (1+1 + CV, no inner dev) |
| Option A (all-pairs) | 1+1 | 30 pairs | 5 / 4 | 60 | 5 | 180 | 11 | 60 (+2 sealed) | Yes (same + 30 pairs) |
| **Option B (cyclic)** | **0+0** | **7 cyclic** | **6 / 5** | **150** | **75** | **2,700** | **1** | **14** | Yes (no sealed, no inner dev) |
| Option B (all-pairs) | 0+0 | 42 pairs | 6 / 5 | 150 | 75 | 2,700 | 13 | 84 | Yes (same + 42 pairs) |

- **Cyclic vs all-pairs:** Under cyclic pairing, each donor is evaluated once except one smaller-group donor evaluated twice (weighted 1/2 each, so every donor sums to 1). Under all-pairs, Option A runs 30 folds (60 fold-donor evaluations; IPF tested 5× weighted 1/5, Control 6× weighted 1/6) and Option B runs 42 folds (84 fold-donor evaluations; IPF tested 6× weighted 1/6, Control 7× weighted 1/7). All-pairs reduces arbitrary pairing variance without increasing independent donor count (`n=11` CV or `n=13`).
- **Five draws vs exhaustive:** Five distinct matched draws per fold (seeds `0..4`, alternating shuffled IPF/control so each 4-donor draw nests inside its 8-donor draw) keep compute tractable while freezing identical folds, draws, and seeds across methods. Exhaustive enumeration (60/5/180 in Option A; 150/75/2,700 in Option B) eliminates draw-selection noise but multiplies fit cost 12×–30× (at 4 donors) and does not add independent donors.
- **Final-pair scoring rule (before unsealing):** Under Option A, lock the pipeline, hyperparameters, panel rule, weights, and draw seeds after development CV; then score the single sealed 1+1 pair once using the prespecified paired difference (atlas minus paired within-sample gene PCC), reporting each donor separately with no CI (`n=2` is descriptive only). Do not designate actual sealed donors until the user selects Option A.

### 3. Leakage and exposure tracking

- `ExposureTracker` records every paired donor whose RNA informs `fit`, `preprocess`, `select`, `early_stop`, or `tune`, raising `ValueError` if an evaluation or sealed donor is touched or if the `k`-donor budget (e.g., `k=4`) is exceeded.
- **Per-run vs development-wide exposure:** Inside any single 4-donor run, at most 4 paired donors inform fitting/tuning. Across outer CV, however, inspecting CV aggregates to pick a model family or protocol exposes development decisions to all 11 CV donors (Option A) or all 13 donors (Option B). Only Option A preserves 2 untouched sealed donors.
- `assemble_split` rejects train/eval, train/sealed, eval/sealed, and atlas/(eval|sealed) overlap and returns evaluation RNA strictly under `scoring_only["Y_eval"]`, never in `model_inputs`. Atlas independence (`GSE136831`) is explicitly flagged `unknown`.

### 4. Weighting shares and uncertainty

| Scheme | `B14` (`D11`, 8,005) sample / donor | `B19`+`B20` (`D17`) donor | `B01`+`B02` (`D07`) donor | `B13` (`D00`, 2,773) | `B09` (`D06`, 167) | Sample max/min | Donor max/min |
|---|---|---|---|---|---|---|---|
| `equal_tile` | **28.1% / 28.1%** | 10.2% | 5.3% | 9.7% | **0.6%** | **47.9×** | **47.9×** |
| `equal_group_donor` | 7.1% / 7.1% | 7.1% | 8.3% | 8.3% | 8.3% | 4.4× | 1.2× |
| **`equal_group_donor_sample`** | **7.1% / 7.1%** | **7.1%** (`3.6%`+`3.6%`) | **8.3%** (`4.2%`+`4.2%`) | **8.3%** | **8.3%** | **2.3×** | **1.2×** |
| `equal_sample_tile` | 6.7% / 6.7% | 13.3% | 13.3% | 6.7% | 6.7% | 1.0× | 2.0× |

- `equal_tile` lets one IPF sample (`B14`, TMA3) dominate 28.1% of the entire primary cohort and gives IPF 76.9% of total weight vs 23.1% for Control.
- `equal_group_donor_sample` gives equal weight per disease group, per donor within group, per sample within donor, and per tile within sample. It is **strictly invariant** to duplicating all tiles of any sample (verified in tests) and balances multi-sample donors (`D17`, `D07`).
- **Role-specific weights (proposed):**
  - **PCA / paired basis fit:** `equal_group_donor_sample` (so `B14` does not dominate principal directions).
  - **Training loss:** `equal_group_donor_sample` (primary); `equal_tile` as sensitivity.
  - **Evaluation endpoint:** Preserve the original `PLAN.md` patient-level endpoint (average defined gene PCCs within sample, average samples equally within donor, average draws equally within donor, weight tested donors equally; paired donor bootstrap of 10,000 resamples with seed `0`, omitted if `n < 2`).
- **Uncertainty limits:** Under overlapping CV folds, training sets share donors across folds and one control donor is tested twice under cyclic pairing (more under all-pairs). The paired donor bootstrap (`n=11` or `n=13`) treats donor-level paired differences as exchangeable draws conditional on fitted models; it does not capture variance from training-set overlap, draw choice, or unmeasured slide/batch shifts. Small `n` severely limits interval precision.

### 5. Reversal evidence and limitations

This recommendation would reverse if: (a) manual landmark review disqualifies `B01` or other primary donors (shrinking the pool below `5/4`), (b) `B19` is excluded rather than fixed via protocol v2 (reducing `D17` to single-sample `B20`, though still 7 IPF donors), (c) GSE136831 donor overlap with GSE250346 is discovered, or (d) the user prioritizes maximizing evaluation donor count (`n=13`) over keeping a sealed pair (`1+1`), favoring Option B.

## Utilities and tests

- Module: `phase2/validity/design/design-s01/design_audit.py`
- Tests: `phase2/validity/design/design-s01/test_design_audit.py` (8 stdlib `unittest` tests, deterministic synthetic fixtures, no network, no real IDs).
- Reproducible commands:
  - `.\run.ps1 python -W error -m unittest discover -s phase2/validity/design/design-s01 -v` (8/8 passed, 0 warnings)
  - `.\run.ps1 python phase2/validity/design/design-s01/design_audit.py > local/phase2/design-s01/analysis.json`
  - `.\run.ps1 python -m phase2.validity.handoff check design-s01`

## Unresolved dependencies

- User decision on **Option A vs Option B vs `reserve11`** and explicit amendment to `EXPERIMENT.md` (owner: `user`, blocking).
- User designation of actual sealed 1+1 donors if Option A is chosen (owner: `user`, blocking before fitting).
- Resolution of `B19` panel failure (protocol v2 vs exclude `B19`) (owner: `user`, blocking).
- Verification of GSE136831 vs GSE250346 donor independence (owner: `authors`/`coordinator`, non-blocking for split math, blocking for atlas claims).
- Manual landmark review of 288 blinded overlays, TMA1 first (owner: `user`, blocking for final alignment trust).

## Recommendation

Adopt **Option A (cyclic)** — seal 1 IPF + 1 control donor before selection, run 6-fold cyclic outer donor-pair CV on the remaining 6 IPF + 5 controls (pool 5/4, 60 balanced 4-donor sets, 5 eight-donor sets, 180 matched 4⊂8 pairs per fold), fix hyperparameters or tune strictly inside each selected training set (no second inner dev pair), and use 5 distinct matched draws per fold (seeds `0..4`). Apply **hierarchical `equal_group_donor_sample` weighting** to PCA and loss, while preserving the original patient-level endpoint for evaluation. Run **Option B (cyclic, all 13 donors)**, **all-pairs outer CV**, and **`equal_tile` weighting** as prespecified sensitivity analyses.
