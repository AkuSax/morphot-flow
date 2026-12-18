# Corrective Design Validity Audit (`design-s02`)

Status: **complete**. Offline design, state-machine enforcement, and combinatorial verification only. No image-to-RNA models were trained, no Phase 1 outcomes were inspected, no actual sealed donors were designated, and no real donor or sample identifiers appear in committed files.

## Question

How can the Option A vs Option B conflict in the January 20 paired-vs-atlas experiment be resolved with enforceable stage gates, and do independent checks of combinatorics, seed `0..4` draws, pairing imbalance, hierarchical weighting, `B19` exclusion, and `n=2` sealed precision confirm or revise `design-s01`?

## Evidence inventory

- **Measured (executable verification):** `phase2/validity/design/design-s02/design_schedule.py` joined coded `phase2/runs/b1-s01/evidence.json` with ignored `local/phase2/b1-s01/evidence_codes_private.json` and `local/phase2/b1-s01/pseudonym_donor_map.json` strictly in memory, writing pseudonymized outputs to ignored `local/phase2/design-s02/analysis.json`.
  - Primary cohort: 7 IPF (`D03`, `D08`, `D09`, `D10`, `D11`, `D12`, `D17`), 6 Control (`D00`, `D01`, `D04`, `D05`, `D06`, `D07`), 15 samples, 28,517 kept tiles, 81 zero-total tiles (60 IPF, 21 Control: `B11`=47, `B14`=13, `B09`=10, `B07`=6, `B17`=5).
- **Measured (closed-form vs brute-force):** `verify_combinatorics(7, 6)` verified binomial formulas against full enumeration for all 6 schemes.
- **Measured (seed `0..4` draws & pairing imbalance):** `analyze_all_folds_seed_draws(...)` and `analyze_pairing_imbalance(...)` evaluated cyclic and all-pairs outer folds using sorted index-0 placeholder exclusions solely for math (never designating real sealed donors).
- **Proposed/reference:** `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, `phase2/b1/SPLITS.md`, `phase2/validity/design/design-s01/REPORT.md`, and `phase2/validity/design/design-s02/EXPERIMENT_AMENDMENT_PROPOSAL.md`.
- **Unknown:** Actual sealed donor identities (intentionally unassigned until user approval) and `GSE136831` vs `GSE250346` donor independence.

## Assessment

### 1. Six-stage Option A → Option B schedule (enforced)

`EvaluationSchedule` enforces six sequential gates with `StageGateError`:
1. **Stage 1:** Select and seal 1 IPF + 1 Control donor only with `user_approved=True`.
2. **Stage 2:** Option A development restricted strictly to the remaining 11 donors (6 IPF, 5 Control).
3. **Stage 3:** Freeze all 8 required specification fields (`preprocessing`, `encoder`, `model_architecture`, `hyperparameters`, `weighting`, `panel_rule`, `draw_seeds`, `analysis_rules`) with a SHA-256 digest.
4. **Stage 4:** Evaluate the sealed pair **once** against the matching digest; premature reads and second evaluations raise `StageGateError`.
5. **Stage 5:** Permit Option B (all-13-donor sensitivity) only after Stage 4 completes, tagged `sensitivity_only`.
6. **Stage 6:** Prohibit pipeline selection using Option B while the sealed result is retained as confirmatory evidence. Explicit user-approved downgrade to `exploratory_only` is required to unlock redesign.

### 2. Independent verification of combinatorics and seed `0..4` draws

| Scheme | Pool (IPF/Ctrl) | 4-donor sets | 8-donor sets | Matched `4⊂8` pairs | `set8` per `set4` | Raw seeds `0..4` unique `set4` / `set8` |
|---|---|---|---|---|---|---|
| `reserve22` (original) | 3 / 2 | 3 | 0 | 0 | 0 | infeasible |
| `reserve11` | 5 / 4 | 60 | 5 | 180 | 3 | — |
| `reserve11_final_then_cv_inner_dev` | 4 / 3 | 18 | 0 | 0 | 0 | infeasible (no k=8) |
| **Option A** | **5 / 4** | **60** | **5** | **180** | **3** | **5/5 unique `set4`; only 3/5 unique `set8` (6/6 folds)** |
| **Option B** | **6 / 5** | **150** | **75** | **2,700** | **18** | **5/5 unique `set4`; 5/5 unique `set8` (7/7 folds)** |

- **New defect identified (measured):** Under Option A (`5/4` fold pool), raw alternating draws with seeds `0..4` produce 5/5 unique 4-donor sets in every fold, **but repeat 8-donor sets (`2` duplicates, only `3/5` unique `set8`) in all 6/6 folds**. Because only 5 eight-donor sets exist, the Option A 8-donor arm should enumerate all 5 distinct sets deterministically (or deduplicate on `set8`).

### 3. Cyclic vs all-pairs imbalance and effective sample size

| Scheme | Folds | Repeated donors | Same-TMA test pairs | TMA appearances (1/2/3/4) | Kish `n_eff` (raw / weighted) |
|---|---|---|---|---|---|
| Option A cyclic | 6 | 1 (`D01`, 2×) | **4/6 (66.7%)** | 3 / **5** / **1** / 3 | 10.29 / 11.0 |
| Option A all-pairs | 30 | 11 (5× IPF, 6× Ctrl) | 9/30 (30.0%) | 16 / 28 / 5 / 11 | — (equalized within group) |
| Option B cyclic | 7 | 1 (`D00`, 2×) | **3/7 (42.9%)** | 3 / **5** / 3 / 3 | 12.25 / 13.0 |
| Option B all-pairs | 42 | 13 (6× IPF, 7× Ctrl) | 11/42 (26.2%) | 19 / 33 / 13 / 19 | — (equalized within group) |

- Cyclic pairing depends on donor ordering and concentrates same-TMA test pairs (`66.7%` in Option A placeholder, `42.9%` in Option B). All-pairs removes ordering dependence and halves same-TMA fraction (`30.0%` / `26.2%`). Inverse-frequency fold weights restore equal donor sums (`1.0`), but overlapping training folds mean true independent `n` remains strictly bounded below `11` (Option A) or `13` (Option B).

### 4. Weighting, endpoint, `B19` impact, and sealed-pair limits

- **Hierarchical weighting:** `equal_group_donor_sample` is strictly invariant to duplicating all tiles of a sample (tested) and recommended for PCA and training loss. The original `PLAN.md` patient-level gene PCC endpoint is preserved for evaluation (constant truth excluded; constant prediction zeroed; 81 zero-total tiles reported separately).
- **`B19` retained (protocol v2) vs excluded:** Excluding `B19` leaves donor counts unchanged (`7 IPF / 6 Control`, `split_counts_unchanged: true`, zero-total tiles remain `81`). Under `equal_group_donor_sample`, `D17`'s donor weight stays `7.14%` while `B20` absorbs `B19`'s half (`3.57% → 7.14%`, single 875-tile sample). Under `equal_tile`, `B14` rises from `28.1% → 30.2%` and `D17` drops from `10.2% → 3.3%`.
- **Sealed-pair (`n=2`) limits:** Only `3` distinct bootstrap means exist; CI is omitted (`n < 2` per group) and minimum two-sided sign-test `p = 0.50` — strictly descriptive only.

### 5. Conflicts with January 20 `EXPERIMENT.md`

Documented in `EXPERIMENT_AMENDMENT_PROPOSAL.md`: (1) `2+2` sealed + `2+2` dev reservation is infeasible; (2) tuning on dev set conflicts with outer CV; (3) `EXPERIMENT.md` lacks post-unsealing Option B sensitivity and confirmatory-lock gates; (4) `set8` seeds `0..4` collide in Option A; (5) `EXPERIMENT.md` requests a paired bootstrap CI that is undefined/degenerate for `n=2`.

## Utilities and tests

- Module: `phase2/validity/design/design-s02/design_schedule.py`
- Proposal: `phase2/validity/design/design-s02/EXPERIMENT_AMENDMENT_PROPOSAL.md`
- Tests: `phase2/validity/design/design-s02/test_design_s02.py` (10 stdlib `unittest` tests, deterministic offline fixtures, fallback imports for root suite discovery).
- Commands:
  - `.\run.ps1 python -W error -m unittest discover -s phase2/validity/design/design-s02 -v`
  - `.\run.ps1 python -W error -m tools.suite phase2`
  - `.\run.ps1 python -m phase2.validity.handoff_s02 check design-s02`

## Unresolved dependencies

- User decision on Option A → Option B 6-stage schedule vs Option B-only vs `reserve11`, and approval of `EXPERIMENT_AMENDMENT_PROPOSAL.md` (owner: `user`, blocking).
- User designation of actual sealed `1+1` donor pair after design approval (owner: `user`, blocking before fitting).
- User decision on `B19` protocol v2 vs exclusion (owner: `user`, blocking).
- Verification of `GSE136831` vs `GSE250346` donor independence (owner: `authors`, non-blocking for split math, blocking for atlas claims).

## Recommendation

Adopt the **6-stage Option A → Option B schedule** via the proposed `EXPERIMENT.md` amendment, keep `equal_group_donor_sample` weighting for PCA/loss and the original `PLAN.md` patient-level PCC endpoint for evaluation, **enumerate all 5 distinct 8-donor sets in Option A** instead of relying on raw seeds `0..4`, and run all-pairs CV as a prespecified sensitivity to check cyclic ordering and same-TMA pairing imbalance.
