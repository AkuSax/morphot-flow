# MorphOT Phase 2 Corrective Validity Audit Report (`s02`) · December 18, 2026

**Baseline:** Commit `5439ba6` (s01 validity audit preserved intact) → `5f6378d` (`CONTRACT_S02.md`, `handoff_s02.py`, briefs).
**Scope:** Independent reproduction and remediation of the five issues raised by independent Codex review, plus an independent adversarial scientific challenge (`challenge-s02`). No real image-to-RNA model was trained, no Phase 1 outcome was inspected, no cloud instance was started ($0.00 spend), no raw dataset or encoder weight was downloaded, no sealed donor was designated, and no human landmark judgment was fabricated.

## 1. Corrective Resolution Table (Original Review Findings)

| # | Issue / Original Claim | Independent Reproduction | Root Cause | Correction | Verification Evidence | Remaining Limitation | Final Status |
|---|---|---|---|---|---|---|---|
| 1 | **Protocol v2 raw reconstruction coverage:** `panel-s01` rebuilt only `B08`, `B19`, `B20` from raw inputs despite 20 locally available samples | **Confirmed:** Local inventory verified `20/24` samples have complete raw `transcripts.csv.gz` + `HE.tif.gz` (`19` in `b1-s01/inputs/`, `B08` H&E in `downloads/gse250346/`); `4` Other-ILD samples (`B06`, `B12`, `B23`, `B24`) lack raw files locally | `panel-s01` stopped after spot-checking 3 samples and relied on cached `v1` conservation for the rest | Implemented `panel-s02/verify_panel_s02.py` and executed serial raw protocol v2 rebuild + exact `v1` comparison on all 17 remaining local samples (`4,618.86s` total) + re-verified `B08`, `B19`, `B20` | `20/20` locally available samples (`15/15` primary IPF+Control + `5/9` Other ILD; `48,947` tiles) pass bit-for-bit (`19` `exact_v1`, `B19` `v1_plus_zero_VPREB3`, `0` unexpected/missing targets); `11/11` tests pass (`-W error`) | `4` Other-ILD samples (`B06`, `B12`, `B23`, `B24`) lack local raw files (`7` public GEO files); user decision on protocol v2 vs `B19` exclusion pending | **Partially resolved** (`Requires unavailable data` for 4 Other-ILD; `Requires user decision` for v2 adoption) |
| 2 | **Manual landmark scoring defects:** `alignment-s01/review_workflow.py` returned `fail` for (a) 9 pass / 1 fail / 2 missing, and (b) 12 expected / 0 submitted | **Confirmed:** Coordinator & `alignment-s02` reproduced both defects: `score_review_marks([], key, sample_codes)` returned `n_expected=0, status='fail'`, and omitted rows reduced `n_expected` below 12 | `alignment-s01` derived `n_expected` from submitted `rows` instead of authoritative `key_by_code` and lacked optimistic upper-bound (`pass + remaining >= 10`) logic | Implemented `alignment-s02/review_workflow.py` deriving expected codes from `key_by_code`, separating missing vs blank rows, distinguishing `pending`/`incomplete`/`invalid`/`pass`/`fail`, tracking `review_complete` separately, requiring 288-overlay accounting, and generating unlabeled blinded queues | `10/10` deterministic tests pass (`-W error`), including exhaustive verification of all `1,820` combinations of 12 landmarks and exact `5.0 µm` / `10`-landmark boundaries | `0/288` blinded overlays have been scored by a human reviewer; prioritizing 72 TMA1 overlays in a labeled block would risk slide-identity leakage (mitigated via unlabeled queue) | **Resolved** (software & blinding workflow); **Requires human review** (288 overlays) |
| 3 | **End-to-end leakage & donor exposure:** `design-s01` checked donor-set separation only, not preprocessing/model input isolation | **Confirmed:** Existing Phase 2 code has 7 production interfaces (`make_batch`, `draw`, `score`, `fit_predict`, `benchmark.predict`, `b1.splits.assemble`, `linkage.audit`) but lacks production `EXPERIMENT.md` transforms (10k norm, rank-16 PCA, mixtures, shuffle control, tuning, early stopping, weights) | Production experiment pipeline for Jan 20 has not yet been implemented beyond scaffold/B1 utilities | Implemented `leakage-s02/audit.py` + `test_leakage_s02.py` running independent perturbations on all 7 production interfaces + minimal synthetic harness for missing transforms, verifying 4-donor cap & within-run vs dev-wide exposure separation | `12/12` perturbation & exposure tests pass (`-W error`); `linkage.audit` gap identified (exact string match only, returns `overlapping_donors=None` without crosswalk) | Missing production `EXPERIMENT.md` interfaces, canonical ID normalization, sealed-donor guards, and biological `GSE136831` independence (`unknown`) | **Partially resolved** (`Confirmed limitation` on missing production interfaces & unknown atlas independence) |
| 4 | **Option A vs Option B conflict & statistical validity:** Unstaged Option B sensitivity could contaminate Option A's sealed pair | **Confirmed** + **New defect discovered:** Raw seeds `0..4` produce duplicate 8-donor sets in **6/6 Option A folds** (`3/5` unique `set8`), and cyclic pairing creates same-TMA pairing imbalance (`4/6` Option A, `3/7` Option B) | `design-s01` proposed Option A + Option B without a stage-gated lock or seed-collision check | Implemented enforced 6-stage `Option A → Option B` state machine in `design-s02/design_schedule.py` and drafted `design-s02/EXPERIMENT_AMENDMENT_PROPOSAL.md` (without editing `phase2/EXPERIMENT.md`) | `10/10` tests pass (`-W error`), blocking premature sealed reads, duplicate Stage 4 runs, and Option B selection under confirmatory lock; combinatorics (`60/5/180`; `150/75/2,700`) and hierarchical weighting invariance verified | User must approve amendment & sealed-pair design; `challenge-s02` (`C11`) flags that `n=2` sealed donors cannot provide formal confirmatory power (min sign-test `p=0.50`) | **Resolved** (stage-gating & amendment draft); **Requires user decision** |
| 5 | **Receipt provenance discrepancy:** `panel-s01.json` referenced unreachable commit `0dbd8ae` (not an ancestor of `5439ba6`) | **Confirmed:** `0dbd8ae` is not an ancestor of `5439ba6`; `git diff --name-only 0dbd8ae 5439ba6` touches only `phase2/validity/receipts/panel-s01.json` | Coordinator ran `git commit --amend` after re-sealing `panel-s01.json` against `0dbd8ae` | Built backward-compatible `provenance-s02/verifier.py` separating **artifact integrity** from **historical provenance**, tested in a clean `--no-local` clone, and created `PROVENANCE_ATTESTATION.json` without rewriting Git history or original receipts | `12/12` prior receipts pass artifact integrity; `11/12` pass historical provenance (`panel-s01` attested as `artifact_intact_provenance_gap`); all `6/6` new `s02` receipts sealed against reachable ancestor `5f6378d`; `11/11` tests pass (`-W error`) | `0dbd8ae` remains unreachable in clean clones by design (history preserved intact) | **Resolved** (backward-compatible verifier + attestation + non-amended `s02` receipts) |

## 2. Sample-Level Reconstruction Verification Table (`panel-s02`)

See [panel-s02/REPORT.md](panel/panel-s02/REPORT.md) for full per-sample metrics.
- **Verified exact raw protocol v2 vs v1:** **20 / 24** samples (**15 / 15 primary IPF + Control**, `5 / 9` Other ILD; `48,947` tiles; `206,486,237` raw transcripts; `0` failures; `0` unexpected/missing raw targets).
  - `19` passing samples (`B01`–`B05`, `B07`–`B11`, `B13`–`B18`, `B20`–`B22`): bitwise identical to `v1` on `X`, `Y`, `row_ids`, coordinates, totals, and discrete registration peaks (`r_peak` float agreement within `3.39e-09`).
  - `B19` (IPF, TMA4): bitwise identical to `v1 + zero VPREB3 column` at index `332` (`82` raw `VPREB3` records, max QV `18.45`, `0` at `QV >= 20`).
- **Explicitly unresolved (4 / 24, all Other ILD):** `B06`, `B12`, `B23` (missing both transcripts and H&E locally), `B24` (missing transcripts locally). Smallest remaining job: download 7 public GEO files (~3.1 GB) and run `verify_panel_s02.py rebuild-remaining --codes B06 B12 B23 B24`.

## 3. Corrected Manual Review Workflow (`alignment-s02`)

Implemented in [alignment-s02/review_workflow.py](alignment/alignment-s02/review_workflow.py) (`10/10` tests covering all `1,820` 12-landmark combinations and `5.0 µm` / `10`-landmark boundaries). All 288 original overlays and `review.csv` remain untouched (`0/288` human marks completed).

## 4. Leakage Verification Matrix (`leakage-s02`)

See [leakage-s02/REPORT.md](leakage/leakage-s02/REPORT.md):
- **Production-verified (7/7 pass perturbation invariance):** `phase2.data.make_batch`, `phase2.design.draw`, `phase2.design.score`, `phase2.models.fit_predict`, `phase2.integration.benchmark.predict`, `phase2.b1.splits.assemble`, `phase2.integration.linkage.audit` (exact string match only; returns `overlapping_donors=None` when crosswalk absent).
- **Harness-verified / Missing production interfaces:** 10k+log1p normalization, rank-16 paired/atlas PCA, 100-cell atlas mixtures, shuffled-gene control, inner hyperparameter tuning, early stopping, hierarchical loss weights, feature selection, canonical donor-ID normalization, sealed-donor guards, and exposure ledger.
- **Biological provenance:** Computational isolation does **not** prove biological donor independence between `GSE136831` and `GSE250346` (`unknown`).

## 5. Proposed Evaluation Schedule & `EXPERIMENT.md` Amendment (`design-s02`)

Implemented in [design-s02/design_schedule.py](design/design-s02/design_schedule.py) and drafted in [design-s02/EXPERIMENT_AMENDMENT_PROPOSAL.md](design/design-s02/EXPERIMENT_AMENDMENT_PROPOSAL.md) (original `phase2/EXPERIMENT.md` untouched). Enforces the 6-stage `Option A → Option B` gate, resolves the Option A raw-seed `0..4` 8-donor collision (`3/5` unique `set8` → enumerate all `5` distinct 8-donor sets), and documents `B19` exclusion impact (`equal_tile` `B14` share shifts `28.1% → 30.2%`).

## 6. Receipt Provenance Report (`provenance-s02`)

Implemented in [provenance-s02/verifier.py](provenance/provenance-s02/verifier.py) and attested in [provenance-s02/PROVENANCE_ATTESTATION.json](provenance/provenance-s02/PROVENANCE_ATTESTATION.json). All 6 feasibility receipts, all 6 `s01` validity receipts, and all 6 `s02` validity receipts pass artifact integrity (`18/18`); `17/18` pass reachable `base_commit` ancestry (`panel-s01` attested as `artifact_intact_provenance_gap`).

## 7. Independent Scientific Challenge (`challenge-s02`)

See [challenge-s02/REPORT.md](challenge/challenge-s02/REPORT.md) (`10/10` schema/register tests):
- **Fatal to confirmatory claim (1):** `C11` — Option A's `n=2` sealed pair cannot provide statistical confirmation (minimum sign-test `p = 0.50`); Stage 4 must be relabeled as an *unbiased out-of-sample sanity check*, not formal confirmation.
- **Blocking before outcome modelling (4):** `C05` (density/composition shortcuts within slides), `C06` (atlas exploitation of unknown donor overlap, gene frequencies, or lineage proportions), `C09` (`0/288` manual landmarks + coarse `5 µm` threshold), `C12` (missing essential negative controls: spatial-permutation / cell-density baseline / dual shuffled-gene controls).
- **Required sensitivity analyses (4):** `C02` (disease/donor/TMA/area confounding), `C07` (336-gene normalization/selection bias), `C08` (`54.4 µm` patch FOV context), `C10` (overlapping-fold uncertainty calibration).
- **Limitations on interpretation (3):** `C01` (7 IPF + 6 control power limit), `C03` (0 cross-slide donors), `C04` (slide classifier alone does not prove prediction bias).

## 8. Consolidated Register of Remaining Risks

1. **Human registration unverified (`Requires human review`):** `0/288` blinded overlays scored; TMA1 holds all 3 nonzero automated peaks (`B06` at `(2, 4)` µm).
2. **Missing production `EXPERIMENT.md` interfaces & negative controls (`Blocking before outcome modelling`):** PCA, normalization, mixtures, dual shuffled-gene & composition/density baselines not yet in production code.
3. **Unknown `GSE136831` biological donor independence (`Confirmed limitation`):** Prevents claiming independent-donor atlas generalization unless resolved.
4. **Option A `n=2` sealed pair over-interpretation (`Fatal` if framed as confirmatory):** Must be relabeled as an unbiased sanity check.
5. **Encoder unapproved & local weights incomplete (`Requires user decision` / `Requires authorized compute`):** Local `Midnight-12k` is partial (`259.9 MB / 4.55 GB`); cross-TMA benchmark & full extraction await user encoder selection + GPU authorization.
6. **4 Other-ILD raw reconstructions pending (`Requires unavailable data`):** `B06`, `B12`, `B23`, `B24` lack 7 local raw files.

## 9. Prioritized Execution Plan (December 23 → January 20)

1. **By December 23 (User Decisions):**
   - Approve provisional GSE250346 B1 selection (**Decision A: CONDITIONAL GO**).
   - Choose candidate **protocol v2** (retain `B19`) vs exclude `B19`.
   - Choose **Option A** (with Stage 4 relabeled as sanity check + all-5-`set8` enumeration) vs **Option B** and approve `EXPERIMENT.md` amendment.
   - Confirm **Midnight-12k** (`256→224` resize) or supply gated encoder access/license.
2. **Pre-Extraction Gate (Late Dec / Early Jan):**
   - Complete blinded human review of 288 overlays using `alignment-s02/review_workflow.py` (unlabeled queue, covering TMA1 early without exposing slide labels).
   - Optionally fetch 7 missing raw files for `B06`, `B12`, `B23`, `B24` if Other-ILD descriptive analyses are retained.
   - Authorize GPU run for small cross-TMA encoder benchmark + scale sensitivity, then full `56,707`-tile extraction (**Decision B**).
3. **Pre-Modelling Gate (Before January 20):**
   - Implement production `EXPERIMENT.md` transforms, sealed-donor guards, exposure ledger, and `challenge-s02` blocking controls (`C05`, `C06`, `C12`), plus donor-disjoint slide probe.
   - Designate sealed pair (if Option A) and freeze pipeline before running Stage 4 / January 20 outcome modelling (**Decision C**).
