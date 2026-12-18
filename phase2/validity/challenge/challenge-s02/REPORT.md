# Adversarial Scientific Challenge Report (`challenge-s02`)

Status: **complete** (independent adversarial review across `s01` and available `s02` reports). No real model was trained, no Phase 1 outcome was inspected, no cloud resource was used, and no real donor or sample identifier appears in committed files.

## Question

Even if every Phase 2 software test passes, can the proposed `GSE250346` B1 experiment validly answer its intended scientific question—and which of the 12 core scientific concerns are fatal, blocking before outcome modelling, required sensitivity analyses, limitations on interpretation, or optional improvements?

## Evidence inventory

| Source | Scope | Class | Notes |
|---|---|---|---|
| `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md` | Experimental design & evaluation protocol | `measured` | Inspected directly for endpoints, controls, and claim scope. |
| `phase2/b1/REPORT.md` | B1 reconstruction & panel baseline | `measured` | 24 TMA1-4 samples, 19 donors (7 IPF, 6 Control, 6 Other ILD), 56,707 tiles. |
| `phase2/validity/REPORT.md`, `DECISION.md` | Original `s01` synthesis & triggers | `measured` | Checked claims, replacement triggers, and open decisions. |
| `phase2/validity/panel/panel-s01/REPORT.md` | `B19` `VPREB3` audit & 336-gene overlap | `measured` | Used because `panel-s02` report/findings were not yet present. |
| `phase2/validity/panel/panel-s02/verify_panel_s02.py` | Partial `panel-s02` script | `measured` | No `SUMMARY.md`, `REPORT.md`, or `findings.json` available at review time. |
| `phase2/validity/provenance/provenance-s01/REPORT.md` | `GSE136831` independence & mixtures | `measured` | `independence=unknown`; 68.5%/77.3% random myeloid; 54/336 genes `<1%`. |
| `phase2/validity/alignment/alignment-s01/REPORT.md`, `alignment-s02/REPORT.md` | Registration, overlays, LOSO, slide probe | `measured` | Two s01 scorer defects fixed; 0/288 human marks completed. |
| `phase2/validity/leakage/leakage-s02/REPORT.md` | Production vs missing pipeline interfaces | `measured` | 11 missing `EXPERIMENT.md` components; exact-string-only `linkage.audit`. |
| `phase2/validity/design/design-s01/REPORT.md`, `design-s02/REPORT.md` | Option A/B combinatorics, seeds, weighting | `measured` | Option A `set8` repeats (3/5 unique); `n=2` sealed min `p=0.50`. |
| `phase2/validity/encoder/encoder-s01/SUMMARY.md` | `Midnight-12k` scale & FOV | `measured` | 256->224 px preserves 54.4 um FOV at 0.2429 um/px; weights partial locally. |
| `phase2/validity/provenance/provenance-s02/REPORT.md` | Receipt integrity & `0dbd8ae` root cause | `measured` | 12/12 artifact integrity pass; `panel-s01` amend gap documented. |

All identifiers below are coded (`B01`-`B24`) or pseudonymized (`D00`-`D18`).

## Assessment

### Severity distribution across all 12 concerns

| Severity Tier | Count | Concerns |
|---|---:|---|
| `Fatal to the current scientific question` | 1 | C11 |
| `Blocking before outcome modelling` | 4 | C05, C06, C09, C12 |
| `Required sensitivity analysis` | 4 | C02, C07, C08, C10 |
| `Limitation on interpretation` | 3 | C01, C03, C04 |
| `Optional improvement` | 0 | — |

### 1. Summary of challenges against `s01` and `s02`

- **C11 — `Fatal to the current scientific question` (`measured`, Option A `n=2` confirmation):** `design-s01` and `design-s02` both recommend Option A (`1 IPF + 1 Control` sealed pair) as a confirmatory Stage 4 gate, while `design-s02` simultaneously proves that `n=2` admits only 3 distinct bootstrap means, omits any 95% CI, and has minimum two-sided sign-test `p = 0.50`. Stage 4 works as an anti-overfitting sanity check, **not** as independent confirmation. *Reversal:* downgrade Stage 4 language in `EXPERIMENT.md` to "descriptive sanity check" (drops to `Limitation on interpretation`) or secure an independent external cohort with `>= 6-8` donors per group.
- **C05 — `Blocking before outcome modelling` (`inferred`, morphology vs composition shortcuts):** Although `PLAN.md`'s within-sample per-gene PCC across tiles strips constant sample-mean offsets, neither `s01` nor `s02` tests whether high PCC reflects specific molecular morphology rather than coarse tissue-composition proxies (airspace fraction, overall cellularity, RGB/stain density, or library size). *Falsification:* image-only low-level density/color baseline and within-sample tile-shuffle control; morphology claim fails if the frozen encoder cannot beat the low-level baseline.
- **C06 — `Blocking before outcome modelling` (`measured`, atlas exploitation):** `GSE136831` donor independence is `unknown`, random mixtures are 68.5%/77.3% myeloid vs worker-inferred 20%/26% spatial, and 54/336 genes are `<1%` in both groups. `leakage-s02` confirms production code lacks 10k normalization, mixture sampling, rank-16 atlas PCA, and gene-permutation controls, and `linkage.audit` misses case/punctuation alias collisions. *Falsification:* fails if atlas `delta_PCC` does not beat both full-336 and 54-fixed/282-permuted controls, if donor overlap is discovered, or if gains vanish under lineage-stratified mixtures.
- **C09 — `Blocking before outcome modelling` (`measured`, manual registration criterion):** `alignment-s02` corrected two scoring bugs and verified the `0.4062 um` framing bound, yet `0/288` overlays are scored and the criterion (`>= 10` landmarks within `5 um`) is coarse: `5 um` is ~9% of the `54.4 um` tile width, 10 landmarks cannot bound non-rigid warp, and TMA1 holds all 3 nonzero automated peaks (`B06` at `(2, 4) um`; `B05` margin `0.0047`). *Falsification:* block if any primary sample fails `< 10/12` within `5 um` without recoverable rigid correction, or if real-data `+/-2` / `+/-4 um` transcript shifts flip `delta_PCC` or degrade baseline PCC by `> 10%`.
- **C12 — `Blocking before outcome modelling` (`proposed`, missing negative controls):** `EXPERIMENT.md` specifies only one gene-permutation control. Three essential controls remain absent from production code: (1) within-sample tile-shuffled image-RNA pairing, (2) image-only low-level density/color baseline, and (3) random-subspace regularization control in the PCA arm. *Falsification:* any atlas gain failing to beat random-subspace, tile-shuffled, or gene-permuted controls falsifies biological supervision.
- **C02 — `Required sensitivity analysis` (`measured`, multi-way confounding):** Single-TMA donors, imbalanced tile counts (`B14` = 28.1%), and unequal sample counts (`D07`, `D17` have 2 samples each). *Reversal:* escalate to blocking if `equal_group_donor_sample` vs `equal_tile` vs feasible LOSO (TMA1/3/4) vs single-sample deduplication flips `delta_PCC` sign.
- **C07 — `Required sensitivity analysis` (`measured`, 336-gene panel bias):** Dropping 7 genes (incl. `CD68`, `PDGFRA`, `MS4A7`, `CCN2`/`CTGF`) alters 10k normalization denominators; `VPREB3` stays in 336 despite 0 post-QV counts in `B19`. Note: `panel-s02` report/findings were unavailable at review time. *Reversal:* escalate to blocking if 343-vs-336 normalization or toggling `CCN2`/`VPREB3` flips `delta_PCC` sign.
- **C08 — `Required sensitivity analysis` (`inferred`, 54.4 um context):** `encoder-s01` matched pixel scale (`0.2429` vs `0.25 um/px`), not biological context. A `54.4 um` patch spans only ~3-5 cells. *Falsification:* compare `54.4` vs `108.8` vs `217.6 um` windows centered on the same `54.4 um` RNA target; confirm insufficiency if wider FOV gains `delta_PCC > 0.05` in a majority of dev donors.
- **C10 — `Required sensitivity analysis` (`measured`, uncertainty procedure):** Conditional paired donor bootstrap ignores overlapping CV training folds, draw selection, and repeated-donor weighting; raw seeds `0..4` repeat `set8` in Option A (`3/5` unique in 6/6 folds). *Falsification:* downgrade coverage claims if exact sign-flip permutation, jackknife, or all-pairs CV disagrees in sign or expands interval width `> 1.5x`.
- **C01 — `Limitation on interpretation` (`inferred`, small donor count):** `7 IPF + 6 Control` supports only exploratory feasibility at `k=4`, not population superiority, subgroup effects, or precise label savings. *Reversal:* escalate to fatal if claims expand beyond exploratory feasibility or MDE exceeds `delta_PCC > 0.10` at 80% power.
- **C03 — `Limitation on interpretation` (`measured`, no cross-slide donors):** With `0` cross-slide donors, slide and donor effects are structurally non-identifiable in B1; TMA2 LOSO is infeasible for 4-vs-8. *Reversal:* add `>= 2-3` cross-slide replicate donors, or escalate to fatal if the claim requires isolating pure slide batch variance within B1.
- **C04 — `Limitation on interpretation` (`inferred`, slide classifier alone):** `DECISION.md` cites slide-probe confounding as a replacement trigger without requiring residual RNA-error evidence. Benign stain differences can yield high slide predictability without harming within-sample PCC. *Falsification:* harmful confounding requires both systematic cross-slide PCC residual bias beyond permutation null and loss of RNA advantage after removing slide-predictable directions.

### 2. Where `challenge-s02` disagrees with `s01` / `s02`

1. **`DECISION.md` slide-probe trigger (C04):** Too broad without pairing probe accuracy to downstream residual RNA error.
2. **Option A confirmatory framing (`design-s01`, `design-s02`, C11):** Enforcing a digest gate does not create statistical power for `n=2`; Stage 4 must be explicitly relabeled as a descriptive sanity check.
3. **Sufficiency of software checks (`alignment-s02`, `encoder-s01`, C05/C08/C09):** Fixing scorer bugs and matching pixel scale do not establish biological alignment sufficiency, morphological context adequacy, or immunity to density shortcuts.

## Utilities and tests

- `phase2/validity/challenge/challenge-s02/challenge_register.py`: stdlib structured register for all 12 concerns (`SEVERITY_TIERS`, `CHALLENGE_REGISTER`, `validate_register`, `tier_counts`, `get_concern`, `blocking_or_fatal`).
- `phase2/validity/challenge/challenge-s02/findings.json`: schema v1 audit record synced identically with `challenge_register.py`.
- `phase2/validity/challenge/challenge-s02/test_challenge_register.py`: 10 deterministic offline `unittest` tests verifying exact 12-concern coverage, strict 5-tier classification, reversal criteria, `findings.json` consistency, `handoff_s02` validation, zero private-ID leakage, and rejection of malformed registers.

Commands:

```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/validity/challenge/challenge-s02 -v
.\run.ps1 python -W error -m tools.suite phase2
.\run.ps1 python -m phase2.validity.handoff_s02 check challenge-s02
```

## Unresolved dependencies

1. **Human landmark review (`user`, blocking):** `0/288` blinded overlays scored (`C09`).
2. **Production pipeline & negative controls (`coordinator`, blocking):** Implement missing `EXPERIMENT.md` components plus tile-shuffle, low-level image-density, random-subspace, and alias-collision checks (`C05`, `C06`, `C12`).
3. **Option A Stage 4 claim scope (`user`, blocking):** Explicitly downgrade `n=2` Stage 4 from confirmatory validation to descriptive sanity check in `EXPERIMENT.md` (`C11`).
4. **`GSE136831` donor independence (`authors`, blocking confirmatory atlas claims):** Remains `unknown` (`C06`).
5. **`panel-s02` final report (`worker`, non-blocking for challenge register):** Not yet finalized at review time (`C07`).

## Recommendation

Proceed to the December 23 design decision **only** with narrowed, exploratory-feasibility claim scope: relabel Option A Stage 4 (`n=2`) as a descriptive sanity check (never confirmatory), tighten the `DECISION.md` slide-probe trigger to require residual RNA-error evidence, complete the 288 blinded landmarks (TMA1 first), and block real outcome modelling until the production pipeline implements 10k normalization, atlas/PCA controls, alias-collision checking, tile-shuffle, low-level density/color baseline, and random-subspace controls. Execute all four required sensitivity analyses (`C02`, `C07`, `C08`, `C10`) before interpreting any January 20 `delta_PCC` result.
