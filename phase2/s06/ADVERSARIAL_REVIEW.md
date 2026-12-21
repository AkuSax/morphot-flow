# s06 adversarial review (independent H)

Date: 2026-12-20, after 18:04. This review is read-only. I edited only this file. I made no Git changes, uploads, costs, human marks or outcome reads. I did not open the answer keys. I read the raw diagnostics in `local/phase2/s06/geometry/` (30 sample JSONs, `tiles.npz`, `pairs.npz`, `field_model.json`, `consistency/`). I did not use the aggregate documents as evidence. Three Haiku 5.5 delegates (medium effort) did read-only checks: the early.md fixes, Sweden, and vision/challenge. I re-checked the main delegate claims where noted. Scratch analysis was in memory only.

Priorities:
- **P0:** invalidates a stated conclusion or permits an unsafe use.
- **P1:** material.
- **P2:** minor.

## Verdicts

| Item | Verdict |
|---|---|
| Extraction (decision I) | **Stays NO-GO.** The new geometry makes the case stronger. 20 of 24 B1 samples fail the prespecified P2 flags. |
| Release or publication of B1 registration (decision A) | **NO-GO.** The local fields predict that about 14 of 24 B1 samples will fail the 10-of-12 human gate (see G2). |
| TMA5 inclusion (decision B) | Geometry supports 5 of 6. extra4 (a control) fails p95 and has only 104 holdout tiles. Expansion to 19 donors (C) stays at risk. |
| Geometry as a diagnostic | GO. Inputs, hashes and the B13 rerun are reproducible. Magnitudes in the worst samples are not validated (G1). |
| Geometry as a substitute for human marks | NO-GO. Not claimed, and correct. |
| AI vision (E) | NO-GO for any use. The reason given is still worded as model failure against unvalidated truth (V1). |
| Synthetic challenge | The verifier FAIL stands. There are hash gaps after the freeze (V3). |
| Sweden (H) | "Conditional GO for external qualification" overreaches. Two threshold changes are undisclosed or unrecorded (S1, S2). |
| Human audit readiness | Not ready. The key files are still in the reviewer tree (U1). |

## Geometry (raw outputs, 30 of 30)

All 30 JSONs exist. Every input hash matches. The TMA5 fit-point hashes match. I compared the B13 rerun with `consistency/old_B13.*`: the JSON (except `compute`), tiles and pairs are bit-identical. Flags: 9 pass (B04, B18, B20, B23, extra0, extra1, extra2, extra3, extra5), 16 fail, and 5 insufficient + fail (B03, B05, B11, B14, B15). These match the files.

**G1 (P1). In the worst samples, independent nucleus pairs do not confirm the "smooth warp" reading.**
- **Claim:** `AUTOMATED_VERIFICATION.md` says "most of each field is a smooth nonlinear warp rather than noise". The basis is held-out checkerboard smoothing and P2/P3 agreement.
- **Problem:** Both checks prove spatial coherence only. P2 and P3 both use haematoxylin against Xenium nuclear positions. A coherent texture-driven bias, such as a mode locked on oriented alveolar walls, would pass both checks.
- **Counterexample:** For each P1 pair, I subtracted the field predicted from opposite-parity tiles only (Gaussian 150 µm). The pair's own tile was excluded. Table: median |d| and the fraction ≤2 µm, before and after the correction.

| Sample | Before: median, ≤2 µm | After: median, ≤2 µm |
|---|---|---|
| B05 | 3.83, 0.16 | 4.38, 0.25 |
| B15 | 3.56, 0.18 | 4.42, 0.20 |
| B01 | 3.37, 0.19 | 3.49, 0.27 |
| B14 | 3.82, 0.16 | 3.75, 0.31 |

  The field does confirm the pairs in B02 (0.24 → 0.51), B12 (0.45 → 0.64), B13 (0.36 → 0.50), B21 (0.50 → 0.71), B22 (0.37 → 0.55) and B04 (0.78 → 0.92). A shuffled field never helps.
- **Also:** In B05, P1 ≤5 µm is 0.70 against a 30 µm null of 0.67. In B15 it is 0.76 against 0.71. In these samples nucleus matching is close to chance.
- **Effect:** The verdict does not change, because a sample fails either way. But the reported magnitudes of 5–7 µm in B01, B03, B05, B06, B14 and B15 are not measured TRE. Report them as "no nucleus-level correspondence; P2/P3 coherent offset of about X". Do not report them as a measured warp.
- **Fix:** Add this pair test, or soften the sentence. Do not use these fields to design a warp correction until landmarks confirm them.

**G2 (P1). The expected human outcome is failure for most B1 samples. The audit design assumes zero failures.**
- **Method:** I took p = the fraction of each sample's confident tiles above 5 µm, and assumed 12 landmarks drawn at random over the tiles.
- **Result:** P(fewer than 10 of 12 ≤5 µm) is above 0.9 for B01, B02, B03, B05, B06, B09, B10, B11, B14, B15 and B16. The sum is about 14 B1 samples expected to fail. P(both reduced-stage draws ≤5) is 0.08 for B05 and 0.13 for B14 and B15.
- **Effect:** The "zero failures → ≤16/360" bound in decision G is the unlikely branch. The binding constraint is the correction path (re-registration, new checkpoints), not review volume.
- **Fix:** State this prediction before any human starts. It is a falsifiable, preregistered expectation. Plan the escalation and deferral path as the main path.
- **Caveat:** Landmark selection is not uniform over tiles. G1 applies.

**G3 (P1). No P2 null. The confidence and coverage rules cannot fire.**
- `contrast ≥ 3` passes 87–100% of tiles in every sample.
- The correlation between magnitude and contrast is −0.40 to +0.07. It is never positive in any useful way.
- The "coverage < 50% → insufficient" rule therefore cannot trigger on real data. This confirms early.md #13 on real outputs. It is still OPEN.
- P1 has a 30 µm null. P2, the primary estimator, does not.
- **Fix:** Run P2 with Xenium points shifted 30 µm. Report the null magnitude distribution next to each sample. Define coverage against that null.

**G4 (P2). Censoring.**
- The vote drops peaks beyond 10 µm per axis (`core.py` `continue`) and searches only 12 µm.
- p95 is 10.5–10.9 µm in B03, B05, B06, B14 and B15, which is at the ceiling. 5–7% of their tiles sit at ≥9.5 µm on an axis.
- **Fix:** Report these p95 values as ">10 µm (censored)". The insufficient label here means "worse than measurable", not "unknown".

**G5 (P2). Wrong number.** The doc says "affine scale is under 0.25% in every sample". The value for B11 is 0.252% (and −0.188% on the other axis). B02 is 0.243%. Fix: say "≤0.26%", or report the anisotropy.

**G6 (P1). TMA5 versus B1 is a pipeline contrast, not only a slide contrast.**
- TMA5 uses different inputs:
  - H&E: s05 cached crops, not GEO registered crops;
  - nuclei: `nuclear.npz` cell groups, not the `transcripts.csv` filter;
  - transform: a fitted translation.
- TMA5 passes 5 of 6, and B1 passes 4 of 24. The doc names slide as the confound for disease, but not pipeline as the confound for TMA5.
- **Counter-hypothesis to test:** the GEO "nonlinearly registered" B1 crops add local warps that a rigid transform from the raw H&E would not have.
- **Fix:** State the pipeline difference. Do not pool TMA5 with B1 in the by-disease table. That table now mixes them: IPF shows "7 pass", and 4 of those are TMA5.

**G7 (P2). The holdout claim is too general.** The doc says "frozen s05 origins hold outside the fit region". This is true for extra0, extra1, extra2, extra3 and extra5. extra4 has 104 holdout tiles with p95 6.25 (fit region p95 5.77). extra3 has fit-region p95 9.66 on 43 tiles. A leakage risk is negligible: the fit is a 2-parameter translation, and all 6 fit-point hashes match. P3 is not independent of the s05 fit in TMA5, because the fit used the same stain-density signal. Fix: say "5 of 6", and name extra4.

**G8 (clean).**
- Primary B1 IPF + control: 3 of 15 pass. All 7 B1 controls fail.
- Per window, P3 agrees with P2 at a median of 0.11–1.11 µm.
- Injection Δdx is −1.60 to −3.00.
- Field-model numbers match `field_model.json`, which was regenerated at 18:04 with 30 rows matching the current tile counts.
- The by-slide counts match.

## Vision truth and challenge

**V1 (P0, still open from early.md #1).**
- `vision2/REPORT_V2.md:59` still says "both reviewers fail gate T".
- `REPORT_V2.md:91` calls S "the genuine positives".
- `REGISTRATION_DECISION.md` row E says "Both models missed the frozen operational targets".
- `REPORT_V2.md:102` concedes that S truth is assumed.
- The new geometry makes the problem worse. Most B1 samples have 12–72% of tiles above 5 µm (G2), so S items drawn from B1 are plausibly misregistered.
- **Fix:** Use "inconclusive: positives not validated" everywhere. Keep the NO-GO.

**V2 (P1).** `REPORT_V2.md:119` says Haiku abstained on 29 of 60. `machine_judgments/v2/haiku-5-5/score.json` gives 27 (delegate count, from metrics and the per-item tally).

**V3 (P1). Frozen artefacts were touched after the runs.**
- The v2 `task_prompt.txt` files have mtime 18:00. The `raw.jsonl` files are from 17:24–17:26. The prompt is not hashed in FREEZE. The raw hashes still match.
- Challenge `build.py` and `BUILD.json` have mtime 18:00. `RESULTS.json` is from 17:43.
- `score.py` (17:28) is not hashed in FREEZE or RESULTS. `RESULTS.json` records no key hash.
- The key sha (`7baaf36d`) and the manifest still match BUILD.json.
- **Fix:** Explain the 18:00 writes. Hash the scorer, builder and prompts, and record the key sha inside RESULTS.

**V4 (P2).** Challenge "zero" cases treat the original B1 alignment as truth. G2 shows that it is not. The 9.6 µm committed error therefore mixes verifier error with real residual. This is disclosed as gap 2. Keep it prominent.

## Sweden qualification (delegate; spot-checked against the cited lines)

**S1 (P1). Undisclosed change.** The v1 checks `global_shift` and `local_shift` (`visium/run_checks.py:268-279`) are not in the v2 list (`:285-296`). `SWEDEN_VALIDATION.md:62-64` names only three v2 changes. The stain global shift has a median of 50 µm and a max of 106 µm, and 19 of 25 sections are above 25 µm. It was moved to "diagnostic" without a statement.

**S2 (P1). Unrecorded v3 rule.**
- The v3 fiducial rule (`geometry.py:339-354`) relaxed the rule after v2 failed 11 sections.
- Its results are stored inside the `"v2"` block. No test covers it.
- 4 of the 9 local-fiducial passes (09, 22, 23, 24) exist only under v3.
- The rationale "glass 40–50" is wrong. The actual range is 28.5–55.6.

**S3 (P1). Blinding key location.** The key is at `local/phase2/s05/sweden_review/overlay_key.json`, beside the overlays and not under `private/`. The codes come from a fixed seed in public code (`s05/sweden/overlays.py`).

**S4 (P1). Overreach.**
- "Within about 12 µm globally" is a frame-to-fiducial offset. It is not H&E-to-tissue registration.
- 0 of 150 reviews are done, and no section passes every check.
- "External qualification" is not defined anywhere.
- **Fix:** Downgrade to "slide geometry checked; tissue registration unqualified".

**S5 (P2).** Sweden exclusion in `audit/frame.py:69` fails open if `local/phase2/b1-s01/manifest.json` is missing. No s06 selection code imports visium outputs (grep clean).

## Human UI and statistics (status of early.md fixes)

Delegate table, from the current code. Items I re-checked are marked.

| early.md # | Status |
|---|---|
| 2, 3, 4, 7, 8, 12a, 12b, 16, 17, 18, 19, 21, 23 | FIXED |
| 1, 5, 11, 12c, 12d, 12e, 15, 20, 24 | PARTIAL |
| 6, 10, 12f, 13, 14, 22 | OPEN |

- **U1 (P1, #6 OPEN).** `local/phase2/s06/audit/private/` sits inside the reviewer tree. It holds `key_full.json`, `key_reduced.json`, `second_link.json` (new), `seed_*.txt` and `sentinels*`. This blocks any human start. Re-checked by listing the folder.
- **U2 (P1, #24 PARTIAL).** The census can still open before any reduced answer exists, through the census-only path.
- **U3 (P1, #15 PARTIAL).** Extension non-pass now gives CONFLICT, but the shortcut status still uses random and escalation items only. The 210 count is not reported from code.
- **U4 (P2).** #10: `coords_reliable` is not gated, and REPORT_V2 still says the coordinates "count as reliable". #22: seed 20261222 is in source. #12d: `--skip-tutorial` is behind `DEV_ENV=1` only. #12f: there is no click-to-µm test. #20: there is no file-versus-`summary()` test.
- **Statistics.** These limits still hold:
  - The 16/360 bound needs perfect detection. At sensitivity 0.95, the 7-draw miss is 6.26%.
  - It covers the selected landmarks only, not the tissue.
  - G2 makes the zero-failure branch unlikely. Report the reduced stage as an estimate of the failure burden, never as clearance.

## Priorities for the coordinator

1. V1: change the wording in REPORT_V2 and decision row E.
2. G1, G6: soften "smooth warp", and separate TMA5 from B1 in the disease table.
3. U1: move the keys before any human session.
4. G2: put the predicted failure burden into HUMAN_AUDIT_DESIGN before review.
5. G3: add the P2 null.
6. S1–S4: disclose and record the threshold changes, and downgrade the Sweden verdict.
7. V3: explain the 18:00 writes, and hash the scorer, builder and prompts.

## Not covered

- I did not view rendered overlays or images.
- I did not open the answer keys or `visium/private/`.
- I did not run the unit tests.
- The P2 null (G3) was not computed. It needs H&E detections, which are not saved.
