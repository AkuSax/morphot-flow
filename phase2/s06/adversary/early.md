# s06 adversarial review: early findings

Date: 2026-12-20. This review is read-only, except for this folder. It made no human annotations, uploads, costs, training or Git changes, and it opened no outcomes. All probes used in-memory or scratch fixtures. I did not wait for the full-field geometry runs. Haiku 5.5 (medium effort) delegates checked vision v1, the human app, and audit/extension. The vision v2 delegate declined, so I did v2 myself. I re-verified each delegate finding that is included below.

Tests: `.\run.ps1 python -B -m unittest phase2.s06.adversary.test_adversary`. The 5 tests pass. They pin the sign conventions, the specificity weakness and the hypergeometric numbers.

Priorities:
- **P0:** invalidates a stated conclusion or permits an unsafe use.
- **P1:** material.
- **P2:** minor.

## P0

1. **v2 gate truth is contaminated, so the reason for the NO-GO is unsupported.**
   - **Finding:** R4 assumes that the 20 S items (same-frame source overlays) are true positives. The build excluded only samples with a nonzero *global* peak, not per-landmark residuals.
   - **Counterexample:** I joined each S base overlay to its independent dominant-blob estimate in `local_screen/machine.json`. Luna rejects the S items with a screen distance above 5 µm and accepts those below it: match&≤5 = 8, match&>5 = 1, no_match&>5 = 7, no_match&≤5 = 1 (Fisher p = 0.003). Haiku has 9 / 1 / 3 / 0. Haiku's uncertain answers fall on >5 µm items in 6 of 7 cases. V15, V18 and V48 have screen distances of 7.5, 12.5 and 7.6 µm.
   - **Effect on the gates:** Luna fails gate T **only** on R4. If the bases with a screen distance ≤5 are kept (post hoc, illustration only), S acceptance is 8/10 for Luna and 9/10 for Haiku.
   - **D items:** the D labels have the same problem. The effective separation is |r − d|. V07 and V40 are nominal D6 items, but their effective separation is about 3 µm. Both are counted as Haiku false accepts under R5. V04, V10, V13 and V34 are nominal D3/D4 items with an effective separation of 7–20 µm.
   - **Caveats:** many screen estimates have quality below 0.2, and the screen used the 30 µm source frame. The two methods can also react to the same visual cue. This result is not proof of misregistration.
   - **Fix:** restate `REPORT_V2.md` as "inconclusive: positives not validated", not "models fail". Keep the NO-GO for any use. Send all S and D bases with a screen distance above 5 µm to the human landmark audit as targeted items. Treat this result as an early warning about the B1 local residuals themselves.

2. **The specificity check does not detect material shifts.**
   - **Counterexample:** I shifted the spatial panel in memory on the real 360 overlays and reran the `specificity.py` scoring. The native-above-mismatch result held for 29 of 30 samples at 0 µm, 26/30 at 5 µm, 23/30 at 7 µm and 19/30 at 10 µm. The wins were 3089, 2449, 2261 and 2074 of 3960.
   - **Effect:** `status.json` stores `native_above_mismatch: true` next to `human_gate`. A reader can take it as alignment evidence, but it is consistent with shifts of 5–10 µm.
   - **Fix:** rename the field (for example `coarse_dependence`). Add the shift curve to `LOCAL_TESTS.md`. Never use the field as a screen.

## P1

3. **Sign in `status.json`.** `shift_xy_um` comes from `corr.npy`, where a peak at d means H&E = spatial + d, so the value is **H&E − spatial**. The contract and `screen.py` use spatial − H&E. The TMA5 rows (`residual_um`) are written to the same field. The test `test_b1_grid_peak_is_he_minus_spatial` shows the flip. Fix: negate the value or rename the field, and state the convention.
4. **v1 scorer changed after the raw output arrived.** `vision/score_pilot.py` mtime is 17:13:08. The FREEZE time is 17:11:19 and the Haiku `raw.jsonl` time is 17:12:48. FREEZE does not hash the scorer, and the thresholds are in the scorer. The current thresholds match `PILOT_CRITERIA.md`, but I cannot verify the edit. Fix: state this in `VISION_MODEL_EVALUATION.md`. Hash scorers in every future freeze, as v2 did.
5. **v1 P2 failure rests on mislabelled M items.** All 5 Haiku false accepts are M items, and M had the same-offset defect. The doc still calls the 4 shared M accepts "a shared failure mode". Fix: say that M is uninterpretable and that the v1 NO-GO rests on D and on v2.
6. **App: the key can be read beside the queue.** `audit/build.py` writes `private/key_*.json`, `seed_*.txt` and `sentinels.json` under `local/phase2/s06/audit/`, which the reviewer can read. The `guard_path` check limits only the app. Fix: move these files outside the reviewer tree, or restrict the ACL, before any human starts.
7. **App: the queue is not checked at launch.** `load_queue` (`ui/session.py:179`) does not check the sha256 against `build_receipt.json`, the item count (68 or 364), or the prerequisite for escalation or extension. `check_ui.py` does these checks, but `audit.ps1` does not call it. A delegate probe loaded a 3-item queue. Fix: check the sha, the count and the mode gate inside `load_queue`.
8. **App: a crash during a revision loses the earlier answer.** `submit()` (`ui/session.py:660-675`) appends `retract` before the new `submit`. A crash between the two writes leaves no live answer. Fix: do not write the retract, because `replay` already replaces on submit.

## P2

9. **Haematoxylin coefficients.** `verify.py` uses (1.88, −0.07, −1.14). The H column of the Ruifrok `hed_from_rgb` is (1.88, −0.07, −0.60). The effect is a scale of about 0.84 on pure H and more eosin rejection, so the results stay H-selective. Fix: correct the value or document it.
10. **v1 `coords_reliable` is true for Haiku while `pilot_pass` is false**, and the v2 report says the coordinates "count as reliable". Fix: gate the flag on the pilot passing, or call it descriptive.
11. **v1 parsing.** A duplicate `file` line overwrites the earlier one without notice. Invalid verdicts become abstentions with no count, and a `null` line crashes the parser. Fix: count duplicate, invalid and unknown lines.
12. **App details.**
    - Ctrl+Z on an earlier item retracts a different item (the stack top).
    - There is no single-instance lock.
    - An unterminated final line is accepted, then truncated by the next append.
    - `--skip-tutorial` is one flag away.
    - Repeat items are byte-identical copies, so a reviewer can match them by hash.
    - No test drives a click through `canvas_to_um` to µm.
13. **Geometry P2 contrast rule (method only, runs not read).** In `stress.json` the confident count equals the returned count in every row. Random fields give 133/144 confident tiles, and a 15 µm shift gives a median dx of 0.55 µm. The magnitude flags still catch these cases, but the "tile coverage ≥ 50%" insufficiency rule cannot fire. Fix: base coverage on the 30 µm null control, not on contrast.
14. **v2 repeated tissue.** Each transcript panel appears in its own S item and in another base's M item. Cross-item matching could reveal M. This does not change the failed verdicts, but a future pass would be suspect.

## Checked and clean

- `screen.py` and `LOCAL_TESTS.md` numbers: 125/360 resolved, 81 ≤5 µm, the percentiles, 42/50 IPF, 20/39 Control and 19/36 Other ILD.
- `verify.estimate` axes and sign: spatial − H&E.
- The µm scale `(1−4/h)·0.1` in `verify.panels`.
- `specificity.json` totals: 3089/3960, 29/30 samples, B15.
- `sensitivity.py` miss formula, and the claim 36/792 = 4.55%. At 80% sensitivity, 7 draws miss more than 5%.
- v1 recomputed scores and hashes. The v1 key location is consistent with the doc ("outside the repository until judgments were in"). I rejected the delegate's claim on this point.
- v2: the D signs, the S/D/M offsets, and the claim "R4 fails even without V15/V18/V48".
- App: no feedback or pass/fail leaks to the reviewer, the click↔µm transforms are exact inverses, and the answer rules are enforced. The 46 UI tests pass.

## Audit sampling, statistics and extension

A Haiku delegate did these checks, and I re-read the code for each item below. The 29 audit tests pass.

**P1**

15. **The extension never blocks the verdict.**
    - `sample_status` (`audit/score.py:188-210`) sets the shortcut status from the `random` and `escalation` roles only.
    - A delegate probe answered all 150 extension items FAIL. The verdict stayed "REDUCED AUDIT CLEAN".
    - The rule "any failure, ambiguity or flag blocks the shortcut" exists only in `EXTENSION.md`.
    - Fix: a failure, unresolved answer or flag on any extension item blocks the shortcut. Report the 210 count from code.
16. **Prepare does not need the amendment.** `extension.py:26-36` checks only the verdict prefix. Fix: require an amendment ID and hash.
17. **Revisions are invisible.** `live_submissions` (`audit/score.py:51-71`) keeps the last submit. Revision is allowed and no key is shown, so this is not an unblinding path. But a FAIL then PASS on one item scores clean with no record. Fix: count and report revisions and retracts per item, and send revised items to adjudication.
18. **The 7-draw guarantee is fragile.**
    - `miss(3,7,s)` is 4.55% at s = 1, 6.26% at s = 0.95 and 8.22% at s = 0.9.
    - `EXTENSION.md` names only the failure at 80%.
    - Fix: state that the guarantee needs sensitivity close to 1, and that it fails at 95%.
19. **Sweden exclusion is not asserted in the audit code** (`audit/frame.py`). It holds only because the frame inputs are B1 and TMA5. Fix: assert it against an explicit donor list.
20. **`audit/results/bounds.json` is stale.** It has `reviewer_sensitivity_adjusted`, but `bounds.py` now writes `imperfect_reviewer_exact`. Fix: regenerate it, and add a test that compares the file with `summary()`.

**P2**

21. **Non-finite coordinates.**
    - `outcome()` computes `NaN > 5` as False, so a NaN distance is classed `pass`.
    - It is reachable only if a NaN reaches `events.jsonl`.
    - Fix: use `not (d <= 5)`, and treat non-finite values as unresolved.
22. **The extension has no reliability controls.** The seed 20261222 is in committed source. The stage-2 queue has no sentinels or repeats. Fix: commit only a hash of the seed, and add controls.
23. **Targeted items enter the per-sample 10-of-12 count.** `sample_status` uses every `per_code` entry, but the docs say targeted items are separate. Fix: count targeted items separately.
24. **The census can be answered before the reduced stage.** Score ordering uses mode rank, not `t_submit`. Fix: block the census until the reduced stage is complete.

**Clean:**
- The hypergeometric values and the rows in `extension.json`.
- The 2 + 5 draws are equal to a uniform 7-of-12 draw. The totals are 60 + 150 = 210, with no overlap.
- The worst case is exactly 3 bad landmarks.
- The joint-error argument holds for a fixed design.
- Unresolved and flagged answers are never a pass.
- Repeats and sentinels are excluded.
- Draws are without replacement.
- Distances are in µm, with the correct 15 µm centre.
- Queues carry no identifiers.

## Not covered

I did not read the full-field geometry results, because the runs are ongoing.
