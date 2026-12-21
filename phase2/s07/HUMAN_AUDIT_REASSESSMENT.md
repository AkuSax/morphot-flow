# s07 H: reassessment of the s06 reduced human audit

Status on 2026-12-21: complete as a reassessment. The audit verdict does not change. It stays **INCONCLUSIVE**.

## Executive verification after review

We reran the comparison after enforcing the s06 vote contrast rule. The nearest-window counts did not change. The table below uses only the window that contains the landmark. Use this table for local claims. The later six-of-six result includes a substitution 176 µm away.

| Containing 100 µm window | Pass | Fail | Unusable | Unresolved |
|---|---:|---:|---:|---:|
| Above 5 µm | 3 | 5 | 5 | 2 |
| At most 5 µm | 24 | 0 | 2 | 10 |
| No qualifying window | 6 | 1 | 1 | 1 |

These are post hoc associations. The two readings use the same H&E. Fisher tests below ignore clustering and multiple comparisons. Do not use them as confirmatory tests. The audit covers other ILD as well as primary and candidate samples. Four of the six failures concern primary diagnoses.

This document reads the saved audit. It adds no review and changes no s06 file. Everything after section 2 is post hoc. Nothing after section 2 is pre-registered evidence.

## 1. Inputs and integrity

- The inputs are the reduced events (68 of 68 answered, 71 events) and the private key. The scorer is `phase2/s06/audit/score.py`. The script calls `score()` in memory only, so the s06 `score.json` stays unchanged.
- The script replays the seed and the s06 build RNG, and it gets the same 60 random overlays. The seed hash and the queue hash match the s06 receipt. Each sample has 2 random items. The answered items are equal to the key.
- The s07 classes are equal to the s06 scorer classes for every role. A test checks this.
- `results/receipt.json` gives the hashes of all inputs, the code and the outputs.

## 2. Counts (pre-registered classes, random stratum, n = 60)

| Class | n | Rate | Exact 95% (CP) | Stratified design 95% | Donor bootstrap 95% | Frame total of 360 (SRS approx.) |
|---|---|---|---|---|---|---|
| pass | 33 | 0.55 | 0.42–0.68 | 0.47–0.63 | 0.41–0.69 | 154–240 |
| fail (> 5 µm) | 6 | 0.10 | 0.04–0.21 | 0.03–0.17 | 0.03–0.18 | 16–70 |
| unusable | 8 | 0.13 | 0.06–0.25 | 0.06–0.21 | 0.05–0.23 | 24–85 |
| unresolved | 13 | 0.22 | 0.12–0.34 | 0.13–0.31 | 0.12–0.32 | 47–119 |
| nonpass (fail + unusable) | 14 | 0.23 | 0.13–0.36 | 0.13–0.34 | 0.14–0.34 | 51–125 |

- Repeats: 1 pass, 1 unusable, 2 unresolved. Sentinels: 0 pass, 3 unusable, 1 unresolved.
- The s06 rules give the same results: reliability fails because of repeat disagreement (2 of 4) and an unresolved rate of 21.7%, above 20%. There are 3 conflicts. R2 sends the full original cohort to review: 25 samples are pending full review and 2 need 2 more items each. All 30 original gates are NOT_EVALUATED. No zero-failure bound applies.

**Unknowns are kept.** The 13 unresolved items are neither pass nor fail. Bounds with the 13 counted at each extreme:

| Rate | Unresolved counted as pass | Unresolved counted as nonpass | Widest exact 95% |
|---|---|---|---|
| fail | 0.10 | 0.32 | 0.04–0.45 |
| nonpass | 0.23 | 0.45 | 0.13–0.58 |
| pass | 0.55 | 0.77 | 0.42–0.87 |

Of the 13 unresolved items, 12 are "uncertain" without a flag. 9 of them have both clicks. 2 of those 9 are more than 5 µm apart.

Clustering: the 6 fails occur in 6 samples (1 fail each) and 5 donors. One donor has a fail in both of its samples. 13 of 30 samples have a nonpass, and 1 sample has 2. 13 samples have 2 passes. 6 samples have no measurement.

## 3. Selection

- The landmarks are isolated transcript nuclei: at least 20 nuclear transcripts, the nearest other centroid at least 15 µm away, and at least 20 µm inside the extent. They are ordered by cell id, and 12 are evenly spaced per sample. The audit draws 2 of those 12. The claims therefore cover the 360 rendered overlays. They do not cover random tissue.
- The landmarks sit in sparser tissue than the field average. The landmark's own tile has a median of 40 matched pairs, against a per-sample median tile of 48. 9 of 60 landmarks have no confident P2 tile of their own; the script uses the nearest tile (median distance 46 µm, maximum 176 µm).
- The adversarial review projected 15.6 landmarks above 5 µm. The landmarks themselves agree with it: 16 of 60 have a local field above 5 µm. The human result was 6 fails, 14 nonpass, and at most 27 with unresolved.

## 4. Centring

- The transcript cluster sits at the panel centre by construction. The transcript clicks have a median of 0.26 µm from the centre, and 45 of 48 are within 2 µm. The measurement therefore depends almost fully on the H&E click.
- H&E clicks have a median of 2.2 µm from the centre. For the 6 fails they are 6.1–12.8 µm from the centre, and the transcript clicks stay within 1.9 µm.
- 12.5% of usable answers are anchored (both clicks within 0.5 µm of the centre), below the 50% limit. The anchoring check passes. It cannot show whether the reviewer picked the right nucleus.
- The 30 µm window and the 15 µm isolation rule limit measurable shifts to about 15 µm. The largest measured fail is 12.9 µm. Larger errors probably appear as "unusable".

## 5. Reliability controls

- The sentinels caught 4 of 4, but none as a measured fail. The displaced sentinels got "uncertain" and "unusable". The mismatched sentinels got "unusable" twice. So the sentinels show that the reviewer refuses shifted pairs. They do not show that the reviewer localizes a shift correctly.
- Both repeat disagreements are pass → uncertain. No repeat changed between pass and fail. For the measured repeats, the distance changed by at most 0.18 µm.
- Speed: the median active time is 9 s per item. By thirds of the random items it is 21.8, 6.6 and 8.4 s. The design expected 40–60 s. Fails go down by third (3, 2, 1) and unusable goes up (1, 3, 4). This is compatible with fatigue or a criterion shift. The data cannot separate the two.
- The session spans 13.7 h with 1 break longer than 30 min. 3 items were revised; 1 revision changed class.
- Inter-rater agreement cannot be measured: there is one reviewer, and Se is unknown.

## 6. Measurability

- 48 of 60 random items have two valid clicks (0.80; exact 95% 0.68–0.89).
- Measurability is about equal across density terciles (16/21, 17/19, 15/20).
- Unusable items concentrate in TMA3 (5 of 8 TMA3 random items). Unusable items are more frequent where the local field is above 5 µm: 5 of 16, against 3 of 44 elsewhere (Fisher p = 0.026). So some "unusable" answers probably hide misregistration.

## 7. Post hoc links to s06 fields, donor, slide, disease and density

The fields come from s06 geometry (the P2 vote field, computed before the review), the s06 machine screen and the s06 vision pilot. The reviewer did not see them. The links are exploratory: the cells are small and there is no multiplicity control.

| Link | Finding |
|---|---|
| Local P2 field > 5 µm | 6 of 6 fails, 3 of 33 passes. Fisher p = 2.6e-5 (fail vs pass); 6e-6 (nonpass vs pass). No fail where the field is ≤ 5 µm (30 of 30 measured pass). |
| Field magnitude | fails: median 8.5 µm (6.4–11.1); passes: median 1.6 µm. |
| Vector agreement | For the 6 fails, the human H&E − transcript vector follows the field: cosine median 0.99 (0.78–1.00), difference median 2.2 µm (0.6–4.6). One fail uses a tile 176 µm away. |
| Sample geometry flag | Flag fail: 5 fails of 32 items; insufficient + fail: 1 of 10; flag pass: 0 of 18. |
| Slide | TMA1 3, TMA2 2, TMA3 0 (5 unusable), TMA4 1, TMA5 0 fails. |
| Disease | IPF 2/24, Control 2/18, other ILD 2/18 fails. Primary 4/42, non-primary 2/18. |
| Density (pairs ≤ 50 µm, terciles) | fails 2 / 3 / 1 (low / mid / high). No trend. |
| Donor | 5 donors; one donor has fails in both of its samples. |
| Machine screen (s06 verify) | It abstains on 39 of 60, and those 39 include 5 fails. Of its ≤ 5 µm calls, 0 of 17 are fails. Of its > 5 µm calls, 1 of 4 is a fail. The verifier failed its own challenge, so this link is weak. |
| Vision pilot v1 | 8 random items were reused in altered conditions (1 G, 4 M, 2 C, 1 D). This is not interpretable. Vision v2 has no overlap. |

Interpretation, as a hypothesis only: the human fails and the automated local field agree in place, size and direction. This suggests real local misregistration in B1 (TMA1–3), not reviewer noise. It is convergent evidence, not ground truth: both methods compare H&E nuclei with transcript nuclei from the same images, and P2 has no null. The G2 projection gives 15.6 above 5 µm; the humans gave 6 fails. That is too few for the projection (P = 0.0004 under independence). But 5 unusable and 2 unresolved items also sit on fields above 5 µm, so the human data do not contradict the projection once those items count.

## 8. Gaps and unknowns

- Reliability failed. A trained second reviewer and expert adjudication of the 13 unresolved items are still necessary. Nothing here replaces them.
- The ground truth for each landmark is unknown. Se for each reviewer is unknown. The sentinels do not test localization.
- The meaning of "unusable" is unknown: tissue quality or shift. Re-rendering with a larger window or random crop offsets would test this.
- There is no true nuclear density. The density proxy counts matched nucleus pairs, which depend on registration.
- P2 has no null (s06 G3). The field magnitudes are not validated TRE.
- The finite-frame totals use an SRS hypergeometric approximation. The design is stratified.
- The s06 escalation (25 samples full, 2 samples +2) is not done. This task did no new reviews.
- The time zones in the events are UTC. The analysis assumed no clock problems.

## 9. Files and reproduction

- Code: `phase2/s07/human/reassess.py`, `stats.py`, `test_reassess.py` (17 tests).
- Shareable results: `phase2/s07/human/results/aggregate.json`, `receipt.json`, `run_log.txt`. These files contain no item, sample, donor or file identifiers, and a leak check enforces this.
- Private (git-ignored): `local/phase2/s07/human/items.json`, `samples.json`, `run.log`, `test.log`. They hold the mappings and judgments.

```
python -B -m phase2.s07.human.reassess
python -B -m unittest phase2.s07.human.test_reassess
```
