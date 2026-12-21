# s06 reduced human audit: design

Status on December 21. The reduced review has started. The result remains incomplete.

## 1. Scope

This audit is independent human validation (category 4). It is not expert pathological validation (category 5). It does not replace the original protocol.

The original gate stays unchanged: 12 marked landmarks per sample, and at least 10 with |H&E − transcript| ≤ 5 µm. Three confirmed nonpasses already preclude success. Only a complete review can pass. Other samples get `NOT_EVALUATED`. Two marks per sample never establish 10 of 12.

## 2. Frame

| Stratum | Samples | Overlays | Notes |
|---|---|---|---|
| Original B1 (TMA1–4) | 24 | 288 | 15 primary (IPF/control), 9 other ILD |
| TMA5 candidates | 6 | 72 | all primary; transforms provisional |
| Total | 30 | 360 | 25 donors; 19 primary donors; 5 donors have 2 samples; 5 arrays |

Inputs are the frozen keys and PNGs from s01 and s05. They are only read. Their SHA-256 hashes are in [results/build_receipt.json](audit/results/build_receipt.json). `frame.check_frame` asserts that every sample is a GSE250346 accession on TMA1–5 and every donor comes from the B1 manifest or the TMA5 map, so no Swedish (S-BSST1410) section can enter.

## 3. Queues

| Mode | Items the reviewer sees | Contents |
|---|---|---|
| tutorial | 8 | practice items outside the frame, with feedback |
| reduced | **68** | 60 random (2 of 12 per sample, without replacement) + 4 blinded repeats + 4 hidden checks |
| escalation | built on demand | rules in section 6 |
| targeted | built on demand | flagged or conflicting cases from other workstreams; reported separately |
| full | **364** | all 360 + 4 different hidden checks |

- All item codes are new random codes. PNG pixels are re-encoded, so no metadata or filename survives.
- The public queue holds `item` and `png` only. Sample, donor, role and truth stay in `local/phase2/s06/coordinator_keys/` (git-ignored).
- The sampling seed is stored privately. Its SHA-256 is in the receipt. Publish the seed after the audit closes.
- Repeats appear at least 20 positions after their first copy. New builds re-encode repeats so file bytes differ (pixels identical). The current reduced queue was kept intact, so its 4 repeats are byte-identical to their first copies; blinding of repeats there relies on the reviewer not inspecting files.
- The app opens a queue only if its SHA-256 and item count match the receipt. Every follow-up queue (`escalation*`, `targeted`, and any other built by `build_followup`) is registered in the receipt when it is built.
- Order: the reduced audit cannot start once the full review has any answer. The full review opens before any reduced answer (census-only path) or after the reduced audit is finished. Every other mode opens only after the reduced audit is finished.
- One app instance per mode (lock file with the owner PID; a dead owner's lock is replaced).
- Hidden checks are TMA5 nuclei outside every evaluation window. Two are H&E shifts of 8–12 µm. Two are panels from distant nuclei. In 3 of 4 shifted checks, another nucleus sits within 4 µm of the H&E centre, so a centre-clicker fails them.
- Practice feedback labels its basis. `known_injection` items have a known alteration. `assumed_native_alignment` items do not claim a verified answer.

Expected time: tutorial about 10 min. Reduced audit 68 × 40–60 s ≈ 45–70 min. Full review about 4–6 h.

## 4. Exact bounds (one-sided 95%, finite frame, zero observed failures)

A failure is a usable answer with distance > 5 µm, or "unusable". Source: [bounds.py](audit/bounds.py), output [results/bounds.json](audit/results/bounds.json).

| Reviewed n | SRS: max failing of 360 | Stratified worst case: max failing of 360 | Binomial (infinite) | Gate-failing samples that can hide (min per-sample n) | Failing landmarks of 12 needed for 95% per-sample detection |
|---|---|---|---|---|---|
| 30 (1/sample) | 32 (8.9%) | 34 (9.4%) | 9.5% | 10 | 12 |
| 45 (1–2/sample) | 21 (5.8%) | 32 (8.9%) | 6.4% | 10 | 12 |
| **60 (2/sample)** | **16 (4.4%)** | **16 (4.4%)** | 4.9% | **4** | **9** |
| 90 (3/sample) | 10 (2.8%) | 10 (2.8%) | 3.3% | 3 | 7 |
| 120 (4/sample) | 7 (1.9%) | 7 (1.9%) | 2.5% | 2 | 6 |
| 360 (census) | 0 | 0 | 0.8% | 0 | 1 |

- SRS uses the hypergeometric distribution. The stratified worst case is an exact dynamic programme over all placements of failures across samples.
- At n = 45, the stratified worst case is no better than at n = 30. An adversary puts the failures in the 15 samples that have only one item. Do not use 45.
- "Gate-failing samples that can hide": samples with exactly 3 of 12 failing (the mildest gate failure) are each missed with probability 36/66 = 0.545 at 2 per sample. Up to 4 such samples among 30 stay compatible with 0/60.
- Cohort subsets of the 2-per-sample design: original 16 of 288; TMA5 15 of 72 (21%); primary 21 samples 16 of 252. TMA5 alone gets only a weak bound.

Imperfect reviewer (exact; each sampled failure flagged independently with probability Se; no division by Se). It agrees with the independent check in `phase2/s06/sensitivity.json` (test `test_imperfect_reviewer_exact`).

| Se | n = 60 SRS | n = 60 stratified worst | P(miss one 3-of-12 sample), n = 60 | n = 120 stratified worst |
|---|---|---|---|---|
| 1.0 | 16 | 16 | 0.545 | 7 |
| 0.9 | 18 | 18 | 0.587 | 8 |
| 0.8 | 20 | 20 | 0.629 | 9 |
| 0.7 | 23 | 24 | 0.672 | 11 |
| 0.5 | 33 | 34 | 0.761 | 16 |

Se for a non-pathologist is unknown. The 4 hidden checks give only a crude floor (section 6). Independence of reviewer misses is an assumption.

The scorer prints a bound only when all 60 random items pass. For any other result it reports counts and applies the escalation rules.

## 5. Clustering and dependence

- Landmarks in one sample share one transform. Failures are likely clustered by sample, array or donor. The landmark-level bound treats overlays as a finite frame, not as independent units. It is valid for "how many of these 360 overlays fail". It is not a per-sample guarantee.
- Every sample is examined (2 items each). A globally misregistered sample (12 of 12 failing) is detected with certainty if the reviewer is correct, and with probability 0.96 if Se = 0.8.
- Donor level: 19 primary donors, all examined. With 5 two-sample donors, donor-level claims add no independent units beyond sample level.
- The 2 landmarks were rendered from deterministic, evenly spaced candidates (s01/s05 `pick`). The random draw here selects among those 12. It does not randomize over all tissue. Claims cover the 360 rendered overlays only.

## 6. Pre-registered rules

Reliability (any failure → verdict INCONCLUSIVE; a trained second reviewer is required):

- Hidden checks: at least 3 of 4 caught per mode (caught = not a clean pass).
- Repeats: at most 1 of 4 disagree in class.
- Unresolved (Uncertain, or a flagged usable answer): at most 20% of evaluation answers.
- Centre anchoring: at most 50% of usable answers with both clicks within 0.5 µm of the panel centre.

Escalation, from the random stratum:

- R1. Any fail or unusable in a sample → review its remaining 10. Its original gate is then scored.
- R2. ≥ 2 samples with a confirmed > 5 µm failure, or ≥ 3 non-pass random items, in one cohort → full review of that cohort.
- R3. Only unresolved answers in a sample → 2 more random items of that sample. A non-pass among them promotes the sample to R1. Unresolved items always go to expert adjudication.
- Escalation runs in rounds (`escalation`, `escalationb`, …). Each round is a new blinded queue that excludes reviewed overlays.

Item classes: missing, non-finite or out-of-window (outside 0–30 µm) clicks never pass; they are unresolved. Unknown judgments are unresolved.

Conflicts block every clean verdict:

- follow-up answers that disagree with the primary answer for the same overlay;
- disagreeing repeats;
- any non-clean answer in a follow-up role other than escalation (targeted, census, extension or any later role);
- an answer whose class changed on revision (all revisions and retracts are counted and reported; same-class revisions do not block);
- reduced answers submitted after the census began.

Targeted answers never enter the per-sample 10-of-12 count.

Verdicts: INCONCLUSIVE, INCOMPLETE, CONFLICT, ESCALATE, ESCALATION RESOLVED, REDUCED AUDIT CLEAN, and FULL REVIEW COMPLETE (census path; never reported as a reduced result).

## 7. Claims

Allowed after REDUCED AUDIT CLEAN with reliability passed:

- "In a blinded, stratified random audit of 60 of 360 overlays (2 per sample, 30 samples) by one non-expert reviewer, 0 failed the 5 µm criterion. Under a worst-case placement, at most 16 of 360 overlays (4.4%) fail (one-sided 95%, assuming a correct reviewer)."
- Report the imperfect-reviewer table next to it.

Not allowed:

- That any sample meets the original 10-of-12 gate (unless all 12 were reviewed).
- Per-sample or per-donor registration quality.
- Expert or pathologist validation.
- Pooling targeted, escalation or AI-selected cases into the random-audit rate.
- Using AI or automated agreement as human evidence.

Verification bias: only the random stratum estimates the failure rate. Targeted cases selected by automated or AI flags are analysed separately. Agreement between the human and an automated verifier on the random stratum can be reported as agreement. Agreement on targeted cases cannot estimate sensitivity or specificity.

Inter-rater agreement is not measurable with one reviewer. The 4 repeats give intra-rater consistency only. A second independent reviewer on the same 60 items would allow Cohen's kappa. It is recommended for publication.

## 8. Can human review be eliminated?

- Exploratory analysis: conditionally yes, if independent computational verification meets its frozen criteria (CONTRACT_S06: ≥ 90% coverage, ≤ 5% false acceptance on material shifts and mismatches) and is reported as automated verification. The original gate then stays "not evaluated", not "passed".
- Publication quality: no. Use at least this reduced audit with passed reliability checks. Add expert adjudication of unresolved items, and preferably a second reviewer.

## 9. Known limits

- Centre anchoring: every frozen overlay centres the transcript cluster. The frozen PNGs were not re-rendered with random crop offsets, to keep the s01/s05 evidence unchanged. Original H&E inputs exist locally (`local/phase2/b1-s01/inputs/`), so a jittered re-render is possible as a separate amendment. Mitigations now: neighbour-pattern instructions, no mirrored cursor during evaluation, shifted checks with centre distractors, and the anchoring metric.
- Practice "aligned" items assume the published TMA5 alignment.
- Hidden checks come from one TMA5 sample. Pixel style may differ slightly from VM-rendered originals. The interface hides the key. A local account with project access can open it.
- Five hidden checks per mode would tighten little; 4 detect gross unreliability only.
- One reviewer. Se unknown.
- UI: Ctrl+Z without pending clicks retracts only the answer of the item on screen. Revisions write a new submit and no retract. The ETA caps pauses at 60 s.
- The private key, seed and hidden-check record sit under `local/phase2/s06/coordinator_keys/`, which a person with file access can open. The app refuses these paths, but this is procedural blinding. The coordinator handles separation (adversary item 6).

## 10. Reproduce

    .\run.ps1 python -B -m phase2.s06.audit.bounds
    .\run.ps1 python -B -m phase2.s06.audit.qc_render          # once; refuses to overwrite
    .\run.ps1 python -B -m phase2.s06.audit.build              # once; refuses to overwrite
    .\phase2\s06\ui\audit.ps1                                  # human: tutorial, then reduced
    .\run.ps1 python -B -m phase2.s06.audit.score              # after the human finishes
    .\run.ps1 python -B -m phase2.s06.audit.build escalation   # only if the score says ESCALATE
    .\run.ps1 python -B -m unittest phase2.s06.audit.test_audit phase2.s06.ui.test_ui



## Interpretation after adversarial review

The review team projected about 14 failures among 24 B1 samples if 12 independent landmark errors followed the local window frequencies. This is a stress scenario only. The selected landmarks favor isolated nuclei. Neighboring errors cluster. Do not use the projection to set an expected human answer. The current audit has started. No new rule in this section is prospective for that audit.

The clean branch requires zero nonpasses. Expect escalation and independent adjudication. Pause before expanding to a census if the local structure needs correction. Keep all current responses. A replacement image requires new blinded checkpoints. The seven-draw extension has no operational mode.

The reviewer app cannot read the separate coordinator directory. The same Windows account can access both directories. Blinding depends on the reviewer using only the app. The audit began before path separation. Obtain a fresh independent reader for a publication claim. The optional second_reader.py packet has separate opaque codes and a separate answer store. No one has received that packet. Its agreement command requires two completed queues.
