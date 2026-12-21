# I-B: Strongest case against relaxing the registration gate now

Scope: read-only review of repository documents. No audit responses, keys, seeds or outcomes were opened. Paths are relative to `morphot_flow`. "(mine)" marks my calculations.

Position: keep 5 µm and 10 of 12. Any change needs a prospective amendment, then re-registration or prespecified exceptions.

Key facts: 4 of 24 B1 samples pass the local screen, and all 7 B1 controls fail (`phase2/s06/AUTOMATED_VERIFICATION.md:14-17`). The human audit is incomplete (`phase2/s06/HUMAN_AUDIT_DESIGN.md:3`).

## 1. Forking paths

- The gate is fixed in `phase2/s06/CONTRACT_S06.md:3`. Automated flags were fixed before the run (`AUTOMATED_VERIFICATION.md:57`). The estimator changed after the B07 pilot (`:198`). The field model and "agreed" view were added later (`:223`). No flag changed, but the screen was adjusted during the run.
- Relaxing the gate now would choose the criterion from the failure pattern it is meant to test. That is post hoc. `phase2/DECISIONS_2026-12-20.md:16` allows margin changes only before outcomes open, and labels later changes post hoc.
- A prospective change needs three things. First, a signed, dated amendment before any new human answer is read. Second, a rationale from independent precision data. `phase2/s06/LITERATURE_REVIEW.md:17` calls 5 µm and 10/12 "design choices". Third, testing on new landmarks and new checkpoints.

## 2. Is registration error neutral for the contrast?

Not shown.

- Atlas mixtures have no spatial alignment (`phase2/EXPERIMENT.md:50`). Only the paired arm's basis fits noisy paired labels (`:36`, `:39-44`). Error therefore enters the two arms unequally.
- Shared test truth attenuates PCC in both arms, but not necessarily equally. A rank-16 basis smooths labels, and smooth predictions may tolerate shifts better. This is my hypothesis. The atlas arm could gain for reasons unrelated to biology.
- Scale (mine): 5 µm is 9.2% of a 54.4 µm tile (`phase2/s06/EXISTING_REGISTRATION_AUDIT.md:18`).

## 3. Diagnosis-correlated failure and restriction

- Pass counts: IPF 7 of 12, controls 1 of 9, other ILD 1 of 9 (`AUTOMATED_VERIFICATION.md:170-174`). In B1 alone: 3 of 8 IPF, 0 of 7 controls.
- Hypergeometric (mine): P(no control among 3 passes of 15 primary) = C(8,3)/C(15,3) = 56/455 = 0.12.
- Mean share of tiles above 5 µm (mine, from `AUTOMATED_VERIFICATION.md:116-145`): controls 33.1%, IPF 28.1%, other ILD 34.6%. The burden gap is small, so the flag gap depends on the threshold.
- Restriction (mine): all 30 samples average 26.0%. The 9 passing samples average 1.4%. The passing set holds 7 IPF, 1 control and 1 other ILD. It has no TMA2 or TMA3 samples (`:18`). A result on this set would describe mostly IPF.
- Donors: 8 IPF samples map to 7 donors, and 7 control samples to 6 (`phase2/s06/EXISTING_REGISTRATION_AUDIT.md:7`). Excluding flagged samples would remove the control group (`AUTOMATED_VERIFICATION.md:233`).

## 4. Leakage

- Do not tune a warp to audit landmarks (`phase2/s06/REGISTRATION_DECISION.md:24`). Relaxing the gate after reading the 60 random items, then rescoring them, uses those items twice.
- RNA in alignment: nuclei are transcript centroids (`AUTOMATED_VERIFICATION.md:35`). P2 and P3 use them (`:42`, `:48`). The same transcripts give training labels. Candidate selection filters by point counts (`EXISTING_REGISTRATION_AUDIT.md:22`). Gene identity is not kept, but alignment error is linked to RNA density. `EXPERIMENT.md:51` forbids using RNA to assign test cells. `CONTRACT_S06.md:5` allows only pooled geometry.
- Human side: the key sits under the same account (`phase2/s06/REMEDIATION.md:14`). Centre anchoring is possible (`HUMAN_AUDIT_DESIGN.md:138`). Two clicks at (15,15) score zero on every pair (`EXISTING_REGISTRATION_AUDIT.md:24`).

## 5. What "provenance only" cannot show

- Hashes show that files are unchanged, not that alignment is correct (`AUTOMATED_VERIFICATION.md:33`).
- The study's local warp is unknown (`EXISTING_REGISTRATION_AUDIT.md:14`).
- Provenance does not establish donor identity or atlas independence (`phase2/DONOR_REVIEW.md:50`).
- Fit and check share one stain signal (`EXISTING_REGISTRATION_AUDIT.md:16`), so their agreement is not independence (`AUTOMATED_VERIFICATION.md:24`).

## Options

- **Keep strict.** This is the safest path. Most B1 samples will not pass. The path then runs to escalation (`HUMAN_AUDIT_DESIGN.md:160-162`).
- **Re-register from raw images with new checkpoints.** Verify on separate regions (`REGISTRATION_DECISION.md:24`). Never tune to the old audit landmarks.
- **Expert exceptions.** Acceptable only if the rules are fixed in advance. Targeted cases stay outside the random rate (`HUMAN_AUDIT_DESIGN.md:124`, `:127`).

## Smallest credible confirmation before any relaxation

1. A signed, dated amendment that states the new threshold and its rationale, written before any new answer is read.
2. All 12 fresh landmarks reviewed for each sample included. Two per sample cannot clear a sample. A sample with 3 bad marks escapes 2 draws with probability 36/66 = 0.55 (mine; `HUMAN_AUDIT_DESIGN.md:58`).
3. A second, blinded reader on the same items, with agreement measured (`:129`). The reliability rules must pass (`:86-89`).
4. Independent reference marks for the unchanged pairs (`REGISTRATION_DECISION.md:24`).

Cost (mine): 30 samples × 12 = 360 items per reader, close to the 364-item full queue (`HUMAN_AUDIT_DESIGN.md:29`).

## Weakest points of this case

- The B1 diagnosis association is weak (p ≈ 0.12, mine). The burden gap is small. The "controls fail" claim depends on the threshold.
- The 5 µm gate may be lenient. Same-section HyReCo error is 0.9–2.3 µm (`LITERATURE_REVIEW.md:16`). My case rests on process, not on strictness.
- No ground-truth landmark TRE exists (`AUTOMATED_VERIFICATION.md:220`). Every automated number is a proxy.
- The failure forecast (about 14 of 24 B1 samples; `phase2/s06/ADVERSARIAL_REVIEW.md:45-50`) is unverified.
- TMA5 and B1 differ in pipeline as well as slide (`ADVERSARIAL_REVIEW.md:66-73`). I did not separate these effects.
- Burden figures use rounded values and count samples, not donors. Reviewer sensitivity is unknown.
