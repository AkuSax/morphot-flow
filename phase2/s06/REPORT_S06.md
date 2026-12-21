# MorphOT Phase 2 s06 registration report

December 21, 2026. Baseline 6bef603.

**Keep full feature extraction and biological experiments closed.** The data support broad correspondence in many images. They do not establish accurate local registration across the proposed cohort. No biological outcome contributed to this decision.

## Executive findings

- Original Xenium. Three of the 15 primary samples meet the local diagnostic criteria. All seven control samples trigger flags. Across the 24 original samples, four meet the criteria. Median whole-image offsets conceal local discrepancies. Dropping flagged samples would destroy the intended comparison.
- TMA5. Five of six candidates meet the local criteria. One new control has a 6.25 µm 95th percentile outside the fitting region. All six origins remain provisional. The 19-donor comparison needs both new controls.
- Agreement. Local nuclear voting and stain correlation give a median window disagreement of 0.50 µm across primary sample medians. They share input signals. Misidentification, artifacts and deformation can produce spatially consistent results. We cannot attribute them to one cause. Independent target registration error remains unknown.
- Synthetic challenge. The automated overlay verifier abstained on 2,306 of 2,460 cases. It accepted 8 of 936 clearly incorrect cases. It resolved 29 of 810 eligible shift pairs. Its low false acceptance rate reflects low coverage. Neither the challenge nor shifted points establish the accuracy of native images.
- AI vision. Claude Haiku 5.5 and GPT 6 Luna each saw 32 first-pilot and 60 second-pilot presentations. All receipt codes matched. The second pilot used 20 distinct new base overlays. Haiku rejected 3 of 8 nominal 6–7 µm shifts. Luna rejected 6 of 8. They rejected 7 and 16 of 20 independently mismatched pairs. They accepted 10 and 9 of 20 unaltered pairs. Original errors are unknown. These counts cannot establish absolute accuracy. We stopped before scaling.
- Sweden. We counted 19 IPF sections from four donors and six control sections from four donors. The 25 sections have 124,800 spots and 101,907 tissue spots. All 150 crop renders agree with the stored coordinates. No section met all checks. Keep Sweden outside model selection. Defer scoring and the separate 25-overview plus 84-crop review.
- Human work. Complete the initial blinded audit only. It has 60 random overlays and eight reliability checks. Eight practice items precede it. At the last status check six of 68 review items had saved responses. These records have no verified reviewer identity. No automated output entered the human logs. At 40–60 seconds per item, 62 more take about 41–62 minutes. The app estimates time from actual pace.

## Decision and next action

See [decisions A through J](REGISTRATION_DECISION.md) and the [30 sample records](SAMPLE_STATUS.md). Finish the independent random audit before any targeted cases. Use [reviewer instructions](HUMAN_INSTRUCTIONS.md). Keep reference answers, model decisions and diagnostic flags away from the reviewer. The selected landmarks do not represent every tissue region.

The 60-item design is the smallest tested equal allocation that permits an upper bound below 5% after zero observed failures. The one-sided 95% bound is 16 of 360 under perfect detection. At 80% independent detection it is 20 of 360. No sensitivity estimate exists for this reviewer. A sample with three bad landmarks has a 54.5% chance to escape two draws. No clean result authorizes a sample or waives the original gate.

Pause after this audit. Evaluate repeat consistency and conflicts. Use an independent microscopy reviewer for difficult regions. Seek pathological review for tissue interpretation. Establish independent landmarks before any local correction. Preserve the source transforms. Require new spatially separate verification regions after any refit. Do not use performance on RNA prediction to change registration criteria.

## Evidence map

- [Contract](CONTRACT_S06.md), [baseline](EXISTING_REGISTRATION_AUDIT.md), [literature](LITERATURE_REVIEW.md)
- [Full fields](AUTOMATED_VERIFICATION.md), [local screens](LOCAL_TESTS.md), [cohort counts](cohorts.json), [spatial coherence](coherence.json)
- [Challenge](SYNTHETIC_CHALLENGE.md), [pilot](VISION_MODEL_EVALUATION.md), [corrected pilot](vision2/REPORT_V2.md)
- [Audit](HUMAN_AUDIT_DESIGN.md), [Sweden](SWEDEN_VALIDATION.md), [independent review](ADVERSARIAL_REVIEW.md), [review responses](REMEDIATION.md)

## Reproduction

Use the repository root and the existing private caches. These checks never submit answers. Do not regenerate a live queue. The geometry driver resumes completed samples. Review the scripts before using a different cache. The optional restore module checks missing public supplements against the historical VM hashes.

    .\run.ps1 python -m phase2.s05.check_transforms
    .\run.ps1 python -m phase2.s05.review_status
    .\run.ps1 python -m phase2.s06.screen
    .\run.ps1 python -m phase2.s06.specificity
    .\run.ps1 python -m phase2.s06.status
    .\run.ps1 python -m phase2.s06.geometry.run all --jobs 1
    .\run.ps1 python -m phase2.s06.geometry.run summarize
    .\run.ps1 python -m phase2.s06.geometry.field_model
    .\run.ps1 python -m phase2.s06.coherence
    .\run.ps1 python -m phase2.s06.cohorts
    .\run.ps1 python -m phase2.s06.stress
    .\run.ps1 python -m phase2.s06.pair_null
    .\run.ps1 python -m phase2.s06.challenge_b1
    .\run.ps1 python -m phase2.s06.resolution
    .\run.ps1 python -m phase2.s06.check_vision
    .\run.ps1 python -m phase2.s06.sensitivity
    .\run.ps1 python -m phase2.s06.audit.bounds

Use each workstream report for its generation commands. The vision receipts verify recorded judgments. A rerun with new model sessions would be a new experiment. See release.json for the post-review inventory. Keep private mappings and images outside Git.

## Test record

The final focused run covered 251 tests. It had 250 passes and one expected failure. The failure demonstrates about 0.14 µm center bias for a nearby synthetic nucleus. Do not assume exact detector centers. The hidden UI smoke check used an isolated copy. The current queue hashes matched. The count of saved responses did not change during key separation.

    .\run.ps1 python -W error -m unittest phase2.s06.test_screen phase2.s06.audit.test_audit phase2.s06.ui.test_ui phase2.s06.challenge.test_challenge phase2.s06.adversary.test_adversary phase2.s06.geometry.test_detect phase2.s06.geometry.test_fields phase2.s06.visium.test_geometry phase2.s06.visium.test_fiducials_overlays

The first broad run encountered concurrent source changes. The source replay test passed on repeat. The later full Phase 2 run had 977 tests, two failures, one skip and one expected failure. The square-panel test passed after the crop fix. The s04 historical qualification test still requires the live Git head to equal ac21b07a74117dc2382c430545ece5406fbbf928. That commit is an ancestor of the starting checkout. We did not change the test or the sealed qualification. The entire suite has not passed. The new mobile project was outside this review.

## Coordination

The executive coordinator used gpt-6.3-astra at medium effort. The scientific, engineering, vision, challenge, statistics, Swedish and independent review coordinators used claude-opus-5-5 at high effort. The primary workers used claude-haiku-5-5 at medium effort. Independent visual review also used gpt-6-luna at high effort. The catalog offered gpt-6.2-sol at medium effort. No coordinator quota switch was necessary. One secondary vision audit worker declined. Its coordinator performed the review. Public sources sufficed. No institutional login, new license, upload of unpublished material or paid API was required.
