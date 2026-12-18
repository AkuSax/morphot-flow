# Phase 1 archive · use phase2/STATE.md for active work

This record describes the pre-commit state. The phase1-feasibility-audit tag preserves it.

**Verdict: TARGETED** (results/VERDICT.md, results/STAGE1.md). H1 TARGETED, H2 INCONCLUSIVE, H3 STOP for now. Development evidence only.

- EXP-002 (linear baselines): Phikon +0.064, 7 of 8 studies, p 0.023. Closed.
- **Stage 1: CONTINUE.** Over the best nonlinear composition baseline, Phikon +0.054 (7 of 8, p 0.016), ImageNet network +0.004, difference +0.050 (8 of 8, p 0.008). Locks `lock-exp003-stage1-v1.json` and `-imagenet-v1.json`; do not edit locked files.
- Doubts: with tree baselines the difference is only +0.016 (p 0.07); refitted without TENX152 the gain is +0.022, below the 0.03 bar (post hoc); settings often at the grid edge; true composition unmeasured.

**Stage 2a Step 0 done.** The retest reproduces both gate slides exactly (results/STAGE2A_RETEST.md) with **two different checkpoints**: TENX152 (HEST release 1.1.0) from CellViT-256-x40, TENX29 (release 1.0.0) from SAM-H-x40. One slide per release was tested. Under equal study weight the split is 6/8 SAM-H-x40 and 2/8 CellViT-256-x40, and that 25% carries 58% of the Stage 1 gain.

**Caution:** checkpoint choice alone moves TENX29 spot fractions to a squared correlation of 0.17 (35 um) and 0.40 (150 um), below the lowest reliability ever simulated.

**Stage 2a complete (2026-12-18), results/STAGE2A.md. Verdict: H1 TARGETED but restated, H2 INCONCLUSIVE, H3 STOP (D041).** The paired Phikon-minus-ImageNet contrast is the defensible estimand (+0.0165 to +0.0217 across all three forced baseline families, tightest under the strongest); the single-arm "beyond composition" claim is not robust (+0.0230 to +0.0359) and nothing here bounds how much of Stage 1's +0.054 is mismeasured composition. Inference finished on `unico`, 8.3 GB retrieved with every SHA-256 verified, remote job deleted, VM confirmed TERMINATED. Two pre-registration failures are recorded first: the locked registration rule is met by 1 of 12 patients (CRC35 only), and 2 patients lose the epithelial panel.

- **P1 passes** (10 patients, 3,240 spots, ridge+kernel): Phikon +0.0349 over the CellViT composition (LCB +0.0107), ImageNet +0.0133, shuffled control 0.0000, paired Phikon-ImageNet +0.0217 (LCB +0.0017).
- **But it does not mean 'beyond composition'.** The gain is +0.0614 against the weaker checkpoint baseline (reliability 0.289) and +0.0279 against the better one (0.424): the gain tracks how bad the baseline measurement is. CRC37, the patient with inverted registration diagnostics, supplies 37% of it; dropping it gives +0.0245. The `matched >= 0.70` subset fails (+0.0160, LCB -0.0053).
- **P2a:** CellViT composition reliability against protein is 0.424 (SAM-H-x40) and 0.289 (256-x40), weighted 0.39. Immune and stromal are 0.10-0.44. Error correlated to 300 um.
- **P2b:** the checkpoint alone moves spot fractions to r2 0.21/0.31 on TENX152, the finest slide, so model dependence is general, not an upsampling artefact.
- **P2c:** **the tested error model did not reproduce the paired gain.** In the null mode (composition-only synthetic RNA, real embeddings, region noise at ell=300 um) Phikon-minus-ImageNet is -0.0008 (UCB +0.0011) against Stage 1's +0.050. That is one error model, not measurement error in general. Achieved reliability 0.492 (SAM-H-x40) and 0.401 (256-x40) on the 52-column block against fraction targets of 0.424 and 0.289 - the calibration bisects on the 10 fraction columns while the report measures all 52, the injected field is a different draw from the one solved for, the parameter range binds below ~0.36, and the targets came from Orion CellViT-versus-protein but are applied as HEST clean-versus-noised CellViT. **Withdrawn:** mode A's +0.0095 does not bound unmeasured composition (it restores the measured CellViT composition), and mode B does not show Stage 1 is conservative (it only shows what added noise did). D035 stands; whether part of +0.054 is mismeasured composition is open and unbounded (D036, D037). Repeated across five seeds at matched target difficulty (baseline 0.258 against the real 0.265): Phikon +0.0029, paired -0.0014, negative in 5 of 5 with the upper bound below zero in all five; matching difficulty lowered the false gain rather than raising it (D038).

**Amendment v5 (docs/STAGE2A_AMENDMENT_V5.md), written blind to predictions.** The Orion tables are not autofluorescence-corrected; applying the published MIPHEI-ViT constants at cell level rescues the markers and keeps all three classes. 10 of 12 patients usable; CRC23 and CRC39 excluded, CRC29 flagged. The locked gating rule stays primary with Otsu as sensitivity.

**Audit:** the measurement-error simulation runs the EXP-002 pipeline with clean composition as the image block, so its false-gain figures do not bear on Stage 1's +0.054 until rerun (results/STAGE2A_PREP_V3.md).

- **Trees P1 and forced-family check done (D039, D040):** trees chosen in 7 of 10 folds, Phikon +0.0351, paired +0.0252. Forcing one family shows CRC37's +0.1285 was a baseline-fitting artefact (it falls to +0.0240 under trees and stops being an outlier).
- No VM, worker or run is active (`unico` TERMINATED, verified). Nothing is committed to Git.
- Kidney, brain and 60 eligible bowel slides stay closed until a Stage 3 lock exists.

Literature update: H&Enium and HINGE reviewed. See results/biology/ot_flow_review.md for ten studies and the proposed distributional control.

Open: 7 of 12 slides without donor IDs, three cohort identity conflicts.
