# Review · EXP-002-PHIKON (independent, development evidence)

Status: partial. Stage verdict: TARGETED, not GO. Kidney and brain were not opened.

**Survives**
- Claim A arithmetic: +0.0640, 7 of 8 studies, sign-flip p 0.0234, leave-one-study-out [+0.043, +0.074], recomputed.
- Pipeline audit: an independent refit reproduces all 8 folds of frozen per-slide scores to 2e-16. Panel, row and split hashes match.
- Claim E: wide-grid numbers reproduce (+0.059, 6 of 8, p 0.10). A fixed-penalty grid shows the same fragility.

**Does not survive as stated**
- Claim B: only a random-initialised control was run, so "needs pathology pretraining" is unsupported.
- Claim C: the RNA-marker baseline uses the held-out slide's own RNA, so the drop cannot be read as composition.
- Claim D: the residual (+0.0125, 8 of 8) halves at the next image penalty.

**Worst problem**
The gain falls from about 0.06 to 0.002 as the image penalty rises one log unit. TENX152 supplies 41% of the study sum, and "7 of 8" leans on near-zero studies. Dropping TENX152 and ILEUM gives +0.032, 5 of 6.

**Recommendations**
- H1: TARGETED. Finish the frozen controls and handcrafted comparison, add an ImageNet comparator and a nonlinear composition baseline, and report a donor-level, penalty-band summary before replication.
- H2: UNRESOLVED. Needs an independent composition measurement on the same tissue.
- H3: STOP for alignment. The frozen gate fails (2 of 4 pairs above 0.03, 3 needed).

**Pending, not guessed:** frozen composition-matched and Gaussian-block controls; handcrafted paired difference.

**Files:** `results/review/phikon_findings.md`, `results/review/phikon_evidence.json`, `streams/review/phikon_*.py`.
