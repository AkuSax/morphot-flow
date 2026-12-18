# Adversarial Scientific Challenge Summary (`challenge-s02`)

- **Status:** `complete` (all 12 scientific concerns independently audited across `s01` and `s02`; `panel-s02` final report unavailable at review time).
- **Headline:** Software passing does not make the proposed experiment confirmatory. Across 12 concerns: **1 Fatal** (C11: Option A `n=2` sealed pair cannot provide independent confirmation, min sign-test `p=0.50`), **4 Blocking** (C05 morphology vs density/composition shortcuts, C06 atlas overlap/frequency/lineage exploitation with missing production controls, C09 coarse `>=10` within `5 um` criterion with `0/288` human marks, C12 missing negative controls), **4 Required sensitivity analyses** (C02, C07, C08, C10), **3 Limitations** (C01, C03, C04), and **0 Optional**.
- **Tests:** 10 deterministic offline unit tests passing with `-W error`.
- **Main blocker:** Four pre-modelling gates remain open (human landmark scoring, production atlas/PCA/control implementations with alias checking, low-level image-density and tile-shuffle controls, and explicit relabeling of Option A Stage 4 as a sanity check rather than confirmation).
- **Next action:** User resolves December 23 decisions, relabels Option A Stage 4 in `EXPERIMENT.md`, completes 288 blinded landmarks (TMA1 first), and gates real modelling on the missing controls.
