# Phase 2 Validity Decision · December 23 & January 20

## Can GSE250346 B1 proceed?

**Yes, provisionally.** `GSE250346 B1` (24 documented TMA1–4 samples, 19 donors: 7 IPF, 6 control, 6 other ILD) remains the right provisional primary dataset for the December 23 decision and the January 20 paired-vs-atlas experiment, subject to four explicit user decisions and two pre-modelling gates.

## Claims Supported vs Unsupported

- **Supported (verified):**
  - `B1` automated reconstruction is exact and count-conserved (`24/24` in `float64`, `56,707` tiles total). `B19`'s 342-gene output is solely caused by all 82 `VPREB3` transcripts having `QV < 20` (max `18.45`), and candidate protocol v2 reproduces `v1 + zero column` bit-for-bit.
  - Donor-disjoint 4-vs-8 matched draws are mathematically valid under **Option A** (`1+1` sealed + 6 cyclic folds, `5/4` pool, `60/5/180` per fold) or **Option B** (7 cyclic folds on all 13 donors, `6/5` pool, `150/75/2,700` per fold).
  - `Midnight-12k` (`kaiko-ai/midnight`, MIT) is documented at multi-scale `2, 1, 0.5, 0.25 µm/px` (`arXiv:2504.05186`), matching `256→224` resize (`0.2429 µm/px`, `54.4 µm` FOV).
- **Unsupported / Pending:**
  - **Human registration validity:** `0/288` blinded overlays have been manually scored.
  - **Atlas donor independence:** `GSE136831` vs `GSE250346` donor independence is `unknown`. Paired-only feasibility is valid, but atlas-assisted gains cannot yet be claimed as independent-donor generalization.
  - **External cohort generalization:** No independent external Xenium/CosMx cohort is verified; Visium candidates (`S-BSST1410`/`E-MTAB-14121`) are unverified.
  - **Slide confounding:** Real frozen-feature donor-disjoint slide probe is pending encoder selection.

## Unresolved User Decisions (Required Before January 20)

1. **Panel rule:** Adopt candidate **protocol v2** (retain `B19` with zero `VPREB3` column: `24` samples, `56,707` tiles) OR exclude `B19` (`23` samples, `54,665` tiles).
2. **Split & weighting design:** Adopt **Option A** (`1+1` sealed + 6 cyclic folds, recommended) OR **Option B** (all-13 cyclic CV) OR `1+1` without CV, plus **hierarchical `equal_group_donor_sample` weighting** (recommended) vs `equal_tile`, and amend `EXPERIMENT.md`.
3. **Encoder:** Confirm **Midnight-12k** (MIT, ungated, resize `256→224`) OR provide gated license/access for an alternative (`UNI2-h`, `H-optimus-0`, etc.), and approve a small GPU cross-TMA benchmark + full extraction.
4. **Manual landmarks:** Complete blinded review of the 288 overlays (prioritizing the 72 TMA1 overlays).

## Replacement Triggers (When to Replace B1)

Replace `GSE250346 B1` only if:
1. Blinded manual landmarks fail (`< 10` landmarks within `5 µm` per sample) across samples/slides without recoverable rigid correction, OR
2. Primary donor/sample mapping is invalidated, OR
3. Donor-disjoint slide probes show severe slide confounding that invalidates within-slide RNA prediction.
*(Do **not** replace B1 solely because `B19` has zero retained `VPREB3` counts.)*
