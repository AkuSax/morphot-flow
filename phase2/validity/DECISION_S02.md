# MorphOT Phase 2 Revised Decision Document (`s02`) · December 18, 2026

This document supplements (and preserves intact) [DECISION.md](DECISION.md) with the verified `s02` corrective audit and independent adversarial challenge (`challenge-s02`). Three operational decisions are separated explicitly below.

---

## Decision A — Is GSE250346 B1 suitable for provisional dataset selection (December 23)?

**Recommendation: CONDITIONAL GO**

- **Verified basis:** `15/15` (100%) of primary IPF + Control samples (`7` IPF, `6` Control donors) and `20/24` total B1 samples (`48,947` tiles) passed exact bit-for-bit raw protocol v2 reconstruction against `v1` (`panel-s02`). No independent public human lung IPF+Control Xenium/CosMx alternative exists (`external-s01`), and `B19`'s `VPREB3` zero-retained count is fully explained (`82` raw records, max QV `18.45`, `0` at `QV >= 20`).
- **Conditions required from the user:**
  1. Choose candidate **protocol v2** (retain `B19`) vs exclude `B19`.
  2. Choose split/weighting schedule (**Option A** with Stage 4 relabeled as an unbiased sanity check + all-5-`set8` enumeration, vs **Option B**) and approve amending `phase2/EXPERIMENT.md`.
  3. Keep `GSE136831` donor independence explicitly recorded as `unknown` (separate paired-only feasibility from atlas validity).
  4. Keep the 4 Other-ILD samples (`B06`, `B12`, `B23`, `B24`) explicitly unresolved until their 7 missing raw files are downloaded and verified.

---

## Decision B — Is the pipeline ready for frozen-feature extraction?

**Recommendation: NO-GO**

- **Blocking dependencies:**
  1. **Requires user decision:** Confirm `Midnight-12k` (`kaiko-ai/midnight`, MIT, `256→224` resize at `0.2429 µm/px`) or provide gated access/license for an alternative.
  2. **Requires human review:** `0/288` blinded landmark overlays have been scored (`>= 10` landmarks within `5.0 µm` per sample, scored via `alignment-s02/review_workflow.py`). Extraction should wait until TMA1 / cohort registration validity is confirmed.
  3. **Requires authorized compute:** Local `Midnight-12k` weights are partial (`259.9 MB / 4.55 GB`); a small authorized GPU cross-TMA benchmark (reproducibility, collapse, scale sensitivity) is required before full `56,707`-tile extraction (`~348 MB` fp16).

---

## Decision C — Is the experiment ready for outcome modelling and scientific interpretation (January 20)?

**Recommendation: NO-GO**

- **Blocking dependencies (in addition to Decisions A & B):**
  1. **Missing production interfaces (`leakage-s02`):** 10k+log1p normalization, rank-16 paired/atlas PCA, 100-cell mixtures, inner tuning, early stopping, hierarchical loss weights, canonical donor-ID normalization, sealed-donor guards, and exposure ledger are not yet implemented in production Phase 2 code.
  2. **Blocking scientific controls (`challenge-s02` `C05`, `C06`, `C12`):** Must implement cell-density/composition baselines and dual shuffled-gene / lineage-stratified controls before interpreting atlas gains.
  3. **Statistical framing (`challenge-s02` `C11`):** Option A's `n=2` sealed pair cannot provide formal confirmatory power (min sign-test `p = 0.50`) and must be reframed as an unbiased sanity check before Stage 4.
  4. **Slide confounding diagnostic (`alignment-s01`):** Donor-disjoint slide probe on verified frozen features remains pending encoder extraction.
  5. **Atlas provenance (`provenance-s01`):** `GSE136831` independence stays `unknown`, limiting independent-donor generalization claims.
