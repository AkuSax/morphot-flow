# MorphOT Phase 2 · December 18, 2026

**The offline niche benchmark passes. Dataset feasibility is assessed. Real experiments have not started.**
No real training or cloud spending occurred.
No evidence establishes atlas benefit.

## Accepted work

- Accepted design-s01, models-s01 and integration-s01 as complete.
- Accepted data-s01 as partial for the adapter and metadata checks.
- All four scaffold receipts passed.
- Two synthetic runs matched across 84 fits and 89 artifact hashes.
  The [evidence](runs/integration-s01/evidence.json) records versions and commands.
  The [benchmark](integration/README.md) uses nested patient draws at 0, 1, 2, 4, 8 and all.
  The supervised methods require at least one paired patient.

## Dataset feasibility

See the [feasibility report](feasibility/REPORT.md) and the [draft decision](feasibility/DECISION.md).
Receipts use `python -m phase2.feasibility.handoff verify <run>`, because the scaffold handoff
tool only accepts the four scaffold roles.

- Accepted recovery-s01 and recovery-s02 as partial. The CAMEO-Lung column order remains unresolved.
- Accepted reconstruction-s01 as complete and reconstruction-s02 as partial. Manual landmarks are pending.
- Accepted reference-s01 as partial and reference-s02 as complete. Donor independence remains unknown.
- All 155 Phase 2 tests passed with warnings as errors.

Measured:

- The 19 CAMEO patients are the 19 LungMAP-documented donors of GSE250346:
  7 IPF, 6 control and 6 other ILD.
- The preregistered GSE250346 reconstruction passed on 5 of 5 samples across TMA1–4.
  Registration peaks were within 2 µm, and replay was exact.
- GSE136831 shares 336 of the 343 panel genes. 54 of them fall below 1% detection.
  Random atlas mixtures are 68–77% myeloid.

Documented:

- The 35-gene label correction in GSE250346.

Inferred:

- CAMEO-Lung may carry the pre-correction gene labels.

## Recommendation for December 23

Use GSE250346 as primary, starting with the 24 documented TMA1–4 samples (B1).
Keep CAMEO-Lung as a cross-check and fallback.
The user decides. Conditions and triggers are listed in [DECISION.md](feasibility/DECISION.md).

## Blockers

1. CAMEO column order. Needs one gated shard from the user or an author reply. The draft request is in
   [recovery/REPORT.md](feasibility/recovery/REPORT.md) and has not been sent.
2. The encoder for B. UNI is gated and no license has been accepted.
3. With 7 IPF and 6 control documented donors, EXPERIMENT.md cannot keep 2 + 2 reserved per group and
   still have five balanced four-patient draws. Choose a reservation scheme before January 20.
4. Donor independence from GSE136831 is unknown. Do not use GSE135893.
5. Donor links for 21 samples and the TMA5 H&E origins are unpublished.

## Next commands

With one CAMEO shard saved locally:
`.\run.ps1 python -m phase2.feasibility.recovery.record_check <shard.arrow> local/phase2/downloads/gse250346 auto all`.
Adopt the order only if it returns `verified`.

For B1 checks, use
`.\run.ps1 python -m phase2.feasibility.reconstruction.single_sample run …`
per sample, with the inputs shown in the feasibility report.

[MICCAI 2027](https://miccai.org/2026/12/01/call-for-papers-for-miccai-2027/) abstract and reviewer registration deadline is February 11.
The paper deadline is February 25.
