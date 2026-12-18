# MorphOT Phase 2 · December 18, 2026

**The offline niche benchmark passes. Dataset feasibility is assessed. A provisional B1 dataset is built. Real experiments have not started.**
No model was trained. One CPU VM ran for 41 minutes for B1 (estimated cost about $1.7). It is stopped.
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
  Grid peaks were within 2 µm per axis (2.83 µm radial at most). Replay was exact on the one replayed sample.
- GSE136831 shares 336 of the 343 panel genes. 54 of them fall below 1% detection.
  Random atlas mixtures are 68–77% myeloid.

Documented:

- The 35-gene label correction in GSE250346.

Inferred:

- CAMEO-Lung may carry the pre-correction gene labels.

## Provisional B1 build (b1-s01)

See the [B1 report](b1/REPORT.md), the [split draft](b1/SPLITS.md) and the [coded evidence](runs/b1-s01/evidence.json).

- All six feasibility receipts verify against their sealing commits (ec5bcec, e0b91f1).
  The coordinator report is corrected on peak distance and replay scope.
- Mapping reconciles to 24 samples, 19 donors: 7 IPF, 6 control and 6 other ILD.
- 23 of 24 samples pass every automated criterion. One IPF sample has 342 of 343 genes, because
  VPREB3 is fully removed by QV filtering. Its donor's other sample passes.
  Protocol v2, which takes columns from the locked panel, is proposed and not adopted.
- One TMA1 sample peaks at (2, 4) µm, at the 4 µm per-axis limit. Three of six TMA1 samples have nonzero peaks.
- Replay matched on 24 of 24 samples (VM), 15 of 15 across machines and 5 of 5 cached pilots.
- There are 288 blinded landmark overlays. Manual review is pending and not waived.
- CAMEO is blocked: no existing access. Midnight-12k (MIT) is the only ungated permissive encoder.
  Its input scale is unverified. It ran 2.07 tiles/s on 80 vCPUs.
- All 174 Phase 2 tests pass with warnings as errors.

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

6. B1 panel rule (protocol v2) and the manual landmark review. TMA1 is first.

## Next commands

With one CAMEO shard saved locally:
`.\run.ps1 python -m phase2.feasibility.recovery.record_check <shard.arrow> local/phase2/downloads/gse250346 auto all`.
Adopt the order only if it returns `verified`.

B1 rebuild: `python -m phase2.b1.fetch manifest|get`, `python -m phase2.b1.build run OUT run1`, then
`replay` and `regress`. Overlays come from `python -m phase2.b1.overlays OUT`. The
review sheet is `local/phase2/b1-s01/vm/overlays/review.csv`.

## Validity audit (December 18, 2026)

See the [validity report](validity/REPORT.md), [decision](validity/DECISION.md), and [evidence index](validity/EVIDENCE_INDEX.md).
All six validity receipts (`panel-s01`, `design-s01`, `provenance-s01`, `alignment-s01`, `encoder-s01`, `external-s01`) are sealed and verified. All 271 Phase 2 tests pass with `-W error`. Cloud spend: $0.00 (all 17 GCP instances remain TERMINATED).

- **B1 provisional approval:** `GSE250346 B1` can proceed provisionally, pending user decisions on protocol v2 vs `B19` exclusion, Option A (recommended) vs Option B split + `EXPERIMENT.md` amendment, `Midnight-12k` (`arXiv:2504.05186` `2/1/0.5/0.25 µm/px`) vs gated encoder, and blinded manual review of the 288 overlays (72 TMA1 first).
- **Independence & external:** `GSE136831` vs `GSE250346` independence remains `unknown`; `S-BSST1410`/`E-MTAB-14121` is the top external Visium candidate (decoupled from B1 approval).

## Validity corrective audit (`s02`, December 18, 2026)

See the [corrective report](validity/REPORT_S02.md) and [revised decision](validity/DECISION_S02.md).
All six `s02` receipts (`panel-s02`, `alignment-s02`, `leakage-s02`, `design-s02`, `provenance-s02`, `challenge-s02`) are sealed against reachable commit `5f6378d` and verified alongside all 6 feasibility and 6 `s01` validity receipts (`18/18` artifact-intact; `panel-s01` historical `base_commit` gap attested in `provenance-s02/PROVENANCE_ATTESTATION.json`). All **337 Phase 2 tests** pass with `-W error`. Cloud spend: **$0.00** (all 17 GCP instances remain TERMINATED).

- **Raw v2 reconstruction (`panel-s02`):** `20/24` locally available samples (**15/15 primary IPF + Control** + `5/9` Other ILD; `48,947` tiles) passed exact bit-for-bit raw protocol v2 verification (`19` `exact_v1`, `B19` `v1_plus_zero_VPREB3`); `4` Other-ILD samples (`B06`, `B12`, `B23`, `B24`) remain explicitly unresolved due to absent local raw files.
- **Decisions:**
  - **A. Provisional dataset selection (Dec 23):** **CONDITIONAL GO** (pending user choices on protocol v2 vs `B19` exclusion, Option A vs B + `EXPERIMENT.md` amendment, and `GSE136831` `independence=unknown` scope).
  - **B. Frozen-feature extraction:** **NO-GO** (pending encoder choice, human review of `288` blinded overlays via `alignment-s02/review_workflow.py`, and authorized GPU benchmark).
  - **C. Outcome modelling & interpretation (Jan 20):** **NO-GO** (pending Decisions A & B, missing production `EXPERIMENT.md` interfaces/controls from `leakage-s02` and `challenge-s02`, and relabeling Option A Stage 4 `n=2` pair as sanity check rather than formal confirmation).

[MICCAI 2027](https://miccai.org/2026/12/01/call-for-papers-for-miccai-2027/) abstract and reviewer registration deadline is February 11.
The paper deadline is February 25.
