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

## Production implementation & pre-outcome validation (`s03`, December 19, 2026)

See the [`s03` synthesis report](s03/REPORT_S03.md), [contract](s03/CONTRACT_S03.md), [production inventory](s03/PRODUCTION_INVENTORY.md), [decision document](s03/DECISION_S03.md), [proposed `EXPERIMENT.md` amendment](s03/EXPERIMENT_AMENDMENT_S03.md), and [January 20 readiness checklist](s03/JAN20_READINESS_CHECKLIST.md).

- **Reusable production pipeline (`phase2/production/`):** Implemented across 10 isolated **Gemini Helium (Medium)** workstreams (`schedule-s03`, `draws-s03`, `transforms-s03`, `atlas-s03`, `isolation-s03`, `controls-s03`, `registration-s03`, `integrity-s03`, `features-s03`, `challenge-s03`) and integrated in `phase2/production/runner/` (`a3a77d1`) without modifying any historical sealed evidence or opening real B1 RNA outcomes (`$0.00` cloud spend).
- **Verification & receipts:** All **473 Phase 2 tests** (`337` baseline + `136` added `s03` tests, `0` failed, `0` skipped) pass with `-W error`. Two independent integrated synthetic experiment runs matched bit-for-bit (`reproducibility_digest = 57448dafec01720d76326724450debc89f319ac565884d8717d02b409ed60b25` across `600/600` predictions), all **15/15** prespecified synthetic failure-mode scenarios passed, the **18-vector** adversarial challenge (`challenge-s03`) cleared with **0 open defects** (`17` `Rejected with evidence`, `1` `Documented scientific limitation`), and all **28/28** receipts (`6` feasibility + `6` `s01` + `6` `s02` + `10` `s03`) pass artifact integrity (`27/28` full Git provenance; `panel-s01` attested) via `python -m phase2.production.integrity.unified_verifier --require-s03-count 10`.
- **Ten separated readiness decisions (`A`–`J`):**
  - **A. Primary dataset selection:** **CONDITIONAL GO** (`15/15` primary `IPF+Control` & `20/24` B1 raw v2 verified; pending Dec 23 user sign-off).
  - **B. Protocol v2 adoption:** **CONDITIONAL GO** (implemented & verified on `20/20` local samples; pending user approval vs `B19` exclusion).
  - **C. Matched-draw design:** **CONDITIONAL GO** (Option A all-`5` `set8` & Option B `5/5` unique nested `4⊂8` draws verified; pending user Option B vs A selection).
  - **D. Offline production pipeline:** **GO** (complete, integrated, reproducible, and adversarially verified offline).
  - **E. Manual registration review:** **GO** *(to execute human review)* (`288`-overlay uniform randomized blinded sheet & resumable CLI ready; `0/288` human marks completed).
  - **F. Frozen-feature extraction:** **NO-GO** (pending human `288`-overlay review, user encoder selection, full checkpoint weights, & authorized cross-TMA GPU pilot).
  - **G. Real outcome modelling:** **NO-GO** (pending Dec 23 user decisions, passing registration review `E`, & verified feature extraction `F`).
  - **H. Atlas-benefit interpretation:** **CONDITIONAL GO** *(exploratory framework ready; pending real-data controls, user-approved `4`-vs-`8` loss margin, & external image-only composition estimator for Claim `C2`)*.
  - **I. Independent generalization claims:** **NO-GO** (`GSE136831` biological donor independence remains `unknown`; no local external spatial cohort).
  - **J. Confirmatory label-efficiency claims:** **NO-GO** (`N <= 13` dependent CV donors; Option A `n=2` Stage 4 is `"descriptive_final_check"` only with `p >= 0.50`).

## Experimental qualification & pilot preparation (`s04`, December 20, 2026)

See the [`s04` synthesis report](s04/REPORT_S04.md), [contract](s04/CONTRACT_S04.md), [defect reproduction](s04/DEFECT_REPRODUCTION_S04.md), [decision packet (`A`–`M`)](s04/DECISION_PACKET_S04.md), [GCP cost & shutdown report](s04/GCP_COST_AND_SHUTDOWN_REPORT_S04.md), and [unified receipt report](s04/UNIFIED_RECEIPT_REPORT_S04.md).

- **All six `s03` review defects reproduced & closed (`1ece3a6`):** Across **8 isolated Gemini Helium (Medium)** workstreams (`schedule-s04`, `evidence-s04`, `qualification-s04`, `adapters-s04`, `review-ui-s04`, `encoder-pilot-s04`, `composition-s04`, `challenge-s04`) plus coordinator Wave 2 integration (`phase2/production/{runner,integrity}`):
  - **Evaluation integrity (`schedule-s04`):** Complete declared manifest derived before `max_folds`/`max_draws`; shortened/smoke runs (`max_draws=1..4`, partial folds) blocked from freeze & Stage 4; idempotent crash-resume & immutable manifest enforced.
  - **Accounting, claims & provenance (`evidence-s04`):** Forensic reconciliation of `s03-integration` (`600` reported = `540` valid 64-hex prediction hashes + `60` unavailable composition statuses, preserving historical files); strict 64-hex `prediction_digests` separated from statuses; strict `C1`–`C7` claim guards (`real_scientific_claim_eligible=False` in synthetic mode); live Git/source provenance with hard placeholder rejection in real mode.
  - **Full January 20 protocol-equivalent synthetic qualification (`qualification-s04` + coordinator):** Both **Option A** (`780/780` valid hashes, `reproducibility_digest = 75de3b1b39a0d39c7c6e5699ebc67db8d61012b105b90388bd6f349ba1da89e4`) and **Option B** (`910/910` valid hashes, `reproducibility_digest = 1ddae664d75b229b20bb0bd44d96deeb91c48729df0d5e6ea1b096df0fc9a051`) executed twice independently on the full `343/336`-gene fixture (`100`-cell mixtures, rank-`16` PCA, matched MLP across all `5` PCA arms, all `13` methods including dual global + abundance-stratified shuffles & lineage stratification) with `100%` bitwise match across all `10` comparison axes (`13.25 min` local 16-CPU, `$0.00`).
  - **Real-data adapters & preflight (`adapters-s04`):** Metadata-only preflight verified `15/15` primary B1 samples (`28,517` v2 / `26,475` v1 tiles, `B19` `VPREB3` zero-retained) and `GSE136831` (`312,928` cells, `independence=unknown`, `data_manifest_sha256 = 584970bb...`) with `outcomes_loaded=False`, `real_rna_fitted=False`, closed-outcome default CLI, and isolated real-metadata/synthetic-outcome dry run.
  - **Graphical blinded review UI (`review-ui-s04`):** Tkinter+Pillow annotation app (`.\run.ps1 python -m phase2.production.registration.gui`) verified on `288/288` real PNG geometries (`< 0.15 µm` roundtrip, resize/zoom/High-DPI invariant, zero metadata leak, separate coordinator scoring CLI); `0/288` human marks completed (never fabricated).
  - **Bounded real-image-only `Midnight-12k` T4 GPU pilot (`encoder-pilot-s04` + GCP):** Ephemeral `morphot-s04-pilot` (`n1-standard-4 + 1x T4`, `us-central1-f`) verified exact `4.55 GB` MIT checkpoint (`52c14f20...`), cropped `128` real public GEO H&E tiles across `TMA1`–`TMA4` (`8` primary donors, **zero RNA**), passed **all gates** (`0.0` repeat/resume diff, `batch=4` vs `16` `min_cosine=0.999999997`, `effective_rank=32.46`, `4.45–4.93 tiles/s` fp32, `6,755 MB` peak VRAM; `~$0.96` est. for `28,517` primary tiles on T4), and was **deleted cleanly** (`15.75 min` total VM time across 3 attempts, **`~$0.15` est.** incremental spend vs `$50` ceiling; `0` running VMs, `0` new disks remaining).
  - **Image-only composition feasibility (`composition-s04`):** `5`-tier taxonomy, zero-RNA `RuifrokStainNucleiEstimator` (`C1` strengthener), and audit of local `CellViT-256-x40.pth` (`PanNuke` `CC-BY-NC-SA-4.0` broad 5-class weights); missing validated lung composition estimator narrows `C2` without blocking `C3`/`C4`.
  - **Independent adversarial challenge (`challenge-s04`):** **`23/23` vectors `Rejected with evidence`**, **`0` confirmed blocking defects**; independent audit of full synthetic qualification artifacts passed.
- **Verification & receipts:** Complete Phase 2 suite `.\run.ps1 python -W error -m tools.suite phase2` passed **`584 / 584` tests** (`473` baseline + `111` added `s04`, `0` failed, `0` errors, `0` skipped, exit code `0`, `416.830 s`). All **`36 / 36`** Phase 2 receipts (`6` feasibility + `6` `s01` + `6` `s02` + `10` `s03` + `8` `s04`) pass artifact integrity (`35 / 36` full Git provenance; `panel-s01` attested).
- **Thirteen separated readiness verdicts (`A`–`M`):** `A` Primary dataset **CONDITIONAL GO**; `B` Protocol v2 **CONDITIONAL GO**; `C` Experimental design **CONDITIONAL GO**; `D` Production evaluation integrity **GO**; `E` Full synthetic qualification **GO**; `F` Human registration review execution **GO** *(ready for human reviewer; `0/288` marked)*; `G` Real-data adapter readiness **GO**; `H` Frozen encoder pilot **GO** *(engineering check)*; `I` Full real feature extraction **NO-GO**; `J` Real outcome modelling **NO-GO**; `K` Atlas-benefit interpretation **CONDITIONAL GO** *(exploratory)*; `L` Independent generalization claims **NO-GO**; `M` Confirmatory label-efficiency claims **NO-GO**.

[MICCAI 2027](https://miccai.org/2026/12/01/call-for-papers-for-miccai-2027/) abstract and reviewer registration deadline is February 11.
The paper deadline is February 25.

## December 21, 2026 · s06 registration

See [the report](s06/REPORT_S06.md), [decision table](s06/REGISTRATION_DECISION.md) and [reviewer instructions](s06/HUMAN_INSTRUCTIONS.md). The original 13 donors remain provisional. Only 3 of 15 primary samples met the local diagnostic criteria. Five of six TMA5 candidates met them. One required control did not. Do not select samples by these flags. Do not expand to 19 donors. Keep Sweden outside model selection and scoring.

The reduced audit has started. It cannot replace the 12-landmark review. Keep the current answers. Finish only the initial queue before adjudication. No automation qualifies as human evidence. Full extraction, outcome access and biological comparison remain closed. The original protocol and sealed evidence remain unchanged.

## December 21, 2026 · s07 registration investigation

The reduced audit finished with 68 responses. The scorer found 33 passes, 6 failures, 8 unusable and 13 unresolved evaluation items. Reliability failed. Do not request more non-expert annotation. The [report](s07/REPORT_S07.md) supersedes the earlier queue status. The [decisions](s07/REGISTRATION_DECISION.md) retain the original gates. The [amendment](s07/PROPOSED_CONTRACT_AMENDMENT.md) remains inactive.

Retain the supplied registered images for technical checks. Keep TMA5 provisional. Keep Sweden external and resolve three position-file issues. Full extraction and biological work remain closed. No real outcome informed s07.

## s08 DAPI confirmation · 21 December 2026

The [independent channel comparison](s08/REPORT_S08.md) corroborated the s06 warnings in 13 new primary samples from 11 donors. The mean difference was 67.6 percentage points. The comparison shares the original DAPI target. It cannot certify registration accuracy. Keep the existing gates closed. Do not repeat the non-expert audit.
