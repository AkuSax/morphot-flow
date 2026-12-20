# MorphOT Phase 2 Experimental Qualification and Pilot Preparation Report (`s04`) · December 20, 2026

- **Parent baseline:** Commit `ac21b07` (`473/473` Phase 2 tests passing under `-W error`; `28/28` historical receipts artifact-intact; clean working tree).
- **Execution model:** Coordinator + **8 isolated Gemini Helium (Medium) workstreams** across Wave 1 (`schedule-s04`, `evidence-s04`, `qualification-s04`, `adapters-s04`, `review-ui-s04`, `encoder-pilot-s04`, `composition-s04`), Wave 2 coordinator integration + full protocol-equivalent synthetic qualification + bounded GCP T4 GPU real-image pilot, and Wave 3 independent adversarial qualification (`challenge-s04`, `23` vectors).
- **Scientific & preservation boundaries upheld:** Zero historical sealed directories, receipts, or `phase2/EXPERIMENT.md` modified; `local/phase2/s03-integration/run1/` & `run2/` preserved untouched; all `288` original overlay PNGs preserved untouched; zero human landmark marks fabricated (`0/288`); zero Phase 1 replication outcomes inspected; zero real B1 RNA opened for model fitting, fitted preprocessing, outcome-driven selection, or scoring; zero real sealed donors designated; zero new licenses accepted; zero local biological datasets transferred to GCP; zero Git history rewrites or remote pushes.

---

## 1. Independent Reproduction & Resolution of All Six `s03` Review Findings

See [DEFECT_REPRODUCTION_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/DEFECT_REPRODUCTION_S04.md) for the pre-correction baseline reproduction at `ac21b07`.

| Finding | Defect Reproduced at `ac21b07` | Production Correction Implemented in `s04` | Verification |
|---|---|---|---|
| **A** | `max_draws=1` (5 declared draws, 24/120 runs) froze & unlocked Stage 4 | `build_declared_manifest` builds complete manifest BEFORE limits; `is_partial_or_shortened` + `can_unlock_final_evaluation` block shortened/smoke runs from freeze & Stage 4; manifest immutable after init | `test_schedule_s04.py` (`12` tests), `test_runner_s04.py`, `challenge-s04 C01–C03, C10–C11` |
| **B** | `s03-integration` reported `600` matching digests (`540` hashes + `60` status strings) | `summarize_run_accounting` strictly separates `prediction_digests` (64-hex hashes ONLY) from `method_status_records`; `compare_two_runs_accounting` separates reproducibility from completeness; additive forensic reconciliation in `local/phase2/evidence-s04/s03_reconciliation.json` | `test_evidence_s04.py` (`15` tests), `test_runner_s04.py`, `challenge-s04 C04–C05` |
| **C** | `s03` integration used Ridge, rank-8, 40-cell mixtures, 10 methods, 1 shuffle | Upgraded `controls` (`METHOD_IDS_S04`, `13` methods) & `qualification` to full Jan 20 protocol (`343/336` genes, rank-`16` PCA, `100`-cell mixtures, matched MLP across all `5` PCA arms, BOTH global & abundance-stratified shuffles, lineage stratification, direct MLP) | Full Option A (`780/780`) & Option B (`910/910`) double runs + `S16–S18` |
| **D** | Saved config carried placeholders (`64d9a2c`, `synthetic-manifest-v1`, `synthetic-mock-sha256-v1`) | `capture_execution_provenance` captures live Git HEAD, dirty status, production source digest, panel/data/encoder/transform digests, dependency versions, & hardware; `validate_config_provenance` & `validate_execution_provenance` hard-reject placeholders/wrong HEAD in real mode | `test_evidence_s04.py`, `test_runner_s04.py`, `challenge-s04 C08–C09` |
| **E** | `C1` passed without `within_slide_permutation`; `C6` passed from label alone | `evaluate_scientific_claims_s04` enforces required negative controls (`C1`), non-synthetic/RNA-free real composition provenance (`C2`), dual shuffles + competitive direct baselines (`C3`), margin + positive budget slope (`C4`), held-out predictive evidence + disjointness (`C6`), and `real_scientific_claim_eligible=False` in synthetic mode | `test_evidence_s04.py`, `challenge-s04 C06–C07, C18, C23` |
| **F** | `288` blinded codes exist; `0/288` human marks complete | Built Tkinter+Pillow graphical annotation app (`phase2.production.registration.gui`) validated on `288/288` real PNG geometries (`< 0.15 µm` roundtrip, resize/zoom/High-DPI invariant, auto-save + `.bak` + append-only JSONL, zero metadata leak, separate coordinator scoring CLI); `0/288` human marks preserved untouched | `test_review_ui_s04.py` (`14` tests), `challenge-s04 C20, C22` |

---

## 2. Workstream Completion Summary (Waves 1–3)

| Wave | Run ID | Priority | Production Package(s) | Status | Added Tests (`s04`) | Key Deliverable |
|---:|---|---|---|---|---:|---|
| 1 | `schedule-s04` | P0 | `phase2/production/schedule/` | `complete` | `12` | Config-bound full declared manifest before limits, `EXECUTION_MODES`, idempotent crash-resume, shortened-run Stage 4 block |
| 1 | `evidence-s04` | P0 | `phase2/production/evidence/` | `complete` | `15` | Forensic `540+60` reconciliation, strict 64-hex `prediction_digests`, `evaluate_scientific_claims_s04`, live provenance capture & real-mode rejection |
| 1 | `qualification-s04` | P0 | `phase2/production/controls/`, `phase2/production/qualification/` | `complete` | `5` | `13`-method matrix (`METHOD_IDS_S04`) with dual global + abundance-stratified shuffles, `343/336` protocol fixture, timing benchmark, double-run comparator |
| 1 | `adapters-s04` | P0 | `phase2/production/adapters/` | `complete` | `11` | Real B1 (`15/15` primary, `28,517`/`26,475` tiles, `B19` `VPREB3` zero-retained) & `GSE136831` (`312,928` cells, `independence=unknown`) metadata-only preflight, closed-outcome CLI entry, isolated dry run |
| 1 | `review-ui-s04` | P0 | `phase2/production/registration/` | `complete` | `14` | Graphical blinded landmark annotation UI (`gui.py`), `288/288` PNG spine geometry verified, `<0.15 µm` coordinate conversion, `REVIEW_UI_INSTRUCTIONS.md` |
| 1 | `encoder-pilot-s04` | P1 | `phase2/production/features/` | `partial` *(Wave 1 offline; Wave 2 T4 GPU pilot passed)* | `9` | `MidnightFrozenEncoder` qualification pipeline, checkpoint SHA-256 verifier, synthetic + PyTorch benchmarks, cross-TMA pilot planner, cost projections |
| 1 | `composition-s04` | P1 | `phase2/production/composition/` | `complete` | `13` | `5`-tier image-only taxonomy, zero-RNA `CompositionEstimate`, `RuifrokStainNucleiEstimator`, local `CellViT-256-x40.pth` PanNuke audit (`CC-BY-NC-SA-4.0`), `C2` narrowing spec |
| 2 | `coord-s04` | P0 | `phase2/production/runner/`, `phase2/production/integrity/` | `complete` | `8` | Integrated runner (`n_workers` bitwise parallel, `S16–S18`), `s04` receipt verifier (`36` receipts), full Option A & B double runs, bounded real-image T4 GPU pilot |
| 3 | `challenge-s04` | P0 | `phase2/production/challenge/` | `complete` | `24` | Independent `23`-vector adversarial qualification (`C01`–`C23`): **`23/23` `Rejected with evidence`, `0` confirmed blocking defects**, independent full-qualification artifact audit passed |

---

## 3. Clean Four-Way Comparison (s03 Reduced vs. s04 Full Qualification vs. Real Preflight vs. GPU Pilot)

| Dimension | A. Original `s03` Reduced Synthetic Demo (`run1`/`run2`, preserved) | B. Corrected `s04` Full Protocol-Equivalent Synthetic Qualification | C. Real-Data Metadata-Only Preflight (`adapters-s04`) | D. Bounded Real-Image `Midnight-12k` T4 GPU Pilot |
|---|---|---|---|---|
| **Data & Outcomes** | Synthetic `24` genes (`22` shared), `~420` tiles; synthetic RNA | Synthetic `343` spatial / `336` exact shared (`54` low-det), `15` samples, `7 IPF + 6 Control`, `syn_sB19` zero `VPREB3`, `505` tiles; synthetic RNA | **Real B1** (`15/15` primary, `28,517` v2 / `26,475` v1 tiles) + **Real `GSE136831`** (`312,928` cells, `78` donors); **`outcomes_loaded=False`**, **`real_rna_fitted=False`** | **Real B1 H&E only** (`128` tiles across `TMA1`–`TMA4`, `8` primary donors, public GEO `.tif.gz`); **`uses_rna=False`**, **`outcomes_inspected=False`** |
| **Protocol Fidelity** | Ridge predictor, rank-`8` PCA, `40`-cell mixtures, `10` methods (`1` shuffle, no direct MLP, no lineage arm) | **Exact Jan 20 protocol:** matched fixed MLP across all `5` PCA arms (`1` unique arch signature), rank-`16` PCA, `100`-cell mixtures, all **`13` methods** (both global & abundance shuffles + lineage + direct MLP) | Verified exact `343`-gene locked panel (`ae3a7df6...`), `336` exact shared, `B19` `VPREB3` zero-retained, `independence_status="unknown"` | Verified `kaiko-ai/midnight` rev `adc6b156` (MIT, `4.55 GB`, exact SHA-256 `52c14f20...`), `256->224` FOV-preserving resize (`54.4 µm`) vs `47.6 µm` crop |
| **Provenance** | Placeholders (`64d9a2c`, `synthetic-manifest-v1`, `synthetic-mock-sha256-v1`) | Live Git HEAD (`ac21b07a...`), fixture SHA-256 (`fca700fb...`), shared panel SHA-256 (`fe726172...`), encoder SHA-256 | Live redacted `data_manifest_sha256 = 584970bb...`; `allow_mock_features=False`, `allow_outcomes=False` | Exact checkpoint SHA-256, `row_id_sha256`, `embeddings_sha256`, CUDA `Tesla T4` env provenance |
| **Prediction Accounting & Reproducibility** | `600` reported (`540` valid hashes + `60` status strings conflated) | **Option A:** `780/780` valid 64-hex hashes, bitwise exact `75de3b1b...` (`10/10` checks). **Option B:** `910/910` valid 64-hex hashes, bitwise exact `1ddae664...` (`10/10` checks) | Dry run (`real metadata + synthetic outcomes`): `8/8` isolated runs passed | `all_gates_passed=True`: `0.0` repeat & resume diff, `batch=4` vs `16` `min_cosine=0.999999997`, `effective_rank=32.46`, `4.45–4.93 tiles/s` fp32 |
| **Scientific Claim Scope** | Legacy evaluator allowed `C1` without perm & `C6` from label | `real_scientific_claim_eligible=False` on **all 7 claims** (`synthetic_evidence_not_biological_claim`); Stage 4 strictly `"descriptive_final_check"` | Pre-outcome metadata verification only (`real_run_ready=False`) | Engineering check only; no inference on registration, RNA accuracy, or generalization |
| **Compute & Spend** | Local CPU, `$0.00` | Local 16-CPU (`10` workers), `13.25 min` total, `$0.00` | Local CPU, `< 10 s`, `$0.00` | Ephemeral GCP `n1-standard-4 + 1x T4` (`15.75 min` across 3 attempts), **`~$0.15` est.**, deleted (`0` running VMs, `0` new disks) |

---

## 4. Production Deliverables Index

1. `s04` Contract: [CONTRACT_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/CONTRACT_S04.md)
2. Independent `s03` Defect Reproduction: [DEFECT_REPRODUCTION_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/DEFECT_REPRODUCTION_S04.md)
3. Evaluation Integrity (`schedule-s04`): [controller.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/schedule/controller.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/schedule-s04/REPORT.md)
4. Prediction Accounting, Claims & Provenance (`evidence-s04`): [phase2/production/evidence/](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/evidence/__init__.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/evidence-s04/REPORT.md)
5. Full Protocol Qualification (`qualification-s04`): [phase2/production/qualification/](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/qualification/__init__.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/qualification-s04/REPORT.md)
6. Real-Data Adapters & Preflight (`adapters-s04`): [phase2/production/adapters/](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/adapters/__init__.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/adapters-s04/REPORT.md)
7. Graphical Blinded Review UI (`review-ui-s04`): [gui.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/registration/gui.py), [REVIEW_UI_INSTRUCTIONS.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/registration/REVIEW_UI_INSTRUCTIONS.md), & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/review-ui-s04/REPORT.md)
8. Candidate Encoder Pilot (`encoder-pilot-s04`): [midnight_pilot.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/features/midnight_pilot.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/encoder-pilot-s04/REPORT.md)
9. Image-Only Composition Feasibility (`composition-s04`): [phase2/production/composition/](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/composition/__init__.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/composition-s04/REPORT.md)
10. Independent Adversarial Challenge (`challenge-s04`): [adversarial_s04.py](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/production/challenge/adversarial_s04.py) & [REPORT.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/reports/challenge-s04/REPORT.md)
11. GCP Pre-Flight & Shutdown Reports: [GCP_PREFLIGHT_PLAN_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/GCP_PREFLIGHT_PLAN_S04.md) & [GCP_COST_AND_SHUTDOWN_REPORT_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/GCP_COST_AND_SHUTDOWN_REPORT_S04.md)
12. Experimental Decision Packet (`A`–`M`): [DECISION_PACKET_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/DECISION_PACKET_S04.md)
13. Unified Receipt Verification Report: [UNIFIED_RECEIPT_REPORT_S04.md](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/phase2/s04/UNIFIED_RECEIPT_REPORT_S04.md)

---

## 5. Final Consolidated Regression Test & Receipt Summary

- **Implementation commit (`base_commit` for `s04` receipts):** `1ece3a63248d3df4f90ed9a3e4099a6ae9acb584` (`1ece3a6`)
- **Complete Phase 2 Test Suite Command:** `.\run.ps1 python -W error -m tools.suite phase2`
  - **Result:** `Ran 584 tests in 416.830s` — **`OK`**
  - **Exit code:** `0`
  - **Counts:** `584` executed (`473` baseline + `111` added `s04` tests), `0` failures, `0` errors, `0` skipped, `0` warnings (strict `-W error`).
- **Handoff & Receipt Verification:**
  - All `8 / 8` `s04` workstreams passed `handoff_s04 check` (`0` private-ID leaks) and are sealed in `phase2/s04/receipts/*-s04.json`.
  - All `36 / 36` Phase 2 receipts (`6` feasibility + `6` `s01` + `6` `s02` + `10` `s03` + `8` `s04`) pass artifact integrity (`35 / 36` full Git provenance; historical `panel-s01` gap attested).

