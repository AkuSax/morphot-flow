# Phase 2 validity audit contract v1.0

Question: Can GSE250346 B1 (24 documented TMA1–4 samples, 19 donors) validly support the December 23 dataset decision and the January 20 paired-vs-atlas experiment, and which problems require a different dataset?
This audit performs independent verification only. Do not train an image-to-RNA model or inspect Phase 1 outcomes.

## Baseline preservation and prior knowledge

- Baseline commit: `8a93d0c` (174 Phase 2 tests passing with `-W error`; 6 sealed feasibility receipts verified).
- Original `phase2/CONTRACT.md`, `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, `phase2/b1/`, `phase2/b1/SPLITS.md`, `phase2/b1/REPORT.md`, and `phase2/runs/b1-s01/` remain intact.
- Protocol v2 and all new split/weighting/encoder designs are **candidates** until the user decides.
- **Explicit prior knowledge from `b1-s01` (not blinded):**
  - **B19 (IPF, TMA4):** 342 of 343 genes observed post-QV; `VPREB3` has 82 raw transcripts, all below QV 20. The donor's other sample (`B20`) passes.
  - **TMA1:** 3 of 6 TMA1 samples have nonzero registration grid peaks (`B01`, `B05` at `(2, 2)` µm; `B06` at `(2, 4)` µm, at the 4 µm per-axis boundary). No other TMA has nonzero grid peaks.
  - **Blinded overlays:** 288 overlays (12 per sample) exist in `local/phase2/b1-s01/vm/overlays/`.

## Roles, waves, and write boundaries

| Wave | Role | Run ID | Owns (committed) | Scratch (ignored) |
|---|---|---|---|---|
| 1 | panel | `panel-s01` | `phase2/validity/panel/panel-s01/` | `local/phase2/panel-s01/` |
| 1 | design | `design-s01` | `phase2/validity/design/design-s01/` | `local/phase2/design-s01/` |
| 1 | provenance | `provenance-s01` | `phase2/validity/provenance/provenance-s01/` | `local/phase2/provenance-s01/` |
| 2 | alignment | `alignment-s01` | `phase2/validity/alignment/alignment-s01/` | `local/phase2/alignment-s01/` |
| 2 | encoder | `encoder-s01` | `phase2/validity/encoder/encoder-s01/` | `local/phase2/encoder-s01/` |
| 2 | external | `external-s01` | `phase2/validity/external/external-s01/` | `local/phase2/external-s01/` |

- Write only inside your assigned `<run>` directory and scratch directory. Read-only access to the rest of `phase2/` and `tools/`.
- Only the coordinator handles Git commits, integration, shared files, `phase2/validity/REPORT.md`, `phase2/validity/DECISION.md`, `phase2/STATE.md`, and cloud resources.
- Workers must not commit, delegate, edit shared files, or manage cloud resources.
- Failed or retried attempts receive a fresh run ID (e.g., `-s02`); never overwrite sealed evidence.

## Hypotheses, thresholds, seeds, and failure rules

1. **Panel & reconstruction (`panel`):**
   - Hypothesis: B19's 342-gene output is solely caused by all 82 `VPREB3` transcripts having `QV < 20`, and candidate protocol v2 (locked sorted 343-gene panel, pre-QV raw target verification, no silent zero-fill for unverified targets) reproduces all 23 passing samples identically and matches `v1 + zero column` for B19.
   - Thresholds: Exact agreement across all 342 existing columns, 2,042 B19 row identities, image features, coordinates, tile totals, and all 56,707 tiles across 24 samples. Exact panel SHA-256 `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`.
   - Failure rule: Any discrepancy in counts, row/column identities, or unverified-target zero-filling rejects candidate protocol v2.
2. **Splits, budgets, and weighting (`design`):**
   - Hypothesis: With 7 IPF and 6 control donors (21,928 IPF and 6,589 control tiles), original 2+2 reservation is infeasible for 4-vs-8 matched draws, whereas Option A (1+1 sealed + outer CV on 5/4 pool) or Option B (outer CV on all 13 donors, 6/5 pool) preserves donor-disjointness and matched draws.
   - Seeds: `0..4` for 5 matched draws per fold; seed `0` for 10,000 paired patient bootstrap resamples.
   - Failure rule: Any leakage of evaluation RNA into fitting, preprocessing, tuning, or selection fails the split design.
3. **Reference provenance (`provenance`):**
   - Hypothesis: GSE136831 shares 336 exact genes (+1 alias, 6 missing) with the 343-gene panel, but donor independence from GSE250346 remains `unknown` unless primary records document disjoint cohorts. GSE135893 remains excluded unless decisive contrary evidence emerges.
   - Failure rule: Never infer independence from different institutions alone; `no_observed_overlap` never implies `independence_documented`.
4. **Alignment & slide effects (`alignment`):**
   - Hypothesis: Automated registration peaks pass `|dx|, |dy| <= 4` µm on all 24 samples, but TMA1 shows nonzero offsets (`B06` at `(2, 4)` µm) and manual review of 288 blinded overlays (`>= 10` landmarks within `5` µm per sample) is required before trusting alignment.
   - Thresholds: `|dx|, |dy| <= 4` µm automated; `>= 10` landmarks within `5` µm manual; prespecified `±2` and `±4` µm axis shifts.
   - Failure rule: Never invent human judgments or optimize offsets on evaluation RNA.
5. **Encoder validity (`encoder`):**
   - Hypothesis: `Midnight-12k` (MIT, ungated) is the only immediately usable permissive checkpoint, but its physical training scale is unverified and its 224 px resize from 256 px (`0.2125` µm/px, `54.4` µm FOV) changes effective pixel size to `~0.243` µm/px.
   - Failure rule: Never infer training scale from input dimensions; never use RNA to select an encoder; defer full extraction until user selection.
6. **External validation (`external`):**
   - Hypothesis: Public human lung cohorts with paired histology and spatial RNA (prioritizing IPF + healthy controls) are scarce; CAMEO is same-cohort cross-check and additional GSE250346 donors are cohort expansion, neither is independent external validation.
   - Failure rule: Document negative search if none qualify; do not require another dataset solely because B19 has zero retained `VPREB3` counts.

## Decision rules (for December 23 & January 20)

- **B1 provisional approval:** Proceeds if protocol v2 passes exact reconstruction, no disqualifying registration/slide artifact is found, and remaining user decisions (protocol v2 vs B19 exclusion, split Option A vs B vs 1+1, encoder choice, manual landmarks) are explicitly recorded.
- **Replacement trigger:** Replace GSE250346 B1 if manual landmarks fail (`< 10` within `5` µm) unrecoverably, donor/sample mapping is invalidated, or slide confounding invalidates donor-disjoint evaluation.

## Python, data access, and reporting rules

- Follow `phase2/feasibility/CONTRACT.md` conventions for Python interfaces, `ValueError` validation, identifier normalization, mapping status vocabulary (`documented`, `verified`, `inferred`, `unresolved`), independence vocabulary (`overlap_observed`, `no_observed_overlap`, `independence_documented`, `unknown`), evidence classes (`measured`, `documented`, `inferred`, `assumption`, `proposed`), and no-real-IDs in committed files.
- Tests: `test_*.py` under `phase2/validity/<role>/<run>/`, stdlib `unittest`, tiny deterministic synthetic fixtures only, no network, passing with `-W error`.
- Deliverables in `phase2/validity/<role>/<run>/`:
  1. `__init__.py`
  2. `SUMMARY.md` (<= 200 words: status, headline, test count, main blocker, next action)
  3. `REPORT.md` (sections: `Question`, `Evidence inventory`, `Assessment`, `Utilities and tests`, `Unresolved dependencies`, `Recommendation`, plus reversal evidence & limitations)
  4. `findings.json` (schema v1, validated by `python -m phase2.validity.handoff check <run>`)
  5. `test_*.py`
- Validate with `.\run.ps1 python -m phase2.validity.handoff check <run>` before returning. Return at most 120 words with run ID, status, headline, test count, blockers, and next action.
