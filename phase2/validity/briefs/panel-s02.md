# Brief: panel (`panel-s02`)

Read `AGENTS.md`, `phase2/validity/CONTRACT_S02.md`, and this brief. Own `phase2/validity/panel/panel-s02/` and ignored `local/phase2/panel-s02/`. Do not edit shared files or `panel-s01/`, commit, delegate, download missing raw files, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Independently inventory all 24 samples** and confirm local raw input availability (`transcripts.csv.gz` and `HE.tif.gz`) across `local/phase2/b1-s01/inputs/` and `local/phase2/downloads/gse250346/` (read-only). Do NOT download missing raw files.
2. **Verify the existing three reconstruction results** (`B08`, `B19`, `B20`) against their underlying raw inputs and `local/phase2/b1-s01/vm/run1/` v1 artifacts.
3. **Execute candidate protocol v2 serially** (one sample at a time on this 16 GB machine) on every remaining locally available sample (target: 20/24 samples, subject to actual input availability), writing outputs to `local/phase2/panel-s02/rebuild/<CODE>/`.
4. **Compare each reconstruction against the original `v1` artifacts** (`local/phase2/b1-s01/vm/run1/<GSM>/`), verifying exact agreement for:
   - Ordered gene identities (and locked 343-gene SHA-256 `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`)
   - Row identities and ordering
   - Tile coordinates
   - Image features (`X`)
   - RNA counts (`Y`)
   - Per-tile count totals
   - Transcript assignment and conservation
   - Registration diagnostics
   - Panel membership before and after QV filtering
5. Require exact `v1` agreement for passing samples and exact `v1 + zero VPREB3 column` agreement for `B19`. Reject silent zero-filling of unverified targets.
6. Record unexpected raw targets, missing targets, and all discrepancies.
7. Produce a compact, reproducible per-sample evidence table covering all 24 samples (20 locally reconstructed + 4 explicitly unresolved, specifying the smallest remaining verification job for those 4 samples). Never substitute cached `v1` count conservation for raw `v2` reconstruction.

## Deliverables

- `phase2/validity/panel/panel-s02/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}` plus your verification script/module.
- Ensure `test_*.py` uses package-relative or fallback imports so `.\run.ps1 python -W error -m tools.suite phase2` passes cleanly.
- Validate with `.\run.ps1 python -m phase2.validity.handoff_s02 check panel-s02`.
