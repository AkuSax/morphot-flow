# Brief: panel (`panel-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, and this brief. Own `phase2/validity/panel/panel-s01/` and ignored `local/phase2/panel-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Independently recount B19 from raw transcripts:**
   - Locate B19 raw transcripts in `local/phase2/b1-s01/inputs/` (use `local/phase2/b1-s01/evidence_codes_private.json` and `manifest.json` read-only).
   - Independently verify the 82 `VPREB3` records, maximum QV, control removal, panel membership, and zero surviving records at `QV >= 20`.
   - Verify the B19 and B20 donor link privately (in `local/phase2/panel-s01/`).
2. **Implement candidate protocol v2 outside sealed code:**
   - Implement inside `phase2/validity/panel/panel-s01/` (do not modify `phase2/b1/build.py`).
   - Use the locked sorted 343-gene panel and verify its full SHA-256 checksum (`ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`) for every sample.
   - Verify raw targets before quality filtering. Distinguish a measured target with zero retained counts from an absent or unverified target.
   - Flag unexpected non-control targets, duplicate panel names, and ambiguous mappings. Never silently zero-fill an unverified assay target.
   - Keep all original thresholds, geometry, and masks intact.
3. **Rebuild and compare:**
   - Rebuild available samples from source into `local/phase2/panel-s01/rebuild/` (note: check which of the 24 samples have raw inputs locally in `local/phase2/b1-s01/inputs/` vs missing locally; if any of the 24 raw inputs are missing locally, record exact count and either fetch only missing public GEO inputs to `local/phase2/panel-s01/inputs/` if fast or report exact coverage and test all available + B19!). Wait: public GEO downloads for missing samples are approved if needed, or check `fetch.jsonl`/manifest—keep total local download/memory reasonable and avoid concurrent large-memory jobs on this 16 GB machine.
   - Independently reconstruct expected B19 by inserting a zero column in the correct sorted position in `local/phase2/b1-s01/vm/run1/` v1 output. Compare against the raw v2 rebuild.
   - Require exact agreement for all 342 existing columns, 2,042 row identities, image features, coordinates, and tile totals.
   - Require exact agreement with v1 (`local/phase2/b1-s01/vm/run1/`) for the other 23 samples (or all rebuilt samples).
   - Verify count conservation, ordered panel hashes, donor assignments, and all 56,707 tiles. Report every discrepancy.
4. **Tests & edge cases:**
   - Unit tests (`test_*.py`) covering: missing raw targets, all-low-QV targets, QV exactly 20, unexpected genes, reordered inputs, and duplicate names.
   - Check the 336-gene projection, normalization (`10,000` + `log1p`), constant-truth PCC exclusion, and zero-total tile handling.
   - Compare eligibility and donor coverage with B19 excluded vs included under candidate protocol v2. Do not use prediction results to choose a rule.

## Deliverables

- `phase2/validity/panel/panel-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check panel-s01`.
