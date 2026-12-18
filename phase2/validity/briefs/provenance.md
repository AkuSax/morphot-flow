# Brief: provenance (`provenance-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, `phase2/feasibility/reference/`, `phase2/feasibility/REPORT.md`, and this brief. Own `phase2/validity/provenance/provenance-s01/` and ignored `local/phase2/provenance-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Cohort & donor reuse audit:**
   - Check `GSE136831` and `GSE250346` against primary publications, supplements, repositories, and public donor metadata (also inspect cached metadata in `local/phase2/reference-s01/` and `reference-s02/` read-only, plus public web/GEO checks if needed, recording exact access dates).
   - Trace source cohorts and possible reuse. Cite exact records and access dates.
   - Never infer independence from different institutions alone. Use the existing independence vocabulary (`overlap_observed`, `no_observed_overlap`, `independence_documented`, `unknown`).
   - Keep `GSE135893` excluded unless decisive contrary evidence emerges.
2. **Gene panel & detection audit:**
   - Verify the 336 exact genes, one alias (`CCN2`/`CTGF`), and six missing genes between `GSE136831` and the 343-gene locked panel.
   - Check whether `VPREB3` enters the primary endpoint (both in the 336-gene atlas arm and in B19).
   - Confirm the denominator for the 54 low-detection genes (< 1% detection).
3. **Atlas mixtures & sensitivity controls:**
   - Audit the reported myeloid fractions (68–77% in random mixtures) for comparable cell definitions and sampling units.
   - Specify a lineage-stratified sensitivity analysis and shuffled-gene controls (using `local/phase2/reference-s02/` artifacts if verified, or documenting exact specs).
   - State which claims remain permissible if donor independence stays `unknown`.
   - Keep paired-only feasibility separate from atlas validity.

## Deliverables

- `phase2/validity/provenance/provenance-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check provenance-s01`.
