# Brief: external (`external-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, `phase2/feasibility/REPORT.md`, `phase2/b1/REPORT.md`, and this brief. Own `phase2/validity/external/external-s01/` and ignored `local/phase2/external-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Systematic search for external validation cohorts:**
   - Search primary papers, GEO, and public spatial repositories for human lung cohorts with paired histology and spatial RNA.
   - Prioritize IPF and healthy controls. Seek independent donors, usable image registration, documented patient links, and compatible gene coverage.
   - Check cohort reuse, access, licensing, assay, spatial resolution, and data volume.
   - Distinguish confirmed facts from metadata estimates. Do not accept new licenses, request access, or contact authors.
2. **Rank candidates & smallest decisive test:**
   - Rank up to three credible candidates. Give accession links, exclusion reasons, and the smallest decisive test for each.
   - Include a negative search record (exact queries, repositories, dates, and exclusion counts) if none qualify.
   - Treat CAMEO as a same-cohort cross-check. Treat additional `GSE250346` donors as cohort expansion. Neither establishes independent external validation.
   - Keep this search separate from B1 approval. Do not require another dataset solely because B19 has zero retained `VPREB3` counts.

## Deliverables

- `phase2/validity/external/external-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check external-s01`.
