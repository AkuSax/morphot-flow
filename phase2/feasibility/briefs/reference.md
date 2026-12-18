# reference-s01 · Independent reference compatibility

Question: is GSE136831 (IPF Cell Atlas, Adams et al., Sci Adv 2020; single-nucleus/cell
RNA) a suitable independent reference for the paired lung benchmark built on the
Vannan et al. Xenium cohort (GSE250346, 343-gene panel)?

## Known context

- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831 ; files under
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/ (gene IDs, cell
  barcodes, cell metadata table, sparse raw counts). The metadata header contains
  Subject_Identity, Disease_Identity, Library_Identity, CellBarcode_Identity.
- Spatial study: https://doi.org/10.1038/s41588-025-02080-x . Identify the tissue
  sources of both studies. Shared institutions, biobanks or earlier atlases from the
  same groups (for example GSE135893) could imply shared donors. Check; do not assume.
- Existing offline check: `phase2/integration/linkage.py` (`audit`). Reuse it read-only.
  Read `phase2/EXPERIMENT.md` and `phase2/data/README.md` items 2 and 4.
- The ordered 343-gene panel is not yet verified. Where you need the panel, use the
  best public panel gene list as an unordered set, label it as such, and do not claim
  column order.

## Investigate

1. File inventory and metadata structure; sizes. You may save the gene ID file and, if
   under 25 MB, the cell metadata table to `local/phase2/reference-s01/`. Never fetch
   the count matrix.
2. Feature identifiers (Ensembl IDs, symbols, versions, genome build).
3. Compatibility with the spatial panel: intersection size, aliases, duplicates, panel
   genes absent from the atlas.
4. Participant identity and cohort independence: donor counts by diagnosis; collection
   sites; any documented sharing of donors or tissue programs with the spatial study.
5. Diagnostic group compatibility: IPF, COPD, control definitions vs spatial cohort.
6. Measurement scale and representation: UMI counts vs probe counts, nuclei vs cells,
   chemistry, gene detection, dropouts.
7. Distribution shift: assay, site, processing, disease, cell-type composition.
8. Whether the reference supports meaningful comparisons with 4 paired patients.

## Implement (phase2/feasibility/reference/)

Expose at least:

- `normalize_ids(ids, kind)` with `kind` in {"ensembl", "symbol"} → normalized list
  plus a record of each applied rule.
- `intersect_features(panel, reference, aliases)` → panel-ordered shared list,
  reference indices, missing, duplicates, ambiguous; `aliases` may be None.
- `participant_overlap(spatial_donors, reference_donors, crosswalk)` → status in the
  contract independence vocabulary; `crosswalk` None gives `unknown`.
- `missing_metadata(records, required)` → per-field missing counts.

Tests: ordered alignment preserved, version stripping, case and alias matches reported
separately, duplicate and ambiguous IDs, empty intersection, overlap detection, unknown
crosswalk never reported as independent, missing fields counted.

## Deliver

Per `phase2/feasibility/CONTRACT.md`: SUMMARY.md, REPORT.md, findings.json, tests.
In REPORT.md also include: compatibility assessment, verified overlap statistics (state
the panel list used and its provenance), independence evidence and open questions, and
a suitability recommendation.
