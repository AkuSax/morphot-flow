# GSE248082 record, donor and tissue review

Scope: external validation only. No expression values, count matrices or model outputs were opened. Records are labelled by ordinal (1–17) and upload batch (A = submitted Nov 17 2023, 9 records; B = submitted Feb 20 2024, 8 records). Sample, SRA, BioSample and slide identifiers are kept in local scratch and are not written here.

## Sources

- GEO series [GSE248082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248082): status public Nov 22 2024; series last update Jul 14 2025; design text says "nine human IPF tissues from different patients" (one fresh frozen, eight PPFE). Local cached copy.
- Publication: [Eur Respir J 2025, doi:10.1183/13993003.01114-2024](https://doi.org/10.1183/13993003.01114-2024), [PMC12140907](https://pmc.ncbi.nlm.nih.gov/articles/PMC12140907/). The NCBI PubMed record for the article matches the PubMed link in the GEO series (checked with E-utilities, Dec 20 2026).
- Per-record BioSample XML (public attributes only).
- GEO supplementary file listing (sizes and upload times).
- Per-spot barcode lists (public, about 25 KB each, fetched into local scratch). Used only to compare spot sets against tissue flags.

## Duplicate records

Two same-capture pairs exist: batch-A records 5 and 7 are re-uploaded as batch-B records 15 and 16. Each pair shares an identical position table, hi-res PNG dimensions and spot scale.

- **Pair 7/16**: identical barcode lists, identical feature-table size and identical matrix file size. Treat as one capture. Keep record 7 (earlier upload) and exclude 16.
- **Pair 5/15**: same position table and image geometry, but different processing. Record 15 lists all 4,992 spots as barcodes; record 5 lists its 4,076 in-tissue spots. Feature tables differ (18,085 vs 37,082 rows) and matrix sizes differ (80.3 MB vs 99.6 MB). Record 15 fails the tissue-call check (below). Record 5 is retained.

The earlier brief found 10 distinct IPF image layouts. This review confirms that count on the position tables and adds data-level evidence for both pairs.

## Donor count

- Batch A contains 9 IPF records, matching the design text's "nine patients".
- Batch B adds 3 IPF records. Two are re-uploads (above). The third, record 17, is a fresh-frozen Visium capture with a distinct position table and different image dimensions.
- Distinct IPF captures after de-duplication: 10.
- The publication reports 12 IPF lungs for spatial work, and 5 controls. The paper alone does not reconcile the two repeated image pairs with patient counts.

Conclusion: the spatial IPF set contains between 9 and 10 donors. Whether record 17 comes from a new patient or a second block of a batch-A patient cannot be resolved from public data. Controls: 5 distinct captures, so at most 5 donors. The publication cites "4 normal human lungs" in one figure legend and 5 elsewhere; this is unreconciled.

## Release dates and supersession

All 17 records share public date Nov 22 2024. Batch A was submitted Nov 17 2023 and batch B Feb 20 2024. GEO does not mark any record as superseded, and the series update of Jul 14 2025 is not explained in the cached metadata. Without an author-supplied map, the conservative rule is to keep the earliest-submitted record that passes QC.

## Tissue QC

- Tissue calls: barcode lists equal the in-tissue flags for 16 of 17 records. Record 15 is the exception (4,992 barcodes vs 4,076 flagged).
- In-tissue fraction: 0.36 to 0.946.
- Positions outside the estimated full-resolution frame: 329 spots, all off-tissue, in controls 11 (265) and 12 (64).

## Image frames

- Hi-res PNG dimensions: longer side 2,000 px for every record; shorter side 1,789 to 2,000 px.
- Estimated full-resolution frames: 4.0 to 420.8 megapixels (median 10.5 IPF, 79.7 control).
- Rounded full-resolution spot diameters: 16, 18, 19, 34, 35, 92 and 184 px. Physical calibration is not in the metadata, so scale cannot be equated across records.

## Eligibility groups (conservative)

Retained: 15 records (10 IPF, 5 control). Excluded: record 15 (tissue-call mismatch) and record 16 (same capture as 7).

| Group | IPF | Control | Use |
|---|---|---|---|
| CytAssist, 92 px scale | 2 (2, 3) | 3 (10, 11, 12) | Largest matched group. Descriptive only. |
| Visium fresh frozen, 16 px | 2 (1, 17) | 1 (13) | Too small. Not used. |
| Other scales | 6 | 1 | Not used. |

No group is large enough for a diagnosis comparison. Rutgers remains outside training and model selection.

## Reproduction

Run from the repository root:

    python -B -W error phase2/s05/rutgers/checks.py --fetch
    python -B -W error -m unittest phase2.s05.rutgers.test_checks -v

Outputs: `outputs/checks_output.txt`, `outputs/records.json`, `outputs/receipt.json`, `outputs/tests_output.txt`. Requires the local GEO cache and scratch barcode lists.

## Caveats

- Donor identity, record-to-block mapping and the content of the Jul 14 2025 series update remain unknown. Study questions for the authors are drafted in STUDY_QUESTIONS.md and remain unsent.
- No author contact has been made.
- The report uses GEO metadata, file sizes and barcode sets only. It makes no claim about expression, cell composition or model performance.
