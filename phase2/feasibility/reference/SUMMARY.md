# reference-s02 summary

**Status:** complete for the s02 brief, panel detection in GSE136831. Donor independence is still `unknown` (U1).

**Headline (measured):**
- The matrix SHA-256 matches SHA256SUMS. The file is 45,947 genes × 312,928 cells with 692.8M entries.
- Column sums equal the metadata nUMI, and stored entries equal nGene, for all 312,928 cells.
- Streaming took 311 s with a 689 MB peak.
- Detection across the 336 exact genes, after excluding multiplets:
  - IPF median 5.7% of cells. Control median 4.5%.
  - 54 genes are below 1% in both groups.
  - The panel takes about 3.7% of each cell's UMIs.
- Random donor-balanced 100-cell mixtures (seeds 0–4) have no zero totals. Median panel totals are 27,954 (IPF) and 19,922 (Control). They are 68–77% myeloid.
- The lineage-stratified variant needs replacement:
  - IPF: 7 of 32 donors.
  - Control: 15 of 26 donors, and 2 more donors were skipped.

**Tests:** 33 passed, 0 failed.

**Main blocker:** no donor crosswalk (U1).

**Next action:** the coordinator sets the mixture count per donor and the stratification target (U7). The coordinator also decides how the shuffled-gene control treats the 54 low-detection genes (U8).
