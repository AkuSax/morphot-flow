# reference-s01 summary

**Status:** partial. GSE136831 is conditionally suitable as the atlas reference. Donor independence is `unknown` because no crosswalk exists.

**Headline:**
- The atlas metadata is complete (measured): 312,928 cells, 78 subjects (32 IPF, 28 Control, 18 COPD), 107 libraries.
- Panel overlap (measured), using Supplementary Table 8 as an unordered set:
  - 336 of 343 genes match exactly.
  - CCN2 ↔ CTGF matches through a versioned HGNC alias.
  - CD68, PDGFRA, SOX2, FKBP11, MS4A7 and SAA2 are absent from the atlas.
- The diseased tissue comes from different institutions: Brigham and Women's/Yale for the atlas (inferred), VUMC/Norton for the spatial cohort (documented). Overlap is unlikely, but disjointness is undocumented.
- The atlas is about 70% myeloid cells; the spatial data is 20–26% (measured).
- GSE135893 probably shares donors with the spatial cohort (inferred).

**Tests:** 22 passed, 0 failed.

**Main blocker:** no donor crosswalk or statement on cohort disjointness. Adams Table S1 could not be retrieved.

**Next action:** the coordinator verifies the ordered panel and decides on the alias. The user or the authors supply cohort-source records.
