# provenance-s01 summary

**Status:** partial — all local provenance, panel, `VPREB3`, denominator, and mixture checks are verified; donor crosswalk (U1) remains unresolved.

**Headline:**
- `GSE136831` vs `GSE250346` donor independence stays `unknown` (0 label hits across 35 spatial and 78 atlas donors; no published crosswalk; Adams Table S1 blocked). `GSE135893` remains excluded (3 matching spatial labels).
- Sorted 343-gene panel digests (`ae3a7df6…` vs `cedde95c…`) are identical sets differing only by trailing LF. Direct overlap against `GSE136831` verifies 336 exact genes, 1 alias (`CCN2`/`CTGF`), and 6 absent genes.
- `VPREB3` is in the 336 exact genes (IPF `1.24%`, Control `0.41%` non-multiplet detection; not in the 54 `<1%`-in-both genes). Under protocol v2, `B19` keeps a zero column, so `VPREB3` enters both arms if retained.
- The 54 low-detection genes use non-multiplet denominators (`144,404` IPF, `95,303` Control; `5,278` multiplets and `67,943` COPD excluded).
- Random mixtures (`68.5%`/`77.3%` myeloid) are not comparable sampling units to spatial Xenium; stratified Control reuses cells in `15/26` donors (2 skipped).

**Tests:** 12 passed, 0 failed (`-W error`).

**Main blocker:** U1 — no donor crosswalk or control-lung procurement statement.

**Next action:** Coordinator records `independence=unknown`, keeps paired-only feasibility separate, and confirms `CCN2`/`CTGF`, `VPREB3`/`B19`, and dual shuffled-gene controls (336 vs 54-fixed).
