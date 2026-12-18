# external-s01 summary

- **Status:** `partial` (systematic public web search completed; candidate metadata not downloaded or pixel-verified)
- **Headline:** Independent paired human lung IPF+control spatial cohorts are scarce, and no independent public Xenium cohort was found. Three Visium candidates merit staged metadata checks, led by `S-BSST1410`/`E-MTAB-14121` (4 IPF + 4 healthy controls, 25 sections, full-resolution H&E, ungated CC0 processed outputs). `CAMEO-Lung`, `GSE276934`, and `GSE250346` expansions are excluded as non-independent.
- **Test count:** 12 unit tests (`-W error`), 0 failures (`candidates.py` classification, ranking, vocabulary, and search-log validation).
- **Main blocker:** No candidate has verified `independence_documented` status, measured pixel scale (`µm/px`), verified spot-to-H&E registration, or exact 343-gene panel overlap. None of this blocks GSE250346 B1 approval or relates to B19 `VPREB3` retention.
- **Next action:** Keep B1 approval decoupled from external validation. After the December 23 dataset decision, run the smallest decisive test on `S-BSST1410`/`E-MTAB-14121` (1 HC + 1 IPF Space Ranger folder) to check pixel scale, overlay alignment, and 343-gene overlap.
