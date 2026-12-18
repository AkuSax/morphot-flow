# Design Audit Summary (`design-s01`)

- **Status:** complete (no outcomes inspected; no model trained).
- **Headline:** Recount verified 7 IPF (8 samples, 21,928 kept tiles) and 6 control (7 samples, 6,589 kept tiles) primary donors; other ILD (6 donors, 9 samples, 28,190 tiles), inferred links, and TMA5 are excluded. Original 2+2 reservation is infeasible (pool 3/2; 3 four-donor sets; 0 eight-donor sets). Both Option A (1+1 sealed + outer CV on 6/5, pool 5/4, 60/5/180 per fold) and Option B (outer CV on all 13, pool 6/5, 150/75/2,700 per fold) preserve donor-disjointness and matched 4-vs-8 draws. Equal-tile weighting gives `B14` (8,005 tiles) 28.1% of primary weight (47.9× vs `B09`).
- **Recommendation:** Adopt **Option A** (cyclic outer CV) with **hierarchical equal group/donor/sample/tile weighting** as primary, and **Option B** plus equal-tile weighting as sensitivity checks.
- **Tests:** 8/8 stdlib unit tests passing with `-W error`.
- **Main blocker:** User must select split design (Option A vs Option B vs 1+1), designate sealed donors (if Option A), and resolve `B19` panel handling before any run.
- **Next action:** Present Option A vs Option B amendment tradeoffs at the December 23 decision.
