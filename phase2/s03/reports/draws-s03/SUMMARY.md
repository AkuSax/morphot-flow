# Summary: `draws-s03`

**Status:** `complete` (offline production implementation and synthetic/coded-metadata validation only; no real outcomes opened, no real sealed donors designated).

**Headline:** Implemented deterministic production matched-draw generation (`generate_matched_draws_for_pool`, `build_split_manifest`), hierarchical tile weighting (`compute_tile_weights`), and coded-metadata Option A vs Option B evaluation (`compare_option_a_vs_option_b`). Both Option A (`5/4` pool: `60` `set4`, `5` `set8`, `180` nested pairs) and Option B (`6/5` pool: `150` `set4`, `75` `set8`, `2,700` nested pairs) now deliver `5/5` unique `set4` and `5/5` unique `set8` with strict `set4 ⊂ set8` nesting per fold, eliminating the legacy raw-seed collision defect, separating `draw_seed` from `model_seed`, enforcing input-order invariance, and achieving exact inverse-frequency test weights (`1.0` per tested donor). `equal_group_donor_sample_tile` weighting is verified strictly invariant to duplicating all tiles of a sample.

**Tests:** 13/13 `unittest` tests pass under `-W error`.

**Limitations:** Exact donor-to-sample linkage remains private outside coded `b1-s01/evidence.json`, so TMA analysis uses synthetic assignments alongside coded aggregate counts; `n=2` sealed evaluation remains descriptive only (`p >= 0.50`).

**Next dependency:** User approval of Option A (Stage 1-4 + Stage 5 Option B sensitivity) vs Option B-only primary design, `B19` protocol rule, and (if Option A) real sealed donor pair designation before fitting.
