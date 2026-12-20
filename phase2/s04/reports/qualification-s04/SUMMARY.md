# `qualification-s04` Summary

- **Status:** `complete` (strictly synthetic; `real_scientific_claim_eligible = False`).
- **Headline:** Extended `phase2/production/controls/` to run all 13 canonical methods separately in a single comparison matrix while preserving 100% backward compatibility with `s03`. Built `phase2/production/qualification/` with the full 343/336 protocol-equivalent synthetic fixture, Option A/B config builder, double-run comparator, and local timing benchmark.
- **Test count:** `16/16` passing under `-W error` (`11/11` unchanged `test_controls_s03.py` + `5/5` new `test_qualification_s04.py`).
- **Benchmark:** Measured `20.527 s` per fold-draw (budgets 4 and 8, all 13 methods, rank-16 MLP, 100-cell mixtures, 343/336 panel) on 16 local CPUs. Double-run projections: Option A `20.53 min` sequential / `1.71 min` parallel (`n2-standard-16` ~$0.0222); Option B `23.95 min` sequential / `2.00 min` parallel (`n2-standard-16` ~$0.0258). GPU adds cost with no speedup for CPU-only `MLPRegressor`.
- **Remaining limitations:** Real image-only cell-composition estimator remains unresolved on real data; GSE136831 donor independence remains `unknown`; full 30/35-fold-draw execution runs in Wave 2 integration.
- **Next dependency:** Wire `METHOD_IDS_S04`, `SCENARIO_EXTENSIONS_S16_S18`, and `compare_qualification_runs` into `experiment_runner.py` and `scenarios.py` during Wave 2.
