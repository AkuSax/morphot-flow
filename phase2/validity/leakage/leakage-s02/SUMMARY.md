# leakage-s02 Summary

**Status:** partial (production interfaces verified; full EXPERIMENT.md pipeline interfaces missing)

**Headline:** All seven existing Phase 2 production interfaces (`make_batch`, `draw`, `score`, `fit_predict`, `benchmark.predict`, `b1.splits.assemble`, `linkage.audit`) pass deterministic synthetic perturbation checks for evaluation RNA, sealed RNA, unselected training RNA, evaluation ordering, duplicate donor samples, atlas IDs, and gene ordering. However, end-to-end leakage verification cannot be claimed because 10k normalization, rank-16 paired/atlas PCA, atlas mixture sampling, gene-shuffle negative control, feature selection, loss weighting, inner-CV tuning, early stopping, canonical ID normalization, explicit sealed-donor guards, and a cumulative exposure ledger do not yet exist in production code.

**Tests:** 12 passed, 0 failures (`-W error`, offline synthetic fixtures only).

**Main blocker:** Missing production implementations for the EXPERIMENT.md training/selection pipeline and unresolved biological donor independence between the spatial and atlas cohorts (`linkage.audit` returns `overlapping_donors: null` when linkage evidence is absent and uses exact string matching only).

**Next action:** Implement the missing production pipeline interfaces with a built-in sealed-donor guard, exposure ledger, and canonical identifier collision check before claiming end-to-end leakage isolation.
