# Summary: alignment-s01

- **Status:** `partial` (automated verification complete; human landmark review and real-feature slide probe pending).
- **Headline:** All 24 B1 samples reproduce their `corr.npy` registration peaks (`0` mismatches) and pass the `|dx|, |dy| <= 4 µm` per-axis rule, with 3 nonzero peaks confined to TMA1 (`B01`, `B05` at `(2, 2)` µm; `B06` at `(2, 4)` µm, radial `4.472 µm`). All 288 blinded overlays (`12` per sample) are intact with `0` ID leaks in `review.csv`, but all 24 samples remain unreviewed (`pending`). Leave-one-slide-out removes `0` cross-slide donors (all 5 multi-sample donors share one slide), and holding out TMA2 leaves only `3` Control donors (infeasible for 4-vs-8 matched draws).
- **Tests:** 13 passed, 0 failed (`-W error`).
- **Main blocker:** Human review of the 288 blinded overlays (`>= 10` landmarks within `5 µm` per sample, TMA1 first) has not been performed.
- **Next action:** Complete blinded manual review prioritizing the 72 TMA1 overlays via `review_workflow.build_priority_queue`; decide encoder before running the donor-disjoint slide probe; optionally execute transcript-level `±2`/`±4 µm` shift sensitivity on real samples.
