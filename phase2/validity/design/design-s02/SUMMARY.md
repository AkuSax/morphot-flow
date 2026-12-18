# Design Corrective Audit (`design-s02`)

- **Status:** `complete` (offline design and verification audit; no model training, no real IDs, no actual sealed donors designated).
- **Headline:** Implemented and tested an enforced 6-stage Option A → Option B schedule blocking premature sealed-donor access, post-hoc Option B selection under confirmatory lock, and duplicate Stage 4 reads. Independent verification confirms all binomial counts (`60/5/180` Option A; `150/75/2,700` Option B), catches a new defect (**raw seeds `0..4` repeat 8-donor sets in all 6/6 Option A folds: only `3/5` unique `set8`**), quantifies cyclic same-TMA pairing imbalance (`4/6` pairs in Option A; `3/7` in Option B vs `30.0%`/`26.2%` all-pairs), and shows `B19` exclusion leaves split counts unchanged while shifting `equal_tile` weight (`B14`: `28.1% → 30.2%`).
- **Tests:** `10` passed, `0` failed (`-W error`).
- **Main blocker:** User decisions on December 23 (split schedule and `EXPERIMENT.md` amendment, `B19` protocol v2 vs exclusion, and actual sealed pair designation only after approval).
- **Next action:** Review `EXPERIMENT_AMENDMENT_PROPOSAL.md` alongside `panel-s02` and `leakage-s02`, decide whether to adopt the 6-stage schedule, and switch Option A's 8-donor arm to exhaustive enumeration of all 5 distinct sets.
