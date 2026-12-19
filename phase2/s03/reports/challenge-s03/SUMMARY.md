# `challenge-s03` Summary

- **Status:** `complete` (`19/19` tests passing under `-W error`; post-fix recheck complete).
- **Headline:** Independent end-to-end adversarial review tested all 18 required attack vectors against `phase2/production/` using synthetic cohorts. Initial review found zero blocking defects and 3 `Nonblocking engineering issue` defects (`V01`, `V06`, `V10`). After coordinator fixes, independent recheck confirmed **all three resolved**: `17/18` vectors are now `Rejected with evidence`, `1/18` is `Documented scientific limitation` (`V18`), and **0** defects remain open.
- **Recheck results:**
  1. **V01 (`isolation/guards.py:223-250`):** Fixed. `SealedOutcomeBoundary.scoring_outcomes` rejects `execution_token=None` and blank strings with `UndeclaredAccessError`.
  2. **V06 (`runner/experiment_runner.py:841-951`):** Fixed. Stage 4 dynamically selects `donors_4`/`donors_8`, logs paired exposure with exact budget (`4`/`8`) and atlas exposure (`budget=None`), and persists `exposure_ledger.json`.
  3. **V10 (`controls/baselines.py`):** Weighting/deduplication fixed (`direct_ridge=0.0`, `direct_mlp=0.0`, `knn5=0.0`, `pca_ridge=1.95e-14`, collapsed `X`/`w` diff `0.0`). Note: `PCA+MLP` (`L-BFGS`) shows `0.0832` sensitivity to `~1.8e-15` float64 rounding in projected PCA scores, not a weighting bug.
- **Next dependency:** Coordinator seals `phase2/s03/receipts/challenge-s03.json`.
