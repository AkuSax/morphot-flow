# Review stage P0: independent verification (development Bowel, local only)

**Status: review executed and checked. Verdict: INCONCLUSIVE.** No replication data and no pathology encoder weights are on this machine, so the central question (do frozen pathology embeddings add RNA information beyond composition?) is untested.

**Reproduced with own code** (`streams/review/recompute.py`, no scoring imports from streams.methods or core.eval):
- Paired deltas from score files match: E -0.0510, CAT +0.0015, TB +0.0045, RES -0.0017; TB bootstrap interval [-0.005, 0.013].
- TENX70 fold recomputed from raw counts and cached features: C, E and TB PCC match saved scores to 1e-8; 0 hash mismatches; panels match training-only recomputation.
- Eight saved control, measurement and planted runs rescored with 0 hash mismatches.

**Findings** (details in findings.md):
- Fatal for GO: no pathology embedding was evaluated.
- Major: the TB E penalty sits at the grid edge in 7 of 8 folds. TB minus C falls from -0.024 to +0.008 across E penalties, and its gain is 0.003 without TENX152.
- Major: the pilot -0.024 reproduces with fixed penalty 100. It is a penalty effect, not a bug or TENX70.
- Major: the validator accepts a row-rolled composition block (12 of 12). Rolling collapses PCC to about 0, so a barcode guard is needed.
- Major: ILEUM and DEGRADED are each one specimen. Brain replication shares a publication with bowel DEGRADED.
- Power: the 0.03 kidney rule depends on the proxy (MDE 0.078 pilot, 0.029 TB-C). Sign-flip minimum one-sided p is 0.0625 with 4 groups.
- Novelty not established: H&Enium is unopened (HTTP 429), and STORM was read from its abstract only.

**Recommendation: INCONCLUSIVE.**

Files: results/review/*.json, findings.md, receipt.json.
