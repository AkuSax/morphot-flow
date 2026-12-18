# recovery-s02 summary

**Status:** partial. The source-side power analysis and the one-command runner are complete.
The column order is still not recovered, because the gated release shard is not available.

**Headline (measured):** In one public GEO sample, about 12.5k cells and all 343 panel
features are present under D1, D2 and D3. No column is all-zero or tied. A self-permutation
check returns `verified` with the correct order under every definition. About 1,000 to 5,000
paired cells are enough to match all 343 columns. Signature plus centroid makes every cell
unique, using a proxy centroid. The name set equals Supplementary Table 8, and all 35 swapped
genes are nonzero. A marker check (inferred) suggests the file carries the corrected labels.
`record_check` verified a simulated release end to end in 4 s at a peak of 351 MB.

**Tests:** 37 synthetic unit tests, 0 failures (24 from s01, 13 new).

**Main blocker:** One gated CAMEO-Lung shard that contains this sample (U3). The authors have
not answered (U1).

**Next action:** Once the user has a shard, run:
`.\run.ps1 python -m phase2.feasibility.recovery.record_check <shard.arrow> local/phase2/downloads/gse250346 auto all`.
Adopt the order only if the result is `verified`.
