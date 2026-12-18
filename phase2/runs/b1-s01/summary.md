# b1-s01 · partial

Inputs: 24 documented GSE250346 TMA1–4 samples, 19 donors (7 IPF, 6 control, 6 other ILD),
48 public files (18.6 GB), the locked sorted 343-gene panel, and the unchanged single-sample protocol.

Checks: 23 of 24 samples pass every automated criterion. One IPF sample has 342 genes, because
VPREB3 is fully removed by the QV filter. Its donor has another passing sample. Replay matched on
24 of 24 samples (VM), 15 of 15 cross-machine and 5 of 5 cached pilots. The highest peak is (2, 4) µm,
at the per-axis limit. There are 288 blinded landmark overlays, review pending. CAMEO is blocked
(no access). Midnight-12k (MIT) ran 2.07 tiles/s on 80 vCPUs.

Tests: 174 (155 existing, 19 new), all pass with -W error.

Limits: no manual landmarks, encoder scale unverified, protocol v2 undecided.

Next: user decisions on December 23 (dataset, splits, encoder, panel rule), then manual landmarks.
