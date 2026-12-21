# s06 synthetic challenge results (aggregate)

Criteria frozen before scoring: see CRITERIA.json and FREEZE.json. Synthetic sensitivity only; this does not show that the original alignment is correct.

| method | verdict | failed | P1 median / P90 µm (coverage) | FAR [95% CI] | FRR | abstain on acceptable | no-signal accept | jittered vs legacy median µm | ECE |
|---|---|---|---|---|---|---|---|---|---|
| center | FAIL | P1, P2, P4, P6 | 5.00 / 9.76 (1.00) | 1.000 [1.000, 1.000] | 0.000 | 0.000 | 1.000 | 8.00 vs 8.00 | 0.453 |
| accept_all | FAIL | P1, P2, P4, P6 | 5.00 / 9.76 (1.00) | 1.000 [1.000, 1.000] | 0.000 | 0.000 | 1.000 | 8.00 vs 8.00 | 0.453 |
| abstain_all | FAIL | P1, P3, P6, P7 | – / – (0.00) | 0.000 [0.000, 0.000] | 0.000 | 1.000 | 0.000 | – vs – | – |
| centroid_leak | FAIL | P1, P2, P3, P6 | 1.20 / 26.81 (1.00) | 0.071 [0.054, 0.089] | 0.852 | 0.000 | 0.000 | 5.31 vs 7.97 | 0.507 |
| verify | FAIL | P1, P3 | 0.17 / 0.38 (0.04) | 0.009 [0.003, 0.014] | 0.043 | 0.937 | 0.000 | 0.24 vs 0.18 | 0.255 |
| nearest_blob_leak | FAIL | P1, P2, P3, P6, P7 | 0.11 / 13.12 (1.00) | 0.433 [0.388, 0.478] | 0.261 | 0.000 | 0.000 | 6.72 vs 5.28 | 0.362 |

Methods: center: n=2460, 12.4 s, source None; accept_all: n=2460, 10.5 s, source None; abstain_all: n=2460, 12.7 s, source None; centroid_leak: n=2460, 100.9 s, source None; verify: n=2460, 37.3 s, source be10d08da216; nearest_blob_leak: n=2460, 117.9 s, source None
