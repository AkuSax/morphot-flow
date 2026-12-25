# s10 results | 21 December 2026 | exploratory

**Verdict by the frozen rule: CANNOT TELL.** There is a small signal in all nine donors, but it is below the size fixed in advance for "clear", and about half of it is shared with a neighbouring same-type cell. Rule: [PROTOCOL.md](PROTOCOL.md). Numbers: [summary.json](summary.json).

## Main table (donor means, 95% interval)

| Quantity | Value | Donors above 0 |
|---|---:|---:|
| Image vs residual, r | 0.037 (0.030 to 0.044) | 9/9 |
| Noise ceiling | 0.40 | |
| r / ceiling | 0.091 (0.077 to 0.105) | 9/9 |
| Residuals permuted, r | 0.001 | 5/9 |
| Same cells: own residual / neighbour's residual | 0.037 / 0.019 | |
| Own minus neighbour | 0.019 (0.015 to 0.023) | 9/9 |
| Context baseline alone, r with expression | 0.20 | 9/9 |

Per donor about 1,190 cells, 5 types and 540 type-gene pairs; 27% of detected pairs were dropped for low reliability.

**Why not another verdict.** "Clear" needed r/ceiling at least 0.10 (got 0.091) and a cell-specific share at least 0.50 (got 0.4997). "No signal" needed the upper bound below 0.10 (got 0.105) and detection of a planted effect of 0.040 or less. Planted 0.05 and 0.10 were detected, recovered as 0.009 and 0.033; 0.02 was not. Both misses are narrow.

## By type and variant

| Type | r | r/ceiling | Neighbour r |
|---|---:|---:|---:|
| Fibroblast | 0.059 | 0.14 | 0.026 |
| AT2 (8 donors) | 0.045 | 0.11 | 0.018 |
| Myeloid | 0.042 | 0.10 | 0.025 |
| Secretory (5 donors) | 0.034 | 0.08 | 0.018 |
| Endothelial | 0.024 | 0.06 | 0.013 |
| T/NK (5 donors) | 0.016 | 0.04 | 0.009 |

Holm-corrected p below 0.001 for the four types with 7 or more donors. Variants (r): centre tokens 0.041, CLS 0.012, pooled ridge 0.038, broad types 0.043, no depth term 0.043.

## Strongest contrary evidence
The top genes are often not the type's own: in "fibroblasts" PTPRC, CD3E, CD2 and PECAM1; in "AT2" LUM, DCN and PECAM1. This looks like transcripts from an overlapping or touching cell, or a mistyped cell, which the crop can see. It is not evidence of cell state.

**Post hoc** ([posthoc.json](posthoc.json)):

| Genes | r | r/ceiling | Neighbour r |
|---|---:|---:|---:|
| Own lineage markers | 0.072 | 0.14 | 0.039 |
| Other lineages' markers | 0.046 | 0.10 | 0.019 |
| Not a marker (most genes) | 0.031 | 0.08 | 0.016 |

Own-marker signal may partly be identity strength (pure versus mixed cell), not a state.

## Limits
- The image recovers lineage poorly here (balanced accuracy 0.12 to 0.31; chance 0.08), so typing or pipeline power is weak.
- Ceiling assumes independent measurement noise between count thirds. Spillover and segmentation error count as signal.
- Coarse types: a "within-type" effect may be a subtype. Held-out molecules support most type calls, but "other epithelial", AT1 and ciliated are weak.
- Unassigned cells (7 to 23% by donor) are not scored.
- Five donors share a slide; intervals are optimistic. 1-2 um pairing error. One frozen encoder, linear model, at most 1,500 cells per donor. More data might raise r.

## Deviations
- Before any result: thirds instead of halves; planted effect placed on shuffled residuals. The protocol was edited for the second before the first run; the final hash is in `local/phase2/s10/protocol.sha256`.
- The lineage-marker split and the typing check were added after seeing results.
- Literature: several papers were only keyword-scanned.

Run: `python -B -m phase2.s10.run`, `-m phase2.s10.posthoc`, `-m unittest phase2.s10.test_s10` (9 pass). Cell counts per type and donor are in `summary.json` under `typing_seed0`.
