# Panel and Raw Protocol v2 Reconstruction Audit (`panel-s02`)

## Question

Does candidate protocol v2 reproduce every locally available GSE250346 B1 sample from raw transcripts and registered H&E images identically to sealed `v1` outputs (and `v1 + zero VPREB3 column` for `B19`), without silent zero-filling of unverified targets or substituting cached `v1` conservation for raw rebuilds?

## Evidence inventory

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | Local raw inventory | `local/phase2/panel-s02/inventory.json` | `measured` | 20/24 samples have both raw `transcripts.csv.gz` and `HE.tif.gz` locally (19 in `b1-s01/inputs/`, `B08` H&E in `downloads/gse250346/`); 4 Other-ILD samples (`B06`, `B12`, `B23`, `B24`) lack raw files locally |
| E2 | Existing s01 verification | `local/phase2/panel-s02/existing_s01_verification.json` | `measured` | Independently re-verified `B08`, `B19`, and `B20` against raw input hashes and `v1` outputs (`all_checks_pass=true`) |
| E3 | Serial v2 rebuilds (17 remaining) | `local/phase2/panel-s02/comparisons.json` | `measured` | All 17 remaining locally available samples (`B01`–`B05`, `B07`, `B09`–`B11`, `B13`–`B18`, `B21`, `B22`) rebuilt serially and matched `v1` bit-for-bit (`all_checks_pass=true`) |
| E4 | Complete 24-sample summary | `local/phase2/panel-s02/all24_summary.json` | `measured` | `n_total=24`, `n_pass=20`, `n_fail=0`, `n_unresolved=4`, `n_pending=0`; 15/15 primary IPF+Control samples verified |
| E5 | Locked 343-gene panel | `phase2/b1/REPORT.md` | `documented` | Sorted 343-gene panel SHA-256 `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158` |

## Assessment

### Per-sample reconstruction verification table (all 24 B1 samples)

All 20 locally available samples were verified for ordered gene identities, locked panel SHA-256, row IDs and ordering, tile coordinates, image features (`X`), RNA counts (`Y`), per-tile totals, transcript conservation, registration diagnostics (`dx`, `dy`, `r_peak`), and pre-/post-QV panel membership (`0` unexpected raw targets, `0` missing raw targets across all 20).

| Code | Source | Raw inputs | Status | Rows | Total counts | Zero tiles | Pre/Post-QV genes | Y compare | Peak `(dx, dy)` µm | `r_peak` | Reg exact | Wall (s) |
|---|---|---|---|---:|---:|---:|---|---|---|---:|---|---:|
| B01 | `panel-s02` | tx+he | `v2_pass` | 346 | 1,211,781 | 0 | 343 / 343 | `exact_v1` | `(2.0, 2.0)` | 0.4318 | yes | 100.6 |
| B02 | `panel-s02` | tx+he | `v2_pass` | 1,169 | 3,394,676 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4472 | yes | 141.7 |
| B03 | `panel-s02` | tx+he | `v2_pass` | 1,872 | 5,394,398 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.3017 | yes | 187.9 |
| B04 | `panel-s02` | tx+he | `v2_pass` | 3,616 | 12,485,827 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.7450 | yes | 339.8 |
| B05 | `panel-s02` | tx+he | `v2_pass` | 3,607 | 10,375,992 | 3 | 343 / 343 | `exact_v1` | `(2.0, 2.0)` | 0.3531 | yes | 336.5 |
| B06 | `none` | missing both | `unresolved_missing_both` | — | — | — | — | — | — | — | — | — |
| B07 | `panel-s02` | tx+he | `v2_pass` | 807 | 1,854,501 | 6 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4489 | yes | 103.1 |
| B08 | `panel-s01` | tx+he | `v2_pass` | 341 | 919,778 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.5674 | yes | 115.5 |
| B09 | `panel-s02` | tx+he | `v2_pass` | 167 | 398,663 | 10 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4579 | yes | 102.7 |
| B10 | `panel-s02` | tx+he | `v2_pass` | 1,818 | 5,387,108 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4162 | yes | 175.4 |
| B11 | `panel-s02` | tx+he | `v2_pass` | 1,715 | 3,048,578 | 47 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.3385 | yes | 128.4 |
| B12 | `none` | missing both | `unresolved_missing_both` | — | — | — | — | — | — | — | — | — |
| B13 | `panel-s02` | tx+he | `v2_pass` | 2,773 | 9,939,248 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.5798 | yes | 432.9 |
| B14 | `panel-s02` | tx+he | `v2_pass` | 8,005 | 20,457,544 | 13 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.3470 | yes | 628.3 |
| B15 | `panel-s02` | tx+he | `v2_pass` | 5,923 | 19,893,224 | 9 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.3539 | yes | 643.1 |
| B16 | `panel-s02` | tx+he | `v2_pass` | 5,935 | 13,566,575 | 19 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4044 | yes | 453.6 |
| B17 | `panel-s02` | tx+he | `v2_pass` | 986 | 2,011,166 | 5 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.4304 | yes | 147.8 |
| B18 | `panel-s02` | tx+he | `v2_pass` | 1,985 | 6,855,644 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.6608 | yes | 206.3 |
| B19 | `panel-s01` | tx+he | `v2_pass_flagged_zero` | 2,042 | 6,035,388 | 0 | 343 / 342 (`VPREB3`: 82 raw) | `v1_plus_zero_VPREB3` | `(0.0, 0.0)` | 0.5877 | yes | 257.9 |
| B20 | `panel-s01` | tx+he | `v2_pass` | 875 | 2,602,407 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.6340 | yes | 159.4 |
| B21 | `panel-s02` | tx+he | `v2_pass` | 3,027 | 10,081,259 | 0 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.6140 | yes | 272.3 |
| B22 | `panel-s02` | tx+he | `v2_pass` | 1,938 | 6,572,581 | 4 | 343 / 343 | `exact_v1` | `(0.0, 0.0)` | 0.5216 | yes | 218.4 |
| B23 | `none` | missing both | `unresolved_missing_both` | — | — | — | — | — | — | — | — | — |
| B24 | `none` | missing tx (he present) | `unresolved_missing_tx` | — | — | — | — | — | — | — | — | — |

### Key findings

- **100% primary cohort coverage (`15/15` IPF + Control samples):** Every single primary IPF and Control sample (`B01`–`B04`, `B07`–`B11`, `B13`–`B14`, `B17`–`B20`) is independently verified from raw inputs under protocol v2.
- **Zero discrepancies across 20 rebuilt samples:** All 19 passing samples match `v1` bit-for-bit across all 9 required checks; `B19` matches `v1 + zero VPREB3 column` bit-for-bit. No silent zero-filling occurred (`measured_zero_retained` is empty on all 19 other samples and `{"VPREB3": 82}` on `B19`).
- **Smallest remaining verification job for the 4 unresolved Other-ILD samples:** Fetch 7 public GEO files (`B06`, `B12`, `B23` transcripts + H&E; `B24` transcripts only; ~3.1 GB total) when downloads are authorized, then run `verify_panel_s02.py rebuild-remaining --codes B06 B12 B23 B24` (~12–15 min locally or ~3 min on VM).

## Utilities and tests

- `phase2/validity/panel/panel-s02/verify_panel_s02.py`: raw inventory, hash recheck, serial protocol v2 runner, exact v2-vs-v1 comparator, and 24-sample summarizer.
- `phase2/validity/panel/panel-s02/test_panel_s02.py`: 11 deterministic offline unit tests passing with `-W error` (`0.112s`).

## Unresolved dependencies

- `U1`: 4 descriptive Other-ILD samples (`B06`, `B12`, `B23`, `B24`) lack local raw files (no downloads permitted in `s02`).
- `U2`: User decision required to adopt candidate protocol v2 (retain `B19`) vs exclude `B19`.

## Recommendation

Candidate protocol v2 is verified on all 15/15 primary IPF+Control samples and 20/24 total samples with zero discrepancies. Adopt protocol v2 (pending user approval) and keep `B06`, `B12`, `B23`, `B24` marked `unresolved` until their 7 missing raw files are downloaded and rebuilt. **Reversal criterion:** Any count, gene-order, coordinate, or registration mismatch on `B06`, `B12`, `B23`, or `B24` when rebuilt from raw inputs would block protocol v2 for Other-ILD samples.
