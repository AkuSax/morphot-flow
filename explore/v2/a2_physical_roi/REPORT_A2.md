# A2: physical, image-only ROI selection | 23 December 2026

## Gate A1: partial pass

| Question | Answer |
|---|---|
| Can four non-overlapping square windows be chosen from image tiles alone and calibrated with all cells inside? | **Yes** |
| Does V-optimal (Γ = I) beat random windows? | **Yes.** +0.0098 in noise-corrected r at 500 µm, 8 of 8 studies, p = 0.004 |
| Does it beat a cluster mix matched to the *target* tissue? | **Yes, by a small margin.** +0.0041, 7 of 8, p = 0.008. With equal numbers of cells the margin is not significant |
| Does it cleanly beat S2-omics? | **No.** With the full published score as rival it gains +0.0024 (7 of 8, p = 0.008) over the 39 sections. In the full-density image-only sections it is a tie (+0.0001 to +0.0014) |

The paper can claim a robust gain over random windows. It should not claim a clear win over S2-omics.
These are the eight studies already used for H22, so this is a robustness check and not a new confirmation.

## Setup

- **Candidates.** Squares of fixed area on tissue tiles (56 µm grid), at least half tissue. `lattice`: corners every half side, no overlap within a design. `fov`: one fixed grid of adjoining squares. At most 100 candidates, shared by all rules. The FOV grid is generic; I did not check the instrument's real FOV size.
- **Evaluation.** The section is cut at the median *tile*, with a 200 µm guard band. All cached cells on the far side are scored, in both directions. They are the same for every rule, size and geometry.
- **Calibration.** Ridge correction of the public weights at the H22 scale (2e-5), the same for every design. Features are used as stored, never standardized again.
- **V-optimal.** Γ = I, a' = 1e-4 and 2.5 cells per tile, all carried over from H22 and `grid.py`.
- **S2-omics.** `s2_full` is the score in the [public code](https://github.com/ddb-qiwang/S2Omics) (`p6_roi_selection_rectangle.py`): cube root of size x sqrt(valid area) x cosine to uniform. `s2_balance` is the cosine only, as in the current draft. Both use our clusters and greedy search, so this is an adaptation, not a run of their software.
- **Averages.** Halves, sections, donors, studies; one-sided exact sign flip. With 8 studies the smallest possible p is 0.004. No p value is corrected for multiple comparisons.
- **Fixed before scores.** Rules, scales and the main size of pilot 2 (the smallest at which every study has at least 75 cached cells per design in its median half: 500 µm). I also cut candidates from 150 to 100, and 250 µm to the nine densest sections, to save time. No score had been seen.

## Pilot 2: 39 sections, 8 studies

500 µm lattice, 78 halves. Public model 0.1885; correction with every cached cell of the acquisition side 0.2841.

| Rule | r | V-optimal minus rule | Studies won | p | Cached cells per design (mean) |
|---|---|---|---|---|---|
| **V-optimal, Γ = I** | **0.2544** | | | | 741 |
| V-optimal, learned Γ | 0.2548 | -0.0004 | 2 / 8 | 0.91 | 754 |
| S2-omics, full score | 0.2521 | +0.0024 | 7 / 8 | 0.008 | 791 |
| S2-omics, balance only | 0.2521 | +0.0023 | 6 / 8 | 0.090 | 705 |
| Cluster mix of the section | 0.2507 | +0.0037 | 8 / 8 | 0.004 | 613 |
| Cluster mix of the target | 0.2503 | +0.0041 | 7 / 8 | 0.008 | 608 |
| k-medoids | 0.2487 | +0.0057 | 7 / 8 | 0.012 | 700 |
| k-means | 0.2480 | +0.0064 | 7 / 8 | 0.012 | 686 |
| Random, same tissue share | 0.2460 | +0.0085 | 8 / 8 | 0.004 | 695 |
| Random, same distance | 0.2455 | +0.0089 | 8 / 8 | 0.004 | 646 |
| Fullest windows | 0.2449 | +0.0095 | 7 / 8 | 0.008 | 708 |
| Random (20 seeds) | 0.2447 | +0.0098 | 8 / 8 | 0.004 | 651 |

Gain by study at 500 µm:

| Study | Public r | V-optimal r | over random | over target mix | over S2-omics full |
|---|---|---|---|---|---|
| Diabetic skin | 0.3461 | 0.4460 | +0.0255 | +0.0092 | +0.0040 |
| Head and neck | 0.1154 | 0.2283 | +0.0136 | +0.0028 | +0.0029 |
| Brain tumours | 0.2313 | 0.3299 | +0.0132 | +0.0017 | +0.0012 |
| Systemic sclerosis skin | 0.2050 | 0.2292 | +0.0101 | +0.0090 | +0.0013 |
| Kidney | 0.1216 | 0.2711 | +0.0079 | +0.0074 | +0.0065 |
| Lung and breast | 0.1928 | 0.2077 | +0.0035 | +0.0018 | +0.0021 |
| Bone marrow | 0.0707 | 0.0795 | +0.0024 | +0.0013 | +0.0010 |
| Breast atlas | 0.2254 | 0.2436 | +0.0018 | -0.0002 | -0.0001 |

Other sizes and geometries (gain, studies won, p):

| Windows | over random | over target mix | over S2-omics full |
|---|---|---|---|
| 300 µm lattice | +0.0117, 7/8, 0.008 | +0.0070, 7/8, 0.012 | +0.0043, 7/8, 0.012 |
| 500 µm lattice | +0.0098, 8/8, 0.004 | +0.0041, 7/8, 0.008 | +0.0024, 7/8, 0.008 |
| 800 µm lattice (7 studies) | +0.0076, 7/7, 0.008 | +0.0030, 5/7, 0.070 | +0.0007, 3/7, 0.20 |
| 300 µm FOV grid | +0.0102, 8/8, 0.004 | +0.0048, 6/8, 0.023 | +0.0020, 5/8, 0.055 |
| 500 µm FOV grid | +0.0092, 8/8, 0.004 | +0.0026, 7/8, 0.016 | +0.0022, 7/8, 0.008 |

- The margin over random and over S2-omics falls as lattice windows grow. The 800 µm row also lacks one study.
- Leaving out any one study keeps the 500 µm gains positive: at least +0.0075 over random, +0.0034 over the target mix, +0.0018 over S2-omics.

**Is it only more cells?** Partly. V-optimal windows hold 14% more cached cells than random ones. With every design cut to the same number of cells (74 halves, median 226 cells), the gain is +0.0062 over random (8/8, p = 0.004), +0.0023 over S2-omics full (8/8, p = 0.004), +0.0012 over the target mix (5/8, p = 0.16) and +0.0009 over S2-omics balance (6/8, p = 0.13).

## Pilot 1: all cells in the window

TENX132 has no cached tiles. Its cell-centred crops stand in for them, so it is **not image-only** and is kept apart. The other five sections are one study (systemic sclerosis skin, five donors). Their p values speak about donors of that study, not about other studies.

| Five image-only sections | V-optimal r | Random r | over random | over target mix | over S2 balance | over S2 full | Cells: V-optimal / random / S2 full |
|---|---|---|---|---|---|---|---|
| 250 µm | 0.2461 | 0.2222 | +0.0238 (5/5) | +0.0129 (5/5) | +0.0021 (4/5) | +0.0001 (3/5) | 441 / 271 / 560 |
| 300 µm | 0.2518 | 0.2272 | +0.0245 (5/5) | +0.0196 (4/5) | +0.0030 (3/5) | +0.0014 (4/5) | 642 / 382 / 801 |
| 500 µm | 0.2554 | 0.2415 | +0.0140 (5/5) | +0.0130 (4/5) | +0.0029 (4/5) | +0.0007 (3/5) | 1288 / 1074 / 1381 |

Public model 0.2164; whole acquisition side 0.2713.

- **With TENX132 (six sections):** at 250 and 500 µm, +0.0215 and +0.0123 over random (6/6 both), +0.0113 and +0.0129 over the target mix, +0.0023 and -0.0007 over S2-omics full.
- **Cell yield is the main driver at 250 µm.** V-optimal captures 63% more cells than random there. At equal numbers (about 50 cells, set by the poorest design) the gain over random drops to +0.0067 (4/5).
- **500 µm is too large for these sections.** Four windows cover 44% of the acquisition side, and only 17 to about 25 candidates exist.
- **Calibration does not help every section.** In NE01 and NE02 even all cells of the acquisition side fail to beat the public model, and in NE03 and NE07 they add less than 0.003. Share of gap closed means nothing there; use absolute r.
- **The ridge scale does not change the ranking.** From 5e-6 to 4e-5 the gain over random stays between +0.009 and +0.027, and the tie with S2-omics full stays a tie.

## Prior scale and learned Γ

Pilot 2, 500 µm. Only a' x (cells per tile) enters the rule, so this also covers a wrong guess of cell density.

| a' | r | over random | over target mix | over S2-omics full | Window area shared with default |
|---|---|---|---|---|---|
| 1e-5 | 0.2552 | +0.0105 | +0.0049 | +0.0031 | 66% |
| 3e-5 | 0.2553 | +0.0106 | +0.0050 | +0.0032 | 77% |
| 1e-4 (default) | 0.2544 | +0.0098 | +0.0041 | +0.0024 | 100% |
| 3e-4 | 0.2543 | +0.0096 | +0.0040 | +0.0022 | 85% |
| 1e-3 | 0.2535 | +0.0088 | +0.0032 | +0.0014 | 76% |
| 1e-2 | 0.2534 | +0.0088 | +0.0031 | +0.0014 | 72% |
| automatic, 0.1 / tr(C) | 0.2546 | +0.0099 | +0.0043 | +0.0026 | 93% |

- **The scale is not brittle.** Over three orders of magnitude the gain over random moves by 0.002 and holds in 8 of 8 studies. The full-density sections show no consistent best value. I recommend the automatic rule for Phase B: it has a plain meaning (the shift explains 10% of a gene's variance in an average cell) and needs no RNA.
- **Γ = I is close to the learned Γ, not better.** In pilot 2 they differ by at most 0.0016, with the learned one ahead in four of five geometries. In pilot 1 at 500 µm it won in five of six sections and tied in one (+0.0027). Γ = I is a fair simplification at a cost of 0 to 0.003.

## Where the cached cells are too sparse

| Study | Cached cells per 500 µm design | Estimated at full density | Cached cells per 300 µm design |
|---|---|---|---|
| Breast atlas | 86 | 5,552 | 33 |
| Bone marrow | 173 | 809 | 60 |
| Brain tumours | 233 | 4,623 | 85 |
| Diabetic skin | 553 | 2,885 | 206 |
| Kidney | 660 | 4,285 | 245 |
| Lung and breast | 828 | 7,372 | 313 |
| Systemic sclerosis skin | 1,090 | 1,090 | 410 |
| Head and neck | 1,163 | 5,100 | 458 |

500 µm columns: random designs, median half. 300 µm column: mean over all candidates, median half.

- **Under 75 cells per design at 300 µm:** NB01 to NB06, NF01, ND02, ND03, and one half each of NF02, NF03 and ND01 (ND01 at 75.0). At 500 µm only NB03 and NB06 are, at 70 and 74 in one half each.
- **No room for four 800 µm windows:** NG01, NG03, NG08, NE01, NE04, NE05, NE06, NE08.
- **No room on the 500 µm FOV grid:** NG08 and NE08 in both halves; NE04, NE05 and NE06 in one.

## Speed and checks

- **Speed.** At p = 512 one candidate costs 2 to 7 ms with 80 tiles and about 20 ms with 2,000 rows. The n x n formula needs about 2.8 s for a design of 4,000 rows. A whole four-window design took 1.0 to 1.5 s in the pilots, one thread, on a CPU shared with other jobs. So a candidate takes milliseconds but a full design does not.
- **Equivalence.** The fast update equals direct inversion at every greedy step (relative 1e-6) for Γ = I and general Γ, for more rows than features, and for the H22 formula. All 7 unit tests pass.
- **Independent recomputation.** For NB03, NE08, NG01 and NI04, plain NumPy from the raw files gave the same V-optimal choices (against up to 40 rivals per step), and scores within 2e-8 for three rules.

## Phase B

1. **Make 250 to 300 µm the main size.** Margins are largest there and the area budget is realistic. Expect full density to shrink margins: larger windows, which also bring more labels, already do so here.
2. **Embed only what is needed.** Choices depend on tiles alone, so the windows can be fixed first. Then fetch counts and features for cells inside the windows of all rules, and keep the evaluation cells as they are. All 5.26 million eligible cells would take about 5.4 GB at 512 float16 components, or 16 GB as raw 1,536-dimensional features.
3. **Embed every tissue tile.** 16 sections were capped at 8,000 tiles.
4. **Freeze S2-omics (full score) as the main rival**, with the fixed-area and the equal-cells comparison both reported. If possible run the original software.
5. **Get new studies.** With eight studies already used, a margin of 0.002 cannot be confirmed here.

## Limits

- The tile box and the map from image to assay still come from the assay's cells, and cells need 20 transcripts to count. Choice and ranking use tiles only.
- The gene filter (reliability of at least 0.10) uses RNA of the evaluation half, the same for every rule.
- Outside the systemic sclerosis sections, cells inside a window are a thinned sample, so pilot 2 is not a full-density test.

## Files

`selector.py` (rules), `test_selector.py`, `prepare.py` and `spread.py` (cache), `run_pilot.py` (`plan`, `run`, `check`), `report.py`, `results.json` (all numbers). `.cache/` (2.8 GB) holds derived expression data, is ignored by git and can be rebuilt. It also needs the learned Γ files (`w/ln6`, `w/ln_new`) from `method_runs.tgz` in `.cache/gamma`.
