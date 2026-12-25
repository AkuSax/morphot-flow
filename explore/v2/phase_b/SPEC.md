# Phase B execution spec 1 | 24 December 2026

Written after the NE08 pilot and before any other full-density score. It fills in what PLAN.md (revision 1) and
REVIEW.md leave open. PLAN.md wins on conflict. Everything here is retrospective work on the 39 historical external
Xenium sections (NB01 to NI04, `retained_sections` with sets "external (gate keep)" in ../a1_data_audit/manifest.json).
Nothing here can confirm a claim, and nothing here freezes a confirmation.

**Never open:** GSE250346, GSE319940, S-BIAD2339, S-BIAD1600 or any fresh candidate study. Metadata only, where a brief says so.
Never print or copy credentials. Never touch a cloud resource whose name does not start with `morphot-b`, except reading
snapshot `morphot-data-20261224`. Leave disk `morphot-data` and VM `morphot-cpu` as they are.

## 1. Data contract

Root `$PB` (`/data/b` on the cloud disk). ID is the section.

| File | Content |
|---|---|
| `cells/ID.npz` | every eligible cell, sorted by cell_id: `um`, `he` (n x 2, float64), `cell_id`, `total`, `nuc`, `genes`, `old_row` (row in the 10,000-cell cache or -1) |
| `counts/ID.npz` | scipy CSR int32, cells x genes, all transcripts of the cell as in vm/prep.py |
| `feat/frozen/ID.npy`, `feat/lora/ID.npy` | n x 512, float16, same construction as the stored caches |
| `tiles/ID.npz` | every tissue tile in the assay rectangle: `um`, `he`, `frac`, `tissue`, `grid`, `nuclei` (nuclei per tile from H&E) |
| `tilef/frozen/ID.npy`, `tilef/lora/ID.npy` | tile features, float32, tiles x 512 |
| `wide/ID.npz`, `widef/{frozen,lora}/ID.npy` | the same for every tissue tile of the whole H&E image, plus `component` and `in_assay`. No assay input except `in_assay` and `um` |
| `meta/ID.json` | study, organ, donor, px, eligible, tissue, box_um, sources, checksums, code hashes |

Eligible: the rule of vm/prep.py (20 transcripts, 8 nuclear, QV 20, crop inside the image). No sampling.
The assay rectangle is the bounding box of the cells in the stored 10,000-cell cache, so that sections whose tiles were
already complete stay identical. Tile lattice, crop and tissue rule: vm/grid.py without the 8,000 cap.
Acceptance per section: eligible count equals the stored `inside`; every stored cell is found with equal counts per shared gene;
frozen and LoRA features repeat on stored cells (minimum cosine 0.999); every stored tile is found; no nonfinite value.
A section that fails stays listed as failed. It is not replaced.

## 2. Placement

Exactly `windows.py`: 300 um squares, four per direction, guard 200 um, lattice step 150 um, at least 50% tissue, at most 100
candidates, the same seeds, V-optimal with identity Gamma, scale 0.1/tr(C), 2.5 cells per tile, 20 random draws. **Frozen** tile features choose
the windows for both predictors, so both predictors see one set of windows.

- `density`: greedy choice of the four non-overlapping candidates with the most H&E nuclei (`nuclei` of the tiles whose centre lies inside; ties: lower candidate index).
- `s2omics`: windows from the released software, at equal area, where run.
- Selection reads tiles only. No RNA, no cell coordinates.

## 3. Predictors and fits

All fits see only cells inside the four windows. Folds: one window held out. Count streams and masks as in `acquired.py`.
Seed 20261224 + half. Nominal panel: genes of the section that the public head covers.

| Arm | Definition |
|---|---|
| `public` | no local RNA |
| `ridge` | **primary**: public + CV ridge (`calibrate(sigma="ridge")`) |
| `fixed` | public + ridge at the fixed scale 2e-5 of A2/H22, no tuning |
| `cap800` | public + `calibrate(sigma="cap800")`; if the rank or fold size makes it invalid, that fold fails |
| `two` | public + ridge with two strengths, inside and outside the top ten expression components of the training cells, chosen on the product grid by the same CV |
| `local` | the ridge of the same windows, cells, features, folds and grid with the public prediction set to zero |
| `side` | public + CV ridge on every eligible cell of the acquisition side; folds are four strips of equal cell number along the longer axis |
| `side_local` | `side` without the public prediction |

Designs: V-optimal, 20 random, density, and S2-omics where available. `ridge`, `fixed` and `local` for all designs. `cap800` and `two` for all designs as secondary analyses.
Predictors: LoRA first, frozen second. Both are always reported.

**Failure.** No finite CV loss for any strength, or a failed final fit: keep the public prediction, status `failed`, reason logged.
A fold with a nonfinite loss is dropped from all strengths of that fit. At least two valid folds are needed, otherwise the fit is `failed`.
Strength zero chosen by valid folds: status `zero`. For `local`, `failed` and `zero` score as 0. No draw is ever replaced.

**Equal counts.** Per direction, m = the smallest total yield over V-optimal, density, S2-omics where run, and all 20 random draws. For each design take
m cells without replacement from the union of its windows, five fixed subsamples (`default_rng([crc32(ID), half, 300, 77, design, rep])`,
design 0 V-optimal, 1 to 20 random, 21 density, 22 S2-omics), chosen before any count is read. Window membership stays.
Empty folds are reported. The score of a design is the mean over its five subsamples. The main equal-count analysis excludes S2-omics from m so that it covers all sections alike;
where S2-omics ran, repeat with it included. A direction with m below 20 is reported and kept, with the fallback.

## 4. Scores

Cells of the opposite side beyond the guard band, all eligible, the same for every arm. Metric: `compare.py`. For each gene, the mean correlation with the two
thinned halves. **Corrected**: genes with split-half reliability of at least 0.10, each divided by the square root of its reliability, mean over genes.
**Raw**: mean over the whole nominal panel. Fewer than 15 eligible genes in a direction: the direction is flagged `few_genes`, shown, and kept if finite.

**Tile aggregates (separate table, never in the gate).** Predict at the centres of the `wide` tiles, with windows chosen on the image-only geometry of section 6. Truth: summed counts of eligible cells in the 56 um tile,
at least 5 cells, thinned after summing. Same two metrics.

## 5. Aggregation and historical gate

Draws within direction, directions within section, sections within cluster, clusters within study, studies equally. A cluster is a connected set of sections
of one study that share a known donor, block or glass slide. Unknown links are flagged, not guessed. Sensitivities: donors only; sections directly.

The gate uses the original corrected metric, all cells, equal area, LoRA `ridge` as primary. All of:

1. mean gain of V-optimal over the mean random draw at least 0.0085, and positive in at least 7 of 8 studies
2. for LoRA and for frozen, mean V-optimal `ridge` at least mean V-optimal `fixed`
3. no study where V-optimal `ridge` is more than 0.005 below `public` (each predictor)
4. all 39 sections, both directions and all eight studies present; two sections reproduced to 1e-6

Verdict words: `pass`, `fail`, or `blocked` (condition 4 not met). Frozen gains are reported beside LoRA. The verdict under donors-only and section aggregation, and with
jointly valid fits only, is shown; a change is flagged. A pass permits planning only. It measures the total gain, yield included.

**Beyond yield.** Report the equal-count differences to random and to density, all-cell differences to density, 95% t intervals over studies, exact two-sided sign-flip p, study values and leave-one-out means.
Make no claim beyond yield and no claim of equivalence, whatever the numbers: the authors have not set a margin.

## 6. Image-only replay

Repeat split, candidates and all placements on `wide` tiles: tissue components of the image that meet the assay area, with no use of assay bounds, counts or cell positions.
Which component belongs to which section is itself an assay link, and is recorded as such. Compare the split line, masks, candidate pools and windows with section 2, and report the share of chosen windows
that the assay covers. Record for each study when the H&E was made relative to the assay, with the source.

## 7. Checks

- Replace evaluation RNA with noise before any preprocessing: masks, windows, folds, training halves, fits and predictions must be bit-identical.
- Independent code, written from this file and PLAN.md without reading `bench/`, repeats placement and `public`, `ridge`, `fixed`, `local` scores on NE08 and NG01 to 1e-6.
- Bench on NE08 repeats `local/review/ne08-b1` for ridge and V-optimal.

## 8. Order

Rebuild two sections (NE08, NG01) → bench and independent check on both → timing → all 39 → biology, S2-omics → gate file → power for a possible single-platform contrast → readiness review.
Deviations are appended below with date and reason. Nothing above is edited after the first full-density score other than NE08.

## Deviations

None.
