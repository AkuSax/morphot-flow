# A3: fold-clean, self-tuned calibration

## Gate A2 verdict

**Keep Σ. Do not reduce SlideCal to ridge alone.** Default: Γ = I, gene covariance with a trace cap, strength chosen by fold-clean leave-one-region-out CV.

- With 300 cells in four regions, Σ closes more of the public-to-in-section gap than equally tuned ridge on both panel regimes and all three public models: +11.0 points (frozen), +11.8 (MLP), +6.6 (LoRA), in 8 of 8 studies each time.
- The hyperparameter-free signal-scaled Σ also beats ridge in every cell, but loses to the cap by 2.4 to 2.8 points (it wins in at most 1 of 8 studies). By the rule fixed in advance, the cap wins.
- Set the cap to 800, the value HEST picks by itself. The old 400 came from the external sections. The two are nearly identical (HEST 95.2 and 95.2, frozen 85.5 and 85.3, LoRA 79.8 and 80.1).
- Use Γ = I. The frozen Γ helps frozen features but hurts ridge on LoRA in 8 of 8 studies.
- Neighbourhood context does not pass.

The rule is in `GATE_RULE.md`. It was written after HEST and before any external score was opened. The external sections had been used in earlier work, so this is **exploratory evidence, not a confirmation**.

## Main result

Percent of the gap closed. 300 cells, four V-optimal regions, one region per fold, Γ = I, CV argmin unless stated. Above 100 means better than the in-section ridge.

| Data | Ridge CV | Ridge GCV | Σ cap 400 | Σ signal | Cap − ridge [95% CI] | Studies won |
|---|---|---|---|---|---|---|
| HEST, 15 units (development) | 81.1 | 78.2 | 95.2 | 93.4 | +14.1 [11.5, 16.8] | 15/15 |
| Frozen, all | 74.4 | 72.8 | 85.3 | 82.9 | +11.0 [7.5, 15.1] | 8/8, p .004 |
| Frozen, <1,000 genes | 68.8 | 66.4 | 79.3 | 77.8 | +10.5 | 3/3 |
| Frozen, ~5,000 genes | 83.1 | 82.7 | 94.7 | 91.1 | +11.6 | 5/5 |
| MLP, all | 85.8 | 84.0 | 97.5 | 94.8 | +11.8 [6.6, 18.1] | 8/8, p .004 |
| MLP, <1,000 genes | 72.0 | 69.7 | 82.4 | 80.9 | +10.5 | 3/3 |
| MLP, ~5,000 genes | 114.3 | 113.3 | 128.7 | 123.4 | +14.5 | 5/5 |
| LoRA, all | 73.5 | 69.4 | 80.1 | 77.6 | +6.6 [4.4, 9.5] | 8/8, p .004 |
| LoRA, <1,000 genes | 62.0 | 55.8 | 67.1 | 66.3 | +5.1 | 3/3 |
| LoRA, ~5,000 genes | 95.8 | 96.0 | 105.4 | 99.5 | +9.6 | 5/5 |

- **With the HEST-chosen cap of 800**, the gain over ridge is +11.1 (frozen) and +6.3 (LoRA), 8 of 8 studies each. It was not run on the MLP.
- **Spread cells** agree: cap − ridge is +14.5 (HEST), +12.3 (frozen), +13.1 (MLP), +8.2 (LoRA).
- **In correlation units** the LoRA gain is small: 0.2277 public, 0.2827 ridge, 0.2876 cap. Over every nominal gene, whatever its reliability, LoRA goes 0.0593, 0.0734, 0.0752.

## Choosing the strength

| Rule (regions, change against CV argmin) | HEST | Frozen | LoRA |
|---|---|---|---|
| Ridge, GCV | −2.9 | −1.6 | −4.0 |
| Ridge, leave-one-cell-out | −0.1 | −0.0 | −0.9 |
| Ridge, 1-SE | +0.5 | −3.7 | −1.8 |
| Ridge, jackknife average | +0.7 | +0.7 | −0.4 |
| Σ cap 400, GCV | −15.7 | −8.4 | −9.0 |

- **Four regions are enough for CV.** For the cap it lands within 3 points of the best strength per section (oracle).
- **GCV is not a replacement.** It treats neighbouring cells as independent and picks corrections that are too strong. With Σ it is far worse, mostly on small panels. It does work for the signal-scaled Σ on wide panels.
- **1-SE is too cautious** outside HEST. a = 0 stays in the grid.

## Why CV failed on LoRA before

Old prior (Γ frozen, trace G), regions, LoRA. Only the selection of the strength changes.

| Selection | Old Σ prior | Ridge |
|---|---|---|
| Targets standardised on all 300 cells, all genes (old) | 69.3 | 72.5 |
| Same, with a training-cell gene mask | 74.3 | 73.0 |
| Standardised inside the fold, no mask | 15.1 | 12.7 |
| Standardised inside the fold, with the mask (new) | **76.8** | **73.5** |

- The stored H24 follow-up had 66.8 against 74.1. The reversal was an artefact of selection, not of Σ.
- Rare genes did much of the damage. A gene seen in one or two training cells has almost no variance, so a few held-out cells dominate the loss.
- **The mask is required.** Fold-cleaning alone makes things much worse. The mask keeps genes seen in at least 3 training cells and 1% of them; the others keep the public prediction.
- The old lower end of the grid (5e-7) was not the cause (77.0 with it).

## Neighbourhood context

Gaussian mean of neighbouring cells' features, joined to the cell's own. 150 µm was best on HEST. Change in points, ridge CV, regions:

| | HEST | Ext. all | Ext. small | Ext. wide |
|---|---|---|---|---|
| Public model with context, before calibration | +1.6 (13/15) | +1.8 (7/8) | +2.3 | +1.0 |
| Same, after calibration | +0.6 (9/15) | +1.5 (5/8) | +2.8 | −0.4 |
| Context only in the calibrator, frozen | −0.4 (8/15) | +0.7 (3/8) | +2.0 | −1.3 (0/5) |
| Context only in the calibrator, LoRA | n/a | +0.5 (3/8) | +1.5 | −1.4 (0/5) |

The public model gains a little (p .012 on both data sets), but calibration absorbs most of it, and wide panels lose. **Leave it out.** The cache holds only up to 10,000 cells per section, often a few dozen or fewer neighbours within 150 µm, so this does not test context from every cell.

## Runtime and memory

5,003 genes, 3,000 labelled cells in four regions, 8 CPU threads, one run each. Peak is for the whole process, of which about 0.53 GB is input (0.59 for the old code).

| Method | Seconds | Peak MB |
|---|---|---|
| Ridge, GCV | 1.2 | 1,010 |
| Ridge, CV | 2.6 | 1,275 |
| Σ signal, GCV | 2.9 | 1,245 |
| Σ cap, CV (default) | 11.5 | 1,625 |
| Σ signal, CV | 12.1 | 1,626 |
| `explore/method.py` (cell space) | 120.1 | 2,524 |

## What was checked

- Both solver sides match `scipy.linalg.solve_sylvester` below 1e-9 (n < p, n = p, n > p, every Σ, with and without Γ).
- Fold losses, GCV and leave-one-out match direct computation. Changing held-out RNA leaves everything the fold fits bit-identical.
- Public scores, in-section scores and the old frozen-scale corrections match the stored H21, H22 and H24 values within 2e-5 wherever they were compared.

## Limits

- Eight external studies, three of them with small panels, where the smallest possible p is .125. Many comparisons were made without correction.
- LoRA and the MLP were trained on all of HEST, so there is no clean HEST result for them.
- Regions are 75 cached cells each, not complete physical ROIs. The 3,000-cell case measures cost, not accuracy.
- Scored genes have test reliability of at least .10, as in H21 to H24. That affects evaluation only; the calibrator never sees test cells.
- Leave-one-cell-out and GCV use one standardisation of all labelled cells, so they are not fold-clean in the strict sense.
- The cap sweep, the Γ runs on LoRA and the CV diagnosis were added after the external results were open.

## Files

`calibrator.py` (engine), `test_calibrator.py`, `data_a3.py` (cache), `run_benchmark.py` (runs), `report.py` (tables), `attribution.py` (CV diagnosis), `results.json`, `GATE_RULE.md`. `cache/` (0.7 GB) is ignored by Git and can be rebuilt with the commands at the top of each script. GSE250346 was not used.
