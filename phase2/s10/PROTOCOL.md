# s10 | Does H&E predict cell state beyond cell type and neighbours?

Written 2026-12-21, before any image-to-residual number was computed. Exploratory. RNA of nine samples only (B04 B18 B20 B23 extra0 extra1 extra2 extra3 extra5), one per donor, approved by the user. Inputs are the s09 arrays; nothing in s09 is changed.

## Counts
Each cell's 343-gene counts are split at random into three thirds: T, B, C. Five seeds.
- T assigns cell type and gives depth, log1p(total T).
- B and C are two replicates of the target, y = log1p(100 x gene / total of that third).

Change from the suggested two halves: a ceiling estimated from the typing half is biased, because typing selects on that half's noise. With B and C both independent of T, cov(residual B, residual C) is the variance any predictor could explain, for any transform. If counts are Poisson around a per-cell rate, thirds are independent. Spillover, segmentation error and extra-Poisson noise are shared, so they count as signal and raise the ceiling.

## Cell types (from T only, no fitting)
Marker lists in core.py: AT2, AT1, secretory, ciliated, basal, other epithelial, fibroblast, endothelial, macrophage/myeloid, T/NK, B/plasma, mast. A cell takes the lineage with most T molecules if it has at least 2 and strictly more than the runner-up; otherwise unassigned. Unassigned cells are never scored. Fine types limit the chance that a "within-type" effect is only a subtype. Sensitivity: five broad types.

## Context baseline
Fitted by least squares per type and gene, on all cells of the training donors:
intercept; the gene's mean in the 3, 10 and 50 nearest other cells; its mean in the 10 nearest same-type cells; type fractions among the 50 nearest; depth of the cell.
Neighbour values use neighbours' full counts, scaled the same way. The cell's own B and C are never inputs. The 3-nearest term is there for transcript spillover. Residual = y - baseline.

## Image model
Frozen Phikon features (1,536; CLS and centre tokens). Standardize, then 512 principal components, both fitted on training donors. One ridge per cell type on the embedded cells, target (residual B + residual C)/2 centred within donor x type. Penalty from 10^1..10^6 by inner leave-one-donor-out. Outer leave-one-donor-out. Secondary: CLS only, centre only, one pooled ridge across types, broad types, baseline without depth.

## Scoring
- Type scored in a donor if it has at least 50 embedded cells there and at least 200 cells in training donors.
- Gene scored for a type and fold if, in training donors, it is detected in at least 10% of that type's cells (full counts) and residual reliability cov(B,C)/sqrt(var B var C) is at least 0.05. Both rules use training donors only. Losses are reported.
- r = mean of corr(prediction, residual B) and corr(prediction, residual C) within donor x type x gene; average genes, then types, equally.
- Ceiling = sqrt(mean reliability) over the same type x gene set in the held-out donor (negative values kept in the mean, floor 0). It is the correlation a perfect predictor would reach. r/ceiling is slightly conservative (Jensen).
- Seeds are averaged within donor. The donor is the unit. Intervals: t, df = donors - 1.

## Controls
- Permuted: training residuals shuffled within donor x type, refit, scored on true test residuals.
- Swap: the same predictions scored against the residual of the nearest other same-type cell within 30 um. That cell's baseline excludes the target cell. r_cell - r_swap is computed on the same cells.
- Cell type from image: leave-one-donor-out ridge classifier, balanced accuracy.
- Planted: a random direction in the top 50 feature components, added to residual B and C of embedded cells after shuffling them within donor x type (a null background, so real signal cannot help detection), with correlation 0.02, 0.05 and 0.10 to the target. Refit and score with the same pipeline and decision tests. This is a best case, since the effect is linear in the features.

## Decision rule (primary: fine types, both feature blocks, per-type ridge)
"Positive" means: 95% interval of the donor mean above 0 and at least 8 of 9 donors above 0 (one fewer allowed per missing donor). Needs at least 7 scorable donors and mean ceiling at least 0.20, else CANNOT TELL.
- CLEAR SIGNAL: r positive, mean r at least 0.03, mean r/ceiling at least 0.10, r minus permuted positive, and r minus r_swap positive with mean at least half of r on the swap cells.
- SIGNAL NOT CELL-SPECIFIC: all of the above except the swap condition. Not a reason to build a cell-state model.
- NO SIGNAL: upper 95% bound of r/ceiling below 0.10 and a planted effect of size at most 0.10 x mean ceiling is detected (positive).
- CANNOT TELL: everything else.

One primary test. Per-type results: Holm-corrected one-sided t-tests over types. Per type x gene: Benjamini-Hochberg over all pairs seen in at least 7 donors, descriptive only. Anything chosen after results is labelled post hoc.

## Known limits
Five donors share a slide, so intervals are optimistic. 1-2 um pairing error. Nuclei-based cell positions. Marker typing on low counts. One frozen encoder.
