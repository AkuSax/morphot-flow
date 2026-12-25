# A4 plan, written before any biological score was computed

The 39 new sections were already used for H19 to H24, and their average scores are known. Everything here is therefore **exploratory**, with fixed rules, and not a new confirmation. HEST (60 sections, 15 units) is a second look at the same rules; its penalties and gains were tuned on it.

**Arms.** public: ridge on all HEST sections (penalty 1e6; HEST sections leave out their unit). random: 10 random designs of 4 discs x 75 cells, scores averaged. vopt: 4 discs chosen from image features by the prior-free V-optimal rule (`identity` of region.py). Both corrected by residual ridge, scale 2e-5. reference: ridge on the whole training half (penalty 1e5). Designs are those of H22, taken from its stored files and derived again in the test. Test RNA enters no fit and no choice. Test cells: the far half, 200 um gap.

**Unit.** Genes, halves, sections, patients, studies. p: exact one-sided sign flip over 8 studies (smallest possible 0.0039). Rescue = (arm - public) / (reference - public) of study means, 95% interval by bootstrap over studies. Rescue is not read when the gap is under 0.02 or its interval includes 0. Primary contrasts: vopt > public and vopt > random in E1 (all genes), E2, E3, E4a, E4b: 10 tests, Holm.

- **E1.** Noise-corrected r by category of `ontology.py`. Genes: reliability >= 0.10 in the test half, known to HEST. A category counts in a half with >= 3 such genes, and is ranked only with >= 5 studies. Also the paired difference to all other genes of the same half. Coverage: 1-5, 6-15, 16+ HEST titles.
- **E2.** Cells are assigned to parenchyma, immune or stroma/vessel by marker counts (Pearson residual >= 1, lead >= 1, >= 2 counts). All markers are removed from the scored genes. Compartments with < 50 cells are dropped, >= 2 compartments and 300 cells are needed. Primary: correlation after subtracting compartment means from prediction and both count halves, corrected by the reliability of these residuals (>= 0.10). Beside it: the usual r on the same cells and genes, every compartment alone, and a harder control with 10 expression clusters from one half of the genes, scored on the other half, and the reverse.
- **E3.** Signature = mean z-score of the measured genes of a leaf (>= 3); prediction = mean predicted z-score. No gene is dropped for low quality. Cells (primary: mean over signatures) and 200 um bins.
- **E4a.** 50 genes with the highest Moran's I (10 neighbors) in count half B of the test cells. Score: correlation over 200 um bins (>= 5 cells, >= 20 bins) of the binned prediction with binned half C at the same place. Raw is primary, because B chose the genes; beside it the value over the root of the bin reliability, and the same score against the mirrored map, which a smooth but wrong map also gets.
- **E4b.** 100 such genes, mean over 15 nearest cells, z-score, 10 principal components, k-means with 6 clusters (4 and 8 beside it), on prediction and on half C separately. Adjusted Rand index. Ceiling: half B against half C.

**Named genes.** Ranked by gain on HEST (>= 5 units), values quoted from the new studies (>= 4 studies). So the list is not picked on the numbers it reports.

**Figure 4 rule.** In every study the section with the median all-gene gain vopt - public (the lower one if even). One study per organ (the one with the larger gap reference - public). Four organs with the largest gap, not the largest gain. Weak case: the study with the smallest gain. Genes: per section, the ontology gene with the highest split-half reliability in each leaf, then the three leaves with the highest reliability. Accuracy of no arm is used for genes.

## Added after the new-study results were read (post hoc)

- **E2 local.** The same scored genes and cells as E2, but the subtracted mean is that of the compartment inside its own 500 um block (groups of >= 10 cells). What is left cannot come from large tumor or stroma regions. Reported as post hoc, not in the Holm family.
- **Figure 4, typical gene.** Beside the three marker genes, the gene with the median map gain (vopt - public, 200 um) among the genes that are in the top 50 by Moran's I in both halves (the lower one if even). Added because reliable markers are well covered by public data and so have little gap. The median cannot be picked for success.
