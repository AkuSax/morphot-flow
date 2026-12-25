# s10 literature check | 21 December 2026

Question: can H&E predict single-cell expression left over after cell type and neighbours, relative to a measurement-noise ceiling? A short search, not systematic.

| Work | What it did | Overlap | Read |
|---|---|---|---|
| [Tsang et al., arXiv 2611.13649](https://arxiv.org/abs/2611.13649) | Adapted pathology encoders to Xenium 5K single cells; stratified by cell type | Stratifies by type. Authors say within-type variation still needs evaluation | Abstract, parts of full text |
| [sCellST](https://www.nature.com/articles/s41467-025-67965-1) | Single-cell prediction learned from Visium by multiple-instance learning | No residualisation or ceiling seen | Full text, keyword scan |
| [H&Enium](https://www.biorxiv.org/content/10.1101/2025.07.22.665986v1.full) | Aligned image and transcriptome encoders on Xenium | No within-type expression test seen | Full text, keyword scan |
| [STORM, arXiv 2604.03630](https://arxiv.org/abs/2604.03630) | Spatial multimodal foundation model | No within-type test seen | Full text, keyword scan |
| [Sah](https://zenodo.org/records/23873642), [code](https://github.com/raju-sah/histology-gene-expression-prediction) | Xenium 5K pseudo-spots; image vs cell-count and composition baselines | Same worry (composition confound), spot level | Abstract, progress notes |
| [STpath](https://www.biorxiv.org/content/10.64898/2026.03.17.711896v1.full) | Partial correlation of predicted and observed expression given cell-type proportions | Conditions on composition, spot level; correlations fell | Parts of full text |
| [Noisy ground truth](https://www.biorxiv.org/content/10.64898/2026.12.11.773232v1) | Measurement precision and count splitting to judge predictors, prostate Visium | Same noise logic; no cell-type or neighbour conditioning | Abstract |
| [Balan & Larson](https://link.springer.com/article/10.1186/s12859-026-06741-4) | H&E spatial features explain bulk expression beyond composition | Related question, bulk | Abstract |
| [VOICE, arXiv 2608.08366](https://arxiv.org/abs/2608.08366) | Regression plus retrieval for Xenium single cells | No within-type test seen | Keyword scan |
| [GHIST](https://www.nature.com/articles/s41592-025-02795-z) | Single-cell prediction with type and neighbourhood auxiliary tasks | Uses context, does not remove it | Keyword scan |
| [STITCH](https://www.biorxiv.org/content/10.64898/2026.06.07.730714v1.full) | Links cell shape (segmentation outlines) to expression after residualising | Morphology and state, not H&E prediction | Parts of full text |

A keyword scan can miss things; "none seen" is not proof of absence.

**Novelty verdict: partly taken.** The ingredients exist separately: composition-conditioned correlations (spot level), count-splitting precision estimates (spot level), and per-type stratification (single cell). I did not find the combined test: single cells, type and neighbour expression removed, leave-donor-out, against a split-count ceiling, with a neighbour-swap control. Treat it as not found in a short search, not as established priority.
