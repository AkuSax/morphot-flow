# Literature check, biology stream (P0)

Opened on 2026-12-16 through WebFetch. Claims come from the opened pages, not search snippets. Preprint dates are the arXiv submission dates shown on the landing page. Named-work status: CGL-Linear was found under its paper title, "Is H&E Image-to-Spatial Transcriptomics Simpler Than It Looks?". STP-BENCH and sCellST were found under their own names.

## Comparison table (six sources)

| # | Source (URL or DOI) | Version, date, status | Dataset | Split unit | Composition-only baseline | Main number | Overlap with our question |
|---|---|---|---|---|---|---|---|
| 1 | CGL-Linear: Nguyen DT et al., https://arxiv.org/abs/2609.32857 (HTML v1: https://arxiv.org/html/2609.32857v1) | arXiv v1, 26 Sep 2026, preprint | HEST-1k, 10 organs including kidney and brain; panels of 500 to 2,000 HVGs | Biological-unit-disjoint, whole slides, about 70/15/15 | No | Macro flat PCC, UNI, G=500: 0.752 (CGL-Linear), 0.723 (plain linear ridge), 0.745 (SEPAL, best neural); gene PCC 0.166 vs 0.135 vs 0.156 | High. It decomposes MSE into between-slide and within-slide terms, the same concern as our within-slide question. It has no composition control. |
| 2 | STP-BENCH: Chung Y et al., arXiv:2609.05956, https://arxiv.org/abs/2609.05956 (HTML v2: https://arxiv.org/html/2609.05956v2) | arXiv v1 5 Sep 2026, v2 5 Dec 2026, preprint | Seven cancers, Visium and Xenium; external Visium HD | Case, with five-fold case-level CV and external cohorts (v2 HTML) | No; only a frozen UNIv2 linear probe | Abstract: most of 24 re-implemented virtual-ST models fail to beat the linear probe. Per-model numbers not read | High on benchmarking and linear-probe skepticism. Frozen embeddings are not compared with composition. |
| 3 | sCellST: Chadoutaud L et al., Nat Commun 17:1194, DOI 10.1038/s41467-025-67965-1 (published 9 Jan 2026) | Peer-reviewed | HEST kidney (8 Visium slides), prostate (5), breast and ovarian (1 each); 9 Xenium breast | Slide (train on one slide, or leave-one-slide-out) | No (compares cell calls with CellViT labels only) | Spot-level top-50 HVG: best in 8 of 8 comparisons. Xenium median PCC 0.06 to 0.15 | Medium. Single-cell and nucleus-based, so it is the closest to our CellViT proxy. It uses HEST kidney slides, which matters for replication independence. |
| 4 | Tsang AP et al., "Predicting Single-Cell Spatial Gene Expression from H&E using Pathology Foundation Models", arXiv:2611.13649, https://arxiv.org/abs/2611.13649 | arXiv v1 10 Nov 2026, preprint. Comment field says a NeurIPS 2026 workshop submission | Paired H&E and Xenium 5K | Not found | Not found | Mean gene-wise PCC 2.67x over the standard zero-shot baseline. Detection AUROC 0.800. Best PCC 0.643 for spatially variable genes | Medium. Foundation-model single-cell prediction with no composition control. |
| 5 | BCARP: Vu Van An et al., arXiv:2610.35167, https://arxiv.org/abs/2610.35167 | arXiv v1 26 Oct 2026, preprint | HER2ST, Skin, ST-Net, and 10 HEST-1k cohorts | Patient-level (patient-disjoint CV; patient-grouped folds for HEST) | No. HoVer-Net composition is used only as auxiliary training targets | PCC-M, HEST mean: BCARP 0.4217; Virchow2 ridge 0.3898; GigaPath ridge 0.3801; UNI ridge 0.3780 | Medium. It is the closest to our composition link, but composition is a training signal, not a control. Its patient-level split is a precedent. |
| 6 | HEST-1k: Jaume G et al., arXiv:2406.16192, https://arxiv.org/abs/2406.16192 (NeurIPS 2024 proceedings: https://proceedings.neurips.cc/paper_files/paper/2024/file/60a899cc31f763be0bde781a75e04458-Paper-Datasets_and_Benchmarks_Track.pdf) | arXiv v2 2 Nov 2024. The arXiv comment says NeurIPS 2024 Spotlight. The NeurIPS PDF was not readable | 1,229 samples; 2.1 M pairs; 76 M nuclei; nine benchmark tasks | Patient-stratified CV (HEST-Benchmark, Section 6 of the HTML) | No nuclear-only model reported | Univariate Pearson r, neoplastic cells: GATA3 vs nuclear area 0.47; FLNB 0.45; topology, shape and distribution features below 0.2 | Medium. Its nuclear-size correlations show that morphology carries cell-level signal, which is why composition must be controlled. Its cohorts are the source of our replication organs. |

## Caveats found while reading

- Independence. CGL-Linear (10 HEST organs, including kidney and brain), sCellST (HEST kidney) and BCARP (10 HEST cohorts) all use public HEST cohorts. Our replication organs are untouched only in our own protocol. Published numbers on overlapping HEST cohorts exist. Their cohort lists were not checked here, so overlap is unverified. Check it before the lock.
- No composition-only control in any of the six sources. The absence was found in six sources and about 15 searches, so it is not proof that none exists.
- Searches also surfaced ScaleST (bioRxiv 2026.12.13) and ScaleST-style composition-as-readout work, which I did not open. They are not in the table.
- The STP-BENCH HTML was read only up to the split and linear-probe sections. Its per-model table was not read.
- Kidney injury markers (for example Kirita et al., PNAS 2020, PMC7355049) could not be read, because PMC returned a verification page and bioRxiv returned rate limits. They are mouse data in any case, so they are not used as a human endpoint.

## What is already known (sceptical view)

- Frozen pathology encoders with linear or ridge heads are a strong baseline. CGL and STP-BENCH both show this in HEST-scale data. A gain over a linear probe is hard to get.
- Gene-level correlations are low (macro gene PCC about 0.13 to 0.17). Much of the flat correlation reflects slide and tissue structure. Within-slide structure is the hard part, and CGL states this.
- Patient-level splits are now common. Our study-level design is not new.
- Nuclear size and density correlate with some genes (HEST-1k, univariate). Morphology therefore contains cell-composition information, so a composition control is needed.

## What remains defensibly novel

The novelty is in the control and design, not in the encoder. The sources do not test whether frozen-embedding gains survive a nested, tuned composition-only comparator. They also do not test study-level transfer with a prespecified cell-state program. Our pilot already points the same way: nuclear fractions alone (0.219) matched or beat nuclear plus handcrafted patches (0.196), so the claim may fail. A clean negative result would still be publishable as a control study. Novelty beyond this is thin.

## What would be needed for a strong ML or computational biology venue

1. A paired gain of at least 0.03 over a locked, tuned composition comparator in each replication organ, with intervals excluding zero and at least three independent groups per organ.
2. Replication on cohorts not used in CGL, BCARP or sCellST, or an explicit overlap analysis.
3. Pre-registered program gains with orthogonal validation (IHC, protein, or a second platform) and clean negative controls.
4. Robustness to segmentation perturbation and stain shift, since CellViT is an H&E-derived proxy.
5. A gain over the strongest linear probe at least as large as the one CGL reports (about 0.03 flat PCC over plain ridge), or a clear downstream use.

## Do OT, GNNs or flow matching beat simple regression here?

No evidence was found that they do, under composition control.
- OT: no opened source tests OT for this task. Unsupported.
- GNN: BCARP beats the best ridge probe by about 0.03 PCC-M on HEST, but it has no composition control and different splits. STP-BENCH reports that most models fail to beat the linear probe.
- Flow matching: arXiv:2603.19766 claims state-of-the-art, but its numbers were not readable. Unsupported.
- CGL changes only the loss on a linear model and beats plain ridge by about 0.03 flat PCC and 0.03 gene PCC. This is the most credible benefit, and it is not a learned-architecture gain.

Verdict: no evidence of benefit was found for OT, GNN or flow over regression under composition control. None was tested. Keep them as optional extensions, as in protocol section "Optional extensions".

## Addendum (measurement-error follow-up): STORM and H&Enium

- **STORM**, Xiang J et al., arXiv:2604.03630 v1 (4 Apr 2026, preprint, "work in progress"), https://arxiv.org/html/2604.03630. Opened: first 100,000 characters of 116,310. Baselines are HVG+PCA, NOVAE, scGPT, OmiCLIP, STAGATE, GraphST, SpaGCN, BLEEP, DeepPT, Virchow, UNI, GigaPath and others. No baseline uses nuclear composition or cell-type fractions, and HistoPLUS composition is used only post hoc. Expression splits are slide-level 80/20 (within-cohort). Reported gains: colorectal median PCC 0.633 vs DeepPT 0.304. No composition measurement error analysis. Overlap: high on the "image beats expression baselines" claim, and it has no composition control, so it strengthens the case that composition-controlled reanalysis is the missing test.
- **H&Enium**, bioRxiv 10.1101/2025.07.22.665986: **not opened**. bioRxiv returned HTTP 429 on repeated attempts, Europe PMC returned 503, and no published version was found. Its baseline (shape only or composition too), within-slide status, split unit, gain numbers and composition-error handling are unknown. The reported ">10 percent" gain is unverified. **Novelty is not established** against H&Enium.
