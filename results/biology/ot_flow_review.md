# What OT and flow models add to MorphOT

## Attached paper

The earlier review cited arXiv:2603.19766 without reading its results. Fang et al. call their method HINGE. It uses masked diffusion. A frozen image encoder conditions a frozen CellFM expression model through trainable adapters. At inference the model recovers expression from masked genes. STFlow provides the flow-matching comparison. The paper reports acceptance at CVPR 2026. [HINGE, sections 3 and 4](https://arxiv.org/abs/2603.19766)

Table 1 reports mean per-slice Pearson correlation (PCC) for the 50 selected genes. The authors average over test slices and three seeds. The last column subtracts the strongest listed alternative from HINGE.

| Dataset | Study material | HINGE | STFlow | Strongest alternative | Difference |
|---|---|---:|---:|---|---:|
| Cutaneous squamous cell carcinoma | 12 slices, 4 patients | 0.705 | 0.678 | TRIPLEX, 0.683 | +0.022 |
| HER2-positive breast cancer | 36 slices, 8 patients | 0.566 | 0.543 | Stem, 0.559 | +0.007 |
| Kidney | 23 slices, 22 individuals | 0.428 | 0.391 | TRIPLEX, 0.410 | +0.018 |

The breast evaluation used one test slice per patient. Other slices from that patient entered training. The kidney result also depends on the metric. TRIPLEX had lower mean squared error than HINGE (1.315 versus 1.459). The six comparators omit a composition-only model. The authors selected the candidate gene panel from training slices. These experiments support prediction on a new slice. They leave the gain beyond composition on a new study unresolved. [HINGE, Table 1 and Appendix A.2–A.3](https://arxiv.org/abs/2603.19766)

The most informative ablation uses one skin slice. The pretrained model reached PCC-50 of 0.8755. Training from scratch gave 0.7425. Random masking gave 0.8752. This gives a reason to test a gene prior with a simple prediction model before adding a sampler. A single slice gives limited evidence for that choice. [HINGE, Tables 2–3](https://arxiv.org/abs/2603.19766)

## Other work on histology and spatial RNA

| Study | Result | Implication for MorphOT |
|---|---|---|
| STFlow, ICML 2025 | The model generates expression jointly across spots. It conditions on histology and spot positions. The authors tested it on HEST-1k and STImage-1K4M. | Use the same image features and spatial context in a deterministic model. Compare cheap spatial smoothing before attributing a gain to flow matching. [Paper](https://proceedings.mlr.press/v267/huang25t.html) |
| CorrFlow, 2026 preprint | Table 1 gives mean PCC of 0.613 versus 0.600 for STFlow across 10 HEST tasks on 50 genes. Removing the gene graph loss reduced mean PCC to 0.605. | Give the deterministic model access to the same gene prior. Fit expression-derived correlations on training slides only. Public HEST results cannot serve as independent replication here without a cohort audit. [Paper](https://arxiv.org/abs/2609.22187) |
| GeneFlow, 2026 preprint | The authors tested 3,000 genes on prostate data. Their sampling study found little change after two steps. In Table 3, removing UNI reduced PCC-50 from 0.5277 to 0.1865. | Match encoder inputs across methods. This ablation changes an encoder. It cannot estimate the contribution of the flow objective. [Paper](https://arxiv.org/abs/2611.17899) |
| HoloTea, 2025 preprint version | The model retrieves nearby spots on adjacent sections using image features and position. The authors report gains on three datasets. | Adjacent sections supply additional observations. Use donor-level splits and give both models the same adjacent sections if this input becomes available. [Paper](https://arxiv.org/abs/2511.14613) |
| H&Enium, 2025 manuscript | Five spatial folds divide each of three Xenium slides. The geometric baseline uses cell and nuclear shape. Table 4 compares aligned and unaligned image embeddings for RNA. In pancreas, CLIP alignment raised PCC from 0.3612 to 0.4014. | The reported relative gain above 10% concerns embedding alignment. The RNA comparison leaves the contribution of local cell fractions unresolved. Its held-out regions share a slide with training regions. [Methods and Table 4](https://openreview.net/pdf/2563e4c55b4971adcead2debff3850bbf47dd78e.pdf) |

## What transferred in other fields

| Application | Evidence of success | Transferable test and limitation |
|---|---|---|
| CellOT, single-cell perturbations | The authors used neural OT to map untreated cells to a treated distribution. They tested held-out donors. Maximum mean discrepancy measured differences between predicted and observed distributions. Autoencoder controls could recover the mean while missing heterogeneous responses. | Score the distribution of a prespecified RNA program within composition strata. Retain the paired spot score. A model can reproduce a distribution while assigning high expression to the wrong spots. [Nature Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10630137/) |
| LineageOT, development | LineageOT used measured ancestry to constrain transport between time points. It improved ancestor prediction over expression-only OT on 5,123 lineage-annotated worm cells. | An independent measurement can test whether a transport match is biologically credible. Reserve held-out protein labels for checking tissue compartments. Using the same labels to fit and score the match would weaken that check. [Nature Communications, Fig. 3](https://www.nature.com/articles/s41467-021-25133-1) |
| PASTE2, tissue registration | Partial OT aligned the shared tissue in serial sections. The authors tested cropped sections with known overlap. Full alignment lost accuracy as shared tissue decreased. | If alignment becomes necessary, test pairs with a known missing compartment. Compare partial OT, balanced OT and simple normalization. Score matches into the missing compartment. PASTE2 uses measured spatial RNA. MorphOT would need image-only inputs on the test slide. [Genome Research](https://genome.cshlp.org/content/33/7/1124.full.pdf) |
| FlowPacker, structural biology | A flow model predicts side-chain angles given the protein backbone. It beat competing methods on most evaluated metrics across CASP13–15. Its samples also had the fewest atomic clashes. | The backbone constrains the possible answers. Clashes provide a second check on sample quality. For RNA, test held-out program coverage and interval width together. Realistic gene correlations alone cannot verify spatial location. [Bioinformatics](https://pmc.ncbi.nlm.nih.gov/articles/PMC11886813/) |

## Decision for MorphOT

Keep the independent Orion composition check first. It addresses the main ambiguity in the development result. A better RNA generator cannot identify which part of an image embedding reflects missed cell types.

If the composition check supports further work, run one development-only comparison. Use identical frozen features, genes, study folds and tuning budgets for a deterministic residual predictor and a conditional flow. For a distributional baseline, add residual vectors sampled from training spots with similar composition to the deterministic predictions. Fit the sampling rule inside each training fold. Score the mean prediction with the existing per-gene, within-slide PCC. Score draws of one fixed program with the continuous ranked probability score on held-out spots. Average both scores by study. Shuffle image features within composition strata as a control. Retain the flow only if it improves the prespecified distributional endpoint over residual sampling and preserves spatial prediction. No reviewed study ran this comparison.

## Search record

Targeted search on 2026-12-18. The earlier biology review provided the exclusion list. The search used arXiv, proceedings, journal full texts and OpenReview. Search terms included “histology spatial gene expression flow matching”, “H&Enium cell type morphology baseline”, “single cell perturbation neural optimal transport”, “lineage tracing optimal transport”, “partial alignment spatial transcriptomics” and “protein side chain packing flow matching”. Follow-up searches used method names and HINGE references. We retained direct histology competitors and cross-field papers with an observable validation target. This was a targeted search. It cannot establish priority across all publications.

The attached arXiv v1 PDF has 21 pages. Its SHA256 is 2df9069a2c41e96ac09790f5b4c9851347bb17df5f12df3283ffba4ca9a23e7e. To reproduce the comparison, read Table 1 on PDF page 6, Tables 2–3 on page 8 and Appendix A.2 on page 9. The table above uses the largest non-HINGE PCC-50 in each dataset. All results in this review come from the publications. No model was run for this search.
