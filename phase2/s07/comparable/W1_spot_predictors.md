# W1 worker notes: supervised spot-level predictors (H&E to Visium/ST)

Date: 2026-12-21. Protocol: phase2/s07/comparable/PROTOCOL.md. Scope: registration practice only. No performance numbers extracted.
Output: W1_spot_predictors.jsonl (10 rows, all parse).

## 1. Search log

| Date | Engine / index | Query | Hits seen | Screened | Included |
|---|---|---|---|---|---|
| 2026-12-21 | Europe PMC REST | TITLE:"Accurate spatial gene expression prediction by integrating multi-resolution features" | 0 | 0 | 0 |
| 2026-12-21 | Europe PMC REST | TITLE:"HisToGene" | 1 (unrelated 1951 paper) | 1 | 0 |
| 2026-12-21 | Europe PMC REST | TITLE:"TRIPLEX" AND TITLE: histology | 3 (unrelated) | 3 | 0 |
| 2026-12-21 | Europe PMC REST | DOI:10.1038/s41551-020-0578-x OR DOI:10.1093/bib/bbac297 OR DOI:10.1093/bib/bbad402 OR DOI:10.1093/bib/bbab489 | 4 (2 unrelated) | 4 | 0 |
| 2026-12-21 | WebSearch (standard) | TRIPLEX CVPR 2024 full text arxiv | arXiv 2403.07592, CVF, GitHub nexgem/triplex | 5 | 1 (TRIPLEX) |
| 2026-12-21 | WebSearch | HisToGene Pang 2021 bioRxiv | bioRxiv 10.1101/2021.11.28.470212 | 5 | 1 (HisToGene) |
| 2026-12-21 | WebSearch | THItoGene Jia 2024 BIB | PMC10749789, OUP bbad464 | 5 | 1 (THItoGene) |
| 2026-12-21 | WebSearch | DeepSpaCE Monjo 2022 | PMC8904587, bioRxiv 2021.04.22.440763 | 5 | 1 (DeepSpaCE) |
| 2026-12-21 | WebSearch | EGN Yang 2023 WACV | CVF WACV 2023, arXiv 2210.16721, EGGN bioRxiv 2023.03.30.534914 | 5 | 1 (EGN) |
| 2026-12-21 | WebSearch | He 2020 ST-Net full text | Nat BME DOI, Lund record, bioRxiv 2020.07.14.200600 | 5 | 0 full text (paywall) |
| 2026-12-21 | WebSearch | Andersson 2021 HER2+ | PMC8516894, Nat Commun | 3 | trace only |
| 2026-12-21 | WebSearch | Ji 2020 cSCC | PMC7391009 | 3 | trace only |
| 2026-12-21 | WebSearch | M2ORT | arXiv 2401.10608; M2OST arXiv 2409.15092 | 5 | 2 (M2ORT, M2OST) |
| 2026-12-21 | WebSearch | HGGEP | BIB bbae500; PH2ST arXiv 2503.16816 | 5 | 1 (HGGEP) |

Totals: about 10 WebSearch queries and 4 Europe PMC queries. Records screened: about 45. Included: 10.

## 2. Screening log

| Candidate | Decision | Reason |
|---|---|---|
| ST-Net, He B et al. 2020, Nat BME | Include (W1-S1) | Anchor. Full text not read (paywall). Registration fields NC. |
| HisToGene, Pang M et al. 2021, bioRxiv | Include (W1-S2) | Anchor. bioRxiv full text HTTP 429 (3 retries). Registration fields NC. |
| Hist2ST, Zeng Y et al. 2022, BIB | Include (W1-S3) | Anchor. Full text read. |
| THItoGene, Jia Y et al. 2023/24, BIB | Include (W1-S4) | Anchor. Full text read via PMC. Year 2023 (online late 2023; volume 25 issue 1 dated 2023-12-25). The brief said 2024. |
| EGN, Yang Y et al. 2022/23, WACV | Include (W1-S5) | Anchor. arXiv 2210.16721 read. Year set to 2022 (first public version, Oct 2022). |
| TRIPLEX, Chung Y et al. 2024, CVPR | Include (W1-S6) | Anchor. arXiv v2 HTML read. CVF PDF/HTML returned 403. |
| DeepSpaCE, Monjo T et al. 2022, Sci Rep | Include (W1-S7) | Anchor. PMC full text read. |
| HGGEP, Li B et al. 2024, BIB | Include (W1-S8) | Extra study. Full text read on OUP. |
| M2ORT, Wang H et al. 2024, arXiv | Include (W1-S9) | Extra study. arXiv HTML read. |
| M2OST, Wang H et al. 2024, arXiv / AAAI | Include (W1-S10) | Extra study (extension of M2ORT). arXiv HTML read. |
| EGGN, Yang et al. 2023, bioRxiv 2023.03.30.534914 | Not included | Journal extension of EGN. Seen in search result only. Not read. Candidate if the coordinator wants an 11th row. |
| PH2ST, arXiv 2503.16816 | Not included | Hypergraph/prompt follow-up. Not read. Candidate only. |
| Breast cancer H&E gene expression with ST data and deep learning, Sci Rep 2023 (s41598-023-40219-0; arXiv 2303.09987) | Not included | Seen in search result only. Not read. Possible extra study for a later pass. |
| arXiv 2303.03287 (cited as TRIPLEX guess) | Excluded | Wrong ID. Returned an unrelated wireless paper. |
| HisToSGE arXiv 2407.20518 | Deferred | Super-resolution from histology (not in W1 scope). Likely W3 or not spot-level. Not read. |
| XFuse (Bergenstrahle preprint 10.1101/2020.02.28.963413) | Deferred to W3 | Super-resolution family. |
| CHRep arXiv 2604.21573 | Deferred | Out of W1 scope (not checked). |
| Multimodal contrastive learning (arXiv 2407.08216, BLEEP-like) | Deferred to W2 | Contrastive family. |
| 3D-guided flow matching (arXiv 2511.14613) | Excluded | Generative, not W1. |
| What makes for good morphology representations (arXiv 2407.20660) | Deferred | Benchmark/representation study, not W1. |
| Predicting molecular phenotypes from histopathology (arXiv 2009.08917) | Excluded | Bulk/TCGA expression-morphology, not spatial. |
| Spatial deconvolution of HER2+ (Andersson 2021, PMC8516894) | Context trace only | Dataset source paper, not a prediction study. Registration traced below. |
| Ji 2020 cSCC (PMC7391009) | Context trace only | Dataset source paper. Registration traced below. |

## 3. Access log

| URL | Result | What was read |
|---|---|---|
| europepmc REST search (title queries) | OK, 0 or unrelated hits | Metadata only |
| europepmc REST search (DOI query) | OK | Metadata for ST-Net, Hist2ST (PMC not available), others |
| openaccess.thecvf.com TRIPLEX HTML | HTTP 403 | Nothing |
| arxiv.org/abs/2303.03287 | OK but wrong paper | Wireless paper (wrong ID, not used) |
| arxiv.org/html/2403.07592v2 (TRIPLEX) | OK | Sections 3.3, 3.4, 4, Appendix G.1 |
| pmc.ncbi.nlm.nih.gov/articles/PMC10749789 (THItoGene) | OK | Methods, Figure 1 legend |
| pmc.ncbi.nlm.nih.gov/articles/PMC8904587 (DeepSpaCE) | OK | Methods, Figure 3 legend, Discussion |
| arxiv.org/pdf/2210.16721 (EGN PDF) | Raw PDF returned, not parsed | Nothing |
| arxiv.org/html/2210.16721 (EGN) | OK | Sections 3, 4 |
| doi.org/10.1093/bib/bbac297 | Redirect to OUP | Followed |
| academic.oup.com/bib/article/doi/10.1093/bib/bbac297/6645485 (Hist2ST) | OK (first 100k chars) | Methods, Results, Code/Data availability |
| biorxiv.org/content/10.1101/2021.11.28.470212v1.full | HTTP 429 (3 attempts, including .full.pdf and .full-text) | Nothing |
| biorxiv.org/content/10.1101/2020.07.14.200600v1.full.pdf | HTTP 429 | Nothing |
| springer.com/10.1038/s41551-020-0578-x (ST-Net) | Redirect to IdP login | Nothing |
| lup.lub.lu.se (ST-Net record) | OK | No full-text link |
| pmc PMC8516894 (Andersson 2021) | OK (first 100k chars) | Methods (tissue removal, array, filtering, data availability) |
| pmc PMC7391009 (Ji 2020) | OK (first 100k chars) | Methods (Spot visualization and image alignment) |
| arxiv.org/html/2401.10608v2 (M2ORT) | OK | Sections 4.1, 4.2, Appendix B.2 |
| arxiv.org/html/2409.15092v2 (M2OST) | OK | Datasets and Metrics; Implementation Details |
| academic.oup.com/bib/article/25/6/bbae500/7821151 (HGGEP) | OK (first 100k chars) | Data processing; Data and code availability |
| github.com/Yan98/EGN | OK | README |
| github.com/nexgem/triplex | OK | README |
| github.com/maxpmx/HisToGene | OK | README |
| github.com/Dootmaan/M2ORT | OK | README |
| biorxiv.org/content/10.1101/2021.11.28.470212.full.pdf | HTTP 429 | Nothing |

Note: 429 responses on bioRxiv were not retried further, per the protocol rule on blocked hosts.

## 4. Per-study notes with quotes

### W1-S1 ST-Net (He et al. 2020)
- Full text not read. Springer page redirected to login. Lund record has no full-text link.
- Search snippet only: code at https://github.com/bryanhe/ST-Net. Not opened. Not used as a field value.
- Registration: NC. Would need the Nature BME Methods or a repository copy of the accepted manuscript.

### W1-S2 HisToGene (Pang et al. 2021)
- bioRxiv full text blocked (429). Abstract not read directly.
- Code README read: patch_size 'Width/diameter of the spots', example 112. No alignment code described.
- Registration: NC.

### W1-S3 Hist2ST (Zeng et al. 2022)
- Materials and methods, Datasets and pre-processing: "The HER2+ and cSCC datasets consisted of histology images, gene expressions at the spatial spots and their coordinates."
- Same section: "W and H were both set to 112, corresponding to the diameter of each spot in the ST data." Also: "pixels around each sequencing spot, where W and H were width and height of patches, respectively."
- Same section: "We retained 32 sections from seven patients that had at least 180 spots per section." and "We removed the last four sections (V13-V16) since they contained information speckles or other abnormal shapes."
- No Space Ranger mention. No alignment step described.
- Code availability: "https://github.com/biomed-AI/Hist2ST". Data: cSCC "GSE144240"; HER2+ "https://github.com/almaan/her2st/".

### W1-S4 THItoGene (Jia et al.)
- Figure 1 legend: "Segmentation of the histological image into patches corresponding to each spot's location".
- Datasets: "To match the diameter of the spots, we set W and H to 112 pixels."
- Datasets: "We retained 32 sections with a spot count greater than 180 to assess the performance of THItoGene."
- Space Ranger, registration method, and µm: NR.

### W1-S5 EGN (Yang et al.)
- Section 3: "each window is annotated with gene expression." No registration step.
- Section 4: "We perform experiments in the publicly available STNet dataset." 10xProteomic dataset also used.
- Section 4: "We use a ViT backbone with the following settings: patch size 32." Unit NR.
- Dataset links: STNet cited to He et al. ref 13 (accession NR). 10xProteomic link is a general 10x resources page.
- Code: https://github.com/Yan98/EGN. README gives no preprocessing or alignment.

### W1-S6 TRIPLEX (Chung et al.)
- Section 4 (Implementation Details): "For preprocessing, we crop each spot image to 224x224 pixels using the center coordinates of each spot."
- Section 3.4: "This approach addresses the issue of non-uniform alignment and spacing between spots in ST data".
- Section 4: "Neighbor views are obtained by capturing a 1120x1120 image centered on the spot, which is then subdivided into 25 equal-sized sub-images."
- Appendix G.1: "For the extraction of target spot images, we employ pre-defined center coordinates to obtain images of dimensions 224x224."
- Appendix G.1 also: "seven genes absent from a Visium dataset" (gene-level, not spot-level).
- Datasets: BC1 = Andersson et al. ref 1; BC2 = He et al. ref 8; SCC = Ji et al. ref 11; Space Ranger v1.3.0 and v1.1.0 used for external Visium data.
- Code: https://github.com/NEXGEM/TRIPLEX (README: "Use 'hest' mode in data pipeline to pre-process ST datasets"). Alignment code NR in README; src/preprocess not opened.

### W1-S7 DeepSpaCE (Monjo et al.)
- Methods, Preprocessing: "Each spot image was cropped from a tissue slide image, based on the position table in the Space Ranger outputs." This is the only registration statement.
- Methods: "UMI counts were calculated using 10x Genomics Space Ranger software (version 1.0.0)."
- Methods, super-resolution: "New spot image files were created by cropping around three adjacent spots to impute the expression levels".
- Methods, parameter optimisation: "an image size of 150% gave better outcomes than the original and smaller image sizes".
- Figure 3 legend: "Spot size is adjusted to smaller than the exact spot size of the Visium platform to show the background image." (display only)
- Discussion: "All codes for DeepSpaCE are available on GitHub" (https://github.com/tmonjo/DeepSpaCE).
- Dataset accessions: DDBJ JGAS000202, JGAS000290. Immunohistochemistry: mean RGB of each spot (14 × 14 px) on an adjacent IHC image.

### W1-S8 HGGEP (Li et al.)
- Data processing: "For each histology image in the datasets, we segment it into multiple sub-images based on the positions of spots."
- "Each sub-image is cropped by 112 × 112 pixels around the spot's center."
- Data: cSCC GSE144240; HER2+ https://github.com/almaan/her2st/. Code: https://github.com/QSong-github/HGGEP (repo not opened).

### W1-S9 M2ORT (Wang et al.)
- Appendix B.2: "columns detailing the pixel position of this spot in the level 0 pathology image" (producer of this table NR).
- Section 4.2: "For all datasets, we use a patch size of 224×224 for each matching spot on level 0 pathology image".
- Section 4.1: spot geometry HBC 100 µm diameter, 200 µm centre-to-centre; cSCC 110 µm / 150 µm.
- README: "Download the datasets from their official site." Preprocessing NR.

### W1-S10 M2OST (Wang et al.)
- Implementation Details: "we use a patch size of 224×224 (which covers around 110µm×110µm in the pathology image)". Crop taken "for each spot on level 0 pathology image".
- Registration method, validation, exclusions: NR.
- Code: NC.

### Dataset source trace (context, not rows)

**Andersson et al. 2021, Nat Commun 12:6012 (DOI 10.1038/s41467-021-26271-2; PMC8516894), HER2+ breast cancer, 36 sections, 8 patients.**
- Methods, Tissue removal and cDNA release: "in order to obtain Cy3-images for image alignment and spot detection, as described in the protocol." The protocol is cited, not described in the text read.
- Array production: "The microarrays were generated as a 33 × 35 grid of printed spots with a 200 μm center-to-center distance".
- Pre-processing: "Spots with fewer than 300 unique features (genes) were also removed from the merged data sets."
- Accession: raw data in EGA EGAD00001008031 (restricted). Processed data and H&E on Zenodo 10.5281/zenodo.4751624. Code: https://github.com/almaan/her2st.
- Conclusion: the study cites a fluorescence (Cy3) image for alignment and spot detection. It does not state the alignment method or any accuracy. Registration fields for Andersson: NR apart from the Cy3 statement.

**Ji et al. 2020, Cell 182:497-514 (DOI 10.1016/j.cell.2020.05.039; PMC7391009), cutaneous SCC.**
- Methods, Spot visualization and image alignment: "The two images were aligned and the built-in tissue recognition tool was used to extract spots covered by tissue." The spot image was loaded into the web-based ST Spot Detector together with the bright-field tissue image of the same area.
- Visium section: "After tissue staining, bright-field images were taken as described in the Spatial Transcriptomics procedure." Method of alignment for Visium NR in the visible text.
- Accession conflict: Methods/Key Resources list GSE144240. A STOmicsDB record lists GSE144239 for Visium data. Hist2ST and HGGEP cite GSE144240. Accession should be checked on GEO before use. Not resolved in this pass.
- Note: the ST Spot Detector step is a manual web tool. Its alignment accuracy is not reported in the text read.

**He et al. 2020 (ST-Net) breast dataset (BC2).** Not traced. Full text blocked. Registration NC.

## 5. Gaps

1. ST-Net (He et al. 2020) full text not read. Registration, patch size, exclusions NC.
2. HisToGene full text not read (bioRxiv 429). Registration NC. Journal publication not confirmed.
3. No study in W1 reported a registration method beyond (a) Space Ranger position tables (DeepSpaCE), (b) Cy3/ST Spot Detector for the source data (Andersson, Ji), or (c) given spot coordinates (all others). No landmark, TRE, or fiducial value was found in any W1 study read. Most fields are NR, not missing evidence.
4. No study read reported a numeric alignment threshold in µm or px. No study read reported a misalignment or jitter sensitivity test. TRIPLEX explains the neighbour-patch design by non-uniform spot spacing (Section 3.4) but gives no test.
5. Physical spot size in µm for TRIPLEX, THItoGene, Hist2ST, EGN, and DeepSpaCE is NR in the text read. µm values were given only for HBC/cSCC in the M2ORT/M2OST pair (100/110 µm diameter).
6. Code alignment content not inspected for any repo (EGN, TRIPLEX, HisToGene, M2ORT, HGGEP, THItoGene, DeepSpaCE, Hist2ST). Repository READMEs only.
7. Accession conflict for the cSCC Visium data (GSE144240 vs GSE144239). Not resolved.
8. EGGN (journal extension of EGN), PH2ST, and the Sci Rep 2023 breast-cancer paper (s41598-023-40219-0) were seen but not read. Candidates for a later pass if the target of 8-10 rows needs more evidence. Current count is 10.
9. Year fields follow first public version (arXiv or bioRxiv) where the journal is later. THItoGene year is 2023 (online), not 2024 as in the brief.
10. Last authors for Hist2ST, THItoGene (Wang Y per search snippet), HGGEP, M2ORT, M2OST are NC or from search snippet only. EGN and TRIPLEX last authors from search snippet.
11. Visium HD and Xenium platform studies, and W2/W3/W4 families, not searched (out of scope per brief).
