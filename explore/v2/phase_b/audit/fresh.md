# Fresh study audit: incomplete

Metadata only. No candidate data file was opened. The audit does not establish that every candidate list in the repository excludes the four studies. Do not use these lists to freeze a cohort.

## Exclusions and alternate identifiers

- GSE319940, Xen-Spat breast: already scored. The older `explore/v2/a6_protocol/PROTOCOL_V2.md` section 9 lists it as fresh and incorrectly says it was never scored. `explore/v2/phase_b/PLAN.md` corrects this. Alternate accession search is incomplete. Title: https://www.omicsdi.org/dataset/geo/GSE319940
- S-BIAD2339, liver cancer recurrence: already scored. The same older protocol lists it as fresh and incorrectly says it was never scored. Phase B plan corrects this. Alternate accessions and title match remain unresolved.
- GSE250346, pulmonary fibrosis and distal lung remodeling: sealed. The related GEO SuperSeries is GSE276945: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276945 . Other mirrors remain unresolved. The protocol says to exclude its 20 HEST samples.
- S-BIAD1600, spatial cell atlas of developing human meninges and meningioma: deferred. The older protocol lists it as a possible fresh study. Phase B plan defers it. Project page: https://github.com/linnarsson-lab/human-meninges-development ; dataset title: https://www.omicsdi.org/dataset/bioimages/S-BIAD1600 . Other accession links remain unresolved.

## Xenium scout candidates

These are the seven candidates in `explore/v2/a1_data_audit/REPORT_A1.md`. All need title, accession, donor and HEST overlap checks. All pixel sizes are unknown. All have unresolved questions. The donor counts below are those stated by that report.

| Record | Donors or samples | Licence | Main unresolved question |
|---|---|---|---|
| Zenodo 15838935 | 8 samples; donors unknown | CC BY 4.0 | Donors, segmentation, pixel size, overlap |
| Zenodo 15367950 | unknown | CC BY 4.0 | Tissue, donors, segmentation, pixel size, overlap |
| Zenodo 18000256 | unknown | CC BY 4.0 | Same-section H&E and donors |
| Zenodo 18281215 | unknown | CC BY 4.0 | Technology, H&E and donors |
| Zenodo 20511420 | 5 sections; donors unknown | CC BY 4.0; files restricted | Access, H&E and donors |
| Zenodo 17535647 | 3 regions; donors unknown | CC BY 4.0 | Tissue, H&E and donors |
| Zenodo 18149456 | unknown | CC BY 4.0 | Cohort identity, H&E and overlap |

## Visium scout candidates

The A1 scout lists Zenodo 17730701, 16 donors, CC BY 4.0, and GSE311383, 3 donors, licence unknown. Pixel size is unknown for both. Their donor overlap, H&E status, access and training overlap remain unresolved. The A1 scout lists Zenodo 14748859 as low priority because it may contain vendor demos and HEST data. Its donors are one per tissue. Its licence and pixel size need verification.

The following 30 titles are the HEST v1.3 supply inventory in `explore/v2/a6_protocol/visium_supply.json`. They are an upper bound, not a verified fresh cohort. The patient field is the number of sections with patient information, not a donor count. Licence, donor independence, exclusions by alternate accession, and full training overlap remain unresolved for each title. Pixel size is micrometres per pixel.

| Title | Sections | Sections with patient stated | Pixel size |
|---|---:|---:|---:|
| A Spatial Transcriptomic atlas of the human kidney papilla identifies significant immune injury in patients with stone disease | 7 | 0 | 0.758 |
| A new epithelial cell subpopulation predicts response to surgery, chemotherapy, and immunotherapy in bladder cancer | 4 | 4 | 0.488 |
| A single-cell transcriptomic analysis of endometriosis | 2 | 0 | 0.503 |
| A spatially resolved atlas of the human lung characterizes a gland-associated immune niche | 20 | 1 | 0.456 |
| Batf3-dendritic cells and 4-1BB-4-1BB ligand axis are required at the effector phase within the tumor microenvironment for PD-1-PD-L1 blockade efficacy | 2 | 2 | 0.623 |
| COLON MAP: Colon Molecular Atlas Project | 41 | 1 | 0.276 |
| Charting the Heterogeneity of Colorectal Cancer Consensus Molecular Subtypes using Spatial Transcriptomics: datasets | 14 | 7 | 0.46 |
| GENE EXPRESSION WITHIN A HUMAN CHOROIDAL NEOVASCULAR MEMBRANE USING SPATIAL TRANSCRIPTOMICS | 5 | 0 | 0.464 |
| Genome-wide Spatial Expression Profiling in Formalin-fixed Tissues | 15 | 0 | 0.173 |
| Human ileum, Visium | 4 | 1 | 0.172 |
| Human squamous cell carcinoma | 4 | 1 | 0.172 |
| Identification of TREM1+CD163+ myeloid cells as a deleterious immune subset in HCC [Spatial Transcriptomics] | 2 | 2 | 0.454 |
| Integration of spatial and single cell transcriptomics localizes epithelial-immune cross-talk in kidney injury | 1 | 0 | 0.757 |
| Multimodal decoding of human liver regeneration [st_human] | 8 | 0 | 0.937 |
| Prostate ST Internal | 5 | 0 | 0.615 |
| SARS-CoV-2 Niches in Human Placenta Revealed by Spatial Transcriptomics | 15 | 0 | 0.91 |
| Schwann Cells Shape Tumor Cells and Cancer-Associated Fibroblasts in the Pancreatic Ductal Adenocarcinoma Microenvironment [ST] | 4 | 0 | 0.547 |
| Single cell profiling of primary and paired metastatic lymph node tumors in breast cancer patients | 4 | 4 | 0.274 |
| Single-cell and spatial transcriptomics characterisation of the immunological landscape in the healthy and PSC human liver | 4 | 0 | 0.304 |
| Spatial Multimodal Analysis: MALDI-MSI and Spatial Transcriptomics within the same tissue section | 5 | 0 | 0.172 |
| Spatial localization with Spatial Transcriptomics for an atlas of healthy and injured cell states and niches in the human kidney [Visium ST] | 23 | 22 | 0.758 |
| Spatial transcriptomics landscape of non-communicable inflammatory skin diseases | 59 | 0 | 0.526 |
| Spatial transcriptomics of adenoid cystic carcinoma of the lacrimal gland | 1 | 0 | 1.01 |
| Spatial transcriptomics reveal unnresolved wound repair as potential driver of PFA Ependymoma progression | 14 | 11 | 0.797 |
| Spatially resolved clonal copy number alterations in benign and malignant tissueJus | 23 | 2 | 0.349 |
| Spatially resolved multiomics of human cardiac niches | 41 | 1 | 0.456 |
| Spatially resolved transcriptomic profiling of degraded | 21 | 0 | 0.172 |
| Spatiotemporally Deciphering the Unknown Role of Persistent HPV Infection in Precancer to Cervical Cancer Progression: Integrating Single-Cell RNA-Sequencing Landscape and Spatial Transcriptomics Atlas [Spatial Transcriptomics] | 4 | 0 | 0.882 |
| Tertiary lymphoid structures generate and propagate anti-tumor antibody-producing plasma cells in renal cell cancer | 24 | 24 | 0.458 |
| spatialLIBD | 12 | 1 | 0.726 |

## Link and timing limits

`links.csv` uses image names as slide keys. Equal keys mean the manifest uses the same H&E image. Different keys do not prove different glass slides. The systemic sclerosis files have sample prefixes but share slide identifiers 0041183 or 0041181. Kidney donor labels describe paired regions, not identified persons. The kidney image swap is recorded in the local manifest. Unknown block and cross-image slide links must not be assumed absent.

`timing.csv` records only evidence found in this partial audit. A post-Xenium scan does not alone establish when staining occurred. `exposure.csv` does not certify absence of overlap. The UNI2-h card does not publish a donor list. The full HEST training table was not checked.

## Follow-up: HEST metadata

The full local HEST v1.3 metadata table and the 60 training IDs were checked. See `exposure.csv` for the search limits. GSE250346 matches 20 HEST rows and no training ID. Zenodo 18281215 states that it contains HEST colon data. It also cites a 10x CRC source page that HEST associates with training IDs TENX147, TENX148 and TENX149. The exact HESpotEx section identities are not established. Treat this deposit as contaminated at study level until resolved. Source: https://zenodo.org/records/18281215 . The HEST table also shows that TENX147–149 are CRC samples. The older A1 statement that calls them breast samples is incorrect.

The kidney deposit says each of eight subjects has two adjacent assay sections. It does not map region numbers to persons in the accessible description. The local region-pair labels are not verified donor identities. https://zenodo.org/records/15789780 . No new donor identities were verified for GSE349917 or Zenodo 17508360.
