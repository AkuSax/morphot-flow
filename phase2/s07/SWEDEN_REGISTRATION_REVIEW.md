# Sweden registration review

Keep Sweden external. Keep the s06 no-go for external scoring. The releases agree for 22 sections. Two sections disagree in position and tissue flags. One section lacks a usable ArrayExpress position file.

## 1. Release chain

Lovisa Franzén, Martina Olsson Lindvall, and colleagues described manual fiducial alignment and manual tissue-spot selection in Loupe Browser 6. They processed the data with Space Ranger 1.2.2. They deposited human full-resolution H&E, Loupe inputs, and Space Ranger outputs in S-BSST1410. They also deposited human Space Ranger outputs in E-MTAB-14121. The two accessions share the same study and cannot serve as independent registration references. [Mapping spatially resolved transcriptomes in human and mouse pulmonary fibrosis, 2024, Methods and Data availability](https://doi.org/10.1038/s41588-024-01819-2) · [S-BSST1410, file descriptions](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-BSST1410) · [E-MTAB-14121, file list and protocol P-MTAB-143806](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14121)

The fiducial frame places the capture array in the H&E image. The operator selects tissue-covered spots in a separate step. The Loupe export carries both choices into Space Ranger. The E-MTAB-14121 file list supplies spot positions, tissue flags, and fiducial diameter. It lacks full-resolution H&E and fiducial centres. [10x Genomics, Manual Fiducial Alignment for Visium, 2025 archive, Steps 1, 5 and 6](https://web.archive.org/web/20251208002617/https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/inputs/image-fiducial-alignment)

## 2. Release comparison

The offline check joined Space Ranger to Loupe by array row and column. It compared 119,808 spots across 24 sections. Each CSV had 4,992 rows and no header. In 22 sections, every axis difference was at most 0.5 px and every tissue flag agreed. Across the 24 sections, 118,690 flags agreed. The deposited spot and fiducial diameters agreed with Loupe to within 0.121% in the 24 compared sections. Diameter agreement cannot locate the fiducial centres. [Offline comparison](sweden/cross_release.json)

| Section | Median / maximum position difference | Changed tissue flags | Maximum residual after affine fit |
|---|---:|---:|---:|
| 02 | 50.59 / 63.10 px | 289 | 0.7064 px |
| 04 | 520.83 / 584.02 px | 829 | 0.6986 px |
| 06 | CSV entry declares 14,478,025 bytes | Unchecked | Unchecked |

A translation alone leaves maximum residuals of 13.21 px in section 02 and 72.17 px in section 04. An affine fit reduces both residuals to rounding scale. The fit shows how the coordinates differ. It cannot identify the correct transform or tissue flags. The earlier search log records an HDF5 signature for section 06. The offline rerun checks the declared size and skips the entry. [Offline comparison](sweden/cross_release.json) · [Search log](sweden/SEARCH_LOG.json)

## 3. Diameter and pitch

Each Loupe file has 4,992 capture spots and 555 fiducials. The nominal pitch is 100 µm from centre to centre. The observed pitch is 143.09–144.90 px. It gives a scale of 0.6901–0.6988 µm/px. At that scale, the Loupe diameters represent 65 µm for the displayed spot and 105 µm for the modelled fiducial. The physical capture spot is 55 µm. Use 100 µm divided by pitch in pixels for the scale. Use a 55 µm disc for physical capture overlap. The 65 µm display circle adds 5 µm to the radius. The scale comes from the lattice. The microscope calibration remains unverified. [Loupe geometry](sweden/release_geometry.json) · [10x Genomics, Visium Glossary of Terms, 2025 archive, Barcoded Spots](https://web.archive.org/web/20251212190041/https://www.10xgenomics.com/support/software/space-ranger/latest/getting-started/space-ranger-glossary) · [10x Genomics, Space Ranger Spatial Outputs, 2026 access, Scale factors and Tissue positions](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs#scale-factors)

## 4. Reuse

- Xin Tang, Peiyi Bai, Qinyang Du, Wulin Yang, and Gaopeng Li imported the E-MTAB-14121 Space Ranger outputs into Seurat. Their methods give no independent registration check. [Integrating multi-omics and machine learning to reveal IL1R2-driven macrophage-fibroblast spatial interactions in polycyclic aromatic hydrocarbon-induced pulmonary fibrosis, 2026, Methods §2.8](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1968775/full)
- Ganggang Li and colleagues used E-MTAB-14121 in Seurat for 25 Visium sections and reused the original region labels. Their methods give no independent registration check. [A regulatory network underlying idiopathic pulmonary fibrosis, 2026, Methods §2.6](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1919175/full)
- The cached HEST v1.1.0 index has no matched Swedish rows. Later HEST versions and other reprocessings remain unverified. [Source evidence](sweden/EVIDENCE.json) · [Search log](sweden/SEARCH_LOG.json)

## 5. Porous lung and minimum external verification

In s06, all 25 H&E images showed the expected frame. The largest estimated global fiducial offset was 11.6 µm. The median section-level 95th percentile of local fiducial displacement was 21.7 µm. The centroid estimator could not distinguish local registration error from measurement noise. All 150 overlays reproduced the source image crops and marks. Human reviewers had marked zero overlays at the time of that report. [s06 validation](../s06/SWEDEN_VALIDATION.md)

Thin alveolar walls and open air spaces reduce stain contrast. A simple threshold mask can omit thin walls. Hole filling can miss air spaces that connect to the image or tissue boundary. Native placement beat two-pitch shifts in 22 of 25 sections. The stain-based global shift had a median of 50 µm and a maximum of 106 µm. The stain score and mask can flag sections for review. They cannot establish fine tissue registration. The s06 threshold changes followed exposure to the data. [s06 validation](../s06/SWEDEN_VALIDATION.md)

Before any future external scoring, freeze the image and coordinate source, the verification procedure, and the error limits. Use the S-BSST1410 H&E and Loupe pair as the reference candidate. Resolve the release differences for 02 and 04 and the unusable entry for 06 before using ArrayExpress geometry for those sections.

Check each section's four corner markers, orientation, scale, and local residuals against the native H&E. Use visible fiducials that were held out of any fitted correction. Have a blinded reviewer inspect tissue boundaries, thin alveolar walls, and folds or tears on the existing overlays. Record pass, fail, or uncertain for each section. Keep unresolved sections out of external scoring. A matching frame cannot prove that tissue stayed in place. Fine tissue registration needs independent evidence at the scale of the intended analysis.

For scale, a rigid 10 µm shift retains 77.0% of a 55 µm disc. A 20 µm shift retains 54.7%. These values describe geometry. They set no biological tolerance and give no Xenium calibration. Keep Sweden out of primary model selection and training. [Overlap calculation](sweden/cross_release.json)

## Reproduce

Run from the repository root with the existing local caches.

```powershell
local\stage2a\venv\Scripts\python.exe -B -I phase2\s07\sweden\release_geometry.py
local\stage2a\venv\Scripts\python.exe -B -I phase2\s07\sweden\cross_release.py
```
