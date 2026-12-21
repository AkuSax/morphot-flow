# W5: Automated nucleus-correspondence registration QC and automated vs manual landmark validation

Date of check: 2026-12-20. Public web sources only. No files edited other than this one.

Legend: VERIFIED = Y only if the page or abstract was opened and title, authors and year were confirmed. Otherwise N (search snippet only).

---

## S1. Xenium-Align: automatic H&E to Xenium DAPI keypoints by nucleus matching

- Citation: Lin Y, Wang Y, Wang J, Raina M, Ferreira RM, Eadon MT, Liang Y, Xu D. "Defining Keypoints to Align H&E Images and Xenium DAPI-Stained Images Automatically." Cells. 2025 Jun 30;14(13):1000.
- DOI: 10.3390/cells14131000
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC12248767/ (also https://www.mdpi.com/2073-4409/14/13/1000 from search)
- VERIFIED: Y (PMC page opened; title, authors, journal, year, DOI confirmed)
- Claim: Automatic keypoint generation for Xenium Explorer. H&E nuclei are segmented with Cellpose (StarDist as fallback). DAPI nuclei come from cell polygon vertices. Each H&E nucleus is matched to DAPI by PSNR of image patches over five positions (centre plus four shifts). Outliers are removed by Delaunay triangulation graph matching and polygon overlap.
- Numbers and quotes:
  - "Cellpose or StarDist is used as the optional nucleus segmentation model for the H&E image." (Methods)
  - "the cell nuclei with the maximum PSNR values are considered matched candidates in each moving direction." (Methods)
  - Polygon overlap threshold: "the average overlap threshold value to 0.9" (FF samples); 0.92 in improved variant.
  - Search-region radius: "0.06, 0.125, and 0.5, relative to the minimum value" of DAPI image dimensions. Region needs at least 50 cells.
  - Keypoints: minimum 15 (FF), 10 (FFPE). Manual placement used 112, 229 and 234 keypoints on three samples. Manual placement took "several hours of labor" per sample.
  - Accuracy: "Xenium-Align can generate all correct keypoints on 14 Xenium samples from two human organs." Text and Table 2 disagree on one or two mistakes.
  - Registration error: not found. The paper reports no error in um or pixels and no quantitative alignment metric. Alignment is judged visually.
  - Distance gate for accepting a match: not found.
  - Manual vs automatic: "They illustrate only minor differences in alignment performances." (qualitative only)
- Relevance: Closest direct precedent for nucleus matching between H&E and Xenium DAPI. It supports the approach but does not report a dense TRE or any centroid-displacement statistic. Our proposed metric would be new relative to this paper.

## S2. Burlingame et al., SHIFT (H&E to IF translation)

- Citation: Burlingame EA, McDonnell M, Schau GF, Thibault G, Lanciault C, Morgan T, Johnson BE, Corless C, Gray JW, Chang YH. "SHIFT: speedy histological-to-immunofluorescent translation of a tumor signature enabled by deep learning." Scientific Reports. 2020 Oct 15;10:17507.
- DOI: 10.1038/s41598-020-74500-3
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC7566625/ (Springer page redirected to login; not used)
- VERIFIED: Y (PMC page opened; title, authors, journal, year, DOI confirmed)
- Correction: the venue is Scientific Reports, not Nature Communications as stated in the brief. No Nature Communications paper by this group was found.
- Claim: H&E and IF whole slide images are aligned with an affine transform. The transform is "estimated using matched SURF features" from hematoxylin and DAPI binary nuclei masks (Otsu threshold). Feature count capped at "min(10,000, number of features detected)". The same transform is applied to IF images.
- Numbers: 10X tile resolution 0.44 microns/pixel (not an alignment error).
- Registration error: not found. The paper reports no registration error in pixels or microns.
- Centroid-matching or distance criteria: not found. Matching is descriptor-based.
- Relevance: Precedent for nucleus-mask-based H&E to DAPI registration. It shows nuclei-driven registration is used, but it gives no error metric to compare against.

## S3. Wodzinski et al., automatic multistep nonrigid histology registration (ANHIR-related, manual landmark benchmark)

- Citation: Wodzinski M, ..., Skalski A. "Multistep, automatic and nonrigid image registration method for histology samples acquired using multiple stains." Physics in Medicine & Biology. 2021;66(2):025006.
- DOI: 10.1088/1361-6560/abcad7
- URL: https://iopscience.iop.org/article/10.1088/1361-6560/abcad7
- VERIFIED: Y (IOP page opened; title, journal, year, DOI confirmed; first and last author names from fetch output)
- Note: This is not the ANHIR TMI paper. ANHIR is a separate paper (see S7).
- Claim: Manual landmarks define target registration error (TRE). Normalised TRE (rTRE) is TRE divided by image diagonal.
- Quotes and numbers:
  - "landmarks for calculating the target registration error were annotated by histological experts"
  - "The landmarks were annotated by 9 experts and there are on the average 86 landmarks per image."
  - "The average error between the same landmarks chosen by two annotators is 0.05% of the image size"
  - "The normalization by the image diagonal made it possible to compare TREs between image pairs with different resolutions."
- Automatic vs manual: not directly compared. Authors note results "can be hardly improved at all because they are close to the human annotation error".
- Relevance: Gives a manual inter-annotator baseline (0.05% of image size) and a landmark count (about 86 per image). Useful to set a floor for any automated TRE. Shows that automatic results are judged against manual landmarks, with no direct agreement study.

## S4. Gatenbee et al., VALIS (groupwise multi-modal WSI registration)

- Citation: Gatenbee CD, ..., Anderson ARA. "Virtual alignment of pathology image series for multi-gigapixel whole slide images." Nature Communications. 2023;14:4502.
- DOI: 10.1038/s41467-023-40218-9
- URL: https://www.nature.com/articles/s41467-023-40218-9 (redirected to login; not opened). Also https://pmc.ncbi.nlm.nih.gov/articles/PMC10372014 (not opened)
- VERIFIED: N (search snippet only; page not opened)
- Claim (snippet): VALIS registers brightfield and immunofluorescent WSIs, with rigid and non-rigid options. Authors report benchmark accuracy on public datasets. No numeric TRE found in the snippet.
- Matched nuclei or features as the registration evaluation: not found.
- Relevance: Possible tool for H&E to IF registration. Whether it uses nuclei or features is unverified.

## S5. Schmidt et al., StarDist

- Citation: Schmidt U, Weigert M, Broaddus C, Myers G. "Cell Detection with Star-convex Polygons." MICCAI 2018. arXiv:1806.03535.
- DOI: 10.1007/978-3-030-00934-2_30 (from search result; not opened)
- URL: https://arxiv.org/abs/1806.03535
- VERIFIED: Y (arXiv abstract opened; title, authors, year 2018 confirmed; MICCAI venue from arXiv comments field)
- Claim: "we propose to localize cell nuclei via star-convex polygons." CNN predicts a polygon per pixel. Strength: no bounding boxes.
- Centroid localization accuracy: not found. Matching threshold: not found.
- Relevance: Segmentation tool option for H&E and DAPI. Gives no centroid error, so the proposed QC would need its own calibration.

## S6. Graham et al., HoVer-Net

- Citation: Graham S, Vu QD, Raza SEA, Azam A, Tsang YW, Kwak JT, Rajpoot N. "HoVer-Net: Simultaneous Segmentation and Classification of Nuclei in Multi-Tissue Histology Images." arXiv:1812.06499 (v1 Dec 2018, v5 Nov 2019). Medical Image Analysis 58 (2019) 101563 per search snippet.
- DOI: 10.1016/j.media.2019.101563 (from search snippet; journal version not opened)
- URL: https://arxiv.org/abs/1812.06499
- VERIFIED: Y for arXiv title, authors, year. N for journal venue and DOI (not opened).
- Claim: Abstract states dataset of "24,319 exhaustively annotated nuclei with associated class labels" from H&E colorectal adenocarcinoma tiles. HoVer distance maps are used to separate clustered nuclei.
- Centroid-based evaluation distance or F1 threshold: not described in the abstract. No value given.
- Relevance: Segmentation tool option for H&E. Its 6-pixel matching convention (see Gaps) is not confirmed from this page.

## S7. Borovec et al., ANHIR challenge (manual landmark TRE benchmark)

- Citation: Borovec J, Kybic J, Arganda-Carreras I, et al. "ANHIR: Automatic Non-Rigid Histological Image Registration Challenge." IEEE Transactions on Medical Imaging. 2020.
- DOI: not confirmed (DBLP and arXiv 1912.13452 found in search)
- URL: https://arxiv.org/pdf/1912.13452 (not opened)
- VERIFIED: N (search snippet only)
- Claim (snippet): 8 datasets, 355 images, 18 stains, 481 image pairs. Accuracy judged against manual landmarks. Metric: TRE normalised by image diagonal. Best mean TRE: "0.44% of the image diagonal" with more than 98% of landmarks registered.
- Protocol details (annotation, number of landmarks, rTRE formula): not found.
- Relevance: Largest public benchmark for landmark-based histology registration. Automatic results are scored against manual landmarks. No automatic-vs-manual agreement analysis found in snippet.

## S8. Stringer et al., Cellpose

- Citation: Stringer C, Wang T, Michaelos M, Pachitariu M. "Cellpose: a generalist algorithm for cellular segmentation." Nature Methods. 2021;18:100-106. DOI 10.1038/s41592-020-01018-x (from search snippet).
- URL: https://pubmed.ncbi.nlm.nih.gov/33318659/ (cookie block, not read); https://www.nature.com/articles/s41592-020-01018-x (login redirect, not read)
- VERIFIED: N (search snippet only)
- Claim (snippet): flow fields let pixels be assigned to cells far from centre. Generalist model, no retraining needed.
- Centroid localization error: not found.
- Relevance: Used in S1 for H&E nucleus segmentation. Centroid error not reported in the sources read.

## S9. Point-matching thresholds for nucleus detection (6 px, 12 px, and micron tiers)

- Affine-Consistent Transformer for Multi-Class Cell Nuclei Detection. arXiv:2310.14154. URL: https://arxiv.org/pdf/2310.14154. VERIFIED: N (snippet only). Snippet claim: Euclidean centroid distance, Hungarian pairing, pairs beyond 6 pixels treated as unmatched, F-score from counts. Dataset not confirmed.
- PanNuke Dataset Extension, Insights and Baselines. arXiv:2003.10778. URL: https://arxiv.org/pdf/2003.10778. VERIFIED: N (snippet only). Snippet claim: true positive if within 12 pixels of labelled centroid.
- Spatial transcriptomics nucleus-centroid matching (arXiv:2611.13649). URL: https://arxiv.org/pdf/2611.13649. VERIFIED: N (snippet only). Snippet claim: Hungarian assignment in cumulative distance tiers, F1 at 2, 3 and 5 um. Analogy only.
- Springer Sci Rep 2023 (10.1038/s41598-023-35605-7). URL: https://link.springer.com/article/10.1038/s41598-023-35605-7. VERIFIED: N (snippet only). Snippet claim: IoU-based matching poorly suited to small nuclei.
- Standard 6 px rule across MoNuSeg, CoNIC, Lizard and PanNuke: not found.

## S10. 10x Genomics Xenium H&E to DAPI registration guides

- URL: https://www.10xgenomics.com/analysis-guides/he-to-xenium-dapi-image-registration-with-fiji
- URL: https://www.10xgenomics.com/support/software/xenium-explorer/latest/tutorials/xe-image-alignment (search result)
- VERIFIED: N (snippets only)
- Claim (snippet): Xenium Explorer v1.2+ aligns H&E to DAPI with manual keypoints. Fiji guide uses SIFT and DAPI inversion. Hematoxylin/DAPI contrast is negatively correlated.
- Relevance: Vendor manual-keypoint baseline that the team already uses.

---

## Gaps

- Direct precedent for nucleus-matching TRE between H&E and Xenium DAPI: not found. S1 (Xenium-Align) is the closest. It matches nuclei and places keypoints, but reports no quantitative error, no centroid displacement and no distance gate. A dense automated TRE from matched centroids is therefore not established in the sources read.
- Automatic vs manual landmark agreement in histology: not found in any opened source. S3 shows manual inter-annotator error (0.05% of image size) but no automatic-vs-manual study.
- Circularity (same features driving registration and evaluation): not found. A nuclear-matching QC built on the same nuclei used for registration would be circular. This must be designed out.
- Rivenson virtual staining registration: not searched (budget).
- Burlingame venue: brief said Nature Communications; verified as Scientific Reports.
- ANHIR TMI paper and VALIS full text: not opened. Claims are from snippets.
- 6 px and 12 px matching gates: only snippets. Official MoNuSeg, CoNIC, Lizard and PanNuke evaluation code not checked.
- Centroid localization error for StarDist, HoVer-Net, Cellpose: not found in opened pages.

## Search log

Approximately 24 tool calls. Web search returned results. No quota block.

1. WebSearch: SHIFT / Burlingame registration (returned Sci Rep, not Nat Commun)
2. WebSearch: VALIS Gatenbee 2023
3. WebSearch: Xenium H&E DAPI registration
4. WebSearch: centroid F1 gate, MoNuSeg/CoNIC/Lizard/PanNuke
5. WebFetch: PMC12248767 (Xenium-Align) redirect; retried at pmc.ncbi.nlm.nih.gov, opened
6. WebFetch: Springer Sci Rep 10.1038/s41598-020-74500-3 (redirect to login, failed)
7. WebFetch: arXiv 1908.11211 (wrong paper, DeepDistance; discarded)
8. WebSearch: StarDist Schmidt 2018
9. WebSearch: Cellpose Stringer 2021
10. WebSearch: HoVer-Net Graham 2019
11. WebFetch: PMC7566625 (SHIFT) opened
12. WebSearch: ANHIR / Borovec 2020
13. WebSearch: Hungarian 6 px HoVer-Net protocol
14. WebFetch: doi.org VALIS (redirect); nature.com retry (login redirect)
15. WebFetch: doi.org Wodzinski (redirect); iopscience retry opened
16. WebFetch: arXiv 1812.06499 opened
17. WebFetch: arXiv 1806.03535 opened
18. WebFetch: nature.com Cellpose (login redirect)
19. WebFetch: pubmed 33318659 (cookie block)
20. WebFetch: nature.com VALIS (login redirect)
21. WebFetch: iopscience Wodzinski opened
22. WebFetch: pubmed Cellpose retry (failed)
23. Bash: directory check (target folder exists, empty)
24. ToolSearch: loaded WebSearch and WebFetch
</content>
