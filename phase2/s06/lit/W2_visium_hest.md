# W2: Visium / Visium HD and HEST-1k image alignment and QC

Scope: public web sources only. Date of check: 2026-12-20.
Status key: VERIFIED = Y only if the page or abstract was opened and title, authors and year were confirmed. Otherwise N.
Note: quotes marked "(summary)" come from a page-summary tool, not from the verbatim page. Re-check them against the full text before use.

---

## S1. HEST-1k (Jaume et al.)

- Citation: Jaume G, Doucet P, Song AH, Lu MY, Almagro-Perez C, Wagner SJ, Vaidya AJ, Chen RJ, Williamson DFK, Kim A, Mahmood F. "HEST-1k: A Dataset for Spatial Transcriptomics and Histology Image Analysis." arXiv preprint, 2024. Listed as NeurIPS 2024 Spotlight (Datasets and Benchmarks track).
- arXiv: 2406.16192 (cs.CV). URL: https://arxiv.org/abs/2406.16192 ; full text used: https://arxiv.org/html/2406.16192v2
- VERIFIED: Y (abstract opened; title, authors, 2024 confirmed. Full HTML also opened for Section 3.4 and Section 4.)
- Method claim:
  - Visium: automatic. "for all Visium samples, we developed an automatic alignment pipeline based on fiducial detection." (summary, Section 3.4). Fiducial detector: YOLOv8, trained on "119 fiducial regions" (Section 4, summary).
  - Xenium: VALIS registration of the DAPI image to H&E. "we used the publicly available VALIS pipeline for fine-grained image registration to align the DAPI image" (Section 3.4, summary). For Xenium, the team also uses "the H&E alignment file provided as part of the assay" (Section 4, summary).
  - Manual alignment: not described as a method. Manual step only for checking image resolution: "to manually inspect and correct discrepancies" (Section 4, summary; refers to resolution values, not alignment).
  - Landmark count: not found.
  - Reported error or tolerance (px, µm): not found. The paper does not report alignment error in pixels or micrometers, or a tolerance threshold (per summary of full text, first 100,000 characters only).
  - Caveat quoted (summary): "most datasets report alignment with respect to a low-resolution version of the image," "are not standardized," and "alignment quality can be low."
- Relevance: Closest precedent for a benchmark-scale pipeline. Uses automatic fiducial or VALIS registration with no reported error. Our Xenium work needs a measured error that HEST does not give. Note the caveat about unstandardized alignment in public data.

## S2. HEST GitHub repository

- Citation: mahmoodlab/HEST (HEST-Library and HEST-1k data release). Citation block on README points to S1.
- URL: https://github.com/mahmoodlab/HEST
- VERIFIED: Y (README opened).
- Method claim: README does not describe a registration method. Released "aligned Xenium transcripts + the aligned DAPI segmented cells/nuclei" (Sept 2024 update, verbatim as read). Supports "Xenium, Visium, Visium HD" in assembly helpers. Visium HD (v1.2.0, Jan 2026) and Xenium incl. Xenium 5k (v1.3.0, Feb 2026) samples added. Quality statement: "high-quality" only.
- Reported error or tolerance: not found. No QC or alignment-error statements in README.
- Relevance: Confirms HEST ships pre-aligned Xenium data. Does not document how it was checked. Useful as a data-source precedent only.

## S3. STalign (Clifton et al., 2023)

- Citation: Clifton K, Anant M, Aihara G, Atta L, Aimiuwu OK, Kebschull JM, Miller MI, Tward D, Fan J. "STalign: Alignment of spatial transcriptomics data using diffeomorphic metric mapping." Nature Communications, 2023 (published Dec 8, 2023).
- DOI: 10.1038/s41467-023-43915-7. PMCID: PMC10709594. URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC10709594
- VERIFIED: Y (PMC article opened; title, authors, journal, year, DOI confirmed).
- Method claim: LDDMM-based image-to-image alignment. Compared to affine alignment on manually placed landmarks. Dataset: MERFISH mouse brain.
  - Landmarks: "We manually placed 12 to 13 landmarks that could be reproducibly identified." Manual: yes.
  - Affine RMSE (µm): "RMSE was 202 + /- 17.1 µm, 170 + /- 3.47 µm, and 266 + /- 6.65 µm" (three slice locations).
  - STalign RMSE (µm): "RMSE was 113 + /- 10.5 µm, 169 + /- 4.53 µm, and 175 + /- 5.47 µm" (same locations).
  - Xenium-to-H&E alignment used "3 manually chosen landmark points" for initial affine only. No error values reported for that step.
- Relevance: Best primary precedent for a manual landmark TRE in µm. Gives a comparison, not a sub-cell accuracy. Landmark count is 12 to 13 for MERFISH, not Xenium. Error is far above nuclear scale, so it is a warning for our target.

## S4. 10x Genomics Space Ranger: Visium HD manual alignment (Loupe)

- Citation: 10x Genomics. Space Ranger documentation, "Visium HD Manual Alignment" (analysis/inputs/visium-hd-loupe-alignment), versions 3.0, 3.1, latest.
- URL: https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/visium-hd-loupe-alignment
- VERIFIED: N. All fetch attempts (latest, 3.0, 3.1) returned HTTP 429. Content below is from search snippets only.
- Method claim (snippet): "in most cases, Space Ranger uses automated image analysis algorithms to determine the position of fiducial markers." "in cases where one of these steps fails or is unsatisfactory, manual alignment and tissue detection are necessary." Loupe Browser v8.0 or later needed. "five to eight landmarks should be enough for the auto-refinement algorithm in most cases" (3.1 snippet). Export alignment JSON, pass via --loupe-alignment.
- Registration QC metrics: not found (not checked; pages blocked).
- Reported error or tolerance: not found.
- Relevance: Shows the official trigger for manual alignment (automatic step failed or unsatisfactory). Needs re-check when rate limit lifts.

## S5. 10x Genomics Xenium Explorer: H&E to DAPI image alignment

- Citation: 10x Genomics. Xenium Explorer documentation, "Image Alignment" (analysis/image-alignment/xe-image-alignment, latest).
- URL: https://www.10xgenomics.com/support/software/xenium-explorer/latest/analysis/image-alignment/xe-image-alignment
- VERIFIED: N. Fetch returned HTTP 429. Content from search snippet only.
- Method claim (snippet): manual landmark selection on matching nuclei in DAPI and H&E. "at least 6-8 keypoints on each image." Another 10x page: "25-30 keypoints may be required for a satisfactory alignment, depending on image quality." Verification: check that red DAPI nucleus boundaries fit imported nuclei.
- Reported error or tolerance (µm/px): not found.
- Relevance: Official manual Xenium guidance. Keypoint counts differ across 10x pages (6-8 vs 25-30). Re-check before using either number.

## S6. Lin Y et al. (2025), Xenium-Align keypoints for H&E to Xenium DAPI

- Citation: Lin Y, Wang Y, Wang J, Raina M, Melo Ferreira R, Eadon MT, Liang Y, Xu D. "Defining Keypoints to Align H&E Images and Xenium DAPI-Stained Images Automatically." Cells, 2025, vol. 14, issue 13, article 1000.
- DOI: 10.3390/cells14131000. URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC12248767/ (redirect from www.ncbi.nlm.nih.gov/pmc/articles/PMC12248767/)
- VERIFIED: Y (article opened; title, authors, journal, year, DOI confirmed).
- Method claim: automatic keypoint generation (Xenium-Align). Manual placement used only as baseline.
  - Automatic keypoints, 12 kidney samples: 257 generated, 255 accurate (Table 2, FF method).
  - Manual baseline: "112, 229, and 234 keypoints were manually placed during image alignment in Xenium Explorer" (samples 3775, 40610, 40775).
  - Accuracy measure: count of correct keypoints and visual check in Xenium Explorer. No µm or px error.
- Reported error (µm/px): not found. No TRE. No formal success rate.
- Internal inconsistency: text says all keypoints are correct on 14 samples and one error on 3781. Table 2 also lists an error in F59. Note this when citing.
- Relevance: Most direct Xenium-specific precedent for automated vs manual landmarks. Shows that manual use is large (112 to 234 points). It does not give a µm error.

## S7. Jones A et al. (2023), GPSA (Nature Methods)

- Citation: Jones A, Townes FW, Li D, Engelhardt BE. "Alignment of spatial genomics data using deep Gaussian processes." Nature Methods, 2023; 20(9):1379-1387.
- DOI: 10.1038/s41592-023-01972-2. URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC10482692
- VERIFIED: Y (article opened; title, authors, journal, year, DOI confirmed).
- Method claim: landmark-free probabilistic alignment. Landmarks described only as related work (Eggplant, STIM).
- Reported error: simulation MSE in normalized unitless coordinates (0 to 10 range). "The mean squared error (MSE) for the aligned coordinates was 0.000134". Not µm. Slide-seqV2 landmark distances only in Fig. 5i (not read). Landmark placement (manual or not): not stated.
- TRE in µm: not found.
- Relevance: Shows image-level alignment without manual landmarks. Its error is not a µm TRE, so it cannot be compared directly.

## S8. Wang C et al. (2025), benchmark of histology to spatial expression prediction

- Citation: Wang C, Chan AS, Fu X, Ghazanfar S, Kim J, Patrick E, Yang JYH. "Benchmarking the translational potential of spatial gene expression prediction from histology." Nature Communications, 2025; 16:1544.
- DOI: 10.1038/s41467-025-56618-y. URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC11814321
- VERIFIED: Y (article opened; title, authors, journal, year, DOI confirmed). Note: this is a benchmark paper that is related to HEST-Benchmark. It is not the HEST-1k paper.
- Alignment claim: none. Patches: "224 × 224 pixel patches were extracted around each spot." Spot spacing: "around 150–200 μm and 100 μm apart from centre-to-centre" (ST and Visium).
- Alignment error or limitation: not found.
- Relevance: Confirms that benchmark papers do not report H&E-to-spot alignment error. This is a gap for our benchmark design.

## S9. HESCAPE (cross-modal benchmark, arXiv 2508.01490)

- Citation: "A Large-Scale Benchmark of Cross-Modal Learning for Histology and Gene Expression in Spatial Transcriptomics" (HESCAPE). arXiv 2508.01490.
- URL: https://arxiv.org/abs/2508.01490
- VERIFIED: N. Search snippet only. Page not opened.
- Claim (snippet): contrastive pretraining "degrades direct gene expression prediction compared to baseline encoders." Authors attribute this partly to batch effects. Not alignment error.
- Relevance: Possible alignment-related limitation in a HEST-based benchmark. Needs full-text check before use.

## S10. STitch3D

- Status: not found. Snippet describes a graph neural network for multi-slice 3D reconstruction. No TRE in µm.
- Relevance: Not useful for our image-to-transcript alignment question.

---

## Gaps

1. Space Ranger and Xenium Explorer pages returned HTTP 429. Their claims (S4, S5) are from search snippets. Re-fetch when limit clears. Also check Space Ranger "registration QC" metrics: not checked.
2. HEST-1k Section 3.4 and Section 4 were read from the first 100,000 characters of the HTML only. The rest (about 57,000 characters) was not read. A later section may contain alignment QC or a figure caption with error values.
3. No source found that reports pixel or µm accuracy for Visium or Visium HD H&E alignment in a benchmark dataset.
4. No µm TRE found for GPSA or STitch3D.
5. HEST-Benchmark alignment limitation: not found in the benchmark paper (S8 is a different paper). The HEST GitHub README has no QC statement.
6. Xenium keypoint counts conflict across 10x pages (6-8 vs 25-30). Not resolved.
7. Quotes for S1 Section 3.4 and Section 4 are from a summary tool. Verify before citing.

## Search log

1. ToolSearch: load WebSearch and WebFetch (ok).
2. Bash: check output directory (exists, empty).
3. WebFetch arxiv.org/abs/2406.16192 (abstract only; no alignment detail).
4. WebFetch github.com/mahmoodlab/HEST (ok).
5. WebSearch: STalign Clifton 2023 (snippet with RMSE values).
6. WebSearch: 10x Space Ranger Visium HD manual alignment (snippets only).
7. WebFetch arxiv.org/html/2406.16192v2 (Section 3.4 and 4 read; first 100k chars).
8. WebFetch PMC10709594 (STalign; ok).
9. WebFetch 10x Space Ranger latest page (HTTP 429).
10. WebSearch: HEST-Benchmark alignment limitations (snippets).
11. WebFetch 10x Space Ranger 3.0 page (HTTP 429).
12. WebSearch: Xenium Ranger H&E alignment (snippets).
13. WebSearch: STitch3D / GPSA TRE (snippets; no TRE).
14. WebFetch PMC11814321 (Wang 2025 benchmark; ok).
15. WebFetch PMC12248767 via www.ncbi.nlm.nih.gov (301 redirect, not followed).
16. WebFetch 10x Xenium Explorer latest page (HTTP 429).
17. WebFetch PMC10482692 (GPSA; ok).
18. WebFetch PMC12248767 (redirect URL; ok).
19. WebFetch 10x Space Ranger 3.1 page (HTTP 429).

Total tool calls: about 20 of the budget of 25.
