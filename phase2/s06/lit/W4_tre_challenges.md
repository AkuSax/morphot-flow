# W4: Histology registration benchmarks and TRE conventions

Date of check: 2026-12-20. Public web sources only. Verified = Y only when the abstract or page was opened and title, authors and year were confirmed.

Summary: 6 sources. 4 verified for metadata (ANHIR, ACROBAT arXiv, HyReCo, Learn2Reg). The ICIP 2018 paper is not verified. The ACROBAT journal paper is not verified. Full text was read for ANHIR (PMC), HyReCo (ar5iv), Learn2Reg (ar5iv), and arXiv 1912.13452 (ar5iv).

Key point for our criterion: no source found gives a pass threshold rule (for example "within X µm" or "below cell diameter") for a landmark pass/fail. The reported manual precision in HyReCo (0.5 to 1.1 µm) is much smaller than our 5 µm pass threshold. This comparison needs the HyReCo pixel size, which was not checked.

---

## Source 1. ANHIR challenge (Borovec et al., 2020)

- Citation: Borovec J, Kybic J, Arganda-Carreras I, et al. (29 authors total). "ANHIR: Automatic Non-rigid Histological Image Registration Challenge." IEEE Transactions on Medical Imaging, 39(10):3042-3052, 2020. DOI 10.1109/TMI.2020.2986331.
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC7584382 (opened, full text). DOI page: https://doi.org/10.1109/TMI.2020.2986331 (not opened).
- VERIFIED: Y (PMC page opened; title, authors, journal, year, DOI confirmed).
- Metric definition: rTRE is "the Euclidean distance between the submitted coordinates," "normalized by the length of the image diagonal." Section II-C.
- Robustness: "We define the robustness as the relative number of successfully registered landmarks." Section II-C. A landmark is successful when rTRE_l < rIRE_l (relative initial registration error).
- Primary ranking metric: "the average rank of median rTRE (ARMrTRE)." Section II-C. Other reported measures: average/median rTRE, maximum rTRE, robustness.
- Landmark count: "We have placed on the average 86 landmarks per image." Section II-B. Per-dataset counts are in supplementary material (not read).
- Annotation process: "We have annotated significant structures in the images with landmarks spread over the tissue." "There were 9 annotators." "All images were annotated by at least two different people." Section II-B. Annotation of one set took "around 2 hours on average," plus "20-30%" for proofreading. Annotation tool: not found.
- Inter-annotator error: average inter-annotator distance "0.05% of the image diagonal," which "corresponds to several pixels at the original resolution." Section II-B. No micrometer value found for manual placement.
- Reported values:
  - "their mean landmark registration accuracy (TRE) was 0.44% of the image diagonal." Abstract. Unit: % of diagonal. Statistic: mean (best methods).
  - "The best methods could successfully register over 98% of all landmarks." Abstract. Unit: %. Statistic: robustness (fraction).
  - "the best six methods have a very high robustness (> 98%)." Section IV-C.
  - "a median landmark localization error measured in tens of pixels at the original resolution even for the best methods." Section V. This is algorithm error, not manual error.
- Relevance: Closest precedent. Uses rTRE (normalized by diagonal), a robustness fraction, and reports inter-annotator error. Our 12-landmark, 5 µm criterion is a fixed-unit rule. ANHIR uses a relative unit. Our criterion does not scale with image size.

## Source 2. ACROBAT 2022 challenge (Weitz et al.)

- Citation: Weitz P, et al. (41 authors total per arXiv listing). "The ACROBAT 2022 Challenge: Automatic Registration Of Breast Cancer Tissue." arXiv:2305.18033 [eess.IV], submitted 29 May 2023. Journal version: Medical Image Analysis 2024 (volume 97, article 103257). Journal details came from a search snippet only and were not opened.
- URL (arXiv abstract, opened): https://arxiv.org/abs/2305.18033. Challenge site: https://acrobat.grand-challenge.org/ (fetch returned HTTP 403). Journal PDF (utupub.fi): fetch returned HTTP 403.
- VERIFIED: Y for arXiv abstract (title, first author, year, arXiv ID confirmed). N for the 2024 journal version (not opened).
- Metric definition: not found. Abstract does not name the metric or units. The arXiv PDF could not be read (fetch size limit).
- Landmark count per slide pair: not found.
- Annotation process: not found.
- Annotator variability: not found.
- Abstract text (only usable quote): "based on the largest WSI registration dataset to date, including 4,212 WSIs from 1,152 breast cancer patients." Abstract.
- Relevance: H&E to IHC challenge. Likely uses a TRE-type metric (the task says 90th percentile TRE in µm), but this is not confirmed here. Needs the full text (journal or PDF) before use.

## Source 3. HyReCo dataset and consecutive vs re-stained comparison (Lotz et al., 2021)

- Citation: Lotz J, Weiss N, van der Laak J, Heldmann S. "Comparison of Consecutive and Re-stained Sections for Image Registration in Histopathology." arXiv:2106.13150 [eess.IV], submitted 24 Jun 2021 (v2 revised 29 Sep 2022).
- URL: https://arxiv.org/abs/2106.13150 (opened). Full text read via https://ar5iv.labs.arxiv.org/html/2106.13150 (opened). Dataset page: https://ieee-dataport.org/node/4508 (not opened).
- VERIFIED: Y (arXiv abstract and full text opened; title, authors, year, ID confirmed). Journal version: not checked.
- Metric definition (Section 3, "Evaluation"): target registration error as "the Euclidean norm" between registered and target landmarks. Statistic: median, called MTRE, "over all available landmarks" and over all image pairs. Unit: µm.
- Landmark count:
  - Subset A (re-stained and consecutive, Section 3.0.1): "11-19 landmarks (138 per stain, 690 in total)" per set of sections.
  - Subset B (re-stained, Section 3.0.1): "approx. 43 annotations per pair," for 54 H&E-PHH3 pairs (2303 annotations).
  - Abstract gives a different total: "HyReCo, 81 slide pairs, approx. 3000 landmarks." This does not match the dataset subsets. Use the dataset release.
- Annotation process: landmarks "have been placed manually on corresponding structures" and "verified by two experienced researchers." Section 3.0.1. Who placed them: not stated.
- Manual precision (Section 3.0.1, subset B):
  - Inter-observer error on same section: "0.57 μm ± 0.36" (mean ± SD).
  - Intra-observer error: "0.53 μm ± 0.32."
  - Inter-observer error, consecutive sections (H&E and Ki67): "1.1 μm ± 0.6."
- Reported medians (Abstract):
  - "median landmark error after registration of 7.1 µm (HyReCo)" for consecutive sections.
  - "16.0 µm (ANHIR)" for consecutive sections.
  - "the median registration error is 2.3 µm and 0.9 µm in the two subsets of the HyReCo dataset" for re-stained sections.
- Relevance: Best source for manual landmark precision in µm. Shows that human placement error (about 0.5 to 1.1 µm) is smaller than our 5 µm pass threshold. Pixel size of HyReCo images was not checked, so the comparison is provisional.

## Source 4. BIRL benchmark (Borovec, arXiv 1912.13452) and ICIP 2018 paper

- Citation (ICIP 2018, title from search snippet only, not opened): Borovec J, Muñoz-Barrutia A, Kybic J. "Benchmarking of image registration methods for differently stained histological slides." ICIP 2018, pp. 3368-3372. Not verified.
- arXiv record opened: Borovec J. "BIRL: Benchmark on Image Registration methods with Landmark validation." arXiv:1912.13452, submitted 31 Dec 2019 (v2 21 Jan 2020). Single author on arXiv page. URL: https://arxiv.org/abs/1912.13452.
- VERIFIED: N for ICIP 2018 (not opened). Y for arXiv 1912.13452 abstract (title, author, ID, year confirmed). The arXiv title differs from the ICIP title. Whether the ar5iv full text matches the ICIP paper is not verified.
- Full text read (ar5iv, https://ar5iv.labs.arxiv.org/html/1912.13452):
  - TRE is normalized by image diagonal: "all TRE are normalised by the image diagonal of the fixed image" (Section 2.2), rTRE = TRE / diagonal(I^F), reported in %. Raw TRE unit: not found.
  - CIMA landmarks: Table 2 "points per image" column, about 76 to 107 per image (Section 3.2).
  - Annotation: "each landmark annotation was performed by two experts, and each annotation was validated by another expert independently." Section 3.2. Tool: not named. Annotator names: not found.
  - Results: column headers "Median rTRE [%]" and "Max rTRE [%]" (Section 3.4, Table 4). Example: ANTs at 10k scope, median rTRE 2.30 ± 2.00 (average ± STD), median 1.67. Table layout is partly garbled. Check against the source before use.
- Relevance: Same group as ANHIR. Confirms rTRE in % of diagonal and a two-annotator protocol. Does not give a pass threshold.

## Source 5. Manual landmark precision and pass-threshold precedent (cross-source)

- Found: HyReCo inter- and intra-observer precision in µm (Source 3). ANHIR inter-annotator distance in % of diagonal (Source 1).
- Not found: a published rule for choosing a pass threshold (for example "within X µm" or "below cell diameter") for landmark TRE in histology. No source opened gave this rule.
- Relevance: Our 5 µm criterion has no source in this set. It should be justified from pixel size and manual precision, or stated as a choice.

## Source 6. Learn2Reg (Hering et al., 2022)

- Citation: Hering A, Hansen L, Mok TCW, et al. (53 authors total per arXiv listing). "Learn2Reg: comprehensive multi-task medical image registration challenge, dataset and evaluation in the era of deep learning." arXiv:2112.04489 [eess.IV], submitted 8 Dec 2021 (v3 revised 7 Oct 2022). Journal: IEEE TMI 42(3):697-712, 2022, DOI 10.1109/TMI.2022.3213983 (from search snippet, not opened).
- URL: https://arxiv.org/abs/2112.04489 (opened). Full text read via https://ar5iv.labs.arxiv.org/html/2112.04489 (opened).
- VERIFIED: Y (arXiv abstract and full text opened; title, authors, year, ID confirmed). N for TMI journal details (not opened).
- Metric definitions (Section II-C1):
  - TRE: "The target registration error (TRE) is defined as the euclidean distance."
  - TRE30: "Similar to the DSC30 score the TRE30 metric collects the 30th percentile of largest landmark distances."
  - Smoothness: "the standard deviation of the logarithm of the Jacobian determinant (SDlogJ) of the displacement field." Central differencing approximation.
  - Robustness: "To assess robustness, the DSC30 metric considers the 30th percentile in DSC scores over all anatomical structures and cases."
- Landmark counts and annotation: not in scope for this source.
- Relevance: Convention reference. TRE30 (30th percentile of largest distances) is a robust statistic. SDlogJ is a smoothness measure. Both could support a second criterion. Brief use only.

---

## Gaps

1. ACROBAT metric, landmark count, and annotator variability: not found. The arXiv PDF exceeded the fetch size limit. The challenge site and utupub PDF returned HTTP 403. Needs a full-text read (local PDF download or Medical Image Analysis article).
2. ACROBAT 2024 journal details (volume 97, article 103257, author list): from search snippet only. Not verified.
3. ICIP 2018 paper full text and exact title: not opened. The ar5iv copy of arXiv 1912.13452 was read, but whether it is the same paper is not checked. The search snippet claimed 616 image pairs at scales of 2.4k and 5k pixel diagonals. Not verified.
4. ANHIR per-dataset landmark counts and tool: in supplementary material, not read.
5. HyReCo pixel size (µm per pixel): not found. Needed to convert the 0.5 to 1.1 µm precision into pixels for our comparison.
6. HyReCo landmark count discrepancy: abstract says about 3000 landmarks and 81 pairs. Subsets say 690 (subset A) plus 2303 (subset B). Dataset release not checked.
7. Pass-threshold precedent (for example "within X µm" or "below cell diameter"): not found.
8. Learn2Reg TMI journal version: not opened.
9. Two-observer rule in ANHIR and HyReCo: both use at least two annotators. Annotator identities and training: not found.

## Search log

Tool calls used: about 20 of 25 budget.

1. WebSearch: ANHIR Borovec IEEE TMI 2020. Result: DOI and author list from snippets.
2. WebSearch: ACROBAT Weitz MedIA 2024 arXiv. Result: arXiv 2305.18033 and 2211.13621 found.
3. WebSearch: HyReCo Lotz 2021. Result: arXiv 2106.13150 and IEEE DataPort 4508 found.
4. WebSearch: Borovec ICIP 2018 benchmark. Result: dblp page and arXiv 1912.13452 found.
5. WebSearch: Learn2Reg Hering TMI 2022. Result: arXiv 2112.04489 found.
6. WebFetch: PMC7584382 (ANHIR). Full text read. Verified.
7. WebFetch: arxiv.org/abs/2305.18033 (ACROBAT). Abstract only. Verified.
8. WebFetch: arxiv.org/abs/2106.13150 (HyReCo). Abstract read.
9. WebFetch: arxiv.org/abs/1912.13452 (BIRL). Abstract read.
10. WebFetch: arxiv.org/abs/2112.04489 (Learn2Reg). Abstract read.
11. WebFetch: arxiv.org/pdf/2305.18033. Failed (size limit).
12. WebFetch: arxiv.org/pdf/2106.13150. Failed (size limit).
13. WebFetch: arxiv.org/pdf/2112.04489. Raw PDF returned, no text extracted.
14. WebFetch: arxiv.org/pdf/1912.13452. Raw PDF returned, no text extracted.
15. WebFetch: ar5iv 2305.18033. Redirected to abs page.
16. WebFetch: ar5iv 2106.13150. Full text read. Verified.
17. WebFetch: ar5iv 2112.04489. Full text read. Verified.
18. WebFetch: ar5iv 1912.13452. Full text read.
19. WebFetch: acrobat.grand-challenge.org. HTTP 403.
20. WebFetch: utupub.fi journal PDF. HTTP 403.
