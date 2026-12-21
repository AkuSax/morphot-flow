# W1: Xenium to H&E image registration practice

Scope: published practice for registering H&E to Xenium DAPI, and any reported accuracy in µm.
Checked: 2026-12-20. Public web sources only.

Bottom line: No source found reports a residual registration error in µm for Xenium H&E-to-DAPI alignment. Published methods use manual landmarks (BigWarp, Xenium Explorer) or an automatic nucleus-keypoint method (Xenium-Align). Accuracy is reported as qualitative or as keypoint counts, not as distance error.

---

## Source 1. Janesick et al. 2023, Nature Communications

- **Citation:** Janesick A, Shelansky R, Gottscho AD, Wagner F, Williams SR, Rouault M, Beliakoff G, Morrison CA, Oliveira MF, Sicherman JT, Kohlway A, Abousoud J, Yu Drennon T, Mohabbat SH, Taylor SEB. "High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis." Nat Commun. 2023;14:8353.
- **DOI:** 10.1038/s41467-023-43458-x
- **URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC10730913/ (opened via PMC; nature.com URL redirected to a login page)
- **VERIFIED:** Y (PMC page opened; title, authors, year, DOI confirmed)
- **Method claim:** "Post-Xenium H&E and IF images were registered to Xenium data using Fiji BigWarp." Manual vs automatic for the BigWarp landmarks: not stated.
- **Landmark count for H&E step:** not found.
- **Reported error or tolerance (µm or px):** not found.
- **Other registration steps in same paper (context only):**
  - IF to Xenium DAPI: automatic SIFT registration. Quote: "we used a SIFT registration with the cv2 4.5.4 package in python v3.9.7." (IF, not H&E.)
  - Visium H&E to Xenium (serial sections): "a manual-defined keypoint registration between the corresponding H&E images (serial sections)." Quote: "Over 100 landmark features were identified on commonly shared microstructures." No error reported.
- **Relevance:** Closest published Xenium-with-H&E workflow. It reports the tool (BigWarp) but no accuracy number. Supports manual landmark practice.

## Source 2. Vannan A, Lyu R, Williams AL, et al. 2025, Nature Genetics (lung Xenium, PF)

- **Citation:** Vannan A, Lyu R, Williams AL, Negretti NM, Mee ED, Hirsh J, Hirsh S, Hadad N, Nichols DS, Calvi CL, Taylor CJ, Polosukhin VV, Serezani APM, McCall AS, Gokey JJ, Shim H, Ware LB, Bacchetta MJ, Shaver CM, Blackwell TS, Walia R, Sucre JMS, Kropski JA, McCarthy DJ, Banovich NE. "Spatial transcriptomics identifies molecular niche dysregulation associated with distal lung remodeling in pulmonary fibrosis." Nat Genet. 2025;57(3):647-658.
- **DOI:** 10.1038/s41588-025-02080-x
- **URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/ (opened via PMC; nature.com redirected to login)
- **VERIFIED:** Y (PMC page opened; title, authors, journal, year, DOI confirmed)
- **Method claim:** Yes, H&E was registered to Xenium. Tool: BigWarp (Fiji/ImageJ), thin plate spline warp. Partly manual.
  - Quote: "Registration was performed between Xenium DAPI morphology images (that is, nuclei) and H&E-stained images of the same slice."
  - Quote: "Anchors were placed on identifiable landmarks on both images (approximately 200 landmarks per image pair)."
  - Quote: "A thin plate spline warp was then applied to align the corresponding anchor points between the two images."
  - Quote: "Registered images were manually reviewed for potential visual artifacts resulting from the registration process."
  - H&E is the moving image; DAPI is the target. Overlays viewed in Xenium Explorer 3.0.0.
- **Landmark count:** about 200 per image pair (numeric claim, quoted above).
- **Reported error or tolerance (µm or px):** not found. No error value given.
- **GEO GSE250346:** not confirmed in the text I could read. The data availability section was truncated in my fetch. Do not cite the GEO link as verified.
- **Relevance:** Same disease area and platform as our study. Shows a published lung Xenium H&E workflow: BigWarp, about 200 landmarks, visual QC only. No numeric QC. Note: a 45-sample vs 28-sample count difference exists between versions. Not relevant to registration.

## Source 3. Lin Y, Wang Y, Wang J, et al. 2025, Cells (Xenium-Align)

- **Citation:** Lin Y, Wang Y, Wang J, Raina M, Melo Ferreira R, Eadon MT, Liang Y, Xu D. "Defining Keypoints to Align H&E Images and Xenium DAPI-Stained Images Automatically." Cells. 2025;14(13):1000.
- **DOI:** 10.3390/cells14131000
- **URL:** https://www.mdpi.com/2073-4409/14/13/1000 (opened)
- **VERIFIED:** Y (page opened; title, authors, journal, volume, year, DOI confirmed)
- **Method claim:** Automatic keypoint generation by nucleus matching.
  - Nucleus segmentation on H&E: Cellpose, with StarDist fallback when Cellpose segment ratio is below 50 percent. Quote: "In the case of ineffective segmentation results by the Cellpose model, where the segment ratio is lower than 50 percent, the StarDist model is used."
  - Matching: PSNR patch comparison, then Delaunay triangulation graph matching, then nucleus polygon overlap matching.
  - Output: CSV keypoint file for Xenium Explorer (v3.2.0 per paper). Explorer needs at least three keypoints.
- **Landmark / keypoint counts:**
  - Minimum targets: 15 for fresh-frozen kidney, 10 for FFPE. (Stated in paper.)
  - Quote: "two samples (F59 and 40610) that can generate more than 30 keypoints," and seven samples yielded fewer than 20.
  - Quote: "36 generated keypoints are uniformly distributed across the different overall matched regions." (sample F59)
  - Total matched nuclei: not reported.
- **Accuracy:** Reported as proportion of correct keypoints, not distance.
  - Quote: "Xenium-Align can generate all correct keypoints on 14 Xenium samples from two human organs."
  - Quote: "The matching of the placed keypoints between the DAPI-stained image and H&E image in image alignment is 100 percent accurate for these three samples." (FFPE test set)
  - Internal inconsistency: Results report one false pair each for F59 and 3781. Conclusions say "there is only one mistake in the placement of the keypoint file on sample 3781." Treat the accuracy claim with care.
- **Residual error (µm or px):** not found. Pixel values in paper (400 px patch radius, 300 px move) are method parameters, not error.
- **Relevance:** Only source found that does nucleus-level DAPI-to-H&E matching, which is our centroid idea. It gives no distance error, so it does not give us a µm benchmark. Its keypoint count targets (10 to 15 minimum) are a usable reference point.

## Source 4. 10x Genomics, Xenium Explorer tutorial: image alignment (manual landmarks)

- **Citation:** 10x Genomics. "Xenium Explorer: Tutorials, Image Alignment (xe-image-alignment)." Support pages, several locales and versions.
- **DOI:** none (vendor documentation).
- **URL:** https://www.10xgenomics.com/support/software/xenium-explorer/latest/tutorials/image-alignment/xe-image-alignment
- **VERIFIED:** N. Fetch returned HTTP 429 (rate limit) three times. Content below is from search result snippets only, not from an opened page.
- **Method claim (from search snippet):** Manual keypoint alignment in Xenium Explorer v1.2+. Best similarity transform, least-squares, saved as a 3x3 matrix in an _imagealignment.csv file. Image must be pyramidal tiled OME-TIFF. Rotate or flip H&E to match DAPI before placing points.
- **Keypoint count (from snippets, versions differ):**
  - "at least 6-8 keypoints on each image" (one page)
  - "25-30 keypoints may be required for a satisfactory alignment" (another locale page)
- **QC (from snippet):** Zoom in and compare red DAPI nuclei outlines with H&E nuclei. Add keypoints in regions of interest. Click "Back To Keypoints" to adjust.
- **Reported error or tolerance (µm):** not found in snippets.
- **Relevance:** Vendor's own QC is visual. Keypoint counts conflict across versions. Should be checked directly when access returns.

## Source 5. 10x Genomics, Analysis Guide: H&E to Xenium DAPI registration with Fiji

- **Citation:** 10x Genomics. "H&E to Xenium DAPI image registration with Fiji." Analysis Guides.
- **DOI:** none (vendor guide).
- **URL:** https://www.10xgenomics.com/analysis-guides/he-to-xenium-dapi-image-registration-with-fiji
- **VERIFIED:** N. Fetch returned HTTP 429. Snippet only.
- **Method claim (from snippet):** Manual landmarks in Xenium Explorer or feature-based linear registration in Fiji. Guide says the hematoxylin features of the registered H&E "will approximately match the DAPI image features in relative XY space." This is described as approximate, not measured.
- **Caveat (snippet):** Results "may or may not be suitable for more refined analyses," e.g. correlating transcripts to H&E-based cell segmentation.
- **Numeric error / tolerance:** not found.
- **Relevance:** Supports that the vendor does not quantify registration error for this workflow.

## Source 6. Mayr CH, et al. 2024, Science Advances (IPF spatial niches; negative check)

- **Citation:** Mayr CH, Santacruz D, Jarosch S, et al. "Spatial transcriptomic characterization of pathologic niches in IPF." Sci Adv. 2024;10(32):eadl5473.
- **DOI:** 10.1126/sciadv.adl5473
- **URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC11313858/ (opened)
- **VERIFIED:** Y (title, authors, journal, year, DOI confirmed)
- **Method claim:** H&E not registered to Xenium. H&E used for pathologist annotation in HALO Link. Xenium run on adjacent sections.
  - Quote: "we applied Xenium multiplexed in situ hybridization to adjacent sections of two IPF and two control patient tissue blocks"
- **Error values:** none.
- **Relevance:** Negative. Adjacent-section design. Not a registration reference.

## Source 7. Franzen L, et al. 2024, Nature Genetics (Visium, human and mouse PF; negative check)

- **Citation:** Franzen L, Olsson Lindvall M, Huhn M, et al. "Mapping spatially resolved transcriptomes in human and mouse pulmonary fibrosis." Nat Genet. 2024;56(8):1725-1736.
- **DOI:** 10.1038/s41588-024-01819-2
- **URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC11319205 (opened). nature.com URL not opened.
- **VERIFIED:** Y (title, authors, journal, year, DOI confirmed)
- **Method claim:** Visium only, no Xenium in the visible text. H&E used for histopathology. Only alignment is Visium fiducial, manual in Loupe Browser: "Manual alignment to the fiducial frame."
- **Error values:** none.
- **Relevance:** Negative. Not a Xenium-H&E reference.

---

## Sources not reached

- Xenium-to-H&E benchmark papers comparing Xenium with CosMx or MERSCOPE, with H&E QC: not searched (search budget used).

---

## Gaps

Searched for, not found:
1. Any published residual registration error in µm for Xenium H&E-to-DAPI alignment. Not found in sources 1-3, 6, 7. Sources 4 and 5 are vendor pages, not opened.
2. A 10x numeric tolerance for Xenium Explorer alignment. Only keypoint counts (snippets) found. Page fetch was rate-limited.
3. Centroid-matching validation with distance error in µm. Xenium-Align reports keypoint accuracy as a proportion only.
4. Vannan et al. GEO GSE250346 accession in the text read. Data availability section truncated.
5. Vannan et al. remaining text (about 65 000 chars) not read. Supplementary QC may exist there.
6. Janesick et al. Nature site and remaining Methods text (after 100 000 chars) not read. The H&E step is one paragraph; a QC line may be in the truncated part.
7. Benchmark papers comparing Xenium with CosMx/MERSCOPE and H&E QC: not searched.

Blocked: 10x support pages returned HTTP 429 on all fetch attempts (4 tries). Nature.com returned a login redirect (2 papers). PMC copies were used instead.

## Search log

1. Janesick 2023 Nature Communications Xenium breast cancer H&E alignment DAPI (WebSearch)
2. Vannan Xenium pulmonary fibrosis niches Nature Genetics 2025 GSE250346 (WebSearch)
3. 10x Genomics Xenium Explorer image alignment H&E keypoints manual alignment (WebSearch)
4. Xenium H&E registration nucleus centroid DAPI residual error micrometers benchmark (WebSearch)
5. Vannan Lyu 2025 Nature Genetics "image-based spatial transcriptomics" molecular niche pulmonary fibrosis (WebSearch)
6. Xenium H&E alignment Xenium Explorer keypoints tolerance micrometers post-Xenium H&E registration accuracy (WebSearch)
7. Fetch: nature.com s41467-023-43458-x (redirect to login)
8. Fetch: 10x xe-image-alignment (HTTP 429)
9. Fetch: mdpi.com Cells 14(13) 1000 (opened)
10. Fetch: nature.com s41588-025-02080-x (redirect to login)
11. Fetch: PMC10730913 Janesick (opened)
12. Fetch: 10x Fiji H&E-to-DAPI guide (HTTP 429)
13. Fetch: PMC11313858 Mayr (opened)
14. Fetch: PMC11319205 Franzen (opened)
15. Fetch: 10x xe-image-alignment, alt URL (HTTP 429)
16. Fetch: ncbi PMC11906353 (301 redirect)
17. Fetch: 10x xe-image-alignment, cn locale (HTTP 429)
18. Fetch: PMC11906353 Vannan (opened)
19. Fetch: 10x xe-image-alignment, analysis path (HTTP 429)
