# s06 literature review: H&E to spatial transcriptomics registration QC

Date: 2026-12-20. Coordinator A (scientific). Public sources only. No uploads, costs, training or Git changes.
Worker notes are in [lit/](lit/). This file is the checked synthesis. When a worker note and this file disagree, this file is correct (see "Corrections").

Labels: **Verified** = the coordinator read the claim in the primary full text or abstract. **Metadata** = the DOI or arXiv ID resolves, and the title, first author and year match, but the claim itself was not read. **Snippet** = search snippet only. Do not cite snippet claims.

## 1. Bottom line

1. We found no published source that reports a numeric residual error (µm) for H&E-to-Xenium registration. Our GSE250346 source paper does not report one either. Field practice is manual landmarks with visual review.
2. Vannan et al. 2025, the GSE250346 paper, registered H&E to Xenium DAPI with BigWarp. They used about 200 manual landmarks per pair and a thin-plate-spline warp. They report only visual review. (Verified)
3. Automated nucleus correspondence has precedent, but we found no source that validates it as a registration error metric.
   - Xenium-Align (Cells 2025) matches H&E nuclei to DAPI nuclei automatically. It reports only that the keypoints are correct, and gives no distance error. (Verified)
   - Tsang et al. 2026 (arXiv 2611.13649) matched CellViT++ H&E nuclei to Xenium cell centroids with Hungarian matching in 2, 3 and 5 µm tiers. Median F1 was 0.748, 0.841 and 0.887. (Verified) This is the closest dense precedent. It measures cell correspondence, not registration error.
4. Manual landmark precision is far below 5 µm. HyReCo reports an inter-observer error of 0.57 ± 0.36 µm on the same section and 1.1 ± 0.6 µm across consecutive sections. (Verified)
5. Same-section (re-stained) registration reaches a median TRE of 0.9–2.3 µm in HyReCo. Our post-Xenium H&E is on the same section, so this is the closest accuracy reference. A 5 µm landmark gate is lenient against it. (Verified; the comparison is inferred)
6. We found no source that gives a rule for a pass threshold such as "within X µm per landmark". Our 5 µm and ≥10/12 criteria are design choices. We must justify them from precision data and nucleus size.
7. The fit quality of a registration is not evidence of its accuracy.
   - Fitzpatrick 1998 warns against using FRE as an accuracy measure. (Verified, abstract)
   - Rohlfing 2012 shows that image similarity and overlap are not valid evidence of accuracy. (Verified, abstract)
   - So our cross-correlation peak is not an accuracy claim. Accuracy needs independent points.

## 2. Evidence by question

### Q1. Xenium–H&E registration practice

| Source | Method | Landmarks | Reported error | Status |
|---|---|---|---|---|
| Vannan 2025 Nat Genet 57:647 | BigWarp TPS, H&E moving, DAPI fixed | ~200 per pair, manual | None; "manually reviewed for potential visual artifacts" | Verified |
| Janesick 2023 Nat Commun 14:8353 | "Post-Xenium H&E and IF images were registered to Xenium data using Fiji BigWarp" | Not stated | None | Verified |
| Lin 2025 Cells 14:1000 (Xenium-Align) | Automated nucleus keypoints for Xenium Explorer | Min. 10 (FFPE) to 15 (FF); manual baseline 112–234 per sample | Correct-keypoint counts only; "only minor differences" vs manual | Verified |
| 10x Xenium Explorer and Fiji guides | Manual keypoints, similarity transform | 6–8 or 25–30 (pages differ) | None | Snippet (HTTP 429) |

- Vannan also confirms GEO GSE250346 in the data availability statement. (Verified)
- Xenium-Align reports that manual placement took "several hours of labor" per sample. (Verified)
- Xenium-Align has an internal inconsistency. The text says all keypoints are correct, but its Table 2 lists errors. Cite it with care.
- Open check for the team (inferred): Vannan used a non-rigid TPS warp. Our B1 uses a rigid grid cross-correlation. Confirm which H&E image GSE250346 provides: raw, or already warped by BigWarp. This changes what our residuals mean.

### Q2. Visium and HEST

- HEST-1k (Jaume 2024, arXiv 2406.16192, NeurIPS D&B) aligns Visium with automatic fiducial detection (YOLOv8). It aligns Xenium with VALIS or with the alignment file that comes with the assay. It reports no alignment error in µm or px. It states that public alignment "can be low" quality and is not standardized. (Metadata, plus a worker read of the HTML; the quotes come from a summary tool, so re-read them before citing.)
- STalign (Clifton 2023 Nat Commun 14:8123) used 12–13 manual landmarks. RMSE was 113–175 µm after STalign and 170–266 µm after affine alignment. This was MERFISH across animals, so it does not compare to same-section accuracy. (Verified)
- Space Ranger asks for manual Loupe alignment only when automatic fiducial detection fails or is unsatisfactory. It says 5–8 landmarks are usually enough for auto-refinement. (Snippet)
- Benchmark papers on histology-to-expression prediction report no alignment error. Examples are Wang 2025 Nat Commun 16:1544 and HESCAPE (arXiv 2508.01490). (Wang: Verified negative. HESCAPE: Metadata.)
- Implication (inferred): a measured registration error would be new for an H&E–ST benchmark. Reviewers who know HEST may still ask for it.

### Q3. Multiplex microscopy

- VALIS (Gatenbee 2023 Nat Commun 14:4502), all verified:
  - ACROBAT primary metric: "90th percentile of physical distances between registered moving and fixed landmarks, in μm". VALIS scored 131.96 µm (validation set) and 123.3 µm (test set). These are different sections, H&E to IHC.
  - ANHIR prostate: 11.41 µm mean TRE. The liver value of 52.98 has no unit in the text.
  - The 4099-pair cohort error is "the median distance (μm) between the features … and the corresponding matched features". This is an automated, feature-based estimate.
  - CyCIF: "the maximum being estimated at 6μm". This is also feature-based.
- ASHLAR (Muhlich 2022 Bioinformatics 38:4613), verified:
  - Local error is the optical-flow magnitude on the Hoechst channel. The median was 0.119 µm for ASHLAR and 1.94 µm for MIST.
  - The authors state: "there is no separate ground truth data in this method—it only measures the consistency". This is the precedent for a dense automated local error map, and also for its limit.
- Orion (Lin 2023 Nat Cancer 4:1036) registered same-section H&E to IF "using ASHLAR and PALOM". It reports no accuracy number. (Verified)
- MCMICRO (Schapiro 2022 Nat Methods 19:311) validates by visual inspection only. (Worker-verified)
- Implication (inferred): the multiplex field accepts automated, feature-based dense error estimates. It labels them as consistency measures, not ground truth.

### Q4. TRE conventions

- ANHIR (Borovec 2020 IEEE TMI 39:3042), verified:
  - rTRE is the distance normalized by the image diagonal.
  - Robustness is the fraction of landmarks that improve on their initial error.
  - About 86 landmarks per image, 9 annotators, and at least 2 annotators per image.
  - Inter-annotator distance is 0.05% of the diagonal.
  - The best methods have a mean TRE of 0.44% of the diagonal, with robustness above 98%.
- ACROBAT (Weitz 2024 MedIA 97:103257; arXiv 2305.18033): the metric is the 90th-percentile TRE in µm. This is verified only through the VALIS description; the primary full text was not readable. Landmark count and annotator variability: not found.
- HyReCo (Lotz, arXiv 2106.13150), verified:
  - Two observers placed about 20 landmarks each.
  - Inter-observer error was 0.57 ± 0.36 µm (2.3 ± 1.5 px, so about 0.25 µm/px) and intra-observer error was 0.53 ± 0.32 µm.
  - Across consecutive sections the error was 1.1 ± 0.6 µm.
  - Median TRE after registration: re-stained sections 2.3 and 0.9 µm, consecutive sections 7.1 µm.
- Learn2Reg (Hering 2023 IEEE TMI 42:697): TRE30 is the 30th percentile of the largest landmark distances. SDlogJ is the standard deviation of the log Jacobian determinant, used as the smoothness measure. (Worker read the ar5iv full text. Metadata verified by coordinator.)

### Q5. Automated nucleus correspondence vs manual review

- Direct precedent for nucleus matching between H&E and Xenium:
  - Xenium-Align: keypoints only.
  - Tsang 2026: about 2.37 M CellViT++ nuclei against about 2.45 M Xenium cells, 91 samples, 0.2125 µm/px. Median precision/recall at ≤5 µm was 0.901/0.876. (Verified)
  - Caution: Tsang matches H&E nucleus centroids to Xenium *cell* centroids. The offset therefore mixes registration error, the nucleus-to-cell centroid difference and segmentation error. Its tiers (2, 3, 5 µm) are a usable gate precedent.
- No source compares automated nucleus-based TRE with manual landmark TRE on the same images. This is the main gap. A MICCAI reviewer will likely ask for this calibration. (Inferred)
- Circularity risk (inferred from Fitzpatrick and Rohlfing): if the same nuclei drive the transform fit and the QC, the QC reports FRE, not TRE. Our B1 transform comes from a grid cross-correlation, not from nucleus matches. Nucleus matching is therefore partly independent. It still uses the same images, so a manual subset stays necessary.
- Segmentation tools: StarDist (MICCAI 2018), HoVer-Net (MedIA 58:101563), Cellpose (Nat Methods 18:100) and CellViT++. None of the pages read reports a centroid localization error. (Metadata)
- Cell-detection gates: 6 px (arXiv 2310.14154) and 12 px (PanNuke, arXiv 2003.10778). (Metadata for the papers; the gate values are Snippet.) Foucart 2023 (Sci Rep 13:8614) argues against IoU-based panoptic quality for small nuclei. (Metadata)

### Q6. Uncertainty, thresholds and local deformation

- Luo 2020 (MICCAI, LNCS 12263:264) found only "a weak-to-moderate positive monotonic correlation" between registration uncertainty and error. Model uncertainty is not a substitute for measured error. (Verified, abstract)
- Small-n pass rates (coordinator calculation, 95% two-sided):
  - 10/12: Wilson 0.55–0.95, Clopper–Pearson lower bound 0.52.
  - 12/12: Wilson lower bound 0.76, Clopper–Pearson lower bound 0.74.
  - A per-sample ≥10/12 rule therefore cannot show a high true pass rate for one sample. Pool across samples, or report the interval.
  - Brown, Cai and DasGupta 2001 (Stat Sci 16:101) recommend Wilson or Jeffreys over Wald. (Metadata; the content is a well-known result.)
- Local deformation controls with precedent:
  - Dense local error maps: the ASHLAR flow-magnitude field, and VALIS per-pair median feature distance.
  - Percentile statistics: the 90th percentile (ACROBAT) and TRE30 (Learn2Reg). They expose local failures that a median hides.
  - Jacobian folding and SDlogJ (Learn2Reg). These apply only if we adopt a non-rigid warp.
- Pluim 2016 (ICPR, DOI 10.1109/ICPR.2016.7899978) says ground truth for registration is hard to build. It says overlap is reliable only for small local structures. (Metadata; the quote is Snippet.)
- Fitzpatrick 2009 (SPIE, DOI 10.1117/12.813601): "Fiducial registration error and target registration error are uncorrelated". (Metadata; the title matches.)

### Q7. Reviewer expectations (inferred from the precedents above)

- Report TRE in µm, together with the statistic used (median and 90th percentile), the landmark count, the annotator count and the inter-annotator error. ANHIR, HyReCo and ACROBAT all do this.
- Use points that the registration did not fit (Fitzpatrick, Rohlfing).
- Report a robustness fraction, and give intervals for small n.
- Document annotation in a datasheet (Gebru 2021 CACM 64:86). (Worker-verified, arXiv)
- Metrics Reloaded (Nat Methods 21:195) does not list registration as a problem category. If we use it, we must state TRE as an extension. (Partial)
- MICCAI reproducibility checklist: not checked.

## 3. Design implications for s06 (inferred; for coordinator decision)

1. Run automated nucleus correspondence QC on all samples, as a dense TRE proxy.
   - Report the median, the 90th percentile and per-core maps of the matched-nucleus displacement.
   - Use 2, 3 and 5 µm gates, following Tsang 2026.
   - Label it a consistency measure, as ASHLAR does.
2. Keep a manual landmark subset to calibrate the automated metric. Use at least 2 annotators. Report the inter-annotator error and compare it with HyReCo (0.57 µm). Report the agreement between automated and manual error. This closes the main gap that reviewers will see.
3. Keep 5 µm as a coarse gate. Report continuous TRE as well. Justify 5 µm against nucleus size and the 2.3 µm same-section median in HyReCo. Do not present the cross-correlation peak as accuracy.
4. Pool the pass-rate statistics, and report Wilson intervals.

## 4. Citation verification (coordinator)

All 32 DOIs resolve on Crossref, and the title, first author, year, venue and volume/pages match: Janesick, Vannan, Lin (Cells), Mayr, Franzén, Clifton, Jones, Wang, Gatenbee, Muhlich, Schapiro, Lin (Nat Cancer), Lin (eLife), Borovec, Weitz, Hering, Burlingame, Wodzinski, Schmidt, Graham, Stringer, Luo, Rohlfing, Fitzpatrick 1998, Fitzpatrick 2009, Pluim, Brown, Maier-Hein, Reinke, Gebru, Foucart and Patterson.

All 13 arXiv IDs resolve on the arXiv API, and the title and first author match: 2406.16192, 2305.18033, 2106.13150, 1912.13452, 2112.04489, 1908.07709, 1803.09010, 1806.03535, 1812.06499, 2310.14154, 2003.10778, 2611.13649 and 2508.01490.

The coordinator read these numeric claims in the primary full text: Vannan, Janesick, Xenium-Align, STalign, VALIS, ASHLAR, ANHIR, Orion, HyReCo and Tsang. The Fitzpatrick 1998 claim was read in the PubMed abstract (PMID 9874293).

## 5. Corrections to worker notes

- W6: PubMed 9845304 is not Fitzpatrick; it is an unrelated paper. The correct PMID is 9874293.
- W5 marked VALIS (S4) and ANHIR (S7) as N. Both are now verified in full text.
- W5 cited Wodzinski as 2021 66(2):025006. Crossref gives 2020 as the online year and no volume or page. Confirm before citing.
- W3 VALIS: the 131.96 µm and 6 µm values are confirmed. Both come from VALIS's own feature-based or 90th-percentile metrics, not from µm TRE on our kind of data.
- W4 gap "HyReCo pixel size": about 0.25 µm/px, derived from 0.57 µm = 2.3 px.
- W4 gap "ACROBAT metric": the 90th-percentile µm metric is confirmed through VALIS (a secondary source).
- W1 gap "GSE250346 not confirmed": now confirmed in the Vannan data availability statement.
- W5 S9 Tsang 2026: upgraded from Snippet to Verified. It is now a key source.
- W2 S1 HEST quotes: the worker's quotes came from a summary tool and were not re-read by the coordinator.

## 6. Gaps

1. No study compares automated nucleus-based TRE with manual landmarks on the same images.
2. No published µm error exists for H&E-to-Xenium registration, including in GSE250346.
3. ACROBAT primary full text was not read: landmark count and annotator variability are unknown.
4. The 10x Xenium Explorer and Space Ranger pages returned HTTP 429. The keypoint guidance (6–8 vs 25–30) is unverified.
5. The HEST-1k alignment QC was read only in part, through a summary tool.
6. Not checked: MICCAI reproducibility checklist, Risholm Bayesian uncertainty, the CosMx/MERSCOPE comparison papers, Rivenson virtual staining and wsireg TRE.
7. No source reports the centroid localization error of StarDist, Cellpose or HoVer-Net.
8. It is not known whether the GSE250346 H&E images were already warped by Vannan's BigWarp TPS.

## 7. Worker status

Six Claude Haiku 5.5 workers ran at medium effort, each with its own file. All six completed, and none hit a quota block. GPT 6 Luna was not used.

| Worker | File | Sources | Worker-verified | Blocks |
|---|---|---|---|---|
| W1 Xenium–H&E | [lit/W1_xenium_he.md](lit/W1_xenium_he.md) | 7 | 5 | 10x HTTP 429; nature.com login |
| W2 Visium/HEST | [lit/W2_visium_hest.md](lit/W2_visium_hest.md) | 10 | 6 | 10x HTTP 429; HEST read in part |
| W3 Multiplex | [lit/W3_multiplex.md](lit/W3_multiplex.md) | 6 | 4 | eLife and TU Delft blocked |
| W4 TRE challenges | [lit/W4_tre_challenges.md](lit/W4_tre_challenges.md) | 6 | 4 | ACROBAT PDF and site blocked |
| W5 Nuclear automation | [lit/W5_nuclear_automation.md](lit/W5_nuclear_automation.md) | 10 | 5 | Nature and Springer login |
| W6 Uncertainty/reporting | [lit/W6_uncertainty_reporting.md](lit/W6_uncertainty_reporting.md) | 13 | 4 | Nature, PubMed and Project Euclid blocked |

Coordinator verification used the Crossref API, the arXiv API, NCBI efetch and the arXiv HTML pages. These are public metadata and full-text endpoints, with no account and no cost.


## Independent source check

The executive coordinator accessed the [10x Xenium Explorer alignment guide](https://www.10xgenomics.com/support/software/xenium-explorer/latest/analysis/image-alignment/xe-image-alignment). The guide asks users to compare DAPI nuclear outlines with stained nuclei across the field. Our transcript dots do not provide those outlines. The [ANHIR benchmark](https://anhir.grand-challenge.org/Data/) uses independent manual correspondences and withholds test landmarks. Neither source establishes a 10-of-12 rule for this dataset. These sources support separate checks of image content and landmark accuracy. We do not use counts from search snippets.
