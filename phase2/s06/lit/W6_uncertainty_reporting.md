# W6: Registration uncertainty, local deformation, thresholds, and reporting

Date of search: 2026-12-20. Public web sources only.
Scope: MICCAI 2027 H&E to spatial transcriptomics benchmark. Global rigid alignment within 4 um per axis. Concern: local deformation and small landmark counts.

Key for status:
- VERIFIED Y = I opened the page or abstract and confirmed title, authors, and year.
- VERIFIED N = I did not open the page. Facts come from search snippets or aggregators only.

---

## S1. Luo et al., registration uncertainty vs. error (MICCAI 2020)

- Citation: Jie Luo, Sarah Frisken, Duo Wang, Alexandra Golby, Masashi Sugiyama, William M. Wells III. "Are Registration Uncertainty and Error Monotonically Associated?" MICCAI 2020, LNCS vol. 12263, pp. 264-274, Springer. DOI 10.1007/978-3-030-59716-0_26 (DOI from Crossref search result). arXiv:1908.07709 (Aug 2019, rev. Mar 2020).
- URL: https://arxiv.org/abs/1908.07709
- VERIFIED: Y (arXiv abstract opened: title, authors, arXiv date). MICCAI venue and DOI are from search snippets (N).
- Claim: For Gaussian process (GP) registration, point-wise uncertainty and non-rigid registration error show only a weak-to-moderate positive monotonic correlation. Uncertainty is not a reliable stand-in for error.
- Quote (arXiv abstract, verified): "a weak-to-moderate positive monotonic correlation" between point-wise GP uncertainty and non-rigid registration error.
- Numbers: not found (no correlation coefficient in the fetched text).
- Relevance: Warns against using model uncertainty as an error surrogate. Supports reporting measured error (TRE) with uncertainty, not uncertainty alone. Applies to GP/Bayesian methods. Our rigid method has no native uncertainty output, so this limits its use.

## S2. Risholm et al., Bayesian registration uncertainty

- Status: not searched in this run. Not found in this session.

## S3. Learn2Reg (Hering et al., IEEE TMI 2022/2023)

- Citation: Alessa Hering et al. "Learn2Reg: comprehensive multi-task medical image registration challenge, dataset and evaluation in the era of deep learning." Published as Lessmann N, van Ginneken B, Dalca AV, Heinrich MP, IEEE Trans. Med. Imaging 2023 (author list differs by version). DOI 10.1109/TMI.2022.3213983 (from Crossref search result). arXiv:2112.04489 (Dec 2021, v3 Oct 2022).
- URL: https://arxiv.org/abs/2112.04489
- VERIFIED: Y for arXiv title and authors (abstract opened). TMI venue and DOI: N (search snippets only).
- Claim (folding/plausibility): The challenge reports a set of metrics that includes "robustness, accuracy, plausibility, and runtime" (arXiv abstract, verified). The main folding measure is SDlogJ (SD of log Jacobian determinant), per search snippet (N, not opened in full text).
- Numbers: not found in the abstract. The search did not confirm any specific negative-Jacobian percentage threshold.
- Relevance: Basis for a standard plausibility check on our deformation fields (SDlogJ, % negative Jacobian). Must be checked in the full text before we cite a definition.

## S4. Local deformation diagnostics (Jacobian, % folding)

- Status: No primary source verified for this run. The term "percentage of voxels with negative Jacobian determinant" comes from a search snippet of UniReg (arXiv:2503.12868). Not opened. VERIFIED N.
- Finding: not found (primary definition in Learn2Reg full text not read).

## S5. Rohlfing (IEEE TMI 2012) on surrogates for registration accuracy

- Citation: Torsten Rohlfing. "Image Similarity and Tissue Overlaps as Surrogates for Image Registration Accuracy: Widely Used but Unreliable." IEEE Trans. Med. Imaging 31(2):153-163, 2012 (online Aug 2011). DOI 10.1109/TMI.2011.2163944 (search snippet, N). PMC3274625.
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC3274625
- VERIFIED: Y (PMC page opened: title, author, journal, volume, pages, year).
- Claim: Image similarity and tissue overlap do not give valid evidence of accurate registration. Overlap of localized anatomical regions is the exception and performed better.
- Quote (verified): "We conclude that tissue overlap and image similarity, whether used alone or together, do not provide valid evidence" for accurate registrations.
- Numbers: not found in the fetched abstract.
- Relevance: Strong reason to not use global image similarity (cross-correlation) as the accuracy claim. Report landmark or region-based TRE instead. Localized region overlap is acceptable as a secondary check.

## S6. Fitzpatrick, West, Maurer (IEEE TMI 1998) on FRE vs. TRE

- Citation: J. Michael Fitzpatrick, Jay B. West, Calvin R. Maurer Jr. "Predicting error in rigid-body, point-based registration." IEEE Trans. Med. Imaging 17(5):694-702, 1998. DOI 10.1109/42.736021 (aggregator, N).
- URL: https://dblp.org/rec/journals/tmi/FitzpatrickWM98.html (bibliographic record; not the publisher page).
- VERIFIED: N (dblp and aggregator search results only; paper not opened).
- Claim (from search snippet, N): FRE is an unreliable indicator of TRE. Expected TRE is worst near the fiducials that are most closely aligned.
- Quote (snippet, unverified): "FRE ... is in fact an unreliable indicator of registration-accuracy."
- Numbers: not found.
- Relevance: Key point for us. Our fiducial or cross-correlation fit values must not be used as accuracy evidence. Use independent check points.
- Note on the "uncorrelated" claim: Fitzpatrick, Proc. SPIE 7261 (2009), "Fiducial registration error and target registration error are uncorrelated." Search snippet only (N). Do not cite the TMI 1998 paper for the word "uncorrelated" without checking. The snippet says the 2009 SPIE paper proves FRE and TRE are statistically independent to first order.

## S7. Pluim et al., "The truth is hard to make" (ICPR 2016)

- Citation: Josien P. W. Pluim, Sascha E. A. Muenzing, Koen A. J. Eppenhof, Keelin Murphy. "The truth is hard to make: Validation of medical image registration." ICPR 2016, Cancun, pp. 2294-2300. Published in IEEE proceedings 2017. IEEE Xplore: https://ieeexplore.ieee.org/abstract/document/7899978
- URL: https://ieeexplore.ieee.org/abstract/document/7899978
- VERIFIED: N (search result only; page not opened).
- Claim (from search snippet, N): Few methods give a true ground truth for registration. Most rely on a gold standard. Overlap is reliable only for small, local structures.
- Quote (snippet, unverified): "Overlap is a common gold-standard measure, but only with relatively small, local structures, can overlap be considered a reliable measure of registration quality."
- Numbers: not found.
- Relevance: Supports using landmark-based TRE on small local structures, and explicitly stating the reference standard limits.

## S8. Wilson interval and small n (Brown, Cai, DasGupta 2001)

- Citation: Lawrence D. Brown, T. Tony Cai, Anirban DasGupta. "Interval Estimation for a Binomial Proportion." Statistical Science 16(2):101-133, 2001. DOI 10.1214/ss/1009213286 (from doi.org link in search result).
- URL: https://www.doi.org/10.1214/SS/1009213286
- VERIFIED: N (search result only; the Project Euclid page I tried returned empty content).
- Claim (snippet, unverified): Wald interval coverage is erratic. Recommends Wilson or equal-tailed Jeffreys for small n. Agresti-Coull for larger n.
- Numbers: not found in fetched text.
- Relevance: For a pass rate such as 14/15 or 9/10 landmarks, the Wald interval is unsafe. Use Wilson or Clopper-Pearson, and state the method in the paper. Still needs one primary read before citation.

## S9. Metrics Reloaded (Maier-Hein et al., Nature Methods 2024)

- Citation: Lena Maier-Hein, Annika Reinke, et al. "Metrics reloaded: recommendations for image analysis validation." Nature Methods 21(2):195-212, 2024. DOI 10.1038/s41592-023-02151-z (search snippet).
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC11182665 (content fetched; PMC title line not shown in fetch output). Publisher page redirected to login (not read).
- VERIFIED: Partial. Page content opened. Title, authors, and year taken from search snippet (N).
- Claim: Framework (problem fingerprint) guides metric choice. Scope listed as image-level classification, object detection, semantic segmentation, instance segmentation. Recommends Normalized Surface Distance for boundary-based segmentation.
- Quote (verified in fetched page): "An essential part of the validation is to decide whether a prediction matches a reference object." (Object detection section.) Also: "the reference may be noisy."
- Numbers: not found.
- Reporting of uncertainty or CIs: not found in the first 100,000 characters read. TRE and Hausdorff distance: not found.
- Relevance: Registration or landmark localization is not a listed problem category. We must justify our metric choice (TRE) from the framework and state it as an extension. Reviewers may ask about this.

## S10. Reinke et al., "Understanding metric-related pitfalls" (Nature Methods 2024)

- Citation: Annika Reinke et al. "Understanding metric-related pitfalls in image analysis validation." Nature Methods 21(2):182-194, 2024. DOI 10.1038/s41592-023-02150-0 (search snippet).
- URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC11181963
- VERIFIED: N (search snippet only; page not opened).
- Claim (snippet, unverified): Pitfalls are grouped into [P1] problem category choice, [P2] metric selection, [P3] metric application. Domain-agnostic taxonomy.
- Numbers: not found.
- Relevance: Use as a checklist for how we pick and apply TRE and pass thresholds. Confidence intervals and inter-rater variability: not found in the snippet.

## S11. Datasheets for Datasets (Gebru et al., CACM 2021)

- Citation: Timnit Gebru, Jamie Morgenstern, Briana Vecchione, Jennifer Wortman Vaughan, Hanna Wallach, Hal Daume III, Kate Crawford. "Datasheets for Datasets." Communications of the ACM, Dec 2021. arXiv:1803.09010 (Mar 2018).
- URL: https://arxiv.org/abs/1803.09010
- VERIFIED: Y (arXiv listing opened: title, authors, CACM note, year).
- Claim: Each dataset should have a datasheet documenting motivation, composition, and collection process.
- Quote (verified): "every dataset be accompanied with a datasheet that documents its motivation, composition, collection process".
- Annotation QC or inter-rater agreement: not found in the fetched text.
- Relevance: Basis for a datasheet section covering H&E and ST sources, registration method, and landmark annotation.

## S12. NeurIPS Datasets and Benchmarks track (checklist and licence)

- Citation: NeurIPS Datasets and Benchmarks track guidelines and FAQ (2025). Also a 2024 track paper "A Systematic Review of NeurIPS Dataset Management Practices." Search results only.
- URL: https://neurips.cc/Conferences/2025/DatasetsBenchmarks-FAQ
- VERIFIED: N (search snippets only; FAQ not opened).
- Claim (snippet, unverified): The 2025 track requires a formal checklist and structured metadata (Croissant). A valid data licence must be stated (since 2022). Datasets are not supplementary material.
- Numbers (snippet): 11.9 percent of 2025 submissions lacked licence info. 4.9 percent lacked dataset descriptions.
- Relevance: Sets expectations if we submit to a D&B-style venue. MICCAI is not this track.

## S13. MICCAI reproducibility checklist

- Status: not searched in this run. Not found.

---

## Gaps

1. No primary source opened for Fitzpatrick 1998, Pluim 2016, Brown 2001, Reinke 2024, or the NeurIPS FAQ. Their claims are from search snippets.
2. Learn2Reg SDlogJ and % negative Jacobian definitions were not read in the full text. Specific threshold values are not found.
3. Risholm et al. (Bayesian registration uncertainty) not searched.
4. Local TRE maps and tile-wise cross-correlation checks: no primary source searched.
5. MICCAI reproducibility checklist: not searched.
6. No source found for a specific CI or sample-size rule for landmark pass rates in registration papers. Only the general binomial interval reference (S8) was found, and it was not opened.
7. Metrics Reloaded: no reporting or CI guidance found in the first 100,000 characters.
8. Fitzpatrick 2009 SPIE "uncorrelated" claim: not opened.

## Search log

Tool calls used: about 21 of 25.
- WebSearch: Luo MICCAI 2020 (ok, DOI found).
- WebSearch: Learn2Reg Jacobian (ok, citation found; no Jacobian numbers).
- WebSearch: Rohlfing 2012 (ok).
- WebSearch: Fitzpatrick "uncorrelated" (returned SPIE 2009 paper, not TMI 1998; flagged).
- WebSearch: Metrics Reloaded (ok, DOI found).
- WebFetch: arXiv 1908.07709 (ok, verified).
- WebFetch: arXiv 2112.04489 (ok, verified title/authors; no metric detail).
- WebFetch: PMC3274625 Rohlfing (ok, verified).
- WebFetch: PubMed 9845304 Fitzpatrick 1998 (failed: cookie wall, no content).
- WebFetch: Nature s41592-023-02151-z Metrics Reloaded (redirected to login, failed).
- WebSearch: Pluim ICPR 2016 (ok, snippet only).
- WebSearch: Brown/Cai/DasGupta (ok, metadata only).
- WebFetch: arXiv 1803.09010 Datasheets (ok, verified).
- WebSearch: Fitzpatrick 1998 DOI (ok, aggregator metadata).
- WebFetch: Nature s41592-023-02150-0 Reinke (redirected to login, failed).
- WebFetch: PMC11182665 Metrics Reloaded content (ok, partial).
- WebSearch: Reinke PMC (ok, snippet only).
- WebSearch: NeurIPS D&B checklist (ok, snippet only).
- WebFetch: Project Euclid Brown 2001 (empty content, failed).
- Not run: MICCAI checklist, Risholm, Learn2Reg full text, tile-wise QC sources, Wilson primary read.
