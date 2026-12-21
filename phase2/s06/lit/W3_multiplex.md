# W3: Registration in multiplex / cyclic microscopy and H&E-to-IF co-registration

Date of check: 2026-12-20. Public web sources only.

Note on quotes: the quotes below are the text returned by the WebFetch summary tool. They were not checked character by character against the page. Re-check each quote before citing it in a paper.

---

## Source 1. VALIS

**Citation:** Gatenbee CD, Baker A-M, Prabhakaran S, Swinyard O, Slebos RJC, Mandal G, Mulholland E, Andor N, Marusyk A, Leedham S, Conejo-Garcia JR, Chung CH, Robertson-Tessi M, Graham TA, Anderson ARA. "Virtual alignment of pathology image series for multi-gigapixel whole slide images." *Nature Communications* 14, 2023 (article 4502 per search snippet).
**DOI:** 10.1038/s41467-023-40218-9
**URL:** https://doi.org/10.1038/s41467-023-40218-9 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC10372014
**VERIFIED:** Y (PMC page opened; title, authors, journal, year, DOI confirmed)

**Method claim:** Automated feature-based registration of WSI series (brightfield and IF). Accuracy was reported on several datasets. Validation used both manual landmarks and automated feature matches.

**Reported errors and validation:**

| Dataset / check | Reported value | Units | Statistic | Validation type | Quote |
|---|---|---|---|---|---|
| ANHIR liver | mean TRE 52.98 (VALIS) vs 27.3 (baseline LS 1) | unit not stated in extract | mean TRE | Hand-selected fiducial landmarks | "VALIS produces a mean TRE of 52.98, compared to the baseline reference value of 27.3 (LS 1)" |
| ANHIR prostate | 11.41 (VALIS) vs 15.6 (baseline LS 1) | µm | mean TRE | Hand-selected fiducial landmarks | "In the case of prostate, VALIS scored 11.41 μm, compared to the baseline reference value of 15.6 (LS 1)" |
| ACROBAT validation set | 131.96 | µm | 90th percentile landmark distance | Hand-matched landmarks, 13,130 pairs total | "VALIS had a high accuracy score of 131.96 μm in the validation dataset, and 123.3 μm in the test dataset" |
| ACROBAT test set | 123.3 | µm | 90th percentile landmark distance | Hand-matched landmarks | (same quote as above) |
| CyCIF check (3D / multi-round) | max estimated error 6 | µm | maximum (not median, mean or percentile) | Not stated in extract | "the maximum being estimated at 6μm" |
| Validation cohort, 4099 image pairs | median error value not extracted | µm | median distance between features and matched counterpart | Automated feature matches | "registration error was calculated as the median distance (μm) between the features in the image" |

**Validation method summary:**
- ANHIR and ACROBAT: manual landmarks (ACROBAT metric: 90th percentile of physical distance between registered landmarks, in µm).
- 3D prostate reconstruction: human-placed landmarks on structures visible in both slices.
- 3D liver reconstruction: physical laser-cut holes as fiducials.
- Large validation cohort: automated feature matches between neighbouring images.

**Relevance:** Closest published method to our H&E-to-DAPI job. Shows that TRE and 90th-percentile landmark distance are the usual metrics for WSI series. The error values are in the tens of µm on ACROBAT, which is much larger than a nuclear-scale target. Use the 90th-percentile statistic and the landmark count when we report our own results.

---

## Source 2. ASHLAR

**Citation:** Muhlich JL, Chen Y-A, Yapp C, Russell D, Santagata S, Sorger PK. "Stitching and registering highly multiplexed whole-slide images of tissues and tumors using ASHLAR." *Bioinformatics* 38(19):4613–4621, 2022.
**DOI:** 10.1093/bioinformatics/btac544
**URL:** https://doi.org/10.1093/bioinformatics/btac544 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC9525007
**VERIFIED:** Y (PMC page opened; title, authors, journal, volume, year, DOI confirmed)

**Method claim:** Stitching and registration of cyclic image tiles. ASHLAR uses features in the Hoechst (nuclear) reference channel. Later cycles are registered to the first cycle.

**Reported errors:**

| Comparison | Reported value | Units | Statistic | Validation | Quote |
|---|---|---|---|---|---|
| Registration, human colon mosaics: MIST | 1.94 | µm (~3 px) | median | Optical flow on Hoechst; no independent ground truth | "The median error was 1.94 µm for the MIST mosaics (∼3 pixels)" |
| Registration, human colon mosaics: ASHLAR | 0.119 | µm (~0.2 px) | median | Same as above | "0.119 µm (∼0.2 pixels) for the corresponding ASHLAR mosaics" |
| Stitching, cultured stem cell colonies: ASHLAR | 11.5 | pixels | median Derr | Ground truth via Chalfoun et al. framework | "ASHLAR median Derr = 11.5 pixels" (MIST 10.8 px; Mood's median test P = 0.32) |

Note: the ASHLAR registration number (0.119 µm) comes from a self-consistency method. The authors state "there is no separate ground truth data in this method." Treat it as a consistency measure, not a true accuracy.

**Relevance:** Only source here with a quantitative nuclear-channel registration error. It supports using Hoechst/DAPI as the registration reference and gives a useful median-µm benchmark for our own check. The stitching test uses real ground truth and is a better template for our QC.

---

## Source 3. MCMICRO (ASHLAR as the registration step)

**Citation:** Schapiro D, Sokolov A, Yapp C, Chen Y-A, Muhlich JL, Hess J, Creason AL, Nirmal AJ, Baker GJ, Nariya MK, Lin J-R, Maliga Z, Jacobson CA, Hodgman MW, Ruokonen J, Farhi SL, Abbondanza D, McKinley ET, Persson D, Betts C, Sivagnanam S, Regev A, Goecks J, Coffey RJ, Coussens LM, Santagata S, Sorger PK. "MCMICRO: a scalable, modular image-processing pipeline for multiplexed tissue imaging." *Nature Methods* 19(3):311–315, 2022 (online Nov 2021).
**DOI:** 10.1038/s41592-021-01308-y
**URL:** https://doi.org/10.1038/s41592-021-01308-y ; https://pmc.ncbi.nlm.nih.gov/articles/PMC8916956
**VERIFIED:** Y (PMC page opened; title, authors, journal, year, DOI confirmed)

**Method claim:** BaSiC illumination correction, then ASHLAR stitching and cross-channel registration, using nuclear stain data. Later cycles are aligned to the first cycle. Validation was visual.

**Reported errors:**
- Numeric accuracy: not found.
- Qualitative claim (Fig. 1 legend): "is used to stitch and register individual CyCIF image tiles with subcellular accuracy." No µm or pixel value given.
- Validation: "Visual inspection of stitched and registered CyCIF, CODEX and mIHC images."
- Methods: ASHLAR "performs stitching and registration on cyclic immunofluorescence images using data from nuclear stains."

**Relevance:** Shows the common practice for cyclic IF QC is visual inspection with no numeric error. Useful as a gap marker: our numeric QC will be stronger than the field standard.

---

## Source 4. Lin et al., Orion / same-section H&E and multiplex IF

**Citation:** Lin J-R, Chen Y-A, Campton D, Cooper J, Coy S, Yapp C, Tefft JB, McCarty E, Ligon KL, Rodig SJ, Reese S, George T, Santagata S, Sorger PK. "High-plex immunofluorescence imaging and traditional histology of the same tissue section for discovering image-based biomarkers." *Nature Cancer* 4(7):1036–1052, 2023 (published 22 June 2023).
**DOI:** 10.1038/s43018-023-00576-1
**URL:** https://doi.org/10.1038/s43018-023-00576-1 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC10368530
**VERIFIED:** Y (PMC page opened; title, authors, journal, year, DOI confirmed)

**Method claim:** H&E is stained on the same section after IF. "The H&E images were 'registered to the IF images using ASHLAR' and PALOM v2022.3." No landmark method is described.

**Reported errors:**
- Landmarks: not found.
- Validation procedure: not found.
- Registration accuracy (number, units, statistic): not found.
- Note: the search snippet for a Nature Cancer commentary said H&E staining after IF gave high-quality images of both types. That is a qualitative claim, not a registration error.

**Relevance:** Direct precedent for H&E-to-IF on one section, which matches our setup. The registration tool is ASHLAR, so the accuracy claim is not repeated here. No accuracy number is available from this paper. We must measure our own.

---

## Source 5. Patterson et al., wsireg / MALDI registration (2018)

**Citation:** Patterson NH, et al. "Advanced registration and analysis of MALDI imaging mass spectrometry measurements through autofluorescence microscopy." *Analytical Chemistry* 90(21):12395–12403, 2018.
**DOI:** not verified (not confirmed on a page)
**URL:** https://research.tudelft.nl/en/publications/advanced-registration-and-analysis-of-maldi-imaging-mass-spectrom (returned HTTP 403 on fetch)
**VERIFIED:** N (the page returned HTTP 403. Title and journal come from a search snippet only.)

**Method claim:** Autofluorescence microscopy plus computational registration, linked to MALDI ablation marks. The companion paper (Analytical Chemistry 90(21):12404–12413, "Next generation histology-directed imaging mass spectrometry driven by autofluorescence microscopy") was reported in a search snippet as "~3-10 μm based on 4 organs from 2 species." This is not labelled as TRE, and the page was not opened. Not verified.

**Reported errors:** Not verified. The 3–10 µm figure is from a search snippet only.

**wsireg:** Patterson NH, GitHub nhpatterson/wsireg (docs at wsireg.readthedocs.io). Not opened. The search snippet says "All transforms for complex registration paths are internally composited and only 1 interpolation step is performed." No TRE figure found in the snippet. TRE for wsireg: not found.

**Relevance:** Possible multimodal tool for H&E-to-IF. Accuracy is not confirmed. Needs a direct check of the full text or the wsireg docs.

---

## Source 6. Lin et al., t-CyCIF (eLife 2018)

**Citation:** Lin J-R, Izar B, Wang S, et al. "Highly multiplexed immunofluorescence imaging of human tissues and tumors using t-CyCIF and conventional optical microscopes." *eLife* 7:e31657, 2018.
**DOI:** 10.7554/eLife.31657 (from eLife URL pattern; not shown on a fetched page)
**URL:** https://elifesciences.org/articles/31657 (fetch returned an error page); https://pmc.ncbi.nlm.nih.gov/articles/PMC6075866 (fetch returned a browser verification screen)
**VERIFIED:** N (no article text was retrieved. Title and journal come from a search snippet only.)

**Method claim:** Not verified. Search snippet only: "t-CyCIF assembles up to 60-plex images of FFPE tissue sections via successive rounds of four-channel imaging." No registration method, nuclei match or QC metric was read.

**Reported errors:** Not found (page not read).

**Relevance:** Original cyclic IF method. Likely source of cycle registration and nuclei-based QC, but this was not confirmed. Needs a direct read.

---

## Gaps

1. No numeric accuracy for ASHLAR-based H&E-to-IF registration. Lin et al. 2023 (Source 4) gives no number. Our own measurement is needed.
2. VALIS ANHIR liver value (52.98) has no unit in the extract. Check the VALIS paper's figure or table before quoting it.
3. VALIS median error for the 4099-pair validation cohort was not extracted as a number. Re-fetch the PMC page with offset 100000 to read the rest.
4. wsireg TRE: not found. The Patterson 2018 page returned HTTP 403, and the wsireg docs and GitHub were not opened.
5. Lin eLife 2018 (t-CyCIF): the article and PMC pages were not readable. No QC or nuclei-matching metric confirmed.
6. Cell-loss or nuclear-centroid QC across rounds: not found in any source opened. Schapiro MCMICRO has no numeric value. A search for the 2022 Communications Biology QC paper (snippet only) was not followed up.
7. Quotes come from a summary tool. Verify each one against the page before citing.

---

## Search log

Tool calls used: about 19 of 25 budget.

1. WebSearch: VALIS Gatenbee 2023. Result: DOI and PMC links found.
2. WebSearch: ASHLAR Muhlich 2022. Result: Bioinformatics DOI and PMC links found.
3. WebSearch: Lin Nature Cancer 2023 Orion H&E. Result: DOI and PMC links found.
4. WebFetch: PMC10372014 (VALIS). Result: title, authors, DOI, and error values extracted. Read to 100000 of 114555 characters.
5. WebFetch: PMC9525007 (ASHLAR). Result: title, authors, DOI, and error values extracted.
6. WebFetch: PMC10368530 (Lin 2023). Result: H&E registration method extracted. No accuracy number.
7. WebSearch: Patterson wsireg 2018. Result: TU Delft and DOI-less records found. No TRE figure.
8. WebSearch: MCMICRO Schapiro 2022. Result: DOI found.
9. WebSearch: Lin eLife 2018 CyCIF. Result: title and PMC link found.
10. WebFetch: TU Delft Patterson 2018 record. Result: HTTP 403.
11. WebFetch: eLife 31657. Result: error page only.
12. WebFetch: PMC8916956 (MCMICRO). Result: ASHLAR description extracted, no number.
13. WebSearch: wsireg docs and TRE. Result: docs and GitHub URLs found, no TRE figure.
14. WebFetch: PMC6075866 (eLife 2018). Result: browser verification screen only.

Not done: direct fetch of wsireg GitHub or docs; Nature Cancer full text (Lin 2023) beyond the first 100000 characters; Communications Biology CyCIF QC paper; Ashlar vs MIST second check.
