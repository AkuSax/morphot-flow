# W1 notes: registration accuracy evidence in histology and microscopy

Date 2026-12-21. Records: `W1_citations.jsonl` (24 records: 21 verified against full text, 3 abstract-only). Search log: `W1_search_log.jsonl` (31 entries). Units are kept as published. Where a source gives % of diagonal or px, no um conversion is made.

## Q1. TRE definitions and reported values (challenges and datasets)

- **ANHIR (Borovec 2020).** rTRE is the Euclidean distance between submitted and ground-truth landmark coordinates, divided by the image diagonal (Sec. II-C, Eq. 1). Ranking uses the average rank of median rTRE. Best methods: mean landmark TRE 0.44% of the diagonal (Abstract). See W1-01, W1-04.
- **ANHIR robustness.** Robustness is the fraction of landmarks with rTRE smaller than the relative initial error rIRE (Sec. II-C, Eq. 8). It is a relative test, not an absolute pass/fail threshold. See W1-02.
- **ACROBAT 2022 (Weitz et al., arXiv 2305.18033).** Primary metric: median over WSI pairs of the 90th percentile of TRE, in um. Each TRE is the mean distance from a registered landmark to two annotators' target points. See W1-10, W1-11.
- **HyReCo (Lotz et al., JMI 2023).** Metric is the median landmark error (MTRE) in um, per Table 2 and Results. Values in W1-07.
- **VALIS (Gatenbee et al., Nat Commun 2023).** Reports ACROBAT scores of 131.96 um (validation) and 123.3 um (test), 90th-percentile metric (W1-12).
- **Kartasalo 2018 (Bioinformatics).** Pairwise TRE in um on serial sections, plus accumulated TRE (ATRE). Table values not extracted (W1-15).
- **ZeroReg3D (JMI 2025).** AMrTRE 0.0024 on mouse serial sections. The table header says um, but AMrTRE is dimensionless (W1-20).
- **Venet et al. 2021 (Appl Sci).** Average rTRE 0.2% on ANHIR public pairs (W1-21).
- **CIMA dataset:** not found under that name. BIRL (Borovec arXiv 1912.13452) is the nearest benchmark with landmark validation. Abstract only (W1-24).
- **DeeperHistReg:** not found under that name. The nearest is DeepHistReg (Wodzinski & Müller 2021). Abstract only, no numbers (W1-22).
- **RegWSI (ACROBAT 2023 winner).** Abstract only; no numbers read (W1-23). The s06 note calls it ACROBAT 2022, but the title says 2023.

## Q2. Landmark placement uncertainty

- **Same section, re-stained (inter-observer):** 0.57 um (2.3 px), SD 0.36. Intra-observer: 0.53 um, SD 0.32. Source: Lotz JMI 2023, Results intro (W1-06). This uses two researchers annotating about 20 landmarks each (Evaluation section).
- **Consecutive sections (inter-observer, H&E vs Ki67):** 1.1 um (4.7 px), SD 0.6 (W1-06).
- **ANHIR inter-annotator:** 0.05% of the diagonal, about 86 landmarks per image, 9 annotators (W1-03). No um value is given.
- **ACROBAT annotator disagreement:** median 90th percentile of DBA 67.0 um, 90th percentile between annotator 1 and 2 98.47 um, and mean across landmarks 31.1 um (W1-11). These are for H&E vs IHC, not same-section.
- Not found: a published intra-observer error for consecutive sections on the same tissue.

## Q3. Same-section vs serial-section registration

- Lotz JMI 2023 is the clearest comparison on the same tissue block. Median landmark error for restained sections is 2.2 um (H&E-pHH3) and 0.9 um (subset B). For consecutive sections it is 6.5 um (HyReCo) and 24.1 um (ANHIR). The gap is about 2 to 4 times (W1-07). Affine-only restained error is 1.7 um vs 20.2 um consecutive (W1-08).
- Reasons given by the authors: consecutive sections carry section-to-section morphology change and processing-induced deformation. Restained sections are nearly the same section, so the mechanical deformation is smaller (W1-08, Results Sec. 4.2.1).
- Section thickness: 4 um for HyReCo (W1-09), 5 um for Kartasalo and Vannan, 2 um for ZeroReg3D (W1-20), 10 um for the MALDI/Stereo-seq pair in COAST (W1-19).
- Conflict to note: the s06 note gives ANHIR consecutive as 16.0 um and HyReCo as 81 pairs. This JMI 2023 version reports 24.1 um and 86 pairs. The record uses the JMI values. The arXiv 2106.13150 version was not read this session.

## Q4. Local nonlinear deformation (tears, folds, shrinkage, stretching)

- Magnitude proxy from Lotz JMI 2023: the affine-to-deformable improvement is 15.0 um on consecutive HyReCo (20.2 to 5.3), 14.1 um on ANHIR (38.1 to 24.1), and 0.8 um on restained (1.7 to 0.9) (W1-08). This is a lower-bound estimate of the nonlinear part of the change, not a direct measure of tears or folds.
- Kartasalo 2018 names the "banana problem" (accumulated error across a stack) and reports shrinkage and overlap as separate measures (Sec. 2.2.2 and 2.2.3). Numeric values are in Table 1, not extracted (W1-15).
- ANHIR (Sec. I, Introduction): the authors list large nonlinear elastic deformation, occlusions and missing sections among histology registration difficulties. Not quantified in the paper.
- Not found: a published histology study that reports fold or tear area in um or percent. Not found after searching "serial histology sections tears folds registration deformation shrinkage magnitude" in Europe PMC (63 hits, mostly off-topic).

## Q5. Propagation of registration uncertainty into downstream measures

- Not found after searching Europe PMC and OpenAlex for registration error propagated into spot/cell/patch measurements (queries listed in search log). No perturbation or jitter analysis in histology registration was found.
- Methodological references available: Fitzpatrick 2010 gives the FLE/FRE/TRE relations and the centroid behaviour (W1-17). Rohlfing 2012 shows that similarity and overlap do not validate accuracy (W1-16). Fitzpatrick's statement that FLE independence fails for skin-affixed fiducials is relevant to any landmark-based QC.

## Q6. Published pass/fail threshold for sample-level registration QC

- The only published threshold found is the ACROBAT landmark-level exclusion: landmarks with distance between annotators (DBA) above 115 um are removed from the metric. It is based on annotator agreement (W1-10). It is not a sample accept/reject rule.
- ANHIR robustness uses a relative criterion (rTRE < rIRE) (W1-02). It is not absolute.
- Not found after searching Europe PMC (histology registration QC threshold query, 7 off-target hits) and OpenAlex (346 hits). An unopened lead: ISBI 2026 "Fast, Unsupervised Framework for Registration Quality Assessment of Multi-Stain Histological Whole Slide Pairs", doi 10.1109/isbi61048.2026.11515726. It was not read and is not verified.

## Q7. H&E to Xenium or spatial transcriptomics registration error

- BigWarp (Vannan 2025, Nat Genet): about 200 landmarks per image pair with a thin-plate spline warp. The full text reports no residual error (W1-18).
- COAST (Cell Rep Methods 2026): consecutive-section alignment across Visium, Xenium, Stereo-seq and MALDI. Landmark distances are reported in pixels only (102.20, 12.39, 135.29 px), so no um value can be stated (W1-19).
- Not found: a paper reporting um residuals for H&E to Xenium registration. Searched "Xenium-Align" and "Xenium H&E registration alignment micrometer error" in Europe PMC; no hits under those names.
- Nat Methods 2024 ELD (PMC11009106) was read in full. It registers Visium and H&E with landmarks, but its text reports no um residual, so it is not recorded.

## Unresolved access restrictions and gaps

- ACROBAT journal version (Medical Image Analysis 2024) not opened. Numbers come from the arXiv PDF only.
- HyReCo arXiv 2106.13150 not opened this session.
- Kartasalo 2018 Table 1 values are not in the PMC XML and were not extracted. Read them from the PMC page or PDF if needed.
- Europe PMC fullTextXML returned HTTP 500 for PMC7584382 and PMC3274625. The NCBI E-utilities efetch was used instead.
- DeepHistReg (PMID 33137701) and RegWSI (PMID 38657383): PubMed abstracts only; full text not open in PMC.
- BIRL (arXiv 1912.13452): abstract only.
- ISBI 2026 registration-QC paper (doi 10.1109/isbi61048.2026.11515726): not read.
- Not located: CIMA dataset, DeeperHistReg, Xenium-Align, HEST-1k primary.
