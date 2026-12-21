# W1 (s07b-w1): Registration of H&E to Xenium DAPI, GSE250346

Quotes: claims.json.

## Answers
**Q1 Same section.** Yes, documented. H&E was done after the Xenium run on the same slide ("Postrun histology": slides removed from the instrument, quencher removed, then H&E). Scanner: Aperio CS2 x20; native um/px not found. A pre-run H&E on an adjacent section guided pathologist labels.

**Q2 Tool and direction.** BigWarp (ImageJ 2.14.0). H&E is moving, DAPI morphology is target. Thin-plate spline. DAPI level (morphology_focus/mip) not stated; 0.2125 um/px is the Xenium coordinate scale in repo code and in HEST metadata for these H&E.

**Q3 Landmarks.** About 200 per image pair ("approximately 200 landmarks"). Manual placement inferred. No landmark files released (repo, tags, GEO listing).

**Q4 Accuracy.** No numeric error reported (not found). QC: "manually reviewed for potential visual artifacts".

**Q5 Exclusions.** No registration or imaging exclusions found. Transcripts from closely placed samples were removed. GEO README removes poor or >95%-coverage H&E annotations.

**Q6 Public crops.** The README says per-sample ".tif.gz" registered TIFFs exist, but the current GEO listing has none. It lists IPFTMA1-5.svs.tiff.gz (whole TMA) and HE_annotations.tar.gz. Export method not found. TMA1-4: instrument 1.1.2.4 / xenium-1.1.0.2. TMA5: 2.0.1.0 / xenium-2.0.0.10, cell-boundary stain, 17 samples.

**Q7 Corrections.** Journal: none found (Crossref, Nature HTML). GEO README (updated Aug 20, 2024 per repo README): decoding error, 34 gene-name swaps; corrected RDS 082024. No registration correction found.

**Q8 Preprint vs paper.** See list below.

## Gaps
- GEO series page blocked (reCAPTCHA); GEO filelist.txt 404.
- bioRxiv v3/v4 HTTP 429; API lists only v1 and v2.
- Supplementary Table xlsx not downloaded (outside allowed types), so TMA layout (Supp Table 1) not read.
- PubMed eSummary and PMC OA failed; Zenodo zip not downloaded.

## Preprint vs paper differences
- Title: "Image-based spatial transcriptomics..." (preprint) vs "Spatial transcriptomics..." (paper).
- Cores/donors: 28 cores, 6 unaffected + 13 PF (v2) vs 45 cores, 9 + 26 PF, plus TMA5 (17 samples) and Visium HD (4 samples).
- Transcripts: 210,370,118 vs 299,018,086.
- Registration text identical v1 vs v2. Paper adds "Xenium Explorer 3.0.0" sentence and "approximately".
- Software: paper adds TMA5 versions and TMA5 cell-boundary segmentation.
- Preprint-only sentence on adjacent non-Xenium sections.
- Preprint gene labels were swapped (corrected in GEO and peer-review response).
