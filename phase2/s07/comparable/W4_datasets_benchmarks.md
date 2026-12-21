# W4 worker note: datasets and benchmarks, H&E to spatial expression registration

Date: 2026-12-21. Family: W4. Protocol: `phase2/s07/comparable/PROTOCOL.md`.
Rows: `phase2/s07/comparable/W4_datasets_benchmarks.jsonl` (10 lines, all parse).
Scope: registration practice only. No model performance numbers extracted.

Method note: arXiv HTML, PMC XML and GitHub READMEs were downloaded with curl and converted to text. Quotes below are copied from that text, not from WebFetch summaries. WebFetch was used only for discovery and one failed attempt.

## 1. Search log

| # | Date | Engine / index | Query (exact) | Hits seen | Screened | Included |
|---|---|---|---|---|---|---|
| 1 | 2026-12-21 | WebSearch | STimage-1K4M NeurIPS datasets and benchmarks Chen 2024 histology spatial transcriptomics | 9 | 1 (arXiv 2406.06393) | 1 |
| 2 | 2026-12-21 | Europe PMC REST | title:"SpaRED" OR title:"SpaCKLE" | 5 (irrelevant "spared") | 0 | 0 |
| 3 | 2026-12-21 | Europe PMC REST | Janesick Xenium Visium H&E single-cell profiling breast cancer 2023 Nature Communications | 2 | 1 (PMC10730913) | 1 |
| 4 | 2026-12-21 | Europe PMC REST | Visium HD colorectal cancer Oliveira Nature Genetics 2025 | 0 direct; 9 related | 1 (PMC12165841) | 1 |
| 5 | 2026-12-21 | Europe PMC REST | benchmark prediction of spatial gene expression from histology Wang Nature Communications 2025 | 5 | 1 (PMC11814321 via DOI check) | 1 |
| 6 | 2026-12-21 | Europe PMC REST | Xenium CosMx MERSCOPE comparison H&E registration benchmark | 5 | 2 (SpatialBenchHighRes bioRxiv, not opened; FineST, not opened) | 0 |
| 7 | 2026-12-21 | Europe PMC REST | Visium HD H&E image registration Xenium benchmark histology gene expression prediction | 7 | 2 (FineST; SpatialCell AI) | 0 |
| 8 | 2026-12-21 | Crossref REST | DOI checks (Wang 2025, SpaRED MedIA, Oliveira, Janesick) | 4 hits | 4 | 4 |
| 9 | 2026-12-21 | arXiv API (export.arxiv.org) | search for SpaRED/SpaCKLE and Tsang 2611.13649 | empty response | 0 | 0 |
| 10 | 2026-12-21 | WebSearch | SpaRED SpaCKLE spatial transcriptomics histology benchmark Mejia arXiv preprint | 10 | 2 (arXiv 2505.02980, 2407.13027) | 2 |
| 11 | 2026-12-21 | WebSearch | Xenium H&E gene expression prediction benchmark histology single-cell registration 2025 2026 arXiv bioRxiv | 10 | 4 (CELLO 2609.36429; SCOPE 2611.24104; HistoTx 2611.02681; HESCAPE) | 1 (CELLO) |
| 12 | 2026-12-21 | arXiv abs | 2611.13649 (Tsang) | 1 | 1 | 1 |

Records screened in total: about 45 unique candidates. Records included: 10.

## 2. Screening log

| Candidate | Decision | Reason |
|---|---|---|
| HEST-1k, arXiv 2406.16192 | Include (W4-S1) | Anchor; dataset with alignment metadata; VALIS and fiducial alignment |
| STimage-1K4M, arXiv 2406.06393 | Include (W4-S2) | Anchor; dataset with manual coordinate mapping |
| HESCAPE, arXiv 2508.01490 | Include (W4-S3) | Anchor; Xenium benchmark; registration not described (NR) |
| SpaRED benchmark 2024, arXiv 2407.13027 | Include (W4-S4) | Anchor (Mejia 2024); Visium; registration NR |
| SpaRED / SpaCKLE 2025, arXiv 2505.02980, MedIA DOI 10.1016/j.media.2025.103754 | Include (W4-S5) | Extended version of anchor; registration NR |
| Wang et al. 2025, Nat Commun 16:1544 | Include (W4-S6) | Anchor; benchmark; registration NR |
| Oliveira et al. 2025, Nat Genet | Include (W4-S8) | Anchor; Visium HD; Space Ranger and Xenium Onboard registration stated |
| Janesick et al. 2023, Nat Commun 14:8353 | Include (W4-S7) | Anchor; manual keypoint and RANSAC registration with landmark count |
| Tsang et al. 2026, arXiv 2611.13649 | Include (W4-S9) | Requested; Xenium 5K cell-level H&E prediction; registration one sentence |
| CELLO (Gao et al. 2026), arXiv 2609.36429 | Include (W4-S10) | Xenium H&E cell-level; inherits HEST-1k affine; fills the 8–10 target |
| SCOPE (Tao et al. 2026), arXiv 2611.24104 | Exclude (overflow, 11th) | Xenium + CODEX; registration "registered to H&E using VALIS" (Sec 4.1 Data) is a useful VALIS example. Dropped to stay within the 8–10 target. Coordinator may add it. |
| HistoTx, arXiv 2611.02681 | Exclude | Grep of text shows no H&E-to-spot registration; uses Visium QC only. Not fully read. |
| SpatialBenchHighRes, bioRxiv 10.64898/2026.04.29.721531 | Exclude (not read) | Cross-platform high-resolution benchmark; the registration text could not be read (HTTP 429). Logged as NC; candidate for a later pass. |
| FineST, Nat Commun 2026, PMC13201544 | Deferred to W3 | Histology plus ST, nuclei-resolved; method paper, not read. |
| SpatialCell AI, Sci Rep 2026, PMC13538567 | Deferred to W3 | Spot-to-single-cell via morphology; method paper, not read. |
| Pixel2Gene (bioRxiv, Feb 2026), skin benchmark poster (Vienna), GHIST3 / SpatialEx | Exclude | Poster or unread preprint; not verified |
| Context-aware Xenium papers cited elsewhere | Not opened | Out of time budget |
| ST-Net, HisToGene, Hist2ST, THItoGene, EGN, TRIPLEX, DeepSpaCE | Deferred to W1 | Named in Wang 2025 benchmark; method papers |
| BLEEP, mclSTExp, Loki/OmiCLIP, Stem, STPath, DeepSpot | Deferred to W2 | Method papers |
| iStar, XFuse, TESLA, GHIST, Hist2Cell, sCellST | Deferred to W3 | Method papers |
| Tangram (Nat Methods 2021), SEPAL, stLearn | Out of scope | ST-to-ST or completion tools without histology prediction (context only) |

## 3. Access log

| URL / identifier | Result | What was read |
|---|---|---|
| https://arxiv.org/html/2406.16192 (WebFetch, then curl raw) | OK (curl 200, 660 kB) | Full text. Sec 3.1, 3.4, 4, C.2, D, F.3-F.4. Quotes from raw text. |
| https://arxiv.org/html/2406.06393v2 (curl) | OK (200, 245 kB) | Full text: Dataset section and datasheet |
| https://arxiv.org/html/2508.01490 (curl, WebFetch) | OK (200, 331 kB) | Full text: Sec 3, 7, 7.2.2 |
| https://arxiv.org/html/2407.13027 (curl) | OK (200, 88 kB) | Full text |
| https://arxiv.org/html/2505.02980 (curl) | OK (200, 204 kB) | Full text (v2) |
| https://arxiv.org/html/2611.13649 (curl) | OK (200, 301 kB) | Full text, Appendix A.3-A.5 |
| https://arxiv.org/abs/2611.13649 (WebFetch-free curl) | OK (200) | Title, author, abstract |
| https://arxiv.org/html/2609.36429 (curl) | OK (200, 562 kB) | Full text, Appendix C |
| https://arxiv.org/html/2611.24104 (curl) | OK (200, 271 kB) | Setup section (overflow) |
| https://arxiv.org/html/2611.02681 (curl) | OK (200, 241 kB) | grep only (excluded) |
| https://pmc.ncbi.nlm.nih.gov/articles/PMC10730913/ via https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10730913/fullTextXML | OK (136 kB) | Full text |
| PMC12165841 via Europe PMC fullTextXML | OK (180 kB) | Full text |
| PMC11814321 via Europe PMC fullTextXML | OK (218 kB) | Full text |
| PMC13538567 via Europe PMC fullTextXML | OK (91 kB) | Not read further (deferred) |
| https://api.crossref.org/works/{DOI} (4 DOIs) | OK (200) | Journal, volume, pages, date, authors |
| https://api.crossref.org/works/10.1038/s44320-026-00247-0 | HTTP 200 (status only) | Not read; "Applying..."-type review hit, not a candidate |
| https://api.crossref.org/works/10.1038/s41467-025-56004-0 | HTTP 404 | Not used (DOI guessed for Wang 2025; wrong, correct DOI is s41467-025-56618-y) |
| https://raw.githubusercontent.com/mahmoodlab/HEST/HEAD/README.md | OK (200) | README |
| https://raw.githubusercontent.com/peng-lab/hescape/HEAD/README.md | OK (200) | README |
| https://raw.githubusercontent.com/BCV-Uniandes/SpaRED/HEAD/README.md | OK (200) | README |
| https://raw.githubusercontent.com/JiawenChenn/STimage-1K4M/HEAD/README.md | OK (200) | README |
| https://raw.githubusercontent.com/10XGenomics/HumanColonCancer_VisiumHD/HEAD/README.md | OK (200) | README |
| https://www.biorxiv.org/content/10.64898/2026.04.29.721531v1.full (WebFetch) | HTTP 429 | Not read |
| https://www.biorxiv.org/content/10.64898/2026.04.29.721531v1 (curl) | HTTP 429 | Not read |
| https://www.sciencedirect.com/science/article/pii/S1361841525003440 (curl) | HTTP 403 | Not read (guessed PII; not a verified URL) |
| https://pubmed.ncbi.nlm.nih.gov/40885036/ (curl) | HTTP 203 (non-standard response) | Not used |
| http://export.arxiv.org/api/query (curl) | Empty body | Not used |
| Hugging Face dataset cards (HESCAPE, HEST) | Not opened | Not checked |
| 10x Genomics analysis guide he-to-xenium-dapi-image-registration-with-fiji (linked in Janesick) | Not opened | Not checked |

Note: No logins, license acceptance, uploads or data downloads. Only HTML, XML and README text were fetched.

## 4. Per-study notes (verbatim quotes in JSONL `quotes` field)

### W4-S1 HEST-1k (Jaume et al. 2024)
- Registration: Visium by automatic fiducial detection (YOLOv8) with spot coordinates derived if >=3 of 4 corner fiducials are found (App. C.2, Fig. 5). Xenium by VALIS on DAPI to H&E (Sec 3.4, Sec 4).
- Gates: image pixel size > 1.15 um/px discarded (Sec 3.1).
- Validation: pixel-size cross-check and manual inspection; no landmark TRE.
- Alignment metadata shipped: spot coordinates in AnnData; Xenium transcripts "aligned with the H&E slide" (Sec 3.4). Warns that public alignment "can be low" (Sec 3.4).

### W4-S2 STimage-1K4M (Chen et al. 2024)
- Coordinates mapped manually for every dataset. CytAssist images are rarely shared, so mapping is hard (Dataset section).
- Ships spot centre coordinates and radius per slide (Dataset summary).
- No numeric QC gate.

### W4-S3 HESCAPE (Gindra et al. 2025)
- No H&E-to-Xenium registration text found. Pixel sizes are documented per panel (Sec 7.2.2). Patch from "surrounding a Xenium patch" (Sec 3.3). Pseudo-spot 55 um by sum pooling (Sec 7).
- Alignment code: none found in README.

### W4-S4 SpaRED benchmark 2024 (Mejia et al.), arXiv 2407.13027
- Visium data reused from publications. No registration text. No patch size found in text read.
- Code and benchmark page linked in Intro.

### W4-S5 SpaRED / SpaCKLE 2025 (Ruiz et al.), arXiv 2505.02980; MedIA 2025
- No registration text. Preprocessing filters are count-based, not alignment.
- Published MedIA full text not opened (Elsevier, not checked).

### W4-S6 Wang et al. 2025, Nat Commun 16:1544
- No registration text. Patches 224 x 224 px around each spot (Methods). Space Ranger named only as input format for DeepSpaCE.
- H&E QC for translational part, not for spot alignment.

### W4-S7 Janesick et al. 2023, Nat Commun 14:8353
- Only study in this set with explicit manual keypoint registration and landmark count: "Over 100 landmark features" with RANSAC and cv2 FindHomography. Serial sections rotated 2.58 degrees. IF-to-Xenium by SIFT.
- Validation: common area (78%), TACSTD2 correlation r2 = 0.88 (biology check). No um error. RANSAC threshold NR.

### W4-S8 Oliveira et al. 2025, Nat Genet
- Visium HD binned by Space Ranger 3.0 (8 um, 16 um). Xenium Onboard 2.0.0 does "image registration" (Methods). Method NR.
- Spatial accuracy by marker localisation in manually selected ROIs: 98.3–99% of UMIs in expected masks. Not a TRE.

### W4-S9 Tsang et al. 2026, arXiv 2611.13649
- One-sentence registration: "registered to the Xenium data". Registrant and method NR.
- App. A.4 compares H&E-only nuclei centroids to Xenium centroids in 2, 3, 5 um tiers (precision 0.901, recall 0.876). This is a centroid-concordance QC, not a registration error in um.

### W4-S10 CELLO (Gao et al. 2026), arXiv 2609.36429
- Inherits HEST-1k affine registration from 10x. "perform no additional alignment". Patch 224 x 224 px.
- Code URL in abstract; alignment code not checked.

## 5. Gaps

1. No study found with a landmark TRE in um for H&E-to-Xenium registration. Janesick (landmark count only) and HEST (qualitative) are the closest.
2. No Xenium vs CosMx vs MERSCOPE comparison with an H&E registration description was found in the searches run. SpatialBenchHighRes (bioRxiv) is the candidate, but it was blocked (HTTP 429) and is NC.
3. Most Xenium H&E benchmarks (HESCAPE, CELLO, Tsang, SCOPE) do not state who registered the images or how. Only CELLO explicitly inherits HEST-1k's affine. This is a finding, not a search failure.
4. Visium HD: Oliveira 2025 names Space Ranger but does not describe H&E-to-bin registration. No Visium HD H&E benchmark with registration detail found.
5. Published versions NC: HEST-1k (NeurIPS proceedings), STimage-1K4M (NeurIPS), SpaRED 2024 (MICCAI), SpaRED 2025 (Elsevier), CELLO and Tsang (arXiv only). Field values come from arXiv or PMC versions read.
6. Code: alignment code content NC for HEST, CELLO, and the 10x guides. READMEs read for HEST, HESCAPE, SpaRED, STimage, and 10x Visium HD.
7. Patch px and um for several studies NR in text read (STimage, SpaRED, Janesick, HESCAPE pretraining, Tsang px count).
8. Janesick Supp. Fig. 8, Oliveira supplementary tables, and HESCAPE Hugging Face card not opened.
9. Author order for HESCAPE last author ("Peng T") should be confirmed against the journal or the arXiv PDF.
10. Overflow for coordinator: SCOPE (arXiv 2611.24104) uses VALIS for H&E-section registration with a one-to-one cell-nucleus match. It is the best VALIS example for MorphOT and is not in the JSONL.
