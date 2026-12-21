# s07 D: comparable methods review — H&E registration in histology-to-spatial-expression studies

Date: 2026-12-21. Owner: s07 D coordinator. Public sources and NYU full-text access.
No outcomes extracted. No uploads, payments, licence acceptance, data downloads, edits to historical files or commits.

Files in [comparable/](comparable/):

- [studies.csv](comparable/studies.csv) and [studies.jsonl](comparable/studies.jsonl): the machine-readable table, one row per study. It contains all schema fields, verbatim quotes, coordinator codes and coordinator notes.
- [missing_reporting.csv](comparable/missing_reporting.csv): the missing-reporting matrix, kept separate from the main table.
- [PROTOCOL.md](comparable/PROTOCOL.md): question, rules, evidence levels, inclusion criteria and schema.
- [build_table.py](comparable/build_table.py): merges the worker rows and applies every coordinator correction in visible code. Run: `python -I phase2/s07/comparable/build_table.py`.
- [coordinator_checks.json](comparable/coordinator_checks.json): metadata check, quote check and coordinator access log.
- `W1`–`W4` `.md`/`.jsonl`: the raw worker notes and rows, with search, screening and access logs.

Labels:

- **Verified**: a reader saw the claim in the primary full text.
- **R**: reported.
- **P**: partly reported.
- **I**: inherited by citation (for example, "from HEST-1k").
- **NR**: not reported in the text read. NR is not evidence of absence.
- **NC**: not checked, because the text was blocked or not read.

## 1. Bottom line

1. We included 38 primary studies (target: 30). The four families are:
   - spot regression (10)
   - contrastive, generative and foundation models (9)
   - super-resolution and cell level (9)
   - datasets, benchmarks and platforms (10)
2. We did not identify a numeric H&E registration error in µm or px in the sections checked (37 NR, 1 P). The P is Tsang 2026, which reports a consistency proxy, not a registration error.
3. Five studies describe their own registration. Reporting varies across the other studies.
   - 20 do not state the origin of the alignment.
   - 9 inherit it from the dataset authors, HEST-1k or STimage-1K4M.
   - 3 use the platform pipeline (Space Ranger or Xenium Onboard Analysis).
   - 1 generated its own data but does not describe the method in the sections read (ST-Net).
   - 5 describe their own registration: HEST-1k, STimage-1K4M, Janesick 2023, STimage (Tan 2026) and SIGMMA.
   - DeepSpot reports morphology-based exclusions. DeepSpot2Cell uses an interior rule for spot membership.
4. Only 1 study tests sensitivity to misalignment. XFuse offsets the training spot locations by 0, 1 and 2 spot radii (r = 55 µm) in a random direction (Extended Data Fig. 6). The executive verified the perturbation in the article and Extended Data Fig. 6.
5. Only 1 study reports a numeric gate on alignment quality: HEST-1k derives spot coordinates only when ≥3 of 4 corner fiducials are detected. HEST-1k also discards images above 1.15 µm/px (an image gate). We found no µm acceptance threshold for registration in any study.
6. Landmarks are reported by 1 study only: Janesick 2023 used >100 manual landmarks, but for the serial-section Visium-to-Xenium pair. The same-section post-Xenium H&E was registered with Fiji BigWarp, with no landmark count given.
7. When a check of the alignment is reported, it is qualitative or a proxy:
   - visual check (GHIST: "aligned … and visually verified"; iStar: figure comparison)
   - manual inspection (HEST-1k: "All alignment files have been manually inspected"; STimage-1K4M: "manually processed and verified every dataset")
   - marker localisation (Oliveira 2025)
   - common capture area and cross-platform concordance (Janesick 2023)
   - centroid concordance tiers of 2, 3 and 5 µm (Tsang 2026)
8. Implication (inferred): a measured registration error with stated gates would exceed current reporting practice for this task. The literature gives no threshold to adopt. Any MorphOT gate stays a design choice, and it needs a justification. This agrees with s06 [LITERATURE_REVIEW.md](../s06/LITERATURE_REVIEW.md) §1.6.

## 2. Evidence by practice

### 2.1 Origin of the alignment

| Origin | n | Studies |
|---|---|---|
| Own registration described | 5 | HEST-1k (Visium: YOLOv8 fiducial detection; Xenium: VALIS DAPI↔H&E); STimage-1K4M (manual coordinate mapping, method per dataset NR); Janesick 2023 (BigWarp; manual keypoints + RANSAC + homography for serial sections); STimage/Tan 2026 (SIFT, Xenium DAPI→H&E); SIGMMA (Palom: affine from 4,000 keypoints, local shift, blockwise affine) |
| Own data, method NR in sections read | 1 | ST-Net |
| Platform pipeline | 3 | DeepSpaCE (Space Ranger position table); Oliveira 2025 (Space Ranger 3.0; Xenium Onboard 2.0.0 "image registration"); Loki/OmiCLIP (Space Ranger, for fine-tuning data only) |
| Inherited | 9 | HisToGene, Hist2ST, TRIPLEX, M2ORT (dataset coordinates); STPath, sCellST, Coladan (HEST-1k); ST-Align (STimage-1K4M); CELLO (10x affine via HEST-1k: "perform no additional alignment") |
| Not stated | 20 | DeepSpot, DeepSpot2Cell,  THItoGene, EGN, HGGEP, M2OST, BLEEP, mclSTExp, Stem, iStar, XFuse, TESLA, GHIST, Hist2Cell, HistoCell, HESCAPE, SpaRED 2024, SpaRED 2025, Wang 2025, Tsang 2026 |


Source datasets behind the spot-regression family (coordinator-verified in Europe PMC full text):

- Andersson 2021 HER2+: "Cy3-images for image alignment and spot detection, as described in the protocol". The method and its accuracy are not in the paper.
- Ji 2020 cSCC: the ST Spot Detector web tool. "The two images were aligned and the built-in tissue recognition tool was used to extract spots covered by tissue." No accuracy is given. The paper gives GEO GSE144240.

So most spot-regression benchmarks since 2020 rest on source alignments that have no reported error.

### 2.2 Physical support and patch size

- Legacy ST: 100 µm spots at 200 µm pitch (ST-Net; M2ORT, HBC). The cSCC data: 110 µm spots at 150 µm pitch (M2ORT, M2OST).
- Visium: 55 µm spots at 100 µm pitch. Visium HD: 2 µm squares, binned to 8 and 16 µm (Oliveira). Xenium: cells.
- Patches are usually 224 px (some 112 px or 299 px). Only 12 of 38 studies state the patch size in µm. Examples:
  - ST-Net: about 150 µm
  - BLEEP: about 55 µm
  - M2OST: about 110 µm
  - HEST-Bench: 112 µm at 0.5 µm/px
  - Tsang: 47.6 µm
  - sCellST: 12 µm per cell
  - iStar: 8 µm tiles
- 16 studies give the patch size only in px, or tie it only to the spot diameter.
- Inferred: a 55–150 µm patch is much larger than a 2–7 µm registration offset. Spot-level studies have little reason to measure registration. Cell-level studies (12–48 µm windows, nucleus matching) do have a reason, and they still do not measure it.

### 2.3 Cell matching and gates at cell level

- GHIST: an H&E nucleus matches when the overlap is ≥50% of the H&E nucleus area. Nuclei <10 µm² are removed. For lung adenocarcinoma, the overlap is computed with cells, not nuclei.
- sCellST: a cell is linked to a spot by coordinates and spot radius.
- Tsang 2026: CellViT++ H&E centroids are matched to Xenium centroids with the Hungarian algorithm in nested 2, 3 and 5 µm tiers. This is a concordance check, not an acceptance gate.
- HEST-1k (App. D): a cell is kept only if its centroid assignment is unique.

### 2.4 Exclusions related to image or alignment

- Image-quality rules exist:
  - HEST-1k: discard images above 1.15 µm/px.
  - Loki: exclude H&E images below 2,000 × 2,000 px.
  - STimage: HistoQC. 3 of 36 HER2ST samples were excluded for low quality.
  - sCellST: exclude non-FFPE slides, and slides where H&E quality is too low for segmentation.
  - Hist2ST: 4 sections removed for "speckles or other abnormal shapes".
  - STimage-1K4M: include only datasets with mapped and unmapped coordinates.
- DeepSpot §4.5.3 excludes lung LC4 and kidney KC2 for mismatch with expected morphology. KC2 also appears in a figure. That exclusion does not establish a numerical tolerance. Avoid outcome-dependent exclusions in MorphOT.

### 2.5 Closest comparables for MorphOT (Xenium, same section, cell level, lung)

| Study | Why it is close | Registration reported |
|---|---|---|
| HEST-1k | Source of the Xenium alignment for many later studies | VALIS DAPI↔H&E and the 10x alignment file; manual inspection; no µm error |
| CELLO (2609.36429) | 52 HEST Xenium pairs, same section | "10x Genomics provides an affine transform"; no own check |
| Tsang 2026 (2611.13649) | Xenium 5K, 0.2125 µm/px, cell level | "registered to the Xenium data" (by whom: NR); centroid tiers 2/3/5 µm |
| GHIST | Xenium lung adenocarcinoma included | "aligned … and visually verified"; 50% overlap gate |
| STimage (Tan 2026) | Xenium nucleus labels on H&E | SIFT, DAPI→H&E; no validation reported |
| SIGMMA (2511.15464) | Own Xenium + H&E | Palom affine + local shift; no validation reported |
| Janesick 2023 | Same-section post-Xenium H&E | Fiji BigWarp; no error |
| Coladan (Genome Med 2026) | 8 HEST Xenium lung sections | Inherited from HEST; Xenium converted to ~64 µm units |

For context, see the s06 review. Vannan 2025 (the GSE250346 source paper) used BigWarp TPS with about 200 manual landmarks per pair and visual review only. Xenium-Align reports keypoint counts only.

## 3. Missing reporting (separate from the evidence)

Counts over 38 studies, from [missing_reporting.csv](comparable/missing_reporting.csv):

| Item | R | P | I | NR | NC |
|---|---|---|---|---|---|
| Registration source | 8 | 1 | 9 | 20 | 0 |
| Registration method | 5 | 2 | 9 | 22 | 0 |
| Validation of alignment | 3 | 5 | 1 | 29 | 0 |
| Landmarks | 1 | 3 | 0 | 34 | 0 |
| Numeric error (µm/px) | 0 | 1 | 0 | 37 | 0 |
| Alignment acceptance threshold | 1 | 3 | 0 | 34 | 0 |
| Image/alignment exclusion rule | 8 | 1 | 0 | 26 | 3 |
| Misalignment sensitivity | 1 | 2 | 0 | 33 | 2 |
| Patch size in µm | 12 | 16 | 0 | 9 | 1 |
| Alignment code confirmed in repo | 0 | 0 | 0 | 16 | 22 |

- "NR" means not found in the text read: the main text, plus appendices where they were read. Supplements were mostly not read. Several NR values could change after a supplement read.
- Alignment code: no repository tree was read. Sixteen READMEs describe no alignment step (NR). The other 22 repositories were not opened (NC).

## 4. Verification by the coordinator

- Metadata:
  - All 38 identifiers resolve: 23 DOIs on Crossref and 16 arXiv IDs (one row has both).
  - Title and first author match for all 38.
  - Four arXiv API calls returned 429. For those, the title and first author were confirmed from the arXiv HTML page.
- Quotes:
  - 30 rows: every quote from the paper text was found verbatim in Europe PMC XML or arXiv HTML. The automatic misses were all × and µ/μ markup, and each was confirmed by hand.
  - 2 rows (ST-Net, HisToGene): the executive coordinator read the full text in a browser on 2026-12-21. The named sections are in `studies.csv`.
  - 3 rows were worker-read but not coordinator-checked: Hist2ST (OUP, no PMC), iStar and TESLA (Europe PMC HTTP 500 twice).
  - The executive verified XFuse, DeepSpot and DeepSpot2Cell in a browser on 2026-12-21. The latter two required versioned preprint URLs. See studies.csv.
- Evidence level of the registration fields: 38 with primary text sections inspected. Do not assume full supplement review.

### Corrections to worker rows (all applied in `build_table.py`)

- **ST-Net:** upgraded from NC to Verified (executive read). Data: 23 patients, 68 sections. Spots: 100 µm at 200 µm pitch. Patch: 224 px, about 150 µm. No numeric registration QC, landmark gate or repeat registration was found in the main Methods read. This is not evidence of absence. The supplement was not read.
- **HisToGene:** upgraded from NC/Snippet to Verified (executive read). It uses the supplied coordinates and spot size. Patch: 112 px, equal to the spot diameter. Data: HER2+, 36 sections from 8 patients, 32 analysed. No independent registration gate was identified.
- **Janesick 2023:** W4 missed the same-section BigWarp statement. The >100 manual keypoints apply only to the serial-section Visium–Xenium pair. The expression concordance value was removed, because it is an outcome.
- **SIGMMA:** the title and authors were missing. They are now filled from the arXiv API.
- Last authors were filled from Crossref or arXiv for 7 rows.
- **XFuse** is in Nature Biotechnology, not Nat Biomed Eng. **TESLA** is pixel-level, not single-cell (worker finding, confirmed by venue metadata).
- The year field is the first public version. The journal year can be later: XFuse 2021, sCellST 2026, Hist2Cell 2026, THItoGene 2023 online.

## 5. Search, screening and access

- Dates: all searches and reads were on 2026-12-21.
- Engines: WebSearch (standard mode), Europe PMC REST search, the arXiv export API, Crossref REST, arXiv HTML, Europe PMC fullTextXML, publisher pages and GitHub READMEs.
- Terms: anchor names (ST-Net, HisToGene, Hist2ST, THItoGene, EGN, TRIPLEX, DeepSpaCE, BLEEP, mclSTExp, Loki/OmiCLIP, Stem, STPath, DeepSpot, iStar, XFuse, TESLA, STimage, GHIST, Hist2Cell, sCellST, HEST-1k, STimage-1K4M, HESCAPE, SpaRED, Wang 2025, Oliveira 2025, Janesick 2023). Plus topic queries, for example:
  - "contrastive pretraining histology spatial transcriptomics registration Visium HD Xenium 2025 arXiv"
  - "Xenium H&E gene expression prediction benchmark histology single-cell registration 2025 2026"
- In-text search terms: align, register, fiducial, Space Ranger, Loupe, ST Spot Detector, BigWarp, VALIS, keypoint, landmark, affine, warp, pixel size, µm, patch, crop, exclude, HEST.
- Screening: about 45 (W1), about 30 (W2), about 25 (W3) and about 30 (W4) records were screened. One worker screened per family, with no dual screening. Exact queries, hits and decisions are in each `W*.md` §1–2.
- Access logs: see each `W*.md` §3 and [coordinator_checks.json](comparable/coordinator_checks.json). Blocks:
  - HTTP 429: bioRxiv, the arXiv API and Crossref (transient)
  - HTTP 403: medRxiv
  - HTTP 500: Europe PMC fullTextXML for iStar and TESLA
  - login wall: Springer/Nature for ST-Net (resolved by the executive)
- Workers: four Claude Haiku workers ran at medium effort, one per family, each with its own files. All completed, and none hit a quota block. The GPT 6 Luna fallback was not used.

## 6. Gaps

1. Coverage: this is a targeted, anchor-led structured review. It is not an exhaustive PRISMA search: no PubMed/Scopus/Embase strategy, no dual screening and no citation chasing. The results can miss studies that report registration.
2. Candidates seen but not screened or read:
   - EGGN, PH2ST, Sci Rep 2023 (s41598-023-40219-0)
   - HECLIP (read, but kept in reserve), HistoTx (2611.02681), CarHE, CHRep, DeepSpot-M, HERO-ST
   - ScaleST, SpatialCell AI, CoxFormer, Zhang A 2026
   - SCOPE (2611.24104; uses VALIS; logged as overflow by W4)
   - Img2ST-Net and DeepPT-spatial: not found
3. Supplements were mostly not read, for example Janesick Suppl. Fig. 8, Oliveira Suppl. Table 5, mclSTExp Suppl. Note 2 and Wang 2025 supplement. Some NR values can change.
4. No repository tree was read. HEST, CELLO, iStar, GHIST and TRIPLEX (`hest` mode) may hold alignment code (NC).
5. The 10x documentation for the Xenium H&E affine transform, which CELLO and HEST rely on, was not read here (s06: HTTP 429).
6. Four rows (Hist2ST, iStar, TESLA, XFuse) are worker-verified only. XFuse holds the only misalignment sensitivity test, so re-reading it is the first priority.
7. Published versions of preprint rows were not read: EGN (WACV), TRIPLEX (CVPR), M2OST (AAAI), Stem (ICLR), HEST-1k and STimage-1K4M (NeurIPS), SpaRED 2024 (MICCAI).
8. No Xenium vs CosMx vs MERSCOPE comparison with an H&E registration method was found. The bioRxiv candidate returned 429.
9. No study compares automated registration QC with manual landmark error for this task. This is the same gap as s06 Gap 1.
