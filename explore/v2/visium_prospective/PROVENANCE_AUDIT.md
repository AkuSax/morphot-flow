# Priority 2 provenance and overlap audit: three staged Visium / Visium HD cohorts

Date 24 December 2026 (revised after the Astra 6.3 review; P2-v1.1). **The provenance audit proper was metadata only.** No count matrix was opened, no model was run and nothing was committed. The pre-freeze image / metadata gates of PROTOCOL §3 were run afterwards on the ephemeral VM `morphot-p2gate-cpu` (images, positions, scalefactors and feature names only; the VM was deleted); their outcome is [gates_results.json](gates_results.json). Machine-readable twin: [provenance.json](provenance.json), rebuilt by [build_provenance.py](build_provenance.py), checked by [test_provenance.py](test_provenance.py) (see `test_provenance.py`; zero skips allowed). Protocol that consumes this audit: [PROTOCOL.md](PROTOCOL.md).

What was read: the three staging manifests; the five GEO series matrices and the GEO `filelist.txt` of GSE359140 (copied from the staged `geo/` prefix, a few KB each, SHA-256 equal to the manifest); the Zenodo record JSONs of 21842070 and 24721402; `HEST_v1_1_0.csv` (the copy shipped in the MoLF repo) and the local `HEST_v1_3_0.csv`; the eight MoLF split files; the A1 manifest; `visium_supply.json`; the two scouts. The copies live in `geo_metadata/` and `ref/` so the tests are self-contained.

## 1. Verdict

| | Lung FFPE (GSE273378) | SIMPlex breast/prostate (GSE359140) | Liver Visium HD (Zenodo 24721402) |
|---|---|---|---|
| Accession / publication overlap with HEST v1.1.0, v1.3.0, MoLF splits, Partition D/E, H19 secondary, sealed GSE250346 | **none** | **none** | **none** |
| Donors / sections | 14 / 16 (13 / 15 pass the authors' QC) | 12 / 15 human spatial | 3 / 3 primary (4 capture units) |
| Inference-eligible (≥ 8 independent donors) | **yes** (13) | **yes for the 11 CytAssist sections (10 donors); no for the 4 HD sections (4 donors)** | **no** (descriptive only) |
| Blocking item before freeze (status after the P2-v1.1 gates, §6) | scale conflict **resolved: 0.5025 µm/px**; the two `flipped` TIFFs need no transform, three others need a flip | mpp **resolved per section**; 3 of 15 sections needed the frame recovered from `alignment.json` (R1, done pre-freeze); only 8 µm HD bins | M2 rule fixed (standalone primary); bin-size field inconsistent but harmless |

Donor-level overlap with the Xenium partitions cannot be proven absent from metadata (donors are de-identified); what is verified is zero overlap of accessions, GSM/sample ids, titles, DOIs, authors and BioProject. That is the standard the earlier partitions were held to.

## 2. Per-cohort facts

### 2.1 `visium_ffpe_lung_gse273378` (GSE273378 + Zenodo 21842070)

- Title: *Vascular invasion-associated gene expression is detectable in pre-surgical biopsies of stage I lung adenocarcinoma [Spatial Transcriptomics]*; Steiner et al., *Nature Communications* 2026, DOI 10.1038/s41467-026-70600-2, PMID 41876493 (from the Zenodo record).
- Platform: 10x Visium FFPE, 55 µm spots on a 100 µm pitch. Site LHMC. All 16 samples are labelled "validation cohort".
- **Counts (re-derived from the manifest): 16 sections, 14 donors, 16 blocks, 4 physical slides (SNV10N16-321…324, four capture areas each), 16 full-resolution TIFFs, 160 tar members.**
- Donors with two sections: **21448** (blocks 21448_1 on slide 323-C, 21448_2 on 322-B) and **30868** (30868_1 on 322-A, 30868_2 on 324-D). Every section is its own block; the donor is the cluster.
- **Donor-slide components: two.** Slides 322, 323, 324 are joined through donors 21448 and 30868 into one component of 12 sections and 10 donors; slide 321 is a second component (4 sections, 4 donors in the full deposit; **3 sections and 3 donors after excluding the QC-failed donor 9475**, so the confirmatory components are 3 and 10). Resampling over slide-blocks is therefore useless (2 blocks); the donor is the inferential unit and slide components are used only for a leave-one-component-out sensitivity.
- License: Zenodo record CC-BY-4.0 (verified from the record); GEO has no explicit license field in the staged metadata.
- Sample-level caveats:
  - `LM_SD_6` (GSM8427435, donor 9475, slide 321-B): the authors' `passed qc` is FALSE. It is that donor's only section, so the QC-passing set is 15 sections / 13 donors. Its TIFF is the only RGBA file (4 samples per pixel).
  - Two **flipped** TIFFs: `V10N16-321_D1_flipped.tif` (GSM8427437) and `V10N16-322_A1_flipped.tif` (GSM8427428). Both are single-page, no pyramid, 72-dpi placeholder resolution tags. Orientation against Space Ranger coordinates is unverified.
  - **Scale conflict (resolved by gate G1, see §6).** `scalefactors` imply 0.4258–0.4264 µm/px (55 µm ÷ spot diameter in pixels), all 16 within 0.13%. The Aperio header of every TIFF says 0.5036 µm/px, 18% larger. The pitch rule is `mpp = physical pitch in µm ÷ measured pitch in pixels` (100 / px for native Visium), **not** pixels ÷ µm.
  - Sequence batch 1 holds only the four `1216` samples (donors 30868_1, 11980, 13034, 22809).

### 2.2 `visium_hd_breast_prostate_gse359140` (GSE359140, "SIMPlex")

- Title: *Highly resolved tumor architecture via matched spatial and nucleus transcriptomics from a single tissue section*; BioProject PRJNA1576438. No article DOI or PMID in the staged metadata.
- **Counts: 30 GSM in the series = 15 human spatial + 2 mouse brain Visium + 13 snRNA (Flex) libraries.** Human spatial = 11 Visium CytAssist 55 µm (10 breast donors) + 4 Visium HD (breast patient4, patient5; prostate pt10, pt20). **12 human donors (10 breast, 2 prostate).** 158 tar members; 15 human `HE.tif.gz` + 15 CytAssist `tif.gz`; the mouse samples have `HE.jpg`. Visium HD is deposited as **8 µm square bins only** (no 2 µm, no 16 µm).
- **Donor sharing across spatial sections (this is the part to read twice):**
  - `patient4`: CytAssist (GSM10279694) and HD (GSM10279702).
  - `patient5`: CytAssist (GSM10279695) and HD (GSM10279703).
  - `patient10`: two fresh-frozen CytAssist sections (GSM10279700, GSM10279701).
  - These are the only donors with more than one spatial section. **`patient6` is not one of them**: it has a single spatial section (GSM10279696). It appears in `snBC03`, `snBC04` (pooled with patient4 and patient5) and `snBC11` (`patient6_ctrl_3x`), all snRNA libraries.
  - `patient10` (breast, fresh frozen) and `pt10` (prostate, FFPE) are namespaced `BC:` and `PC:` and treated as different people; metadata cannot prove it.
- **Mixtures and controls.** `snBC01/03/04/06` and `snPC01` pool several patients by probe barcode; `patient4_ctrl` and `patient6_ctrl_3x` are control snRNA libraries; `snBC07` is `patient10_technical1/2`. None is a spatial sample and none is a P2 input. Their only use is a conservative-block sensitivity: donors pooled in one library are merged, giving 6 blocks ({1,2}, {3}, {4,5,6}, {7,8,9}, {10}, {pt10,pt20}).
- SIMPlex means each section was profiled spatially and then the same section was used for nuclei. The H&E is from before the CytAssist transfer.
- Section-to-glass-slide assignment is not in the metadata, so slide blocks cannot be built. Donor is the only verified cluster.
- Human spatial samples are spread over three GEO platform records (GPL24676, GPL34281, GPL30173; mouse GPL24247). What the split means is not stated in the metadata, so it is kept per sample as a possible batch label and not interpreted.
- mpp: **not in the manifest.** The scout reported 0.3472 (CytAssist) and 0.4425 (HD) from per-sample scalefactors inside the 27 GB `RAW.tar`; the spot-diameter values are re-derived from the pitch at gate G1 (§6).
- License: no license field in the staged GEO metadata. Usage terms are recorded in PROTOCOL §10 and `provenance.json` (`license.usage_terms`): NCBI/GEO standard data-use policy, submitter KTH Royal Institute of Technology, controlled-access twin of six breast Visium libraries at EGA EGAD00001016794 (not used), citation of GSE359140 / PRJNA1576438, no redistribution of raw images or matrices.

### 2.3 `visium_hd_liver_zenodo24721402` (Zenodo 24721402, `VisiumHD.zip` only)

- Title: *A spatial transcriptomics atlas of live donors reveals unique zonation patterns in the healthy human liver*; Yakubovsky, Itzkovitz, Novoselsky. DOI 10.5281/zenodo.24721402, concept DOI 10.5281/zenodo.14276368, **record version v10, published 2026-12-01** (the scout cites v7 and 17730701; the staged record is v10). License CC-BY-4.0 (verified from the record). No article DOI in the record.
- Platform: Visium HD, 2 µm and 8 µm bins deposited (no 16 µm). 51 files in the zip, **9 TIFFs**.
- **Donors and units: 3 healthy live donors (M1 female 57, M2 male 32, M6 male 27); 3 primary sections; 4 capture units.** The `M6_M2` folder is one capture that holds M2 and M6 tissue, with a `M6 only` crop and `M6_bins_*.csv`; `visiumHD_data_M2_M6.h5ad` is a joint object. **M2 is therefore present twice** (own folder `M2`, and inside `M6_M2`). Whether the two are different sections or one section processed twice cannot be settled from a tissue mask; **the standalone `M2/` section is primary and the M2 tissue of `M6_M2` is a secondary sensitivity (PROTOCOL §1).**
- **Donor-slide components: {M1} and {M2, M6}** (shared capture).
- Caveats: `bin_size_um` in the scalefactors is inconsistent (M1 says 8, M2 and M6_M2 say 2); mpp is consistent (0.3204–0.3220 µm/px, 0.5% spread). TIFF resolution tags are unusable for M1 and M6_M2 (unit NONE) and 0.85% off scalefactors for M2. The record has 8 healthy donors and 9 patients in Visium v1/v2 (hires PNG only; that zip was skipped at staging). GSE311383 (another liver Visium HD) is judged distinct by the scout through PMID 42342734; not re-checked here.
- The concept record 14276368 is older than v10 (its id is of late 2024), so earlier versions may have been public for two years. This matters for any third-party training corpus dated 2025.

## 3. Overlap audit

All text searches were case-insensitive over every column of the HEST tables. Search terms: each accession, Zenodo id, concept id, older record id (17730701), BioProject, DOI, PMID, first-author and PI surnames, title keywords, `V10N16`, `LM_SD_`, `SIMPlex`, and every GSM id.

| Axis | Check | Result | Status |
|---|---|---|---|
| (a1) HEST v1.1.0 (1,229 rows) | text search, title similarity (max token Jaccard 0.28 vs. best HEST title) | **0 hits** for any identifier | verified |
| (a2) HEST v1.3.0 (1,276 rows) | same | **0 hits** | verified |
| (a3) `visium_supply.json` (30 studies, 388 sections) | title similarity | max 0.278 | verified |
| (a4) Partition D (60 HEST Xenium) | A1 manifest text; also different assay | 0 hits | verified |
| (b1) Partition E (8 Xenium studies) | A1 manifest text; accession lists of scouts | 0 hits; sibling Visium/HD/Xenium accessions of GSE351850 (GSE351843, GSE351849, GSE350571, S-BIAD3080) are different accessions and are not staged | verified for accessions; **donor-level unverifiable** |
| (b2) H19 secondary (GSE319940, S-BIAD2339, GSE300147 excluded sections, S-BIAD1600, GSE276934) | accession lists | 0 hits | verified |
| (c) MoLF pretraining | all 8 split files (385/96/23/8 and 380/96/28/8 samples) are subsets of the HEST v1.1.0 table; none of the staged identifiers is in that table | **zero overlap** | verified |
| (d1) STPath, HEST-1k half | same HEST tables | zero overlap | verified |
| (d2) STPath, **STImage-1K4M half** | the STImage source-publication list (`stimage_overlap_samples.json`) is not available locally | the corpus was compiled in 2024 (from memory, not re-checked); GSE359140, Zenodo 21842070 and Zenodo 24721402 v10 are 2026 releases; the GSE273378 accession number and the liver concept record id suggest 2024 submissions, but the scout dates their public release to 2026 (GSE273378) and the liver v10 to December 2026 | **UNVERIFIED** |
| (e1) DeepSpot-M (15 Visium cohorts) | cohort list not available locally; weights are manually gated | HEST-1k overlap is verified (zero); the 15-cohort list is not | **UNVERIFIED** |
| (e2) Sealed GSE250346 | HEST rows with that accession: 20 in v1.1.0 and v1.3.0; no staged cohort cites it | not touched | verified |

What stays unverified, and why it matters:
- **STImage-1K4M**: STPath is an optional arm. It stays blocked until someone reads the STImage publication list and the STPath release notes, and writes the outcome into the protocol before any score exists.
- **DeepSpot-M**: not an arm in this protocol.
- **Donor identity across institutions**: unknowable from de-identified metadata. Claims are limited to "no shared accession, publication or sample id".
- Image fingerprints (the second check Astra asked for) were not computed; that needs pixels. It is deferred to the freeze step as an optional perceptual-hash comparison against HEST thumbnails.

### 3.1 A finding that matters for the sealed lung cohort

MoLF's train and validation lists contain **19 of the 20 GSE250346 sections** (15 train and 4 validation in split 0; 15 and 4 in split 1). The sealed lung Xenium cohort can never be a clean MoLF test set, in addition to being sealed. It has no bearing on the three staged cohorts.

## 4. Corrections to earlier statements

- Scout: Zenodo 24721402 "v7, supersedes 17730701". The staged record is **v10**.
- Scout: liver mpp "unverified". Scalefactors give 0.3204–0.3220 µm/px.
- DATA_STORAGE and scout say "12 patients" for GSE359140. True for human donors, but the series also holds mouse brain and 13 snRNA libraries, and **only 4 of 15 human sections are Visium HD**.
- The task text suggests shared donors `patient4/5/6/10`. Verified: **4, 5 and 10** share spatial sections; **6 shares only snRNA pools**.

## 5. Items that were open and how they closed (P2-v1.1)

1. Lung scale conflict and the two flipped TIFFs: **closed**, §6.
2. GSE359140 mpp per section and image ownership: **closed**, §6 (three sections have no verifiable frame).
3. M6_M2: the M2 tissue of `M6_M2` is not the same tissue shape as the standalone M2 (IoU 0.60); the standalone M2 is primary, the M2 tissue of `M6_M2` secondary. **Closed by rule.**
4. GSE359140 license wording: **closed**, PROTOCOL §10 (no license field in GEO; NCBI/GEO standard terms; EGA twin not used).
5. STImage-1K4M publication list: still open and only needed for the optional STPath arm A5.

## 6. Gate results (images, positions, scalefactors and feature names; no counts)

Run on the ephemeral VM `morphot-p2gate-cpu` by `gates_vm.py`, assembled by `build_gates_results.py`; raw output in `gates_raw/`. Correct scale formula: `mpp = physical pitch µm / measured pitch px` (100 / px native Visium, 8 / px HD, 55 / `spot_diameter_fullres` as a cross-check); the earlier text of this audit wrote the reciprocal.

- **Lung: 0.5025 µm/px** from the 100 µm lattice (16 sections, range 0.5021–0.5027), equal to the Aperio header 0.5036 (0.22%); the 0.4262 of the scalefactors is not the pixel size. The two `*_flipped.tif` files are already in the Space Ranger frame (identity); three other files (GSM8427431, GSM8427432, GSM8427436) need a horizontal flip.
- **GSE359140:** the deposited `HE.tif` owns the Space Ranger coordinates in 11 of 15 sections (a twelfth, HD patient4, has the right dimensions but a weak image match); the CytAssist image never does; patient3, patient5 (CytAssist) and patient6 have a deposited `HE.tif` that is a 2× downsampled crop (0.3445 µm/px) of the Space Ranger frame; the frame is recovered from `alignment.json` (PROTOCOL §3.1, R1, NCC 0.94 / 0.97 / 0.95). mpp 0.441–0.443 (FFPE CytAssist, patient4/5 HD), 0.348 (fresh-frozen patient10), 0.502 (prostate), 0.344–0.345 in `HE.tif` pixels for the three recovered sections (0.172 in the full-resolution frame). The scout numbers 0.3472 / 0.4425 were spot-diameter values.
- **Liver:** 0.3204–0.3219 µm/px; M6 crop mapping exact (`crop_px = full_px − (10,232, 19,884)`).
- **Genes:** G\* = 1,357 (L), 1,364 (B-V, B-HD, H).
- Details and per-section values: [PROTOCOL.md §3.1](PROTOCOL.md), [gates_summary.md](gates_summary.md), [gates_results.json](gates_results.json).
