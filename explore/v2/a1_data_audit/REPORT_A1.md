# A1 report: data manifest, provenance and fresh external cohort scout

As of 2026-12-23. Worker A1, Phase A (ICML 2027 and journal extension). Written only under `explore/v2/a1_data_audit/`. No existing `explore/cards`, `explore/results`, `explore/vm`, `explore/paper` or `local/` file was changed. GSE250346 was not touched or proposed. No archive was extracted and no candidate was downloaded.

Files: `manifest.py` (audit script, read-only), `manifest.json` (99 retained sections plus archive and provenance blocks), `gene_overlap.json` (per-gene section and study counts).

## 1. Local assets: what is ready and what is missing

| Item | HEST, 60 sections | External, 39 retained (gate `keep`) |
|---|---|---|
| Cell arrays (`cells`, `counts`, JSON) | complete (60/60) | complete (39/39) |
| Encoder embeddings (512-d, per stored cell) | 8 encoders for all 60: uni2h_56, uni2h_112, phikon_56, phikon_112, virchow2_56, dinov2l_56, hopt1_56, midnight_56 | `uni2h_56` only (39/39). The folder also holds 17 excluded sections |
| H&E crops (`*.56.npy`, `*.112.npy`) | none local (checked `local/explore/new` and `local/explore/h11`) | none local |
| Tile arrays (`data/tiles/`, `last_runs.tar`) | none | 39/39 (`uni2h` tile features `data/tilef/`, 8000 × 512) |
| Eligible cells (`inside`) | 20,850,785 | 5,262,090 |
| Cells stored (`sampled`) | 595,086 (2.85%) | 374,507 (7.12%) |
| Dense core stored | 120,000 (2,000 per section) | 78,000 |
| Spread (random) stored | 475,086 | 296,507 |
| Sections with 100% eligible cells cached | 1 (`TENX132`) | 5 (`NE04`–`NE08`) |

All sections together: 969,593 of 26,112,875 eligible cells are cached (3.71%). The other 93 sections have 25.1 M eligible cells that are not cached.

**Full-density recovery.** Six sections are fully cached: `TENX132` and `NE04`–`NE08`. Their `sampled` equals `inside`, which is the rule `sampled = min(inside, 2000 + 8000)`. The other 93 sections need full-density recovery. `prep.py` deletes the raw transcript and H&E files after processing, so recovery means re-downloading the sources. The HEST sources are gated on Hugging Face. The external sources are BioStudies or Zenodo. Re-running cell extraction and crops needs a GPU or CPU machine, the same route used on 22–23 December.

**CPU-ready now.** Every HEST section has all 8 encoders, so HEST analyses on the stored 10,000 cells per section need no recomputation. External sections have `uni2h_56` only. Re-encoding them with another encoder needs the H&E crops, which are not local and need raw H&E re-download.

**Tiles.** `last_runs.tar` holds tile sets for the 39 external sections only. Stored tiles are capped at 8,000 per section (16 sections hit the cap; the rest keep all tissue tiles). Stored tiles cover 0.25 to 1.00 of the tissue tiles. Tissue tiles are 0.15 to 1.00 of the candidate grid tiles. Tile features (`data/tilef/`) have one 512-d row per stored tile. No HEST tiles are in the archive.

**Donors.** 39 sections have no donor ID: 27 HEST (4 `NCBI88x`, 23 `TENX`) and 12 external (`ND01`–`ND08`, `NI01`–`NI04`). The HEST `patient` field is missing; the external manifest has no donor for these sections either.

**Glass slides and H&E sharing (confounders).** Five external glass-slide groups cover 18 of the 39 sections:
- `NI01`–`NI04` (Zenodo 17508360): one H&E file, `Post-Xenium HE_10392-JF/20x_24-709_0020742.ome.tif`, for 4 sections.
- `NH01`, `NH03`, `NH04` (Zenodo 15789780): one H&E file, `0060390.tiff`, for 3 sections. The deposit notes that the two image files are swapped.
- `GSE311609` (`NSCLC_5k` ndpi): 3 sections.
- `0041183.ome.tif.gz`: 5 sections.
- `0041181.ome.tif.gz`: 3 sections.

Among the 182 section-pair files in `w/pairs/` (one per target/source pair), 48 are flagged same-slide. HEST H&E identity is not stored locally, so HEST slide sharing cannot be assessed from these files.

**Merged units.** Using the `stats.units()` rule (10x datasets of one organ count as one unit), HEST has 15 units and external has 8. The 10x organ merge puts 18 HEST sections in "FFPE Human Breast using the Entire Sample Area" alone.

**Provenance.** `explore/vm/new_manifest.json` (SHA-256 `0cac2017…bc8`) matches `gate.json` and `local/explore/new/manifest.json`. No sealed study (GSE250346 or distal lung remodelling) appears among the 99 retained sections.

**Archives (listing only).**
- `last_runs.tar`: 697 files. Groups include `data/gpu` 104, `data/tilef` 39, `data/tiles` 39, `w/rules_hest` 60, `w/sigma_hest` 61, `w/pairs` 182, and `w/h24` / `w/grid` 40 each.
- `method_runs.tgz`: 848 files (`w/e2` 430, `w/pool` 99, `w/sib` 81).
- `scales_runs.tgz`: 220 files (`w/scl/hest` 61 and `w/scl/new` 41 `.npz`, plus logs).

## 2. Gene overlap

| Set | Sections | Genes in all | Union | Per-section range |
|---|---|---|---|---|
| HEST | 60 | 4 (`CD3E`, `CD8A`, `KIT`, `MKI67`) | 6,008 | 280–5,091 |
| External | 39 | 18 | 5,704 | 366–5,099 |
| All | 99 | 2 (`KIT`, `MKI67`) | 6,396 | 280–5,099 |

Gene sets differ across panels, so only a few genes are shared by all sections. In HEST, 773 genes are measured in at least 10 studies. Of the external genes, 18 are in all 39 sections.

## 3. Fresh cohort scout

The scout used web search and web fetch only. Nothing was downloaded. Caveats are listed below the tables.

### 3a. Fresh human Xenium + same-section H&E candidates (not in HEST v1.3 that we know of; not in the 11 study list; not GSE250346)

| Rank | Candidate | Tissue / design | Donors / sections | Same-section H&E | Cell segmentation | Licence / access | Download note |
|---|---|---|---|---|---|---|---|
| 1 | Zenodo 15838935 (Johnson, Dong, Spence, U. Michigan, 2025-07-08; DOI 10.5281/zenodo.15838935) | Human small intestine atlas: 7 fetal (d54–d142) + 1 adult (44 yr). Xenium | not stated; 8 samples | yes: one `Xenium_fetal_Post-Xenium HE.zip` (1.3 GB) | not stated | CC BY 4.0, open | 44.4 GB total. Direct Zenodo download. Development cohort, not disease. Confirm not in HEST |
| 2 | Zenodo 15367950 (Chen, Hartnett, Feng, UTSW, 2025-05-12) | Xenium outputs with `H&E.tiff` and `IHC.tiff`, QuPath project; organ not stated | not stated; likely 1 block | yes: `H&E.tiff` (1.7 GB) | not stated | CC BY 4.0, open | 9.1 GB total. One 6.9 GB `.rar` of unknown content; very small n |
| 3 | Zenodo 18000256 (Cervilla, Porta-Pardo, Jan 2026; DOI 10.5281/zenodo.18000256) | Multi-cancer platform comparison: breast, colorectal, lung, lymphoma, ovarian (title says six). XeniumMT and Xenium5K | not stated | not stated; no image files listed | not stated | CC BY 4.0, open | 46.8 GB. Cannot use unless a same-section H&E file exists. Check the file list first |
| 4 | Zenodo 18281215 (Yin, Jan 2026; "dataset2 of HESpotEx") | Colon: CRC and healthy. Technology conflicts (Xenium label, Visium HD link) | not stated | not stated | not stated | CC BY 4.0, open | 48.4 GB. Verify technology and H&E before use |
| 5 | Zenodo 20511420 (Mulholland-Illingworth, Moore, Oxford, June 2026) | CRC, PTGS2 plasticity study. Xenium | 5 sections; patients not stated | not stated | post-Xenium derived domain files | CC BY 4.0, but files restricted (login required) | Blocked until access is granted |
| 6 | Zenodo 17535647 ("GPP Xenium", Dey, Nov 2025) | 3 ROIs, organ and disease not stated | 3 ROIs | not stated | not stated | CC BY 4.0, open | 5.3 GB. Too little information to plan |
| 7 | Zenodo 18149456 (jazzPanda benchmark data, Jan 2026) | Mixed benchmark: human breast, lung, liver; mouse brain. Xenium, CosMx, MERSCOPE | not stated | not listed | not stated | CC BY 4.0, open | 82.6 GB. A benchmark bundle, not a cohort design |

Excluded or watch-listed:
- GSE243280 (breast TME, Xenium + post-Xenium H&E, 2023; the Nature Communications 2023 study s41467-023-43458-x): HEST already has this study as `NCBI783`–`785` and `TENX147`–`149` (title match in the local JSON). Treated as a duplicate. The GSE-to-HEST mapping itself is not verified.
- Zenodo 15849955 (EGF tHIO, Xenium + H&E): organoid, not patient tissue. Excluded.
- SAHA (bioRxiv 10.1101/2025.06.16.658716): more than 100 donors, but CosMx + Xenium. Its data links say "to be updated upon acceptance". Not downloadable now. Watch-list.
- bioRxiv 10.1101/2024.12.03.626669 (H&E then Xenium on primary patient specimens, Dec 2024): no accession found. Watch-list.
- 10x vendor demos (single-donor renal carcinoma 2025-09-25, lung post-Xenium technote): excluded under the vendor-demo rule.
- GSE310392 (liver senescence Xenium): mouse. Excluded.

### 3b. Second platform: Visium HD and Visium + H&E, human, multi-donor

| Rank | Candidate | Tissue / design | Donors | Image | Licence / access | Download note |
|---|---|---|---|---|---|---|
| 1 | Zenodo 17730701 (Yakubovsky, Itzkovitz, Weizmann; v6, 2025-11-27; DOI 10.5281/zenodo.17730701) | Healthy liver (8 live donors, "M") + liver pathology with adjacent normal (8, "P"). 16 human Visium samples; Visium HD (8 µm bins) for M1, M2, M6 | 16 | `tissue_hires_image` per Visium sample; H&E status not verified | CC BY 4.0 on record. An earlier record (14795740) said the Visium HD cloupe files are restricted, behind a request form | 45.0 GB (`Visium.zip` 30.5 GB, `VisiumHD.zip` 6.0 GB, `snRNAseq` 8.5 GB). Confirm HD file access before planning |
| 2 | GEO GSE311383 (VisiumHD, human liver, 3 healthy donors; published 2026-04-17; GPL34281; PMID 42342734) | Healthy liver, 3 donors, GSM9324328–30 | 3 | not stated | not stated | GEO page blocked by bot check. Overlap with candidate 1 (healthy liver, VisiumHD) is possible; confirm donor identity before use |
| 3 | Zenodo 14748859 (ENACT supplement, Apr 2025) | 10x CRC Visium HD, tonsil, lung FFPE. Single donors | 1 each | not stated | record-level | Low: probably 10x demos and HEST overlap |
| — | 10x Visium HD single-donor pages (pancreas 2025-07-24, colon sigmoid 2025-07-03, TA, tonsil, heart) | Vendor demos | 1 each | H&E shipped by vendor | CC BY 4.0 | Excluded (vendor demo). Likely already in HEST v1.2 (27 Visium HD added) |

HEST-1k v1.3 Visium studies: not resolved. The metadata file `HEST_v1_3_0.csv` is on a gated Hugging Face page. Reading it needs a licence acceptance, which AGENTS.md rules out without the user's approval. This is the main open gap for de-duplicating Visium candidates against HEST.

## 4. Confounders for any fresh cohort

1. Donor identity. Several candidates (Zenodo 15838935, 18000256, 18281215, 20511420) do not state donor counts or give only section labels. Use donor-level grouping before any split.
2. Glass slide. Zenodo deposits often include one H&E file for several sections (as with `NH` and `NI` above). Group by slide before any train/test split.
3. HEST overlap. 2025 and 2026 deposits may already be in HEST v1.3. A check against the gated CSV is needed.
4. Development and organoid cohorts. Zenodo 15838935 is fetal tissue, a distribution shift from adult disease cohorts.
5. Liver Visium HD: GSE311383 may duplicate Zenodo 17730701.

## 5. Asset gaps

- Full-density recovery: 93 sections (25.1 M eligible cells) need raw re-download and re-extraction. Only the six sections listed above are fully cached.
- H&E crops: not local for any section. Other encoders on externals need H&E re-download and cropping.
- Donor IDs: missing for 27 HEST and 12 external sections.
- Tiles: HEST has none locally.

## 6. Caveats and what was not done

- GEO was blocked (bot check), so GSE311383 is from OmicsDI metadata only. BioStudies, HuBMAP and Broad Single Cell Portal were not searched in depth.
- No candidate was downloaded. Sizes come from Zenodo record pages.
- HEST v1.3 membership could not be checked (gated CSV).
- Web fetches were read in full where the page loaded; claims about H&E and donors are "not stated" when the page did not say.
- For Phase B, none of the candidates has been touched by H19–H24. The H&E and donor checks above still need to happen before any lock.

## 7. Recommended next steps

1. User decision: accept the HEST gated licence so `HEST_v1_3_0.csv` can be read, to de-duplicate HEST against the candidates.
2. Check Zenodo 15838935 and 18000256 file lists for H&E and donor metadata (open records, no download needed).
3. Confirm access to Zenodo 17730701 Visium HD files, and check whether GSE311383 shares donors with it.
