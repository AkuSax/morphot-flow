# reconstruction-s01 · GSE250346 reconstruction feasibility

Run date 2026-12-18. Scratch evidence: `local/phase2/reconstruction-s01/` (index with
sha256 in `evidence_index.json`). This report contains no real sample, donor or
GEO sample accession identifiers. Those stay in scratch only. Evidence class tags are
written as [measured], [documented], [inferred], [assumption] and [proposed].

## Question

Can GSE250346 (Vannan et al., Nat Genet 2025, Xenium lung) support a reproducible
image-to-expression benchmark? Should it be the primary source or a fallback to
theislab/CAMEO-Lung?

## Evidence inventory

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | GEO family SOFT (10 KB, 2026-10-13 build) | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/soft/GSE250346_family.soft.gz | measured (`parse_soft.py` → `samples_parsed.json`) | 45 samples. Per-sample age, sex, ethnicity, tobacco, status, TMA, run, punch size and clinical diagnosis. No donor or patient field. |
| E2 | GEO supplementary listing and `filelist.txt` (18 KB) | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/ | measured (`analyze_filelist.py` → `per_gsm_sizes.json`) | Per-sample and bundled files with byte sizes. See the inventory table. |
| E3 | GEO `GSE250346_RDS_README.txt` (5.1 KB) | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_RDS_README.txt | documented | File semantics. The README states that "343 unique gene IDs should remain" after removing control features at qv ≥ 20. It documents a 35-gene label swap corrected before publication and notes that TMA5 files have a different format. It also says one series-level bundle merges three samples. |
| E4 | Nat Genet 2025 full text (PMC11906353, CC BY) | https://doi.org/10.1038/s41588-025-02080-x (Methods: "Postrun histology", "Image registration", "Annotation of histological features", "Gene panel design", "Cell segmentation") | documented | H&E was stained on the same section after the Xenium run (Aperio CS2, ×20). H&E was registered to DAPI with BigWarp thin-plate spline (~200 landmarks per pair). Annotations were scaled at 0.2125 µm/pixel. The panel has 343 genes, 246 from base panel "PD_277" and 97 custom. TMA1–4 used Xenium analysis 1.1.0.2 and TMA5 used 2.0.0.10. |
| E5 | Supplementary Tables 1–19 (xlsx, 4.8 MB) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02080-x/MediaObjects/41588_2025_2080_MOESM5_ESM.xlsx | measured (`xlsx_read.py`, sha256 44dee8a8…) | Table 1 has 35 donor rows, with diagnosis, TMA and a pairing category, but no sample column. Table 6 has 45 sample names, equal to the GEO file-name sample tokens (45/45 exact). Table 8 lists 343 unique gene names. |
| E6 | LungMAP experiment page | https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411 (fetched 2026-12-18) | measured (`lungmap_sample_rows.json`) | The table has Sample, Donor and GEO Sample columns: 24 rows, 24 distinct GEO samples (all TMA1–4), 19 donors. Donor values equal Supplementary Table 1 IDs in 24/24 rows. Sample labels use pre-publication names (23 distinct labels). |
| E7 | Authors' code, commit 99da8d1 | https://github.com/Banovich-Lab/Spatial_PF/blob/99da8d1954e0c2680f0b87a672ac5eda9f438178/preprocessing_and_celltype_annotation.R (L353–389); `partition_cells_xenium.py` (same commit) | documented | The code sets `patient` by deleting suffix letters from sample names. The merged three-sample region is split by centroid thresholds. Annotation scripts take a per-sample pixel origin (`x_origin`, `y_origin`, blank in the repo) and 0.2125 µm/px. |
| E8 | Registered H&E TIFF headers (first 64 KiB range, 3 samples) | GEO per-sample `*_registered_HE.tif.gz` | measured (`tiff_header_probe.py` → `he_header_tags_*.json`) | Files are ImageJ-written, uncompressed RGB, 8-bit, with a single strip. Resolution is 4.705882 px/µm, i.e. 0.2125 µm/px. There are no GeoTIFF or offset tags. Sizes ranged from 14301×12477 to 28462×33048 px. |
| E9 | `transcripts.csv.gz` headers (first 64 KiB, 2 samples) | GEO per-sample `*_transcripts.csv.gz` | measured (`gz_head_probe.py`) | TMA1–4 columns: transcript_id, cell_id, overlaps_nucleus, feature_name, x/y/z_location (µm), qv, fov_name, nucleus_distance. The first rows have x ≈ 4–250 µm (per-sample frame). TMA5 adds sample, old_sample_name and codeword_index, and its y ≈ 17,000 µm (slide frame). |
| E10 | Per-sample Xenium bundle (first 1 MiB range) | GEO per-sample `*_output-XETG*.tar.gz` | measured | The tar root is a Xenium Ranger run directory (`XENIUM_RANGER_CS/EXPAND_NUCLEI`, `INSITU_COUNTER_CS`). `cells.csv.gz` and `experiment.xenium` are not reachable without the full download. |
| E11 | HTTP HEAD on key files | GEO FTP over HTTPS | measured (`head_checks.txt`) | HTTP 200 with no credentials, and `Accept-Ranges: bytes`. Seurat RDS is 1,014,335,925 B, TMA5 bundle 47,808,535,828 B, annotations tar 28,290,702 B. |
| E12 | Zenodo records | https://doi.org/10.5281/zenodo.14538392 | documented | A code snapshot only (468 KB zip). The second cited DOI (10.5281/zenodo.11562577) is rapids_singlecell, not data. |
| E13 | CAMEO-Lung card as summarised in `phase2/data/README.md` | https://huggingface.co/datasets/theislab/CAMEO-Lung/blob/5cfbe431d628efa1086b680627bea5b9913530c8/README.md | documented (via repo doc) | UNI, 1,024 features. spot_gexp is [1,343]. 71,309 patches from 23 samples and 19 patients. The card does not establish the encoder checkpoint or the preprocessing. |

## Assessment

### File inventory

All files are public on GEO without credentials (E11). Sizes are compressed bytes from `filelist.txt` (E2) [measured].

| Kind | Granularity | Format | Count | Size range (sum) | Needed for benchmark |
|---|---|---|---|---|---|
| Transcripts | per sample | `.csv.gz`, µm coords, cell_id, qv | 45/45 | 37 MB – 1.17 GB (14.1 GB) | yes (RNA) |
| Registered H&E | per sample | `.tif.gz` (one `.tiff.gz`), 0.2125 µm/px | 42/45 (3 TMA5 samples lack H&E) | 106 MB – 1.04 GB (16.6 GB) | yes (image) |
| GraphSAGE embeddings + node meta | per sample | `.npy.gz` [transcripts × 50], `.csv.gz` | 45 / 44 | 0.18–4.0 GB (55.5 GB) / 9.6 GB | no (RNA-derived; never use as X) |
| Xenium bundle | per sample (TMA1–4) | Xenium Ranger dir `.tar.gz` | 25 + one 3-sample series-level bundle (6.1 GB) | 0.93–8.6 GB (80.0 GB) | optional (cells, boundaries, DAPI) |
| TMA5 bundle | series-level, 17 samples | `.tar.gz` | 1 | 47.8 GB | optional |
| Seurat object (corrected) | series-level | `.rds` | 1 | 1.01 GB | optional (nuclei counts, cell types, centroids) |
| Whole-slide TMA H&E | series-level, 5 TMAs | `.svs.tiff.gz` | 5 | 50–211 MB | no (unregistered; "powerpoint" sample map named in README is absent from listing) |
| Pathology annotations | series-level | `.tar.gz` (geojson + cell csv) | 1 | 28 MB | optional (patch labels) |
| RAW tar | series-level | everything per sample | 1 | 175.7 GB | no |
| Overlap removal lists | series-level, 1 sample | `.csv.gz` | 2 | 109 B, 2.1 KB | yes for that sample |

There are no LungMAP-hosted data files. Its page links 24 viewer JSON configs only [measured, E6]. Zenodo holds code only [documented, E12]. No 10x-hosted copy was found.

### Answers to the brief

1. **Inventory.** See the table. Per-sample transcripts and registered H&E are separate files. A minimal benchmark therefore needs about 30.3 GB for all 42 H&E samples and 18.6 GB for the 24 documented samples. Bundles are not needed [measured].
2. **Named features.** The panel's 343 names are published as a set in Supplementary Table 8 [documented, E5]. `check_features` passes on it: 343 unique, no case-fold collisions, no control names. The sorted-list sha256 is `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158` [measured]. No source publishes a stable order. A reconstruction defines its own order, for example sorted, and hashes it [inferred]. The base panel name differs between GEO (PD_336) and the paper (PD_277) [documented, E1/E4]. That difference does not affect names. Files dated 2025 carry the corrected gene labels. Any copy built from pre-publication files has 35 swapped labels [documented, E3].
3. **Samples and donors.** GEO has 45 samples and no donor field [measured, E1]. Supplementary Table 1 has 35 donors but no sample column [measured, E5]. LungMAP documents 24 samples → 19 donors, all on TMA1–4 [measured, E6]. The other 21 links (4 on TMA1–4, 17 on TMA5) can only be inferred. A donor-ID prefix match agrees with sex, age, diagnosis, tobacco, ethnicity, TMA and the pairing category for 45/45 samples. It gives 35 donors with 26×1, 8×2 and 1×3 samples per donor [measured, `crosswalk.py`]. The authors' own code derives patients from names [documented, E7]. Mapping status: `documented` for 24, `inferred` for 21. Diagnoses by donor (inferred links) are IPF 12, control 9, other ILD 14 [measured]. Among samples with H&E, there are 11 IPF and 8 control donors. The documented subset has 7 IPF and 6 control donors [measured].
4. **Registration.** H&E comes from the same section, stained after the Xenium run. It was warped into DAPI morphology space with a non-affine thin-plate spline [documented, E4]. The landmark files and warp fields are not published [measured: absent from E2/E7/E12]. The registered TIFF scale equals Xenium morphology pixels (0.2125 µm/px) [measured, E8]. TMA1–4 transcripts use a per-sample frame near zero, so H&E pixel (0,0) probably equals µm (0,0) [inferred]. TMA5 transcripts use slide coordinates, and the cropped H&E needs an unpublished per-sample origin [inferred from E7/E8/E9].
5. **Transform metadata per sample.** None is published as a file. TMA1–4 needs only the scale, which is known, plus the origin, which is probably zero and must be tested. TMA5 needs an origin to be estimated, for example by maximising the overlap between nuclear-transcript density and haematoxylin density [proposed].
6. **Subset and smallest samples.** The documented 24-sample TMA1–4 subset is the reproducible core. It has per-sample frames, documented donors and H&E for all 24 [measured]. The smallest sample is a 3 mm control core on TMA2: 73.0 MB transcripts and 106.4 MB H&E, 14301×12477 px [measured]. The next four are also controls of 0.30–0.39 GB each [measured].
7. **Comparison with CAMEO-Lung.** See the comparison below.

### Comparison with CAMEO-Lung

| Property | GSE250346 reconstruction | CAMEO-Lung (E13) |
|---|---|---|
| Samples / donors | 45 / 35 (24 / 19 documented) | 23 / 19 |
| Named features and order | 343 names published; we fix order and hash it | [1,343], order unresolved |
| Gene-label correction | guaranteed (2025 files) | unknown [inferred risk] |
| Cell level | transcripts, nuclei, cell types, 27 annotated histology features | patch level only |
| Patching / encoder | under our control | fixed by release; checkpoint not established |
| Diagnoses | per-sample in GEO, per-donor in Supp Table 1 | via release manifest |
| Cost | ~19–30 GB download, encoder compute | already patched |

CAMEO-Lung's 23 samples and 19 patients probably correspond to the LungMAP-documented TMA1–4 subset of 24 samples and 19 donors [inferred, low–medium]. If so, the reconstruction adds 16 donors only through inferred links and the TMA5 origin work.

### Split feasibility under phase2/EXPERIMENT.md

Restricting to IPF and control donors with H&E:

- **Documented 24 samples (7 IPF, 6 control).** Reserving 2+2 final and 2+2 development leaves 3 IPF and 2 control. That allows only 3 distinct balanced 4-patient draws, short of the 5 required [measured counts; inferred split arithmetic].
- **All with H&E (11 IPF, 8 control; 21 donors on inferred links).** The pool after the same reservation is 7 IPF and 4 control. That allows 126 balanced draws but only one control set for an 8-patient arm [inferred].

### Smallest single-sample reconstruction test [proposed]

**Inputs:**
- The smallest documented sample: its `transcripts.csv.gz` (73.0 MB) and `registered_HE.tiff.gz` (106.4 MB). Downloading them exceeds this milestone's 25 MB limit and needs coordinator approval.
- Supplementary Table 8 (panel set) and the LungMAP donor link (both in scratch).

**Steps:**
1. Record the sha256 of both downloads.
2. Stream the transcripts. Keep qv ≥ 20 and drop NegControl, Unassigned and Blank features. Require `check_features(names, 343, table8)` to pass. Fix the panel order to sorted.
3. Read the H&E header, with pixel size 0.2125 µm and origin (0,0) as the hypothesis. Bin nuclear transcripts and haematoxylin optical density onto a 4 µm grid. Cross-correlate them over shifts of ±40 µm in 2 µm steps.
4. Tile the H&E on a lattice of 256 px (54.4 µm, an [assumption]). Keep tiles that are ≥ 50% tissue using an image-only mask. Form row IDs with `patch_row_ids`.
5. Count with `aggregate_transcripts` under the half-open boundary rule.
6. Embed the tiles with a placeholder image feature, such as per-channel mean and std. A frozen encoder comes later.
7. Build the batch with `to_rows`, then `make_batch` using the documented donor. Run `check_samples` first.
8. Run the whole pipeline twice.

**Pass criteria:**
- Panel: 343 unique names that equal Table 8.
- Coverage: ≥ 99% of filtered transcripts fall inside the H&E extent.
- Registration: the correlation peak lies within ±4 µm of zero shift on both axes. As a cross-check, ≥ 10 manual nucleus landmarks pass `check_alignment` at a 5 µm tolerance.
- Counts: patch sums plus unassigned equal the filtered transcript count exactly.
- Batch: `make_batch` succeeds.
- Reproducibility: the two runs give identical sha256 for Y and row_id.
- A failure at any step stops reconstruction for that TMA.

### Resource estimates

| Item | Estimate | Basis |
|---|---|---|
| Download, single test | 0.18 GB | measured sizes |
| Download, 24 documented samples | 18.6 GB (9.6 GB transcripts + 9.0 GB H&E) | measured |
| Download, all 42 with H&E | 30.3 GB; +1.0 GB if RDS is used; bundles not needed | measured |
| Uncompressed H&E | 0.54 GB (test) to 2.8 GB (largest) per sample; 3–5× the gz size (two measured ratios), ~50–80 GB if expanded on disk | measured dims; ratio is an assumption |
| RAM | under 3 GB peak. Single-strip uncompressed TIFFs can be streamed from gzip in row bands (~22 MB per 256-row band at the largest width). Transcripts are read in chunks | inferred |
| Patches | ~2,400 per 3 mm round core, ~3,000 per 3 mm square, ~6,600 per 5 mm round, at 54.4 µm; roughly 110–130k in all. CAMEO's 71,309 for 23 samples is the same order | assumption + arithmetic |
| Embeddings | 1,024 float32 = 4 KB per patch, ~0.5 GB overall | arithmetic |
| CPU | ViT-L/16 at ~60 GFLOP per 224 px patch takes ~0.3–1 s per patch on this CPU-only torch build (torch 2.14.1+cpu [measured]). That is ~10–35 CPU-hours for all patches, or ~1 h for the test sample. Transcript aggregation takes ~1–3 CPU-hours | assumption |
| GPU | any ≥ 8 GB GPU at ~200–500 patches/s: < 15 min plus I/O. No GPU is in this environment [measured: CPU torch] | assumption |

## Utilities and tests

`phase2/feasibility/reconstruction/__init__.py` exposes the following functions. All are offline and use positional arguments. They raise `ValueError` on bad shapes, nonfinite values or bad identifiers.

- `apply_affine(points, matrix)`: 2x3 or affine 3x3. Projective matrices are rejected.
- `pixel_to_um(pixel_size_um, origin_x_um, origin_y_um)`.
- `check_alignment(points_a, points_b, matrix, tol_um)`: returns mean, median, RMSE and max residual, `n_exceeding` and `passed` (max ≤ tol).
- `assign_patches`, `aggregate_patches(cell_xy_um, cell_counts, patch_origin_um, patch_size_um)` and `aggregate_transcripts(xy_um, gene_index, n_genes, ...)`:
  - Boundary rule is half-open: [x0, x0+s) × [y0, y0+s).
  - Origins must lie on one non-overlapping lattice; overlap and duplicate origins are rejected.
  - Outside points get index -1 and are counted.
  - Outputs are int64 counts [P,G] in origin order.
- `check_features(names, expected_count[, reference])`: order-sensitive and sorted sha256, duplicates, case-fold collisions, control probes, set difference.
- `check_samples(sample_to_donor, expected_samples)`: takes a mapping or pairs. Flags missing, unexpected, duplicate and conflicting samples and placeholder donors. It never parses names.
- `patch_row_ids(sample, patch_origin_px, patch_size_px)`: image provenance only.
- `to_rows(sample, row_ids, embeddings, counts)`.

`test_reconstruction.py` has 16 tests on synthetic fixtures. They cover:
- known transforms and inverses recover points;
- a 12 µm misregistration fails at 5 µm;
- edge and corner cells are assigned once;
- patch sums equal cell sums;
- sparse, shuffled patch order is preserved;
- transcript counts equal one-hot cell aggregation;
- overlap and duplicate rejection;
- panel order is preserved and hashed;
- missing, duplicate and conflicting samples are rejected;
- a round trip through the real `phase2.data.make_batch`.

Command: `python -B -W error -m unittest discover -s phase2/feasibility/reconstruction -t . -p "test_*.py"` → 16 tests, 0 failures, about 0.2 s [measured].

## Unresolved dependencies

1. Approval to download 0.18 GB, which exceeds the 25 MB limit, for the single-sample test. After that, 18.6–30.3 GB for the full set (coordinator/user, blocking).
2. An explicit sample→donor table for the 21 samples outside LungMAP. The authors or the Seurat RDS `patient` column could supply it, but the RDS column is itself derived from names (authors, blocking for the TMA5 cohort).
3. Per-sample H&E origins for TMA5 crops, and the landmark files or warp fields for all samples (authors, blocking for TMA5 only; can be estimated [proposed]).
4. The encoder checkpoint and licence. UNI is gated and no licence has been accepted (user, blocking for real embeddings).
5. Whether CAMEO-Lung was built from pre- or post-correction gene labels, and whether its samples match the LungMAP subset (coordinator, with recovery-s01).
6. Independence from the GSE136831 atlas donors (reference-s01). Not assessed here.

## Recommendation

Make GSE250346 the **primary** source for the decision experiment, conditional on the single-sample test passing. Keep CAMEO-Lung as a cross-check and quick fallback.

Reconstruction fixes what CAMEO-Lung leaves open:
- panel order;
- gene-label correction status;
- encoder and patching choices;
- cell-level checks.

It also adds up to 16 donors. Start with the documented 24-sample TMA1–4 subset. Add TMA5 and the inferred links only after a donor table and origins are obtained or validated. Report the split limits stated above.
