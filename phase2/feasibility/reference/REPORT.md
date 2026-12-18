# reference-s02 · GSE136831 as an independent reference for the paired lung benchmark

Status (reference-s02): **complete** for the s02 brief, panel-gene detection in the reference. Section 9 holds the s02 measurements. The s01 content is kept below. Donor independence is still `unknown`, because no crosswalk exists (U1, carried over from s01).

s01 status, kept for the record: the features and diagnoses are compatible, and the atlas metadata is complete.

## Question

Is GSE136831 (IPF Cell Atlas, Adams et al., Sci Adv 2020) a suitable independent reference for the paired benchmark built on the Vannan et al. Xenium cohort (GSE250346, 343 genes)?

s02 adds a second question: how well are the panel genes detected in the atlas count matrix, and what do donor-balanced 100-cell mixtures look like?

## Evidence inventory

All scratch paths are under `local/phase2/reference-s01/`. Measured items come from `scripts/measure.py` (writes `measured.json`), `scripts/run_audit.py` (writes `audit_report.json`) and `scripts/panel_extract.py`. Run them from the repository root with the project Python and `-B`.

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | GEO GSE136831 series and 78 sample records | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831 | documented | Whole-lung dissociates. 10x Genomics 3′ v2 on HiSeq 4000. zUMIs 2.0 / STAR 2.6.0 against GRCh38 Ensembl release 91. Counts are UMIs from intron- and exon-spanning reads, and cells needed >12% intronic reads. HGNC symbols were used only where the 1:1 biomaRt Oct-2018 mapping held. Disease, sex and age are given per sample. |
| E2 | GEO supplementary listing and HEAD | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/ | measured | GeneIDs 323,848 B; cellBarcodes 1,392,307 B; metadata 4,308,752 B; RawCounts_Sparse.mtx.gz 2,150,633,813 B (not fetched); RAW.tar 16 GB (not fetched). |
| E3 | GSE136831 gene, barcode and metadata files | E2 | measured | 45,947 gene rows. The Ensembl IDs are unique and unversioned. The second column holds 30,503 symbols and 15,444 Ensembl fallbacks. There are 312,928 cells, and every metadata field is complete. |
| E4 | Adams et al. 2020 full text (PMC BioC and HTML) | https://pmc.ncbi.nlm.nih.gov/articles/PMC7439502/ | documented | 32 IPF lungs (45 libraries), 18 COPD (24) and 28 control donor lungs (38). "11 of these control lungs were included in another dataset we recently published" (Results ¶1, ref 4 = Raredon et al. 2019). Tissue came from disease explants and unused donor lungs (Fig. 1A). Author contributions: sample collection, procurement and dissociation by Brigham and Women's Hospital authors. Tissue processing was by Yale Pathology Tissue Services (Acknowledgments). The biobanking method cites Chu et al. ERJ 2020, a BWH group. |
| E5 | Vannan et al. 2025 Nat Genet full text | https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/ | documented | Methods "Ethics": PF lungs came from transplant explants at VUMC or Norton Thoracic Institute. Controls were lungs declined for organ donation. There are 35 donors (9 unaffected, 26 PF, 12 IPF) and 45 FFPE TMA cores. The 343 genes are 246 from an early 10x lung base panel ("PD_277") plus 97 custom genes. |
| E6 | GEO GSE250346 sample records | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346 | documented | 45 samples. The hyb protocol describes the base panel as "PD_336", which conflicts with "PD_277" in E5. The custom panel was curated from Habermann et al. 2020 single-cell data (GSE135893). Sample names encode site (VU = Vanderbilt, T = TGen). |
| E7 | Vannan supplementary tables MOESM5 (Supp. Tables 1, 2, 8, 9) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02080-x/MediaObjects/41588_2025_2080_MOESM5_ESM.xlsx | measured | ST8 lists 343 unique gene symbols, used here as the panel. ST9 holds the same 343 under R `make.names` mangling (4 names with `.`). ST1 has 35 donors. ST2 gives cell counts per sample for 47 cell types. |
| E8 | GSE250346 RDS README | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_RDS_README.txt | documented | 35 gene labels were swapped in pre-publication versions and corrected later. 343 genes remain after control probes are removed. The Seurat object holds "expression data for nuclei". |
| E9 | HGNC complete set, quarterly archive 2025-10-07 (sha256 30c2a235…) | https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2025-10-07.txt | measured | Versioned alias and previous-symbol table, plus approved symbol → Ensembl ID. |
| E10 | GEO GSE135893 metadata (Habermann et al. 2020) | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl/GSE135893_IPF_metadata.csv.gz | measured | 30 samples with Sample_Source Vanderbilt 20, NTI 7, DNA 3. Three sample names are identical to spatial donor IDs, and their diagnoses agree. No labels are identical to GSE136831. |
| E11 | Banovich-Lab/Spatial_PF repository at commit 3dd91194 | https://github.com/Banovich-Lab/Spatial_PF | measured | Analysis code only. No panel or donor manifest. |
| E12 | CAMEO-Lung card at the pinned revision; file tree | https://huggingface.co/datasets/theislab/CAMEO-Lung/blob/5cfbe431d628efa1086b680627bea5b9913530c8/README.md | documented | The card and tree are public. `dataset_info.json` is gated: an unauthenticated request was refused with "access restricted". This is recorded as an access restriction, not bypassed. |
| E13 | Adams supplementary material (SM.pdf, Table S1) | https://pmc.ncbi.nlm.nih.gov/articles/PMC7439502/ | measured | The PMC, Europe PMC and Science copies returned a bot challenge or 403, so Table S1 (per-subject sources) was not read. |
| E14 | Chu et al., Eur Respir J 2020, PMID 31699836 | https://pubmed.ncbi.nlm.nih.gov/31699836/ | documented | The lung explant biobank that the atlas protocol cites is a Brigham and Women's Hospital program. |
| E15 | GSE136831_RawCounts_Sparse.mtx.gz (s02). The coordinator fetched it with user approval, into `local/phase2/downloads/gse136831/` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/ | measured | Its SHA-256 matches SHA256SUMS. 45,947 × 312,928 integer coordinate matrix, genes × cells, 692,789,348 entries. Per-gene and per-cell panel statistics come from `python -B -m phase2.feasibility.reference.panel_detection all`. Scratch is `local/phase2/reference-s02/`. Committed outputs are `s02_panel_detection.csv` and `s02_aggregate.json`. |

## Assessment

### 1. File inventory and metadata structure (measured, E2–E3)
- The metadata header has 9 fields: CellBarcode_Identity, nUMI, nGene, CellType_Category, Manuscript_Identity, Subclass_Cell_Identity, Disease_Identity, Subject_Identity, Library_Identity.
- All 312,928 records are complete. `missing_metadata` found 0 absent, null, blank or token values in every field.
- The cellBarcodes file has the same length and order as the metadata, and every barcode is unique.
- For all 312,928 cells, the barcode prefix equals Library_Identity.
- The atlas has 107 libraries. No library spans two subjects.
- Libraries per subject: one library for 55 subjects, two for 18, three for 4 and four for 1.
- `filelist.txt` lists 107 per-library `.rds` files, which matches the library count.
- The matrix orientation is documented as "312,928 cells x 45,947 genes" (E1). s01 could not verify this. s02 measured the file as genes × cells (45,947 rows × 312,928 columns) and found it consistent with every list (section 9.1).

### 2. Feature identifiers (measured or documented)
- Gene build (documented, E1): GRCh38, Ensembl release 91.
- Ensembl IDs (measured): all 45,947 are unique, none carry a version suffix, and none are nonconforming.
- The second column (measured) holds 30,503 HGNC symbols and 15,444 Ensembl IDs where no 1:1 symbol existed. It has no duplicates and no case-fold collisions.

### 3. Compatibility with the spatial panel
**Panel used:** Vannan et al. 2025 Supplementary Table 8 gene column (E7).
- 343 unique symbols.
- Treated as an **unordered set**. sha256 of the sorted, newline-terminated list is `cedde95c7bf2f615b62b086f35c3bd7ed251a80cc98dcc45f369893e51f8c4a9`.
- The ordered release axis has not been verified, and no column order is claimed.
- ST9 equals ST8 after reversing R `make.names` (`.` → `-`). This is a measured observation and is not used as an identity rule.
- 341 symbols are HGNC-approved. 2 are previous symbols: C20orf85 and HIST1H1C.

**Overlap statistics** (measured with `intersect_features`):

| Route | Exact | Normalized | Shared | Missing | Ambiguous | Status |
|---|---|---|---|---|---|---|
| Panel symbol vs atlas symbol column, no aliases | 336 | 0 | 336 | 7 | 0 | verified (name equality) |
| Same, with HGNC 2025-10-07 aliases | 336 | 1 alias (CCN2 ↔ CTGF) | 337 | 5 | 1 (MS4A7) | inferred |
| Panel → HGNC Ensembl ID → atlas Ensembl column | 334 | 0 | 334 of 341 | 7 | 0 | inferred (via HGNC) |
| Existing `linkage.audit` (read-only reuse) | — | — | 336 | — | — | agrees |

How the routes compare:
- **Absent from the atlas by both symbol and Ensembl ID (6):** CD68, FKBP11, MS4A7, PDGFRA, SAA2, SOX2. Their HGNC Ensembl IDs do not appear in the atlas gene file. That means the GEO matrix lacks these genes, not just a symbol for them (measured).
  - The cause is undocumented. One possibility, which is inferred and unverified, is that the authors dropped genes with zero counts under intron+exon counting.
- **MS4A7 is ambiguous**, because HGNC lists "MS4A7" as an alias of MS4A4A as well as an approved symbol. This was correctly left unresolved: MS4A4A is a different gene.
- **CCN2 maps to atlas CTGF** only through the HGNC previous symbol. It is the same Ensembl ID (measured, Ensembl route), but per the contract it is a *normalized* match.
- **Route agreement:** all 334 genes found by both routes map to the same atlas row.
- **SOD2:** the symbols match exactly, but HGNC now gives a different Ensembl ID (ENSG00000291237) than the atlas (ENSG00000112096). The symbol match holds; gene-level identity across annotation versions is *inferred*.
- **Duplicates:** none in the panel or the atlas.
- **Usable panel (proposed):** 336 exact genes, or 337 if the coordinator accepts the alias. Exclude the other 6–7 from both matrices, as `phase2/data/README.md` item 2 requires.
- **Gene labels (assumption):** the panel symbols are taken to reflect the corrected post-publication labels (E8). Using a pre-publication spatial export would scramble 35 genes.

### 4. Participant identity and cohort independence
- **Atlas (measured):** 78 subjects (32 IPF, 28 Control, 18 COPD). No subject carries more than one disease label, and these counts match the 78 GEO sample records.
- **Spatial (measured, ST1):** 35 donors (9 Control, 26 Disease).
  - By site-name prefix, 22 are VU and 13 are T.
  - Controls are 7 VU and 2 T.
  - Diagnoses: IPF 12, cHP 4, ILD 4, CTD-ILD 2, CPFE 1, IPAF 1, NSIP 1, sarcoidosis 1.
- **Collection sites:**
  - Spatial cohort: PF explants from VUMC and Norton Thoracic Institute; controls are declined donor lungs (documented, E5).
  - Atlas: explants collected and dissociated by Brigham and Women's Hospital authors, with tissue processing at Yale (inferred from E4 and E14). The control-lung source is not stated in the retrievable text, and Table S1 is blocked (E13).
- **Documented sharing:** the atlas shares 11 control lungs with Raredon et al. 2019, a Yale dataset (documented, E4). No source found here says the atlas shares donors with the spatial study.
- **GSE135893**, from the same group as the spatial study:
  - Three of its sample names equal spatial donor IDs, and their diagnoses agree (measured, E10). These are **probably the same donors** (inferred).
  - GSE135893 is therefore not an independent reference for this benchmark unless a crosswalk shows otherwise.
  - No GSE135893 label equals a GSE136831 label (measured).
- **Status: `unknown`.** `participant_overlap` with no crosswalk returns `unknown` for 35 spatial and 78 atlas donors, with 0 identical labels. Identical labels are not evidence of independence.
  - The prior probability of overlap is low (inferred). The disease explants come from different institutions in different regions.
  - Control lungs from organ-donation networks cannot be excluded without the authors' records.
  - This is **not** `no_observed_overlap` and **not** `independence_documented`.

### 5. Diagnostic group compatibility
- **Atlas groups (documented, E1/E4):** IPF and COPD transplant explants, and controls from unused donor lungs.
- **Spatial groups (documented, E5):** controls from lungs declined for donation, and PF explants of mixed aetiology with IPF in 12 of 26 donors.
- **What to pool (inferred):** atlas IPF ↔ spatial IPF and atlas Control ↔ spatial Control are compatible definitions. COPD must not serve as a control (`EXPERIMENT.md`). Non-IPF PF must not be pooled with atlas IPF.
- **Age (measured):**
  - Atlas: IPF median 66.5, Control median 47 (IQR 29.5–63.5).
  - Spatial: Disease median 63, Control median 53.5 (n = 8 with age).
- **Sex (measured):** atlas IPF is 26 M / 6 F.

### 6. Measurement scale and representation
- **Atlas:** dissociated whole cells with 3′ UMI counts over the whole transcriptome, including intronic (nascent) reads (documented, E1).
  - Median nUMI per cell: IPF 5,525, Control 4,532, COPD 3,490 (measured).
  - Median nGene: 2,178, 1,917 and 1,593.
- **Spatial:** FFPE sections with probe-based in-situ counts on 343 targets, assigned to segmented cells or nuclei (documented, E5/E8).
- **Detection efficiency (inferred):** efficiency differs per gene between the assays. The planned 10,000-count normalisation on the shared panel and per-assay centring correct depth and mean shifts, but not differences in gene-specific capture.
- **Panel-gene detection and dropout:** s01 did not measure these. s02 measured them; see section 9.

### 7. Distribution shift
- **Lineage composition (measured):**

  | Lineage | Atlas IPF | Atlas Control | Spatial Disease | Spatial Control |
  |---|---|---|---|---|
  | Myeloid | 68% | 77% | 20% | 26% |
  | Stromal | 3.7% | 1.2% | 29% | 21% |
  | Endothelial | 2.8% | 2.3% | 14% | 27% |
  | Epithelial | 9.0% | 5.0% | 17% | 21% |

  - The spatial lineage mapping of the 47 published types is the worker's own (inferred).
  - Per-subject fractions in the atlas vary widely. For example, the Control myeloid fraction ranges from 0.18 to 0.98.
- **Consequence (inferred):** random 100-cell mixtures drawn within a donor will be dominated by macrophages and will not match spatial niches.
- **Other shifts (documented):** assay (3′ scRNA-seq vs Xenium), site (Boston/New Haven vs Nashville/Phoenix), and processing (fresh dissociation with cryopreservation vs FFPE).

### 8. Support for comparisons with 4 paired patients
- **Mixture supply (measured):** all 32 IPF and 28 Control atlas donors have at least 100 non-multiplet cells, which allows donor-balanced 100-cell mixtures.
- **Precision (inferred):** the atlas can enlarge only the basis fit. Precision in the decision is still limited by the paired training and evaluation patients, so an atlas cannot remedy a 4-patient precision limit. The composition shift makes the shuffled-gene control and an assay-shift investigation essential.

### 9. Panel detection in the reference (reference-s02)

Every number in this section is **measured** unless it is labelled otherwise. Source: E15. Command: `python -B -m phase2.feasibility.reference.panel_detection all`, run from the repository root. Per-cell and per-donor arrays are in `local/phase2/reference-s02/`: `panel_counts.npz`, `cell_panel_total.npz`, `donor_detection.npz` and `mixtures_*.npz`. Committed outputs, with no participant identifiers:
- `s02_panel_detection.csv`: one row per gene, 336 exact genes plus CTGF.
- `s02_aggregate.json`: aggregates.

**Gene set:** the 336 exact symbol matches from section 3, which is `verified` by name equality. CTGF is tracked separately as the CCN2 alias candidate and is never pooled with the 336. **Cells:** multiplets are excluded (5,278 cells).

#### 9.1 Header, orientation and consistency
- **Integrity.** The SHA-256 is `266133a9…5850b`, which matches SHA256SUMS. The size is 2,150,633,813 bytes, which equals the s01 HEAD value (E2).
- **Header.** `%%MatrixMarket matrix coordinate integer general`, then 45,947 × 312,928 with 692,789,348 entries and no comment lines.
- **Orientation: genes × cells.** The rows match the 45,947 gene-file rows. The columns match the 312,928 barcodes, and the barcode order equals the metadata order.
  - This corrects E1's wording of "cells x genes" for the file layout. E1 states only the dimensions.
- **Entries.** All 692,789,348 entries are nonzero integers. None is non-integer, and every index is in range.
  - Panel coordinates have no duplicates.
- **Agreement with the metadata.** Per-cell column sums equal the metadata `nUMI` for **312,928 of 312,928** cells. Per-cell stored entries equal `nGene` for all 312,928 cells.
- **All-zero genes.** 578 genes have no entries at all.
  - So the GEO matrix keeps genes with zero counts. That makes it less likely that the 6 absent panel genes (U5) were dropped for having zero counts (inferred).
- **Resources.**
  - Streaming took 311 s, with a peak working set of 689 MB.
  - The analysis step peaked at 938 MB in a separate process. Both are below the 4 GB limit.
  - 14,691,962 panel entries were kept.

#### 9.2 Detection and mean UMI per gene (336 exact genes, multiplets excluded)

| | IPF | Control | COPD (excluded from conclusions) |
|---|---|---|---|
| Cells / donors | 144,404 / 32 | 95,303 / 28 | 67,943 / 18 |
| Cells per donor, median (min) | 4,482 (953) | 2,216 (165) | 3,454 (59) |
| Detection fraction across genes, median (IQR) | 5.7% (1.7–24.1%) | 4.5% (0.96–20.3%) | 3.8% (1.0–17.2%) |
| Highest detection | 84.3% (VIM) | 81.0% | 73.9% |
| Genes detected in < 1% / < 10% / > 50% of cells | 57 / 210 / 28 | 87 / 221 / 27 | 85 / 223 / 17 |
| Mean UMI per cell across genes, median (max) | 0.132 (22.9, HLA-DRA) | 0.089 (18.2) | 0.080 (19.4) |
| Between-donor spread: per-gene IQR of donor detection, median across genes | 0.034 | 0.028 | 0.029 |
| Per-gene donor max/min detection ratio, median (genes detected in every donor) | 7.8 (307 genes) | 10.0 (254 genes) | 7.3 (251 genes) |
| Genes undetected in at least one donor | 29 | 82 | 85 |

- **Per-gene values.** Detection, mean UMI and donor-detection quantiles (min, q25, median, q75, max) are in `s02_panel_detection.csv`. They carry no donor IDs.
- **Direction check.** IPF vs Control detection: MMP7 6.3% vs 0.7%, SPP1 33% vs 10%, COL1A1 6.0% vs 1.2%, SFTPC 6.0% vs 18.6%.
  - These directions agree with known IPF biology (inferred). They serve only as a sanity check on orientation and labels.
- **CTGF (CCN2 candidate, normalized match only).**
  - Detection is 7.6% in IPF (mean UMI 0.40) and 2.6% in Control (0.11).
  - Median donor detection is 6.7% in IPF and 2.0% in Control. At least one Control donor has 0%.
  - CTGF is not a low-detection gene.

#### 9.3 Panel share of total UMI per cell (336 exact genes)

| Group | Pooled share | Per-cell median (IQR) | Myeloid | Lymphoid | Epithelial | Endothelial | Stromal |
|---|---|---|---|---|---|---|---|
| IPF | 3.82% | 3.48% (2.53–4.34%) | 4.04 / 3.84 | 2.44 / 2.35 | 3.22 / 1.34 | 2.70 / 2.57 | 4.42 / 3.67 |
| Control | 3.69% | 3.18% (2.46–3.89%) | 3.56 / 3.35 | 2.45 / 2.33 | 6.68 / 2.48 | 3.12 / 2.87 | 3.48 / 3.21 |
| COPD (excluded) | 3.24% | 2.85% | — | — | — | — | — |

- Lineage cells show the pooled % / per-cell median %.
- No cell has a total of zero.
- In epithelial cells the pooled share is much higher than the per-cell median. A minority of epithelial cells puts a large share of its UMIs into panel genes. One likely example is SFTPC- or SCGB1A1-high cells (inferred).

#### 9.4 Low-detection genes
- **Count.** 54 of the 336 genes (16%) are detected in fewer than 1% of cells in **both** IPF and Control:
  AKR1B10, APLN, APLNR, ASCL1, BMP4, BPIFA1, CA4, CALCA, CD19, CD1A, CD27, CEACAM5, CGA, CHAC1, CHGB, CPA3, CXCR5, DIRAS3, DMBT1, ELANE, FASLG, FGF10, FOXI1, FOXP3, GLP1R, GZMK, IGLL1, IL11, IL37, KIT, KRT14, KRT6A, LGR5, LILRA4, LTF, LY6D, MAL, MMP10, MMP12, MUC5AC, NKX2-1, NOX4, PAEP, PDCD1, PI16, S100A7, SCG2, TBXA2R, TCL1A, TERT, TNFRSF17, WNT2, WNT3A, WT1.
- **Why so many (inferred).** Many of them mark rare populations, such as mast cells, neuroendocrine, basal and secretory cells, B cells and Tregs. Others are lowly expressed regulators. Both kinds are under-sampled by 3′ capture of dissociated whole lung.
- **Effect on the shuffled-gene control (inferred).** Swapping identities among these genes changes the atlas mixtures very little. A permutation that is confined to them would understate the value of gene alignment.

#### 9.5 Mixtures (descriptive, no model fitting)
**Settings.**
- 100 cells per mixture, all from one donor, drawn without replacement. Multiplets are excluded.
- Raw counts are summed over the 336 genes.
- Seeds 0–4. Each seed uses its own `numpy.random.default_rng(seed)` for each group and variant.
- Donor balance comes from **10 mixtures per donor per seed**. This is an *assumption*, because EXPERIMENT.md sets no number.

| Variant · group | Donors used | Mixtures / seed | Panel total per mixture, median (IQR) [range], 5 seeds pooled | Zero-total | Zero-count genes per mixture, median of seed medians (range) | Lineage mix: My / Ly / Ep / En / St |
|---|---|---|---|---|---|---|
| Random · IPF | 32 of 32 | 320 | 27,954 (23,998–31,703) [11,728–100,150] | 0 | 61 (23–122) | 68.5 / 14.7 / 9.6 / 3.3 / 4.0% (mean of seeds) |
| Random · Control | 28 of 28 | 280 | 19,922 (15,855–24,866) [6,225–63,329] | 0 | 84.5 (48–156) | 77.3 / 12.9 / 5.7 / 2.8 / 1.3% |
| Stratified · IPF | 32 of 32 | 320 | 22,960 (18,469–28,259) [9,312–91,523] | 0 | 44 (22–81) | 20 / 20 / 17 / 14 / 29% |
| Stratified · Control | 26 of 28 | 260 | 19,826 (14,934–26,148) [6,348–65,512] | 0 | 63 (34–112) | 25 / 6 / 21 / 27 / 21% |

- **Random mixtures** reproduce the atlas composition, with 68–77% myeloid cells. This confirms the s01 inference that they are dominated by macrophages (measured).
  - CTGF is zero in 0–4 of 320 IPF mixtures and in 54–67 of 280 Control mixtures per seed.
- **Lineage-stratified sensitivity variant.**
  - **Quotas.** The s01 spatial lineage fractions are converted to counts by largest remainder, with ties broken by lineage name.
    - IPF uses the spatial *Disease* fractions, which pool all PF diagnoses and not only IPF. Quota: Myeloid 20, Lymphoid 20, Epithelial 17, Endothelial 14, Stromal 29.
    - Control uses the spatial Control fractions. Quota: Myeloid 25, Lymphoid 6, Epithelial 21, Endothelial 27, Stromal 21.
  - **Shortfalls.** A stratum is drawn with replacement only when the donor has fewer cells in it than the quota requires.
    - **IPF:** 7 of 32 donors (70 mixtures per seed) needed replacement. The short strata were Stromal in 7 donors, Endothelial in 3 and Lymphoid in 1.
    - **Control:** 2 of 28 donors lack a required lineage entirely and were skipped. 15 of the remaining 26 donors (150 of 260 mixtures per seed) needed replacement. The short strata were Stromal in 13 donors, Endothelial in 7 and Epithelial in 6.
  - **Interpretation (inferred).** Stratification is feasible for IPF. For Control it depends heavily on reusing the same stromal and endothelial cells, so stratified Control mixtures are less diverse than their count suggests, and donor balance is lost for 2 donors.
- **Zero totals.** No mixture in any variant has a panel total of zero.

#### 9.6 Implications
- **Signal (inferred).** At 100 cells, every mixture carries about 6,000 to 100,000 panel UMIs. A median of 61–85 of the 336 genes are zero per mixture in the random variant. The atlas mixtures therefore give dense panel profiles for a basis fit.
  - About 54 genes contribute almost nothing.
- **Capture (inferred).** The panel takes about 3.5% of a cell's 3′ UMIs, and this share differs by lineage, from 2.4% (lymphoid) to 4.4% (IPF stromal). Normalising to 10,000 counts on the shared panel removes the depth difference. It does not remove lineage-dependent capture.
- **Proposed.**
  - Report the shuffled-gene control both over all 336 genes and with the 54 low-detection genes held fixed.
  - Keep the stratified variant as a sensitivity analysis only, and report Control cell reuse with it.

## Utilities and tests

`phase2/feasibility/reference/__init__.py` provides:
- `normalize_ids(ids, kind)`
- `intersect_features(panel, reference, aliases)`, which applies exact → Ensembl version → case-fold → versioned-alias tiers. It reports duplicates, ambiguous matches and collisions, and never resolves them.
- `participant_overlap(spatial_donors, reference_donors, crosswalk)`, which reuses `phase2.integration.linkage.donor_ids` read-only.
- `missing_metadata(records, required)`
- `donor_groups(donors, groups)`

`phase2/feasibility/reference/panel_detection.py` (reference-s02) is re-exported from `__init__.py`. NumPy arrays are documented per function.
- `mtx_header(path)` and `mtx_orientation(header, n_genes, n_cells)`
- `stream_mtx(path, orientation, keep, chunk_rows)`: chunked pandas parsing of plain or gzip MatrixMarket. It keeps only the listed genes and accumulates per-cell and per-gene totals. It rejects out-of-range indices, negative or nonfinite values, and a mismatch between the entry count and the header.
- `parse_sha256sums(text)` and `sha256_file(path)`
- `group_detection(counts, groups, donors, include)`: detection and mean per group, plus a donors × genes detection array.
- `panel_share(panel_total, cell_total, labels, include)`
- `low_detection(genes, detection_a, detection_b, threshold)`
- `allocate_quota(fractions, size)`: largest remainder, with ties broken by name.
- `sample_mixtures(donor_cells, per_donor, size, seed, strata, quota)`: donor-balanced and within one donor. The stratified variant reports replacement and skipped donors.
- `mixture_summary(members, counts, lineage)`
- The runner is `python -B -m phase2.feasibility.reference.panel_detection {verify|stream|analyze|all}`.

`phase2.integration.linkage.audit` was reused read-only on scratch metadata.

Tests: `.\run.ps1 python -m unittest discover -s phase2/feasibility/reference -t . -p "test_*.py"` runs 33 tests with 0 failures in about 1.5 s:
- 22 from s01;
- 11 new in `test_panel_detection.py`, which cover a tiny mtx fixture in both orientations, plain and gzip.

All tests use synthetic fixtures only. They also pass with `-W error`.

## Unresolved dependencies

- U1 (authors or user): a donor crosswalk or a documented statement on cohort disjointness. This includes the control-lung procurement sources for both studies, and Adams Table S1, which was blocked for automated access.
- U2 (coordinator): the ordered 343-gene release axis and its checksum. The set used here is unordered.
- U3 (coordinator): approval of the CCN2 ↔ CTGF alias, or the exact-only panel of 336 genes.
- U4: resolved in s02 (section 9).
- U5 (authors): why CD68, PDGFRA, SOX2, FKBP11, MS4A7 and SAA2 are absent from the GEO matrix. The matrix keeps 578 all-zero genes, so dropping genes with zero counts is a less likely explanation.
- U6 (authors): the base-panel identifier conflict (PD_277 vs PD_336).
- U7 (coordinator): settings that EXPERIMENT.md does not fix, used here as assumptions:
  - the number of mixtures per donor (10 used here);
  - whether stratified IPF mixtures should use spatial IPF-only fractions rather than all-PF fractions;
  - how to handle Control donors that lack a lineage.
- U8 (coordinator): whether the shuffled-gene control should also be reported with the 54 low-detection genes held fixed.

## Recommendation

GSE136831 is **conditionally suitable** as the atlas source for development runs:
- Use IPF and Control donors only. Exclude COPD and multiplet cells.
- Use the 336 exact-match genes, plus CCN2 only with approval.
- Record independence as `unknown`, never as independent.

s02 measurements support this:
- The panel is well detected in the atlas, with no zero-total mixtures.
- 54 genes are near-silent and should be tracked in the negative control.
- Random mixtures are 68–77% myeloid. Stratified Control mixtures need heavy cell reuse.

Before confirmation, obtain U1. Pre-register a composition-aware sensitivity analysis, for example lineage-stratified mixtures, because the atlas is about 70% myeloid against about 20–26% in the spatial data. Do not use GSE135893 as an independent reference.
