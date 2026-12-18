# reference-s01 · GSE136831 as an independent reference for the paired lung benchmark

Status: **partial**. The features and diagnoses are compatible, and the atlas metadata is complete. Donor independence remains `unknown` because no crosswalk exists. Panel-gene detection in the atlas was not measured, because the count matrix was out of scope.

## Question

Is GSE136831 (IPF Cell Atlas, Adams et al., Sci Adv 2020) a suitable independent reference for the paired benchmark built on the Vannan et al. Xenium cohort (GSE250346, 343 genes)?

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

## Assessment

### 1. File inventory and metadata structure (measured, E2–E3)
- The metadata header has 9 fields: CellBarcode_Identity, nUMI, nGene, CellType_Category, Manuscript_Identity, Subclass_Cell_Identity, Disease_Identity, Subject_Identity, Library_Identity.
- All 312,928 records are complete. `missing_metadata` found 0 absent, null, blank or token values in every field.
- The cellBarcodes file has the same length and order as the metadata, and every barcode is unique.
- For all 312,928 cells, the barcode prefix equals Library_Identity.
- The atlas has 107 libraries. No library spans two subjects.
- Libraries per subject: one library for 55 subjects, two for 18, three for 4 and four for 1.
- `filelist.txt` lists 107 per-library `.rds` files, which matches the library count.
- The matrix orientation is documented as "312,928 cells x 45,947 genes" (E1). This is not verified, because the mtx header was not fetched.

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
- **Not measured:** panel-gene detection and dropout rates in the atlas. Measuring them needs the 2.15 GB count matrix, which is out of scope.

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

## Utilities and tests

`phase2/feasibility/reference/__init__.py` provides:
- `normalize_ids(ids, kind)`
- `intersect_features(panel, reference, aliases)`, which applies exact → Ensembl version → case-fold → versioned-alias tiers. It reports duplicates, ambiguous matches and collisions, and never resolves them.
- `participant_overlap(spatial_donors, reference_donors, crosswalk)`, which reuses `phase2.integration.linkage.donor_ids` read-only.
- `missing_metadata(records, required)`
- `donor_groups(donors, groups)`

`phase2.integration.linkage.audit` was reused read-only on scratch metadata.

Tests: `.\run.ps1 python -m unittest discover -s phase2/feasibility/reference -t . -p "test_*.py"` runs 22 tests with 0 failures in under 1 s. They use synthetic fixtures only.

## Unresolved dependencies

- U1 (authors or user): a donor crosswalk or a documented statement on cohort disjointness. This includes the control-lung procurement sources for both studies, and Adams Table S1, which was blocked for automated access.
- U2 (coordinator): the ordered 343-gene release axis and its checksum. The set used here is unordered.
- U3 (coordinator): approval of the CCN2 ↔ CTGF alias, or the exact-only panel of 336 genes.
- U4 (coordinator or user): panel-gene detection in the atlas, which requires the count matrix (2.15 GB, out of scope here).
- U5 (authors): why CD68, PDGFRA, SOX2, FKBP11, MS4A7 and SAA2 are absent from the GEO matrix.
- U6 (authors): the base-panel identifier conflict (PD_277 vs PD_336).

## Recommendation

GSE136831 is **conditionally suitable** as the atlas source for development runs:
- Use IPF and Control donors only. Exclude COPD and multiplet cells.
- Use the 336 exact-match genes, plus CCN2 only with approval.
- Record independence as `unknown`, never as independent.

Before confirmation, obtain U1. Pre-register a composition-aware sensitivity analysis, for example lineage-stratified mixtures, because the atlas is about 70% myeloid against about 20–26% in the spatial data. Do not use GSE135893 as an independent reference.
