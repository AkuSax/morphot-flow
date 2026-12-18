# External validation cohort audit (`external-s01`)

## Question

Which public human lung cohorts with paired histology and spatial RNA (prioritizing IPF and healthy controls) can serve as independent external validation for the MorphOT Phase 2 benchmark, and how should non-independent same-cohort resources be classified?

This audit performs independent metadata verification and search only. No model was trained, no Phase 1 outcomes were inspected, no new licenses were accepted, no data were downloaded, and no authors were contacted.

## Evidence inventory

### Ranked candidates (metadata-level; not yet downloaded)

| Rank | Accession | Primary paper / source | Assay & tissue | IPF / control (documented) | Access & license | Independence vs GSE250346 | Image & resolution |
|---|---|---|---|---|---|---|---|
| 1 | [S-BSST1410](https://www.ebi.ac.uk/biostudies/studies/S-BSST1410) / [E-MTAB-14121](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14121) | Franzén & Olsson Lindvall et al., *Nature Genetics* 2024 | 10x Visium, Fresh-Frozen (55 µm spots) | 4 IPF (3 severity sections each) + 4 healthy controls; 25 sections, 16 blocks | Processed outputs + H&E ungated (CC0); raw FASTQ restricted (Swedish law) | `unknown` (Swedish cohort: KI/SciLifeLab/KTH/Gothenburg/Lund vs US VUMC/Norton/TGen) | Full-res H&E `.jpg` + Space Ranger JSONs (`µm/px` unverified) |
| 2 | [GSE248082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248082) | Yang et al., *European Respiratory Journal* 2025 | 10x Visium / CytAssist (predom. FFPE) | 9 IPF-labeled + 5 normal-labeled GEO samples (14 GSMs; unique donor count unverified) | Public NCBI GEO, ungated | `unknown` (Rutgers, NJ vs VUMC/Norton/TGen) | Space Ranger hires/lowres PNGs + `.h5` (full-res WSI availability unverified) |
| 3 | [GSE285246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285246) | Integrated spatial & scRNA-seq (PAK2 / fibroblastic foci in IPF) | 10x Visium + scRNA-seq | Unverified from snippets (≥3 IPF entries; control Visium presence `unknown`) | Public NCBI GEO, ungated | `unknown` | Unverified |

### Negative and excluded search record (date: 2026-12-18)

| Repository / scope | Exact search query (abbreviated) | Key hits screened | Excluded | Reason |
|---|---|---|---|---|
| Web + GEO (`ncbi.nlm.nih.gov/geo`) | `"IPF" "Xenium" OR "Visium" OR "CosMx" human lung "H&E" spatial transcriptomics GEO GSE` | 3 | 1 | `GSE250346` (self), `GSE276934` (same cohort) excluded; `GSE285246` retained (Rank 3) |
| Web + GEO | `"idiopathic pulmonary fibrosis" spatial transcriptomics paired histology public dataset GEO 2024 2025 2026` | 4 | 2 | `GSE276934` (same cohort), `GSE267904` (mouse companion) excluded; `GSE248082` (Rank 2), `GSE285246` (Rank 3) retained |
| Web + GEO | `site:ncbi.nlm.nih.gov/geo "idiopathic pulmonary fibrosis" "spatial transcriptomics" OR "Visium" OR "Xenium"` | 5 | 4 | `GSE250346`, `GSE276934` (same cohort); `GSE234198`, `GSE325253` (mouse) excluded |
| Web + BioStudies / ArrayExpress | `"S-BSST1410" site:ebi.ac.uk/biostudies` and `"E-MTAB-14121" "CC0" OR "CC-BY"` | 1 | 0 | Confirmed `S-BSST1410`/`E-MTAB-14121` (Rank 1) |
| Web (Xenium outside B1) | `"Xenium" "IPF" OR "idiopathic pulmonary fibrosis" human lung NOT "GSE250346" NOT "GSE276934"` | 0 | 0 | Negative search: no independent open public human lung IPF+control Xenium accession verified |
| Web (CosMx) | `"CosMx" "IPF" OR "idiopathic pulmonary fibrosis" human lung dataset GEO OR Zenodo OR HuggingFace` | 0 | 0 | Negative search: `GPL33484` / NSCLC benchmarks exist, but no open paired IPF+control H&E+RNA accession verified |
| Web (aggregators) | `"HEST-1k" OR "SpatialBench" OR "STimage-1K4M" human lung IPF OR "pulmonary fibrosis"` | 3 | 3 | Aggregators/benchmarks, not independent primary cohorts (risk of wrapping `GSE250346` or `E-MTAB-14121`) |

Explicit non-independent exclusions (per contract):
- **CAMEO-Lung (`theislab/CAMEO-Lung`):** Same 19 donors as `GSE250346` B1 (`measured` in `phase2/feasibility/REPORT.md`). Classified as `same_cohort_cross_check` only; also gated.
- **Additional `GSE250346` donors (TMA5 / 21 inferred links):** Classified as `cohort_expansion`, not independent external validation.
- **`GSE276934` (SuperSeries `GSE276945`):** Post-Xenium / Visium arm of the exact same Vannan/Banovich/Kropski (*Nature Genetics* 2025) cohort as `GSE250346`. Classified as `same_cohort_cross_check`.
- **`GSE267904`:** Mouse bleomycin RNA-seq companion to `S-BSST1410`/`E-MTAB-14121`. Excluded for human validation.
- **`GSE135893` and `GSE136831`:** Dissociated scRNA-seq only (no paired spatial histology); `GSE135893` also has suspected sample-name overlap with `GSE250346`.

## Assessment

1. **Independence (`documented` vs `unknown`):** No candidate reaches `independence_documented` because no primary donor crosswalk exists. Different institutions/countries (`S-BSST1410` in Sweden, `GSE248082` at Rutgers) justify `inferred` low overlap risk only, never `independence_documented`.
2. **Smallest decisive tests:**
   - **Rank 1 (`S-BSST1410`/`E-MTAB-14121`):** Download 1 healthy control and 1 IPF Space Ranger folder only (metadata, full-res H&E `.jpg`, `scalefactors_json.json`, filtered matrix). Verify `µm/px`, overlay spot alignment onto H&E, and compute exact symbol overlap against the locked 343-gene panel (SHA-256 `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`).
   - **Rank 2 (`GSE248082`):** Read GEO SOFT/sample metadata only for 1 IPF and 1 normal GSM to verify unique donor counts, confirm whether full-resolution H&E images exist beyond `2000 px` `tissue_hires_image.png`, and check panel overlap.
   - **Rank 3 (`GSE285246`):** Read GEO series matrix header only to verify whether matched healthy control Visium sections and full-resolution H&E images exist.
3. **Decoupling from B1 approval:** Independent external validation is scarce and **must stay separate from GSE250346 B1 approval**. B19 having zero retained `VPREB3` counts after `QV >= 20` filtering does **not** require recruiting a replacement dataset.
4. **Volume estimates (`inferred`):** Individual Space Ranger outputs are typically 50–300 MB uncompressed per capture area; full-resolution image archives may span 1–10+ GB. Exact byte counts for each candidate are `unknown` until downloaded.

### Evidence classes

- **Measured (inherited from `phase2/feasibility/REPORT.md`):** CAMEO-Lung shares all 19 documented donors with `GSE250346` B1; 12 unit tests in `test_candidates.py` pass with `-W error`.
- **Documented:** Repository metadata, accessions, donor/section counts, assay types, and CC0/restricted-FASTQ terms linked in the tables above.
- **Inferred:** Low overlap risk for Swedish (`S-BSST1410`) and Rutgers (`GSE248082`) cohorts vs US VUMC/Norton/TGen `GSE250346`; estimated file sizes (50–300 MB/section); potential TLS ROI selection bias in `GSE248082`.
- **Unknown:** Exact `µm/px` and local registration accuracy of all three candidates; exact 343-gene panel overlap; unique donor mapping in `GSE248082`; healthy control Visium presence in `GSE285246`; donor independence status of all three candidates.

## Utilities and tests

- [candidates.py](candidates.py): Deterministic, offline dataclasses and validators (`validate_candidate`, `classify_external_role`, `rank_candidates`, `summarize_search_log`) enforcing `phase2/validity/CONTRACT.md` vocabulary and excluding same-cohort (`CAMEO-Lung`, `GSE276934`, `GSE250346` expansion), mouse, scRNA-only, and overlapping cohorts.
- [test_candidates.py](test_candidates.py): 12 stdlib `unittest` tests using tiny deterministic synthetic fixtures, no network.

Reproducible commands (run from `morphot_flow` repository root):

```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/validity/external/external-s01 -p "test_*.py" -v
.\run.ps1 python -m phase2.validity.handoff check external-s01
```

## Unresolved dependencies

| ID | Dependency | Owner | Blocking B1? |
|---|---|---|---|
| EXT-U1 | Run smallest decisive test on `S-BSST1410`/`E-MTAB-14121` (1 HC + 1 IPF folder) | coordinator | No |
| EXT-U2 | Verify `GSE248082` unique donor counts and full-resolution H&E availability | coordinator | No |
| EXT-U3 | Verify `GSE285246` control Visium presence and image list via GEO metadata | coordinator | No |
| EXT-U4 | Primary donor-independence documentation if external validation is claimed | authors | No |

## Recommendation

Keep GSE250346 B1 evaluation decoupled from external dataset selection. Retain **`S-BSST1410` / `E-MTAB-14121`** as the primary independent external validation candidate (Visium 55 µm spots, 4 IPF + 4 healthy controls, full-resolution H&E, ungated processed CC0 data), with **`GSE248082`** as secondary fallback and **`GSE285246`** pending metadata screening.

### Reversal evidence and limitations

- **What would reverse Rank 1:** Failure to obtain usable full-resolution H&E pixel scales (`µm/px`), poor spot-to-H&E registration, severe fresh-frozen morphology mismatch preventing encoder transfer, or any documented donor overlap with `GSE250346`.
- **What would elevate Rank 2 or 3:** Confirmed full-resolution WSI H&E files and verified unique donor counts (≥4 IPF + ≥4 controls) with non-TLS-biased parenchymal coverage.
- **Limitations:** Web-search screening only; no repository files were downloaded or checksummed, no `µm/px` tags were parsed, and newly released datasets after 2026-12-18 or restricted-access consortia (dbGaP/EGA) were not audited.
