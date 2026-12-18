# Phase 2 dataset feasibility · December 18, 2026

Question: which paired histology–expression source can support the January 20 decision
experiment, and is GSE136831 a usable independent reference?
No model was trained. No result below measures prediction performance.

Evidence classes follow [CONTRACT.md](CONTRACT.md): **measured** (computed here),
**documented** (stated by a primary source), **inferred**, **assumption**, **proposed**.
Real sample and donor identifiers stay in ignored `local/phase2/`. This report gives
counts only.

## Workers and deliverables

| Run | Status | Deliverables | Tests | Receipt |
|---|---|---|---|---|
| recovery-s01 | partial | Evidence inventory, mapping assessment, author draft, `compare_names`, `match_columns`, `checksum` | 24 | [receipt](receipts/recovery-s01.json) |
| recovery-s02 | partial | Record-level power on public data, `record_check` CLI for one gated shard | +13 | [receipt](receipts/recovery-s02.json) |
| reconstruction-s01 | complete | GSE250346 inventory, feasibility, resource estimates, alignment and patch utilities | 16 | [receipt](receipts/reconstruction-s01.json) |
| reconstruction-s02 | partial | Preregistered single-sample reconstruction test (manual landmarks not run) | +10 | [receipt](receipts/reconstruction-s02.json) |
| reference-s01 | partial | GSE136831 inventory, panel overlap, independence evidence, cohort shift | 22 | [receipt](receipts/reference-s01.json) |
| reference-s02 | complete | Panel detection in the full count matrix, mixture descriptives | +11 | [receipt](receipts/reference-s02.json) |

Worker reports: [recovery](recovery/REPORT.md), [reconstruction](reconstruction/REPORT.md),
[reference](reference/REPORT.md). Briefs are in [briefs/](briefs/). The existing handoff tool
accepts only the four scaffold roles, so `python -m phase2.feasibility.handoff
{check,seal,verify}` provides schema checks, an identifier leak scan and write-once receipts.

## Coordinator verification

Each item below was rerun or recomputed by the coordinator, not taken from a worker report.

| Check | Result | Class |
|---|---|---|
| Phase 2 suite with `-W error` | 155 tests, 0 failures, 0 errors | measured |
| GEO README swap table | 35 genes. It is a closed permutation with cycles 2, 3, 3, 3, 7, 17. All 35 are in the panel | measured |
| Discussion 8 outliers | ITGB6, CCL21, JCHAIN and CCL18 are all among the 35 swapped genes | measured |
| Panel sets across workers | Both workers' Table 8 sets are identical (343 unique). The two digests differ only by a trailing newline | measured |
| Atlas absences | PDGFRA and CD68 are absent from the GSE136831 gene file by symbol and by Ensembl ID | measured |
| Matrix streaming | Raw awk recount of ACTA2: 8,529 cells and 14,927 UMI, equal to the worker's arrays | measured |
| CAMEO cohort identity | All 19 CAMEO Table 3 patients equal the 19 LungMAP-documented donors of GSE250346. Per-donor sample counts agree for 18 of 19 | measured |
| CAMEO diagnoses (LungMAP donor labels) | IPF 7, control 6, other ILD 6. Patches: IPF 25,242, control 13,001, other 33,066 (sum 71,309) | measured |
| Published CAMEO split | All 7 IPF patients are in training. Validation has 1 control and 1 ILD. Test has 1 control and 1 IPAF | measured |
| Single-sample replay | Independent rerun of the reconstruction-s02 sample only, into a separate directory, reproduced the Y, row_id and X hashes. The four coordinator pilots ran once and were not replayed | measured |
| Registration overlay | Transcripts sit over nuclei and tissue and avoid airspace in the central crop | measured (visual, qualitative) |
| Patch definition | CAMEO has 808 patches for the test sample. Our 54.4 µm lattice keeps 341 tiles that are ≥ 50% tissue. The niche definitions differ | measured |
| Matcher fuzz | 300 random permutations or corruptions gave 0 false `verified` results. 200 random lattices matched a brute-force half-open aggregation | measured |
| Pilot registration | The same protocol on four more samples passed every automated criterion (see below) | measured |
| Leak scan | 0 committed files contain any of 401 private identifiers, GSM accessions or donor-pattern tokens | measured |

## Verified findings

### Feature identity

- CAMEO-Lung column order is **unresolved**. No public file, card revision, paper, code
  or discussion reply lists the 343 columns in order (recovery-s01, documented and measured).
- The source study publishes the 343 names as an unordered set, Supplementary Table 8
  (documented). The GEO README states that 343 genes remain after control removal
  (documented). Our GEO sample has exactly this set (measured).
- Pre-publication data mislabeled 35 genes (documented). The four genes that discussion 8
  reports as off under alphabetical order are all among them (measured). CAMEO cites the
  preprint and uses pre-publication sample names (documented). CAMEO may therefore carry
  pre-correction labels (inferred, medium confidence). Name comparison cannot detect this.
  Only content matching can.
- The record-level check has power on the source side. In one public sample all 343
  columns are nonzero and untied under three count definitions. A self-permutation
  returns `verified` (measured). It still needs one gated CAMEO shard (blocked).

### Cohort

- CAMEO-Lung is the documented TMA1–4 subset of GSE250346: 19 donors, the same people
  (measured, by donor-set equality). Paths A and B share the same 19 donors.
- GSE250346 has 45 samples from 35 donors (documented). 42 samples have registered H&E
  (measured). Sample-to-donor links are documented for 24 samples and inferred for 21
  (measured, reconstruction-s01).
- Among donors with H&E and only IPF or control diagnoses: 7 IPF and 6 control on
  documented links; 11 IPF and 8 control including inferred links (measured).

### Split feasibility under [EXPERIMENT.md](../EXPERIMENT.md)

| Cohort (IPF / control) | Reserve per group | Pool left | Balanced 2+2 training draws | 4+4 training sets |
|---|---|---|---|---|
| Documented 19 donors (7 / 6) | 2 final + 2 development | 3 / 2 | 3 | 0 |
| Documented 19 donors (7 / 6) | 1 final + 1 development | 5 / 4 | 60 | 5 |
| Including inferred links (11 / 8) | 2 final + 2 development | 7 / 4 | 126 | 35 IPF sets × 1 control set |

Arithmetic on measured counts. The planned five distinct balanced four-patient draws and
the four-versus-eight comparison are **infeasible on documented donors** with the
preferred reservation. Six non-IPF ILD patients cannot join the IPF stratum, because the
atlas has IPF, COPD and controls only (inferred from the EXPERIMENT.md strata).

### Image alignment (GSE250346)

- H&E was stained on the same section after Xenium and warped to DAPI with a thin-plate
  spline (documented). Landmarks and warp fields are unpublished (measured: absent).
- Registered TIFFs use 0.2125 µm per pixel, equal to the Xenium morphology scale (measured).
- On the smallest documented control core, the preregistered test passed every automated
  criterion. The cross-correlation peak is at (0, 0) µm on a ±40 µm, 2 µm grid, with
  r = 0.567 against a median of 0.179. Coverage is 100%, counts are conserved exactly,
  `make_batch` succeeds and replay is exact (measured).
- Deviation: the first execution counted black warp padding as haematoxylin. The worker
  excluded padding and reran without changing the criteria. Both executions peak at
  (0, 0) (measured). Padding covers 26% of that image (measured).
- The manual ≥ 10-landmark cross-check was not run. It needs a person.
- TMA5 transcripts use slide coordinates, and the per-sample H&E origin is unpublished
  (inferred). Its registration is untested.

### Coordinator pilot on four more samples (measured)

The coordinator chose four more documented samples by metadata, not by content, to cover
TMA1–4 and one more-affected IPF core. It ran the same preregistered protocol and code
without changing anything:
`python -B -m phase2.feasibility.reconstruction.single_sample run …` (local runner
`local/phase2/coordinator-pilot/run_pilot.sh`). All downloads matched GEO sizes and were
checksummed. The first row is reconstruction-s02.

| TMA | Diagnosis (type) | Peak dx, dy µm | Sub-grid µm | r peak / zero / median | Coverage | Transcripts on padding | Tiles ≥ 50% tissue | Transcripts in kept tiles | Wall s | Peak GB |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | Control | 0, 0 | 0.4, 0.5 | 0.567 / 0.567 / 0.179 | 100.00% | 2.8% | 341 of 2,640 | 61% | 80 | 0.71 |
| 1 | Control | 2, 2 | 1.8, 2.0 | 0.432 / 0.421 / 0.121 | 100.00% | 0.0% | 346 of 3,520 | 54% | 82 | 0.91 |
| 4 | IPF (less affected) | 0, 0 | 0.2, 0.4 | 0.634 / 0.634 / 0.076 | 100.00% | 0.0% | 875 of 2,640 | 61% | 92 | 1.09 |
| 2 | IPF (more affected) | 0, 0 | 0.2, −0.1 | 0.338 / 0.338 / 0.150 | 100.00% | 0.0% | 1,715 of 4,224 | 90% | 106 | 1.11 |
| 3 | Control | 0, 0 | 0.7, −0.4 | 0.580 / 0.580 / 0.235 | 100.00% | 0.0% | 2,773 of 11,300 | 85% | 383 | 2.73 |

- **All automated criteria passed on 5 of 5 samples.** Only the first row was replayed. This covers panel identity,
  coverage, registration peak within ±4 µm, exact count conservation and `make_batch`.
- **Offsets (corrected December 18, b1-s01).** The criterion is per axis: |dx| ≤ 4 µm and
  |dy| ≤ 4 µm, peak off the grid edge. It is unchanged. Grid peaks are (0, 0) µm on four samples
  and (2, 2) µm on the TMA1 control, a radial distance of 2.83 µm. Per axis, every grid peak is
  within 2 µm. Interpolated sub-grid offsets are at most 1.96 µm per axis and 2.63 µm radially,
  under 5% of a 54.4 µm tile. The earlier text said every peak lay within 2 µm of zero, which
  holds per axis only.
- **Limits.** The registration check uses only a density correlation at 4 µm bins with a
  2 µm grid. It cannot detect local warp errors smaller than a bin. No manual landmarks
  were placed.
- **Patch yield.** For the four donors with one CAMEO sample each, our lattice keeps 5,704
  tiles against CAMEO's 8,353 patches (ratio 0.68). B1 would yield roughly 48,000 patches
  (inferred).

The worker estimated about 10–35 CPU-hours (assumption, from s01). Scaled to this patch
yield, embedding takes about 4–13 CPU-hours (inferred).

### Reference (GSE136831)

- 78 donors: 32 IPF, 28 control, 18 COPD (measured). Metadata are complete (measured).
- Panel overlap: 336 of 343 genes by exact symbol. CCN2 matches CTGF only through an HGNC
  previous symbol. Six genes are absent from the matrix: CD68, FKBP11, MS4A7, PDGFRA,
  SAA2, SOX2 (measured).
- Detection, multiplets excluded: median 5.7% of IPF cells and 4.5% of control cells per
  gene. 54 genes fall below 1% in both groups. The panel takes about 3.7% of each cell's
  UMI (measured).
- Random 100-cell donor mixtures are 68–77% myeloid. The spatial cohort is 20–26% myeloid
  (measured on published tables). No mixture has a zero panel total. Lineage-stratified
  control mixtures reuse cells for 15 of 26 donors and skip 2 donors (measured).
- Independence is **unknown**. No donor crosswalk exists. Disease explants come from
  different institutions (documented: BWH/Yale vs VUMC/Norton). Control-lung sources
  cannot be excluded (inferred). GSE135893 shares sample names with three spatial donors.
  Do not use it as an independent reference (measured names, inferred identity).

## Dataset comparison

| Criterion | A. CAMEO-Lung after recovery | B. GSE250346 reconstruction | C. Other paired dataset |
|---|---|---|---|
| Verified feature identity | Unresolved. Needs an author list or `record_check` on a gated shard. Risk of pre-correction labels (inferred) | Named set documented. Corrected labels documented for current files. We set and hash the order | Not assessed |
| Patients (IPF / control with H&E) | 19 (7 / 6), measured | 19 documented (7 / 6). Up to 35 (11 / 8) with inferred links | Not assessed |
| Image alignment | Inherited and uncheckable without data. Patch definition and encoder checkpoint undocumented | Passed on 5 of 5 samples across TMA1–4. Grid peaks ≤ 2 µm per axis (≤ 2.83 µm radial). Replay exact on the one replayed sample. TMA5 untested | Not assessed |
| Reference compatibility | Same panel: 336 exact, 1 alias, 6 absent | Same | Not assessed |
| Participant independence | Unknown, the same donors as B | Unknown | Not assessed |
| Reproducibility | Pinned but gated. Extraction record missing | Public, ungated, checksummed inputs, our deterministic pipeline | Not assessed |
| Engineering effort | Low once the order is verified: embeddings exist | Moderate: tiling, tissue mask, encoder, run 24 samples | High: new search, access, audit |
| Compute and storage | 25.9 GB, CPU only | 18.6 GB (24 samples) to 30.3 GB (42). Embedding about 4–13 CPU-hours (inferred), or under 1 GPU-hour | Unknown |
| Time to December 31 baselines | Depends on an external reply or user shard, latency unknown | About 2–4 working days (inferred). Needs an encoder decision | Unlikely before December 31 (inferred) |

## Remaining blockers

1. CAMEO column order. Needs one gated shard from the user, or an author reply.
2. Donor independence from GSE136831. Needs a crosswalk or an author statement.
3. Encoder for path B. UNI is gated and no license was accepted. The user must choose.
4. Documented donors limit splits: 7 IPF and 6 control. A design decision is needed.
5. Sample-to-donor links for 21 samples and TMA5 H&E origins are unpublished.
6. The manual landmark check needs a person, or an explicit waiver.

## Tests

`.\run.ps1 python -W error -m tools.suite phase2` ran 155 tests with 0 failures: 50 existing,
9 report-checker, 37 recovery, 26 reconstruction and 33 reference. All new tests use
synthetic fixtures.
