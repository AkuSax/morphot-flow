# provenance-s01 · Reference provenance and atlas validity audit

## Question

Can `GSE136831` validly serve as an independent single-cell reference for the `GSE250346` B1 benchmark, how do the 343-gene panel, `VPREB3`, and the 54 low-detection genes enter the atlas arm, and which controls and claims remain valid if donor independence stays `unknown`?

## Evidence inventory

All verification was performed read-only on `2026-12-18` using cached records in `local/phase2/reference-s01/`, `local/phase2/reference-s02/`, `phase2/feasibility/reference/`, and public web/GEO checks. No real donor/sample IDs or GSM accessions appear in this report.

| ID | Source | Class | What it shows |
|---|---|---|---|
| E1 | GEO `GSE136831` self record (`gse_self.txt`, updated `2022-12-05`) & Adams et al. 2020 (PMID `32832599`) | documented | 78 subjects (32 IPF, 28 Control, 18 COPD), 107 libraries, 312,928 cells; 11 control lungs shared with Raredon et al. 2019; explants from BWH / Yale. |
| E2 | GEO `GSE250346` self record (`gse250346_self.txt`, updated `2026-02-24`) & Vannan et al. 2025 (PMID `39901013`) | documented | 45 FFPE TMA samples, 35 donors (9 Control, 26 PF incl. 12 IPF); PF explants from VUMC / Norton Thoracic Institute, controls declined donor lungs. |
| E3 | GEO `GSE135893` self record (`gse135893_self.txt`, updated `2025-02-21`) & `gse135893_summary.json` | measured | 30 samples (20 Vanderbilt, 7 NTI, 3 DNA); 3 labels match spatial donors (1 cHP, 1 IPF, 1 NSIP); 0 match `GSE136831`. |
| E4 | `local/phase2/reference-s01/overlap_report.json` & web search (`2026-12-18`) | measured | 0 identical labels across 35 spatial and 78 atlas donors; no published crosswalk; Adams Table S1 blocked (bot challenge/403 in prior run). |
| E5 | `local/phase2/provenance-s01/verify_output.json` (`verify_provenance.py`) | measured | Sorted 343-gene SHA-256 reconciliation (`ae3a7df6…` vs `cedde95c…`); 336 exact, 1 alias (`CCN2`→`CTGF`), 6 absent; metadata counts verified. |
| E6 | `local/phase2/provenance-s01/verify_deep.json` (`verify_deep.py`) & `s02_panel_detection.csv` | measured | Non-multiplet denominators (`144,404` IPF, `95,303` Control), `VPREB3` stats, 54 low-detection genes, donor-level myeloid fractions, seed-0 mixture audit. |
| E7 | `phase2/validity/CONTRACT.md` (prior knowledge) | documented | `B19` has 82 raw `VPREB3` transcripts, all `QV < 20` (0 post-QV counts). |

Reproducible local commands (read-only):
- `.\run.ps1 python -B local/phase2/provenance-s01/verify_provenance.py`
- `.\run.ps1 python -B local/phase2/provenance-s01/verify_deep.py`

## Assessment

### 1. Cohort and donor reuse audit

- **Status: `unknown`** (`measured`, E4). There are 0 identical labels between the 35 spatial donors and 78 atlas subjects, and no public crosswalk exists. A web search on `2026-12-18` found no newly published crosswalk linking `GSE136831` and `GSE250346`.
- Different disease-explant institutions (BWH/Yale vs VUMC/Norton Thoracic Institute) do **not** establish independence, particularly for declined-donor control lungs procured via organ-donation networks. `no_observed_overlap` never implies `independence_documented`.
- **`GSE135893` remains excluded** (`measured`, E3): 3 identical sample labels with matching diagnoses tie it to the spatial cohort, and no contrary evidence emerged.

### 2. Gene panel, `VPREB3`, and detection denominators

- **Panel digest reconciliation (`measured`, E5):** `panel_st8_sorted.txt` (343 unique sorted symbols) hashes to `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158` without trailing LF (matching `CONTRACT.md`) and `cedde95c7bf2f615b62b086f35c3bd7ed251a80cc98dcc45f369893e51f8c4a9` with trailing LF (matching `reference-s02`). Same 343-gene set.
- **Overlap (`measured`, E5):** Verified directly against `GSE136831_AllCells.GeneIDs.txt.gz` (45,947 rows): **336 exact symbols**, **1 alias candidate** (`CCN2` ↔ `CTGF`; `CTGF` present, `CCN2` absent, tracked separately), and **6 absent genes** (`CD68`, `FKBP11`, `MS4A7`, `PDGFRA`, `SAA2`, `SOX2`). `MS4A7` remains unresolved because of HGNC alias ambiguity with `MS4A4A`.
- **`VPREB3` (`measured`, E6; `documented`, E7):** `VPREB3` (`ENSG00000128218`) is in the **336 exact genes** and enters the atlas arm: IPF detection `1.24%` (mean UMI `0.0224`; donor range `0.048%–5.85%`), Control detection `0.41%` (mean UMI `0.0062`; donor range `0%–3.30%`). It is **not** in the 54 genes `<1%` in both groups (`below_1pct_IPF_and_Control = False`), though it is `<1%` in Control alone. In seed-0 mixtures, `VPREB3` is nonzero in `177/320` random IPF, `83/280` random Control, `208/320` stratified IPF, and `58/260` stratified Control mixtures. Under candidate protocol v2, `B19` keeps a zero column for `VPREB3` (82 raw transcripts all `QV < 20`), so `VPREB3` enters both arms if `B19` is retained.
- **54 low-detection gene denominator (`measured`, E6):** **Non-multiplet cells only**, computed within each disease group separately: `144,404` IPF cells (32 donors) and `95,303` Control cells (28 donors). Excluded: `5,278` `Multiplet` cells and `67,943` `COPD` cells (18 donors). Verified counts: `57/336` `<1%` in IPF, `87/336` in Control, and **`54/336` `<1%` in both**.

### 3. Atlas mixtures, sensitivity controls, and permissible claims

- **Myeloid fractions (`measured`, E6):** Random 100-cell within-donor mixtures (`10` per donor per seed, seeds `0–4`, multiplets excluded) are `68.5%` myeloid (IPF) and `77.3%` myeloid (Control), matching the donor-balanced means (`68.4%`, range `34.3%–86.4%`; `77.2%`, range `18.2%–97.7%`; pooled non-multiplet cells `69.5%` and `77.4%`).
- **Sampling-unit comparability (`inferred`):** Atlas counts (dissociated 10x 3′ v2 whole cells, `>12%` intronic reads) and spatial counts (FFPE Xenium segmented cells/nuclei; `20%` Disease / `26%` Control myeloid under a worker-inferred 47-type→5-lineage map) are **not** directly comparable sampling units.
- **Lineage-stratified sensitivity spec (`measured`, E6; `proposed`):** Using largest-remainder quotas (`IPF`: My 20 / Ly 20 / Ep 17 / En 14 / St 29; `Control`: My 25 / Ly 6 / Ep 21 / En 27 / St 21), `IPF` requires replacement in `7/32` donors (`70/320` mixtures/seed; Stromal 7, Endothelial 3, Lymphoid 1); `Control` skips `2/28` donors lacking a required lineage and requires replacement in `15/26` usable donors (`150/260` mixtures/seed; Stromal 13, Endothelial 7, Epithelial 6). Keep stratified mixtures strictly as a **sensitivity analysis** reporting cell reuse and skipped donors.
- **Shuffled-gene control spec (`proposed`):** Run two paired permutations on identical mixture membership, normalization, and seeds `0–4`: (a) full **336-gene** permutation, and (b) restricted permutation holding the **54 genes `<1%` in both groups** fixed and permuting the remaining **282 genes**.
- **Permissible claims if independence stays `unknown` (`proposed`):**
  - *Permissible:* paired-only `GSE250346` B1 feasibility; atlas panel-detection and mixture-density descriptives; exploratory atlas-vs-paired comparisons explicitly labeled `independence=unknown`.
  - *Not permissible:* calling `GSE136831` an independent external reference or making confirmatory donor-disjoint atlas generalization claims.
- **Separation:** Paired-only feasibility (`GSE250346` B1) is strictly independent of `GSE136831` atlas validity.

### Limitations and reversal evidence

- **Limitations:** Adams et al. Table S1 was not retrieved due to prior bot challenge/403; control-lung procurement records are unavailable; the spatial 5-lineage map used for stratification quotas is worker-inferred and pools all PF diagnoses for IPF.
- **Evidence that could reverse this assessment:** (1) Primary author crosswalk or procurement records documenting disjoint donors (upgrades `unknown` → `independence_documented`) or shared donors (→ `overlap_observed`); (2) Evidence that `GSE135893`'s matching labels are coincidental rather than shared donors; (3) Coordinator choice to exclude `VPREB3` or `B19`, or to include `CCN2`/`CTGF`.

## Utilities and tests

`phase2/validity/provenance/provenance-s01/__init__.py` provides pure-stdlib validated helpers: `panel_digest`, `classify_overlap`, `low_detection_both`, `evaluate_independence`, `permissible_claims`, and `shuffled_gene_permutation`.

Tests (`test_provenance.py`, synthetic fixtures only, no network):
- Command: `.\run.ps1 python -W error -m unittest discover -s phase2/validity/provenance/provenance-s01 -t . -p "test_*.py"`
- Result: **12 tests, 0 failures, 0 errors**.

## Unresolved dependencies

- **U1 (authors, blocking confirmatory atlas claims):** Primary donor crosswalk or procurement statement confirming disjointness between `GSE136831` and `GSE250346`, plus Adams Table S1.
- **U2 (coordinator, non-blocking):** Whether `CCN2`/`CTGF` joins the 336 exact genes.
- **U3 (coordinator, non-blocking):** Mixture settings (per-donor count, IPF-only vs all-PF spatial quota, skipped Control donor handling) and dual shuffled-gene control policy.
- **U4 (coordinator, non-blocking):** Whether `VPREB3` stays in the primary endpoint for `B19` under protocol v2.

## Recommendation

Keep `GSE136831` donor independence as `unknown` and keep `GSE135893` excluded. Separate paired-only `GSE250346` B1 feasibility from atlas validity. For exploratory atlas runs, use the 336 exact genes (tracking `CCN2`/`CTGF` separately and documenting `VPREB3` in both arms), report lineage-stratified mixtures strictly as a sensitivity analysis with cell reuse and skipped donors, and pair full-336 with 54-fixed shuffled-gene controls.
