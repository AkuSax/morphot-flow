# panel-s01 Report: Panel Verification and Candidate Protocol v2

## Question

Is B19's 342-gene post-QV output in GSE250346 B1 caused solely by all raw `VPREB3` transcripts falling below `QV 20`, and does candidate protocol v2 (locked sorted 343-gene panel with pre-QV raw target verification and no silent zero-filling for unverified targets) exactly reproduce passing samples and match `v1 + zero column` for B19?

## Evidence inventory

### Local inputs and cached v1 outputs (read-only)
- **Locked panel:** `local/phase2/reconstruction-s01/panel_T8_sorted.json` — 343 unique, sorted, non-control genes; exact SHA-256 `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`.
- **Private code and donor maps:** `local/phase2/b1-s01/evidence_codes_private.json`, `local/phase2/b1-s01/manifest.json`, and `local/phase2/reconstruction-s01/documented_gsm_to_donor_lungmap.json` (real IDs kept strictly in ignored `local/` scratch).
- **Local raw inputs:** 20 of 24 samples have both raw transcripts and registered H&E locally (8.48 GB transcripts, 7.82 GB H&E), including B19 and B20. **Missing locally:** 4 samples — B06, B12, B23 (missing both files) and B24 (missing transcripts; H&E present).
- **Cached v1 outputs:** All 24 samples present in `local/phase2/b1-s01/vm/run1/` and `vm/run2/`.
- **Reference gene list:** `local/phase2/reference-s01/GSE136831_AllCells.GeneIDs.txt.gz` (read-only).

### Generated scratch evidence (`local/phase2/panel-s01/`, ignored)
- `b19_independent_recount.json`: stdlib `gzip` + `csv.DictReader` recount of B19 raw transcripts (independent of `pandas`).
- `donor_link_check_private.json`: private verification that B19 and B20 map to the same donor (`same_donor: true`).
- `v1_all24_audit.json`: audit of all 24 `vm/run1` vs `vm/run2` outputs (hashes, counts conservation, panel SHA-256, donor presence, tile totals).
- `b19_v2_vs_v1.json`, `passing_controls_v2_vs_v1.json`: exact elementwise comparison of candidate protocol v2 rebuilds against v1 outputs.

### Evidence classification
- **Measured:** B19 raw transcript counts (`8,319,180` raw, `34,565` control, `1,617,944` low-QV, `33,309` control+low-QV, `6,699,980` kept), `VPREB3` raw count (`82`), QV range (`3.6867657`–`18.445515`), `0` surviving at `QV >= 20`, 24/24 cached v1 replay identity, 56,707 total tiles, 138 zero-total tiles across 10 samples, cohort-wide `VPREB3` sparsity (2–75 retained counts across 23 passing samples), GSE136831 exact-name overlap (336/343 including `VPREB3`), and exact v2 rebuild agreement for B19, B08, and B20.
- **Documented:** Panel checksum specification and baseline thresholds from `phase2/validity/CONTRACT.md` (locked baseline commit `8a93d0c`).
- **Inferred:** B19's zero retained `VPREB3` counts are consistent with extreme biological/assay sparsity across the cohort (even B20 has only 3 retained counts and B09 has 2) rather than a missing probe or corrupted panel.
- **Unknown:** Pre-QV raw target membership for the 17 local samples not yet raw-rebuilt under v2 and the 4 samples whose raw transcript files are missing locally (B06, B12, B23, B24).

## Assessment

### 1. Independent B19 raw recount
Using stdlib `gzip` + `csv.DictReader` (independent of `pandas` and `single_sample.py`):
- Total raw rows: **8,319,180**; controls (`NegControl`/`Unassigned`/`Blank`): **34,565**; low-QV (`!(qv >= 20.0)`): **1,617,944**; control and low-QV: **33,309**; kept: **6,699,980**.
- Unique raw non-control targets before QV filtering: **343** (exact set match to locked panel; `missing_from_raw_targets: []`, `unexpected_raw_targets: []`).
- Unique kept non-control targets post-QV: **342** (`missing_from_kept_targets: ["VPREB3"]`).
- `VPREB3` (sorted index **332** of 343; control-prefix match: `False`): **82** raw records, min QV `3.6867657`, max QV `18.445515`, **0** records with `QV >= 20`.
- B19 and B20 share the exact same documented donor (`same_donor: true`, verified privately in `local/phase2/panel-s01/donor_link_check_private.json`).

### 2. All-24 cached v1 output audit and cohort `VPREB3` sparsity
- **24/24** samples are hash-identical between `vm/run1` and `vm/run2` (`X`, `Y`, `row_id`, `genes`, `shape_X`, `shape_Y`).
- **24/24** conserve transcript counts (`patch_sum + unassigned == filtered`), pass `batch` construction, and have documented donor assignments (**19 unique donors**).
- **23/24** match the locked 343-gene panel SHA-256; only **B19** fails (`342` genes).
- **Exact tile total:** **56,707** tiles across 24 samples.
- **Zero-total tiles:** **138** across 10 samples (`B05`: 3, `B07`: 6, `B09`: 10, `B11`: 47, `B14`: 13, `B15`: 9, `B16`: 19, `B17`: 5, `B22`: 4, `B24`: 22). B19 has **0** zero-total tiles.
- **Cohort `VPREB3` retained counts:** all 23 passing samples range from **2** (`B09`, 2/167 tiles) to **75** (`B15`, 73/5,923 tiles); B20 has **3** (3/875 tiles).
- **336-gene projection:** `VPREB3` **is** present in the 336-gene exact-name overlap with `GSE136831_AllCells.GeneIDs.txt.gz`. The 7 exact-name misses are `CCN2`, `CD68`, `FKBP11`, `MS4A7`, `PDGFRA`, `SAA2`, and `SOX2`.

### 3. Candidate protocol v2 raw rebuild comparisons
Rebuilding from raw inputs into `local/phase2/panel-s01/rebuild/` with `protocol_v2.run_v2` (without modifying `phase2/b1/build.py` or `single_sample.py`):

| Sample | Wall (s) | Panel v2 pass | `measured_zero_retained` | `Y` shape | `X`, `row_ids`, tile totals exact | `Y` comparison |
|---|---:|---|---|---|---|---|
| **B19** | 204.68 | `True` | `{"VPREB3": 82}` | `[2042, 343]` | exact (`2,042` rows) | exact match to `v1 + zero column` at index 332; all 342 v1 columns exact; registration peak exact |
| **B08** | 115.50 | `True` | `{}` | `[341, 343]` | exact (`341` rows) | exact match to `v1` |
| **B20** | 159.42 | `True` | `{}` | `[875, 343]` | exact (`875` rows) | exact match to `v1` |

### 4. Eligibility and donor coverage: B19 included (v2) vs excluded

| Policy | Samples | Unique donors | Total tiles | Notes |
|---|---:|---:|---:|---|
| B19 included (candidate v2) | 24 | 19 | 56,707 | `VPREB3` flagged as `measured_zero_retained` (`82` raw, `0` kept); constant-truth PCC excludes zero-variance genes per sample |
| B19 excluded | 23 | 19 | 54,665 | Drops 2,042 tiles (3.60% of cohort; 70.0% of that donor's 2,917 tiles), keeps donor via B20 (875 tiles) |

No prediction results were used to compare these rules.

## Utilities and tests

- `phase2/validity/panel/panel-s01/protocol_v2.py`:
  - `verify_locked_panel` / `load_and_verify_panel`: enforces sorted unique 343-gene panel, rejects duplicates, case-fold collisions, control prefixes, and SHA-256 mismatch.
  - `verify_raw_targets` / `read_transcripts_v2`: verifies raw non-control targets **before** QV filtering; distinguishes `missing_raw_targets` (hard fail, no silent zero-fill) from `measured_zero_retained` (flagged pass); flags `unexpected_raw_targets` and `ambiguous_casefold_targets`.
  - `insert_zero_column`, `project_genes`, `normalize_counts` (scale `10,000` + `log1p`, exact zero row on zero-total tiles with no NaN/Inf), and `run_v2`.
- `phase2/validity/panel/panel-s01/test_panel.py`: **16 stdlib `unittest` tests** on synthetic fixtures (no network), covering missing raw targets, all-low-QV targets, QV exactly 20 vs 19.9999, unexpected genes, ambiguous case-fold targets, reordered inputs, duplicate panel names, unsorted panel, SHA-256 mismatch, control-prefix rejection, `insert_zero_column`, 336-gene projection, `10,000` + `log1p` normalization with zero-total tiles, and constant-truth PCC exclusion via `phase2.design.score`.

### Reproducible commands
```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/validity/panel/panel-s01 -p "test_*.py" -v
.\run.ps1 python -m phase2.validity.handoff check panel-s01
```
Result: `Ran 16 tests in 0.948s — OK`.

## Unresolved dependencies

- **4 missing local raw inputs** (`B06`, `B12`, `B23` missing transcripts+HE; `B24` missing transcripts): need fetch from public GEO to run raw v2 pre-QV target verification.
- **17 local samples not yet raw-rebuilt under v2**: cached v1 outputs already match the 343-gene panel post-QV (so all 343 targets are necessarily present pre-QV for them), but full raw v2 rebuilds verifying zero unexpected non-control targets were skipped to avoid long runtime on 16+ GB of compressed files during this audit pass.
- **User policy decision:** choose between candidate protocol v2 (retain B19 with flagged zero-retained `VPREB3`) vs excluding B19.

## Recommendation

Adopt **candidate protocol v2** as the recommended specification for B1 pending user approval and full 24-sample raw v2 verification.

### Limitations and reversal evidence
- **Limitation:** Full raw v2 rebuilds were executed for 3/24 samples (B08, B19, B20). For the other 21 samples, all 343 targets passed post-QV in cached v1 outputs, which proves panel completeness post-QV, not absence of unexpected low-QV non-control features pre-QV.
- **What would reverse this recommendation:** (1) any of the remaining 21 samples showing an unexpected non-control target, duplicate/ambiguous mapping, or missing raw target pre-QV; (2) any discrepancy in counts, row/column identities, or image features between v1 and raw v2 rebuilds on the remaining 21 samples; or (3) a user decision to exclude any sample with a zero-retained gene regardless of pre-QV verification.
