# recovery-s02 · Feature mapping recovery: record-level power and a turnkey runner

recovery-s02 extends recovery-s01 (sealed in commit ec5bcec). The s01 text is kept below.
New in s02: evidence E17–E20, the Assessment section "Record-level power on public data",
`source.py`, `record_check.py` and `power.py`, 13 more tests, and an updated U3 and
recommendation.

## Question

Can we recover the verified order of the 343 `spot_gexp` columns in
`theislab/CAMEO-Lung` at revision `5cfbe431d628efa1086b680627bea5b9913530c8`?

**Answer:** No, not from public sources as of 2026-12-18. The mapping status is
`unresolved`. Two routes remain: a `documented` list from the authors, or a
`verified` exact record-level check that needs gated release rows. This run
implements and tests the utilities for that check.

**s02 answer (measured on public data, simulated release):** the source side has enough power.
In one public GEO sample, every one of the 343 columns is nonzero and no two columns tie
under any of D1–D3. A self-permutation test recovers the full order under every definition.
A simulated release built from this sample reaches `verified` through the one-command runner.
The real release shard is still the only missing input (U3).

## Evidence inventory

All probes were anonymous, used no token and fetched no data files. Scratch scripts and
outputs are in `local/phase2/recovery-s01/` (ignored by Git).

| ID | Source | Link | Class | What it shows |
|---|---|---|---|---|
| E1 | HF revision API, pinned | https://huggingface.co/api/datasets/theislab/CAMEO-Lung/revision/5cfbe431d628efa1086b680627bea5b9913530c8 | measured (`hf_probe.py` → `hf_probe.json`) | `gated: auto`. 52 Arrow shards, `dataset_info.json` (15,229 B), `state.json` (3,259 B), README. No feature-list file. |
| E2 | HF gated endpoints | `/commits/main`, `/refs`, `raw/.../README.md`, `resolve/.../{dataset_info.json,state.json,*.arrow}`, `refs/convert/parquet` files, datasets-server `/info` | measured (`hf_probe.json`, inline HEAD calls) | All return HTTP 401 anonymously. The tree and revision APIs, the blob page and `resolve/.../README.md` return 200. |
| E3 | Tree API on 4 reachable revisions: `aba3052` (DOI commit, 2026-02-27), `2f6ecdb`, `92a6617` (PR 6), `5cfbe43` | https://huggingface.co/api/datasets/theislab/CAMEO-Lung/tree/5cfbe431d628efa1086b680627bea5b9913530c8 | measured (`trees.json`) | All 52 shards, `dataset_info.json` and `state.json` have identical blob oids. Only README differs. The Parquet branch (`e30170e`) holds 8 `partial-train` files (1.31 GB). The viewer reports a partial 69,792 rows. |
| E4 | Pinned card | https://huggingface.co/datasets/theislab/CAMEO-Lung/blob/5cfbe431d628efa1086b680627bea5b9913530c8/README.md ("Column Descriptions") | documented | `gexp` float32 (200, 343) raw per-cell counts. `spot_gexp` = sum over valid cells. `cell_coords` int32 slide-global µm, truncated. 71,309 niches, 23 samples, 19 patients. No gene-name, row-ID or patient field. |
| E5 | PR 6 description | https://huggingface.co/datasets/theislab/CAMEO-Lung/discussions/6 | documented | "The data itself is unchanged" (card-only fix for `cell_coords`). |
| E6 | Discussion 8 | https://huggingface.co/datasets/theislab/CAMEO-Lung/discussions/8 | documented (the request exists); its analysis is a third-party claim | Asks for the gene order and has no reply. Reports alphabetical-order fit r = 0.82 on log means with ~15–20 strong deviants (ITGB6, CCL21, JCHAIN, CCL18). Notes a `breast_median98_gene_order.csv` in a gated repo. |
| E7 | Discussions 1–7 | https://huggingface.co/datasets/theislab/CAMEO-Lung/discussions | measured (`discussions.json`) | Access requests, the Parquet bot and PR 6. None gives features. |
| E8 | Gated author repo `theislab-multimodal-ssl/human-xenium` (last modified 2025-05-09) | https://huggingface.co/datasets/theislab-multimodal-ssl/human-xenium | measured (`human_xenium_dirs.json`) | Lists `anndata/gse250346/lung.h5ad` (1.05 GB), `anndata/{train,test}/lung/*.h5ad` (including `*_median55*`) and `breast_median98_gene_order.csv` (1,680 B). There is no lung gene-order file. Every file except README returns 401. |
| E9 | CAMEO paper v2 | https://arxiv.org/html/2611.30601v2 (Sec. 4.1, App. A, I, J, Table 3) | documented | No gene list or panel description. Preprocessing is described only at niche level. Code "will be released upon publication". Cites the 2023 bioRxiv version of the source study. Table 3 lists samples per split (identifiers withheld here). |
| E10 | GitHub search API, anonymous | https://api.github.com/search/repositories?q=CAMEO+org:theislab | measured (`github_search.json`) | 0 hits for CAMEO in theislab. An absent search hit does not prove the code does not exist. |
| E11 | GEO RDS README | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_RDS_README.txt ("DIRECTIONS FOR SAMPLE-LEVEL TRANSCRIPTS.CSV FILES") | documented | Keep qv ≥ 20 and drop NegControlProbe, NegControlCodeword and UnassignedCodeword features. "343 unique gene IDs should remain after filtering." Old sample names are kept "for posterity". |
| E12 | GEO RDS README | same URL ("IMPORTANT! CHANGES FROM PRIOR VERSIONS") | documented; cycle structure measured (`swap_table.json`) | A decoding error mislabeled 35 genes in pre-publication data. The original→corrected map is a closed permutation of the same 35 names, with cycles of length 2, 3, 3, 3, 7 and 17. |
| E13 | Nature Genetics methods | https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/ (Methods) | documented | 343 genes = 246 from an early Xenium human lung base panel (PD_277) + 97 custom genes. QV < 20 removed. Nuclei kept with ≥ 12 transcripts, ≥ 10 genes and area 6–80 µm². Analysis versions xenium-1.1.0.2 (TMA1–4) and 2.0.0.10 (TMA5). Code: Banovich-Lab/Spatial_PF. |
| E14 | Source study code @ `99da8d1` | https://github.com/Banovich-Lab/Spatial_PF/blob/99da8d1954e0c2680f0b87a672ac5eda9f438178/preprocessing_and_celltype_annotation.R#L187-L190 | documented | Nucleus counts are built by `table()`/`pivot_wider` on transcripts with `overlaps_nucleus == 1`. That subset is drawn from unfiltered transcripts: the qv filter on line 187 goes to a different object. Sample names in the code use the pre-publication scheme. |
| E15 | GEO file list | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/filelist.txt | measured (`filelist.txt`) | Each sample has `transcripts.csv.gz` and a full Xenium output `.tar.gz` (which contains `cell_feature_matrix`). All are over 25 MB and none was fetched. The current names use the post-publication scheme. |
| E17 | Public GEO per-sample `transcripts.csv.gz` for one sample (name withheld). Coordinator-approved download in `local/phase2/downloads/gse250346/` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/ | measured (SHA-256 equals the `SHA256SUMS` entry, recomputed by `record_check`) | 1,807,166 transcripts and 541 features: 343 panel features plus 198 controls (137 UnassignedCodeword, 41 NegControlCodeword, 20 NegControlProbe). 60,200 transcripts are unassigned, 288,217 have qv < 20 and 749,169 overlap a nucleus. The file has no cell-centroid column. |
| E18 | Source-side power run | `python -m phase2.feasibility.recovery.power local/phase2/downloads/gse250346` → `local/phase2/recovery-s02/power.json` | measured (seed 0; 12 s; peak working set 338 MB) | The tables in "Record-level power on public data". |
| E19 | Simulated release, end to end | `local/phase2/recovery-s02/simulate_shard.py` → `simulated_shard.arrow`, `sim_check/` | measured (simulation; the centroid jitter is an assumption) | D2 counts with columns permuted (seed 5) and centroids floor(proxy + N(0, 1.5 µm)) + (1000, −700). 126 niches of ≤ 200 cells, each cell in 2 niches, as an IPC stream with FixedSizeList columns. The CLI (`auto all`) returns `verified` for D2 with 8,280 pairs and the true order checksum. D1 gets 0 pairs and D3 21 pairs (`inferred`). 4.2 s, peak 351 MB. |
| E20 | Supplementary Table 8 digests in sibling reports | `phase2/feasibility/reconstruction/REPORT.md` (Answers 2), `phase2/feasibility/reference/REPORT.md` (Panel used); table at https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02080-x/MediaObjects/41588_2025_2080_MOESM5_ESM.xlsx | measured here (comparison); the digests were measured by those workers | The sorted 343-name set of E17 hashes to `ae3a7df6…f158` without a trailing newline and to `cedde95c…c4a9` with one. Both equal the committed Table 8 digests. |
| E16 | 10x pre-designed panels | https://www.10xgenomics.com/support/software/xenium-panel-designer/latest/analysis/pre-designed-panels/pre-designed-xenium-v1 | documented (search summary only, page not opened; low confidence) | The current Xenium Human Lung panel has 289 genes, which does not match 343. The early PD_277 version is not public. |

## Assessment

### Mapping recovery assessment

| Candidate source of the order | Status | Why |
|---|---|---|
| Release files (`dataset_info.json`, Arrow schema metadata) | unresolved | Gated (E2). Discussion 8 reports that neither contains gene names. That is a third-party claim, which this run could not check. |
| Card, PR history, other revisions | unresolved | No field and no file (E3–E5). The data blobs have been identical since February 2026. |
| CAMEO paper and supplement | unresolved | No gene list (E9). |
| Public code | unresolved | No public CAMEO repository found (E10). Author files are gated (E8). |
| GEO panel (GSE250346) | gives the *set*, not the release *order* | Exactly 343 genes after control removal (E11, E13). The count matches the card. A matching name set does not establish order. |
| Alphabetical order (discussion 8) | inferred at most, **not usable** | Aggregate correlation does not prove identity. The strong deviants coincide with the relabeled genes (below). |
| Exact record-level check | proposed, can reach `verified` | See the design below. It needs gated rows (U3). |

**Decoding-version hazard (inferred, medium confidence).** All four deviating genes
named in discussion 8 are among the 35 relabeled genes (E12). That is 4/4, where
35/343 ≈ 10% would be expected by chance. The card's example sample name and the source code (E14)
use the pre-publication naming scheme, and the CAMEO paper cites the 2023 preprint. Taken
together, this suggests that the release counts may come from pre-correction data. In that case an author-supplied
name list may carry the old labels. Because the 35 names permute among themselves
(E12), name comparison (`compare_names`) cannot detect this. Only content matching
can. Any author list must state its decoding version, and the record-level check
should still be run.

### Record-level correspondence design (proposed, not run on real data)

The release stores exact per-cell integer counts (`gexp`, float32 is exact below 2^24) and
truncated centroids (E4). The column order can therefore be verified without author help.

1. **Inputs.** For one sample: the release rows (`name`, `gexp`, `mask`,
   `cell_coords`, `spot_gexp`) from one gated shard (U3). The source is the public GEO
   `transcripts.csv.gz` for the same sample (the cell ID carries a sample prefix, and
   old names are kept), or `cell_feature_matrix` from the Xenium output.
2. **Release integrity.** Check `spot_gexp == gexp[mask].sum(0)` exactly. Deduplicate cells
   repeated across patches by (centroid, row signature).
3. **Source counts under each candidate definition.** D1: whole cell, qv ≥ 20 (Xenium
   default). D2: nucleus-overlapping transcripts without a qv filter (E14). D3: nucleus, qv ≥ 20.
   Keep control and unassigned features as extra columns (`allow_extra_source=True`).
4. **Row pairing without column order.** Pair a release cell with a source cell only if
   `floor(x_centroid), floor(y_centroid)` match and `row_signatures` (sorted counts,
   invariant to column order) match. Drop any cell with more than one candidate. The
   definition with the highest unique-pair rate is the working definition. A near-zero rate
   for all definitions is itself a finding.
5. **Column match.** `match_columns(release_rows, source_rows, allow_extra_source=True)`.
   The order is `verified` only if all 343 columns pair uniquely. Then record
   `checksum(ordered source names)` and compare it with any author list.
6. **Separation.** A column stays ambiguous when its vector ties another (for example a gene
   undetected in the sampled cells). Add samples until no column is ambiguous, and report
   the residual count. Never break ties by correlation or position.

**Failure modes.**
- The count definition is unknown (D1–D3, Xenium version, re-decoding). If the GEO correction re-ran decoding rather than relabeling, counts can differ, and some columns stay unmatched.
- Cell filtering differs: source QC (≥ 12 transcripts) or release cells outside it. Only paired cells are used.
- Coordinate frames differ: the card says centroids are used "as-is", while the code applies per-TMA offsets.
- One Xenium output merges three samples.
- Release names use old sample names, so the sample mapping is needed (U5).
- Centroid truncation creates ties.
- Up to 200 cells per niche: a cap can break the `spot_gexp` check but not the column matching.
- Partially included cells are counted whole.
- Control probes are present or absent.
- Duplicate or all-zero columns.

### Record-level power on public data

Inputs: one public GEO sample (E17). Its donor is in the published CAMEO training split
(the coordinator measured this; it is not re-measured here). Command:
`python -m phase2.feasibility.recovery.power local/phase2/downloads/gse250346` (E18, seed 0).
Every number in this section is **measured** unless it is labelled otherwise. Controls are
removed in every definition.

| Quantity | D1 cell, qv ≥ 20 | D2 nucleus, any qv | D3 nucleus, qv ≥ 20 |
|---|---|---|---|
| Cells with ≥ 1 count | 12,575 | 12,554 | 12,543 |
| Transcripts counted | 1,466,631 | 745,120 | 617,749 |
| Median counts per cell | 103 | 52 | 43 |
| Panel features present | 343 | 343 | 343 |
| Unique by truncated centroid (proxy, see caveat 1) | 1.000 | 1.000 | 1.000 |
| Unique by `row_signatures` | 0.946 | 0.690 | 0.612 |
| Unique by both | 1.000 | 1.000 | 1.000 |
| Self-permutation `match_columns`, full sample | `verified`, 343/343, order correct | same | same |
| Tied / all-zero columns, full sample | 0 / 0 | 0 / 0 | 0 / 0 |
| Cells needed for no ties among nonzero columns (20/20 subsamples) | 2,000 | 1,000 | 1,000 |
| Cells needed for all 343 columns matched (20/20 subsamples) | 5,000 | 2,000 | 12,543 (5,000 gives 341–343) |
| Swapped genes (of 35) nonzero / uniquely matched | 35 / 35 | 35 / 35 | 35 / 35 |

The name-set checksum (sorted, v1.1 convention) is
`ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158` for every definition.

**Subsample curve.** Each cell gives the median columns matched / the maximum number of tied
nonzero columns / the median number of all-zero columns. There are 20 random subsamples per
size, and columns are permuted with a fixed seed and matched against the unpermuted subsample.

| Cells | D1 | D2 | D3 |
|---|---|---|---|
| 100 | 291.5 / 18 / 39.5 | 280.5 / 19 / 47.5 | 262 / 26 / 62.5 |
| 200 | 321.5 / 8 / 19 | 316.5 / 10 / 20.5 | 304 / 12 / 33 |
| 500 | 336 / 2 / 7 | 338 / 2 / 5 | 330 / 2 / 12.5 |
| 1,000 | 340 / 2 / 3 | 343 / 0 / 1 | 338 / 0 / 5 |
| 2,000 | 343 / 0 / 1 | 343 / 0 / 0 | 341 / 0 / 2 |
| 5,000 | 343 / 0 / 0 | 343 / 0 / 0 | 343 / 0 / 0 |

Above about 1,000 cells, the remaining failures are genes with no counts in the subsample,
not ties. The bottleneck is the number of **paired** cells, not the panel.

**Pairing on a simulated release.** The release is built from the same sample: columns
permuted, centroids = floor(proxy + Gaussian jitter) + a frame offset, then
`record_check.check_one`. The jitter stands in for the unknown gap between the segmentation
centroid and the proxy (**assumption**). The value is the paired fraction of release cells,
then the status. Every `verified` run recovered the true order and the offset.

| Scenario | D1 | D2 | D3 |
|---|---|---|---|
| Exact centroid, tolerance 0 | 0.946 `verified` | 0.690 `verified` | 0.612 `verified` |
| Jitter σ 1.5 µm, tolerance 3 | 0.905 `verified` | 0.659 `verified` | 0.586 `verified` |
| Jitter σ 3 µm, tolerance 3 | 0.543 `verified` | 0.396 `verified` | 0.350 `verified` |
| Jitter σ 3 µm, tolerance 3, `--loose` | 0.573 `verified` | 0.575 `verified` | 0.572 `unresolved` (317 matched) |

In the loose D3 run, nearby cells with the same low-count signature formed false pairs.
These false pairs left columns unmatched, so the check failed safe rather than returning a
wrong order. The default (strict) mode only pairs a source cell whose signature is unique
in the sample. Under strict pairing, all 12 runs were verified.

**Supplementary Table 8 and the decoding version.**
- *Set equality (measured, E20).* The 343 panel names in this file equal the Table 8 set:
  both sibling digests match.
- *What set equality cannot show (documented, E12).* The 35 swapped names permute among
  themselves, so set equality says nothing about the label version.
- *Label-version content check (inferred, medium confidence).* Correlations use log1p
  counts per cell against summed CD68, MARCO and FABP4 (myeloid markers outside the swap set).
  MRC1 correlates with these markers at r = 0.64, 0.58 and 0.54 under D1, D2 and D3. The
  column named ACTA2 gives r = 0.07, 0.05 and 0.03. Under pre-correction labels, the column
  named ACTA2 would hold the MRC1 signal (README example). So this file carries the corrected
  labels.
- *Gap in that check.* The panel has no smooth-muscle marker (MYH11, DES, CNN1 and TAGLN
  are absent), so the ACTA2 side is not tested.
- *Swapped genes are recoverable (measured).* All 35 swapped genes are nonzero and uniquely
  matched here, so content matching can tell the two label versions apart.

**Caveats.**
1. `transcripts.csv.gz` has no cell centroid (measured). The centroid uniqueness above uses
   the truncated mean transcript location. Real segmentation centroids were not measured.
   Ties in them are expected to be equally rare, because cells are several µm apart
   (inferred). `--cells` accepts a Xenium `cells.csv.gz`, which is inside the per-sample
   `.tar.gz` and was not fetched.
2. The number of cells the release keeps for this sample is unknown. If fewer than about
   1,000–5,000 cells pair (depending on the definition), some columns stay unmatched. The
   result is then `inferred`, not wrong (inferred).
3. If the release counts match none of D1–D3 exactly, pairing finds few or no cells and the
   status is `unresolved`. In E19, the wrong definitions gave 0 and 21 pairs and never
   reached `verified` (measured on the simulation).
4. If the release was built from pre-correction data, its per-codeword counts are the same
   and only the labels differ (documented, E12: the decoding file mapped codewords to the
   wrong genes). Content matching against this corrected file then still yields the true
   identities (inferred).

### Turnkey runner (recovery-s02)

`record_check.py` is a CLI. It streams the transcripts, and it memory-maps the Arrow shard
in IPC stream or file format, reading only the five card columns. It then:

1. checks `spot_gexp == gexp[mask].sum(0)` per niche;
2. deduplicates release cells by (centroid, signature);
3. estimates the frame offset from signature-unique pairs;
4. pairs cells under the strict rule;
5. runs `match_columns`.

`auto` tries every `name` in the shard, so the user does not need the release sample name.
The output is aggregate JSON only:
- status;
- counts (paired, matched, ambiguous, unmatched, zero columns, swapped genes matched);
- the offset;
- SHA-256 of the shard and transcripts files;
- the recovered-order checksum.

The sample appears only as a 12-character hash. `--write-order` also writes the ordered
public gene names to scratch, and only when the result is `verified`. Once the user has a
shard:

```powershell
.\run.ps1 python -m phase2.feasibility.recovery.record_check <shard.arrow> local/phase2/downloads/gse250346 auto all
```

The result goes to `local/phase2/recovery-s02/record_check/record_check_auto_all.json`.

## Utilities and tests

`phase2/feasibility/recovery/__init__.py`:

- `compare_names(release, source, aliases=None)` → `status`, `exact`, `normalized`
  (by rule: `ensembl_version`, `case_fold`, `alias` with a required `version`), `missing`,
  `extra`, `duplicates`, `ambiguous` and `order` (only for a unique bijection). An exact pair
  outranks a normalized pair. Contested names stay ambiguous. Status values: `verified` (all exact),
  `inferred` (bijection that needs normalization), `unresolved`. Code never returns `documented`.
- `match_columns(release_counts, source_counts, allow_extra_source=False)` → `order`,
  `partial`, `unmatched`, `ambiguous` (tied vector groups), `zero_release_columns`,
  `status`. Matching uses whole-vector equality only. Input that is non-finite, non-integer,
  negative, boolean, non-2-D or row-mismatched raises `ValueError`.
- `checksum(names)` → SHA-256 of `"\n".join(names)` in UTF-8, with no trailing newline.
- `row_signatures(counts)` → per-row key that does not depend on column order, used for step 4.
- `read_transcripts(path)` (s02, `source.py`) → per-cell counts under D1–D3, sorted panel
  names, a proxy centroid and aggregate statistics. Cell ids stay in memory only.
- `run_record_check(shard, transcripts, sample, definition, out)` (s02, `record_check.py`)
  → the aggregate report. The module is also the CLI described above. `estimate_offset` and
  `pair_records` are its pairing steps.
- `power.py` (s02) → the source-side measurements (`self_match`, `curve`, `table8_equal`,
  a simulated release).

Tests: `.\run.ps1 python -m unittest discover -s phase2/feasibility/recovery -t . -p "test_*.py"`.
**37 tests, 0 failures, about 1 s** (also clean with `-W error`). That is 24 from s01 in
`test_recovery.py` and 13 from s02 in `test_record_check.py`. The s02 tests use a synthetic
gzip transcripts table and synthetic Arrow shards in stream and file format, with padded
niches and two sample names. The s01 tests cover:
- identity and permutation recovery
- missing and extra names and columns
- duplicate names on either side
- case and version normalization, reported separately
- alias table versioning
- case-fold collisions
- exact-over-normalized precedence
- tied and all-zero columns staying ambiguous
- too few rows
- one-count-off columns not matched
- swapped-label recovery by content
- invalid input rejection
- checksum digest and order sensitivity
- row-signature invariance

The s02 tests cover:
- D1–D3 counts and the proxy centroid
- `verified` with the true order checksum
- no sample or cell names in the printed or written output
- `auto` with `all`, and directory input
- wrong definitions are never verified
- IPC file format and `--write-order`
- an absent sample
- tied columns giving `inferred` with no checksum
- a missing column being rejected
- strict versus loose pairing, two candidates in the box
- offset estimation
- `self_match` zero and tie reporting
- the curve and the Table 8 comparison
- the package wrapper

## Unresolved dependencies

| ID | Dependency | Owner | Blocking |
|---|---|---|---|
| U1 | Ordered 343-feature list for revision `5cfbe43`, with its decoding version (pre- or post-August 2024 correction) and SHA-256 | authors | yes |
| U2 | Extraction record: count definition (cell or nucleus, qv filter), source files and version, coordinate frame, 200-cell cap | authors | no (it narrows D1–D3) |
| U3 | One gated release shard that contains the E17 sample, downloaded by the user through the browser. The GEO transcripts are already local (s02). Which of the 52 shards holds this sample is unknown: `auto` reports paired cells per release name (hashed), so a shard without the sample shows 0 pairs. | user | yes, for `verified` |
| U4 | Whether to send the draft below. Workers may not post. | coordinator | no |
| U5 | Release sample manifest: release sample name → current GEO sample → donor | authors | no for the column order; yes for splits |

No changes to `phase2.data.make_batch` or `phase2.integration.linkage.audit` are needed.
`make_batch` documents that it cannot detect a permutation. The planned checks are
`checksum` at load time plus `match_columns` before use.

### Draft message to the CAMEO authors (unsent)

> **Subject:** CAMEO-Lung (rev 5cfbe43): ordered gene list, sample manifest and preprocessing record
>
> Dear CAMEO authors,
>
> Thank you for releasing CAMEO-Lung. We plan to use it for a benchmark and would like
> to cite the gene-level results correctly. Could you share the following for revision
> `5cfbe431d628efa1086b680627bea5b9913530c8`?
>
> 1. The ordered list of the 343 features for the `gexp` and `spot_gexp` columns, as
>    exported (for example `var_names` of the source AnnData), ideally as a file in the
>    repository with its SHA-256.
> 2. Which GSE250346 data version the counts come from. The GEO README describes a
>    codeword correction that relabeled 35 genes. Were the counts produced before or after it?
> 3. The sample manifest: each release `name` value with its GEO sample and donor. The
>    release names appear to follow the pre-publication naming.
> 4. The preprocessing record: whole-cell or nucleus counts, whether a qv ≥ 20 filter was used,
>    the Xenium output files and version, the coordinate frame of `cell_coords`, and
>    how niches with more than 200 cells were handled.
>
> This would also answer the open question in discussion 8. Thank you very much.

## Recommendation

Treat the identity of the `spot_gexp` and `gexp` columns as `unresolved`. Do not use
alphabetical, panel or GEO object order, and do not make any gene-level claim. The
January 20 decision experiment can use expression only in gene-agnostic ways until one
of the following holds: (a) the authors provide a `documented` ordered list with its
decoding version, or (b) the record-level check returns `verified`. Prefer to have both,
because the decoding-version hazard means a documented list alone could carry stale
labels. The fastest route under our control is U3: one shard and one GEO sample, then
`match_columns`.

**s02 update.** The source side is ready and has power (measured): 343/343 columns are
separable in this sample under D1–D3. About 1,000–5,000 paired cells are enough. The runner
verifies a simulated release in seconds with under 0.4 GB of memory. When the user supplies a
shard, run the single command in "Turnkey runner" and adopt the order only if the status is
`verified`. Record its `order_checksum`, `best_definition`, offset and file hashes. If the
status is `inferred` or `unresolved`, try another shard, or add `--cells` with the Xenium
`cells.csv.gz` (it needs approval for a > 25 MB download). Keep the column identity
`unresolved` until then.
