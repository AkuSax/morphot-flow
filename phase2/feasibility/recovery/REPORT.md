# recovery-s01 · Feature mapping recovery

## Question

Can we recover the verified order of the 343 `spot_gexp` columns in
`theislab/CAMEO-Lung` at revision `5cfbe431d628efa1086b680627bea5b9913530c8`?

**Answer:** No, not from public sources as of 2026-12-18. The mapping status is
`unresolved`. Two routes remain: a `documented` list from the authors, or a
`verified` exact record-level check that needs gated release rows. This run
implements and tests the utilities for that check.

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

Tests: `.\run.ps1 python -m unittest discover -s phase2/feasibility/recovery -t . -p "test_*.py"`.
**24 tests, 0 failures, under 1 s** (also clean with `-W error`). They cover:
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

## Unresolved dependencies

| ID | Dependency | Owner | Blocking |
|---|---|---|---|
| U1 | Ordered 343-feature list for revision `5cfbe43`, with its decoding version (pre- or post-August 2024 correction) and SHA-256 | authors | yes |
| U2 | Extraction record: count definition (cell or nucleus, qv filter), source files and version, coordinate frame, 200-cell cap | authors | no (it narrows D1–D3) |
| U3 | One gated release shard (the user has browser access) and approval to fetch one public GEO per-sample `transcripts.csv.gz` (over 25 MB) for the record-level check | user | yes, for `verified` |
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
