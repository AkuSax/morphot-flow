# recovery-s03 · CAMEO-Lung column order: record-level verification on real shards

## Result

**Status: `verified`.** The order of the 343 `gexp`/`spot_gexp` columns in
`theislab/CAMEO-Lung` @ `5cfbe431d628efa1086b680627bea5b9913530c8` was recovered by
exact record-level matching against public GEO GSE250346 transcripts. It was
verified independently on two samples.

- Order checksum (post-correction names, `sha256("\n".join(names))`, no trailing newline):
  **`3730fcbfabcfa10f3fc93d2e29ef332a855625993be318341900ca83b15e7946`**
- Order file: `local/phase2/recovery-s03/cameo_lung_gene_order.json` (git-ignored).
  File SHA-256: `bfd7467cf0a750d897edf84f62d1370e02f8fa8f22d633aa015824a2e61216aa`
  (also in `cameo_lung_gene_order.json.sha256`).
- **Decoding version:** the column *contents* match the current, post-correction GEO
  identities. The column *order* is exactly alphabetical under the **pre-correction**
  labels. Rule, measured: `order = [ORIGINAL_TO_CORRECTED.get(g, g) for g in sorted(panel)]`.
  So the column at the alphabetical position of "ACTA2" holds MRC1, and so on for all 35
  swapped genes. An author list named by alphabetical position, or one that uses the old
  labels, is wrong for exactly these 35 columns.

## Evidence

| ID | Source | Class | What it shows |
|---|---|---|---|
| S1 | `dataset_info.json`, `state.json`, README at the pinned revision (token, HTTP 200) | measured | `features` holds only dtype and shape (`gexp` Array2D [200, 343], `spot_gexp` Array2D **[1, 343]**). No gene names. 52 shards, 71,309 rows. `download_checksums` points to the author repo `theislab-multimodal-ssl/lung_GAT_scvi_PCA_UNI_CONCH_CTtranspath`. |
| S2 | Arrow schema metadata (shard 0) | measured | Only the `huggingface` key, which repeats S1. No feature names. **No `documented` list exists in the release.** |
| S3 | Author org `theislab-multimodal-ssl`: 10 datasets, all `gated: manual` | measured | Tree listing works. Every file fetch returns 403 "awaiting a review from the repo authors". That includes `breast_median98_gene_order.csv`, `metadata.csv`, the lung `spatialdata/lung/*.zarr/tables/table/var/_index/0` (these would hold per-sample gene names) and `dataset_info.json` in the lung repos. Access is per repo, not per file. No lung gene-order CSV is listed. |
| S4 | Name scan of all 52 shards (`meta/shard_names.txt`, per-shard SHA-256) | measured | 23 release names and 71,309 niches, matching the card. The names follow the pre-publication scheme (`…LF`/`…MF`, mapped to GEO `…LA`/`…MA`). Each shard holds 1–3 samples. |
| S5 | Sample A: shard 00000 (SHA `03366ca2…20f0`) vs GEO GSM7990543 transcripts (SHA `bef62c87…514a`) | measured | `spot_gexp == gexp[mask].sum(0)` holds in 1,372/1,372 niches. 14,416 unique release cells. **D1:** offset (0, 0), **12,667 cells paired** (0.879 of release), **343/343 columns matched**, 0 ambiguous, 0 zero, 35/35 swapped genes matched. D2 and D3: 0 pairs, offset support 1 (`unresolved`). |
| S6 | Sample B: shard 00044 (SHA `014ba89a…`) vs the s02 GEO sample (SHA `1764030b…`) | measured | Integrity holds in 808/808 niches. 12,441 unique cells. **D1:** offset (0, 0), **9,481 paired** (0.762), **343/343 matched**, 0 ambiguous. Same order checksum as S5. D2 and D3: 0 pairs. |
| S7 | `label_version` on the recovered order (S5 and S6) | measured | Alphabetical under corrected names: no (35 positions differ). Alphabetical under original names: **yes (0 positions differ)**. |
| S8 | Sorted set of recovered names | measured | Checksum `ae3a7df6…f158` equals the Supplementary Table 8 digest (s02 E20). |

Shard–sample mapping, sample names and raw outputs are in `local/phase2/recovery-s03/`
(`meta/`, `check/`). Release sample names are withheld here, as in s02. The GEO accession of
sample A is given only so the result can be reproduced.

## Method

1. Downloaded the release metadata with the user's token and checked the schema
   (S1, S2). Re-probed the author repos (S3).
2. The s02 runner `record_check.read_release` rejects the real shards ("inconsistent
   shapes") because `spot_gexp` is `[1, 343]`. The new `cameo_s03.read_release` accepts
   both layouts and can pool one sample across several shards. Pairing and matching are
   s02's `check_one`, unchanged: strict signature-unique pairing, 3 µm tolerance,
   mode offset, and `match_columns` on whole-vector equality only.
3. Source counts come from `source.read_transcripts`. D1 = cell-assigned transcripts,
   qv ≥ 20, controls removed. The release counts are exactly the Xenium default
   whole-cell qv ≥ 20 counts. `cell_coords` share the GEO transcript frame
   (offset 0, 0). D2 and D3 (nucleus) never pair.
4. Decoding version: `label_version` tests whether the order is a plain sort under the
   corrected or the original names (GEO RDS README map, 35 genes, closed permutation).

## Caveats

- Identities are the GEO *current* labels. That they are biologically correct relies
  on the GEO correction (documented) and the s02 marker check (inferred). Counts per
  codeword equal the current GEO file exactly, so CAMEO used the same decoded
  transcripts, and only the labels and the sort differ (inferred from S5–S7).
- Two of 23 samples were checked. The remaining samples share the same Array2D schema
  and a single dataset-wide column axis. Per-sample differences are not tested but are
  not expected.
- Paired fractions are below 1. Unpaired release cells have non-unique signatures or
  centroid ties under strict mode. This does not affect matching: every column matched
  uniquely on more than 9k cells.
- No author list exists to compare (status `documented` not available). If one appears,
  compare its checksum against the one above. Expect a mismatch on the 35 swapped genes
  if it uses the old labels.
- Expression counts were used only for identity matching. No biological analysis was run.

## Code and tests

- `phase2/feasibility/recovery_s03/cameo_s03.py`: nested-aware reader, multi-shard pooling,
  `label_version`, `ORIGINAL_TO_CORRECTED`, and `write_order` (JSON with names,
  checksum, per-column pre-correction label and provenance). It is also a CLI. The s02
  files are unchanged.
- `phase2/feasibility/recovery_s03/test_cameo_s03.py`: 8 synthetic tests (s02 rejects
  the real layout and s03 accepts it, flat layout still works, cross-shard pooling,
  verified order file and checksum with no sample or cell names in the output, wrong
  definition never verified and no file written, map closure, label-version flags).
  The suite has 45 tests, 0 failures, and is clean under `-W error`.

## Reproduction

Token use: `HF_TOKEN` from the user's secret file, only inside the command, never echoed.

```bash
R=5cfbe431d628efa1086b680627bea5b9913530c8
curl -sL -H "Authorization: Bearer $(cat <token-file>)" \
  -o local/phase2/recovery-s03/shards/data-00000-of-00052.arrow \
  https://huggingface.co/datasets/theislab/CAMEO-Lung/resolve/$R/data-00000-of-00052.arrow
# GEO per-sample path: https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7990nnn/GSM7990543/suppl/<file>_transcripts.csv.gz
#   -> local/phase2/recovery-s03/geo/A/
```

```powershell
.\run.ps1 python -m phase2.feasibility.recovery_s03.cameo_s03 local/phase2/recovery-s03/geo/A local/phase2/recovery-s03/shards/data-00000-of-00052.arrow --order-out local/phase2/recovery-s03/cameo_lung_gene_order.json
.\run.ps1 python -m phase2.feasibility.recovery_s03.cameo_s03 local/phase2/downloads/gse250346 local/phase2/recovery-s03/shards/data-00044-of-00052.arrow
.\run.ps1 python -m unittest discover -s phase2/feasibility/recovery -t . -p "test_*.py"
```

Each check runs in 17–38 s on CPU. Cloud: none used, so there are no VMs and no spend.
About 26 GB was downloaded for the shard name scan. Only shards 00000 and 00044 are
kept (1.0 GB).

## Open

- Optional: the author repos stay at 403 until manual approval. A `documented` list, if
  one is ever released, should be checked against the checksum above.
- Downstream: load the order by checksum, and do not use positional or alphabetical
  names.
