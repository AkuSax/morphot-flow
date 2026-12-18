# recovery-s01 · Feature mapping recovery

Question: can we recover the verified order of the 343 `spot_gexp` columns in
theislab/CAMEO-Lung at revision `5cfbe431d628efa1086b680627bea5b9913530c8`?

## Known context

- The pinned card lists `img_embed` (UNI, 1,024) and `spot_gexp` [1, 343]. It has no
  `gene_names`, patient or row-ID field. The dataset is gated; `dataset_info.json`
  and `state.json` returned HTTP 401 to anonymous Python. The user has browser
  access only; you have no credentials.
- A discussion asks for the column order:
  https://huggingface.co/datasets/theislab/CAMEO-Lung/discussions/8
- CAMEO paper: https://arxiv.org/abs/2611.30601 (v2). Source study: Vannan et al.,
  Nat Genet 2025, https://doi.org/10.1038/s41588-025-02080-x ; GEO GSE250346.
- Read `phase2/data/README.md` and `phase2/data/probe.py` for prior checks.

## Investigate

1. Pinned release: card, file list, commit history (`/api/datasets/.../commits/main`),
   other revisions, any public metadata file that lists features.
2. CAMEO paper and supplement: panel description, preprocessing, gene lists.
3. Public code: theislab GitHub repositories, release/preprocessing scripts, commit
   history; any hard-coded or exported gene list and the order it implies.
4. All dataset discussions and author replies; related HF datasets from the same org.
5. Original Xenium panel: GSE250346 feature lists, panel files, Seurat feature order,
   10x panel definitions. Record exact counts and whether 343 matches.
6. Record-level correspondence: could exact integer counts of one patch, recomputed from
   original per-cell Xenium data, identify each column uniquely? Specify the inputs,
   the check, and failure modes (normalization, filtering, control probes, duplicates).
   Do not run it on real data in this assignment.

Distinguish documented from inferred mappings. Never assume alphabetical or panel-file
order. Aggregate correlations do not prove identity. Use no held-out evaluation outcomes.

## Implement (phase2/feasibility/recovery/)

Expose at least:

- `compare_names(release, source)` → dict with `status` in contract vocabulary,
  `exact`, `missing`, `extra`, `duplicates`, `ambiguous`, `normalized` (counts and
  synthetic-safe name lists), and `order` (list of source indices) only when a unique
  bijection exists.
- `match_columns(release_counts, source_counts)` → exact column correspondence from
  row-aligned integer matrices [N, G_r] and [N, G_s]. Return `order`, `unmatched`,
  `ambiguous` (columns with identical vectors, e.g. all-zero), and `status`
  (`verified` only for a unique exact bijection). Never use correlation.
- `checksum(names)` → SHA-256 of an ordered list, newline-joined UTF-8.

Synthetic tests: identity, permutation recovery, missing and extra columns, duplicate
names, case/version normalization reported separately, tied columns stay ambiguous,
nonfinite or non-integer input rejected, too few rows to separate columns.

## Deliver

Per `phase2/feasibility/CONTRACT.md`: SUMMARY.md, REPORT.md, findings.json, tests.
In REPORT.md also include: mapping recovery assessment, specific unresolved
dependencies, and a draft (unsent) message to the CAMEO authors requesting the ordered
feature list, sample manifest and preprocessing record. Do not post or send it.
