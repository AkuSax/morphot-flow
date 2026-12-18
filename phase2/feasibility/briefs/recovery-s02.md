# recovery-s02 · Power of the record-level check and a turnkey runner

Prior run: recovery-s01, sealed in commit ec5bcec. Read your own
`phase2/feasibility/recovery/REPORT.md` first, especially the record-level design.

The release shard remains gated. Do not attempt to access it. The user may later
download one shard through the browser. This run measures whether the design can
succeed on the public side and makes the check a single command.

## Inputs (read-only)

- `local/phase2/downloads/gse250346/`: one sample's public `transcripts.csv.gz` with
  `SHA256SUMS`. The coordinator measured that this sample's donor is a CAMEO-Lung
  patient (one sample in the published training split). Downloads were approved.

## Measure (source side only)

For each count definition D1 (cell, qv ≥ 20, controls removed), D2 (nucleus overlap,
no qv filter, controls removed) and D3 (nucleus, qv ≥ 20), report:

- cells; panel features present (expect 343) and their name-set checksum;
- the fraction of cells unique by truncated integer centroid, by `row_signatures`, and by both;
- columns that are tied or all zero in this sample, i.e. columns `match_columns` would
  leave ambiguous if this sample were the release (permute columns with a fixed seed and
  run it on the source matrix against itself);
- the number of cells needed for no ties among nonzero columns (subsample curve).

Also report whether the corrected-label names in this file equal the Supplementary
Table 8 set, and what fraction of the 35 swapped genes is nonzero here.

## Build

`phase2/feasibility/recovery/record_check.py`: a CLI that takes a release Arrow shard
path, a transcripts path, a sample name and a definition, and writes only aggregate
JSON (status, matched, ambiguous, unmatched, checksum of the recovered order) to a
scratch directory. Never print identifiers or rows. Test it on a tiny synthetic Arrow
file (pyarrow is installed) that mimics the card schema (`name`, `gexp`, `mask`,
`cell_coords`, `spot_gexp`).

## Rules

Peak memory under 3 GB, streaming reads. Other workers run concurrently. Arrays stay in
`local/phase2/recovery-s02/`. Committed files contain aggregates only. Update SUMMARY.md,
REPORT.md (add "Record-level power on public data" under Assessment and keep the s01
content) and findings.json with `"run": "recovery-s02"`. Check with
`.\run.ps1 python -m phase2.feasibility.handoff check recovery-s02`.
