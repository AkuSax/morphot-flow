# reference-s02 · Panel-gene detection in the reference

Prior run: reference-s01, sealed in commit ec5bcec. Read your own
`phase2/feasibility/reference/REPORT.md` first.

## Inputs (read-only)

- `local/phase2/downloads/gse136831/GSE136831_RawCounts_Sparse.mtx.gz` with
  `SHA256SUMS`. The user approved the download. The coordinator fetched it. Verify the
  hash before use.
- Your s01 scratch: gene IDs, barcodes, cell metadata, panel set, HGNC table.

## Measure

1. Header, orientation and dimensions of the matrix. Confirm that they agree with the
   gene, barcode and metadata files.
2. Stream the file. Keep only the panel genes: the 336 exact matches, plus CTGF tracked
   separately as the CCN2 alias candidate. Peak memory under 4 GB. Other workers run
   concurrently.
3. Per gene, for IPF and Control cells, excluding multiplets: the detection fraction
   and the mean UMI per cell. Report COPD separately and exclude it from conclusions.
   Give the between-donor spread of detection as quantiles, without donor IDs.
4. The panel's share of total UMI per cell, by group and lineage.
5. Genes detected in fewer than 1% of cells in both groups. These carry little signal
   for the shuffled-gene control.
6. Mixtures as in `phase2/EXPERIMENT.md`: 100 cells within one donor, summed raw panel
   counts, donor-balanced within group, seeds 0–4. Report the distribution of panel
   totals per mixture, zero-total mixtures and the lineage mix. Repeat with
   lineage-stratified sampling that matches the spatial lineage fractions from s01 as a
   sensitivity variant. These are descriptive. No model fitting.

## Rules

No training. Keep per-cell and per-donor arrays in `local/phase2/reference-s02/`.
Committed outputs: compact per-gene CSV (gene symbols are fine) and aggregate JSON, with
no participant identifiers. Put the analysis as a runnable module in your role
directory, with synthetic tests for new logic (for example a tiny mtx fixture).
Update SUMMARY.md, REPORT.md (add "Panel detection in the reference" under Assessment
and keep the s01 content) and findings.json with `"run": "reference-s02"`. Check with
`.\run.ps1 python -m phase2.feasibility.handoff check reference-s02`.
