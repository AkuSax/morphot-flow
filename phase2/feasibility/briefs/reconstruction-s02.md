# reconstruction-s02 · Single-sample reconstruction test

Prior run: reconstruction-s01, sealed in commit ec5bcec. Read your own
`phase2/feasibility/reconstruction/REPORT.md` first. Its section "Smallest
single-sample reconstruction test" is now the preregistered protocol. Run it as written.
Do not change the pass criteria. Report any step that cannot be run as written.

## Inputs (read-only)

- `local/phase2/downloads/gse250346/`: the smallest documented sample's
  `transcripts.csv.gz` and `registered_HE.tiff.gz`, with `SHA256SUMS`. Verify the
  hashes first. Downloads were approved by the user. The coordinator fetched them.
- Your s01 scratch: Supplementary Table 8 panel set and the LungMAP donor link.
- The coordinator measured that this sample's donor is one of the 19 CAMEO-Lung
  patients (a control in the published training split).

## Rules

- Placeholder image features only (per-channel mean and std or similar). No encoder,
  no model fitting, no GraphSAGE embeddings, no RNA-derived inputs to X.
- Peak memory under 4 GB. Stream the TIFF in row bands and the transcripts in chunks.
  Other workers run concurrently.
- Large arrays, patch tables and images stay in `local/phase2/reconstruction-s02/`.
  Committed files hold aggregates, hashes and pass/fail only. No real identifiers.
- Put a runnable script in your role directory (for example `single_sample.py`) that
  takes input paths as arguments and writes to a scratch directory. Add synthetic
  tests for any new logic.

## Report

Update SUMMARY.md, REPORT.md (add a section "Single-sample test results" under
Assessment, keeping the s01 content) and findings.json with `"run": "reconstruction-s02"`.
Give for each pass criterion the measured value and pass/fail, the estimated registration
offset with its search grid, transcript coverage, patch count, wall time and peak memory.
Then revise the recommendation. Check with
`.\run.ps1 python -m phase2.feasibility.handoff check reconstruction-s02`.
