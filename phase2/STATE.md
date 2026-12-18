# MorphOT Phase 2 · December 18, 2026

**The offline niche benchmark passes. Real experiments remain blocked.**
No real training or cloud spending occurred.
No evidence establishes atlas benefit.

## Accepted work

- Accepted design-s01, models-s01 and integration-s01 as complete.
- Accepted data-s01 as partial for the adapter and metadata checks.
- All four current receipt checks passed.
- All 50 tests passed with warnings as errors in a fresh checkout of 15fb2f1.
- Two synthetic runs matched across 84 fits and 89 artifact hashes.
  The [evidence](runs/integration-s01/evidence.json) records versions and commands.
  The [benchmark](integration/README.md) uses nested patient draws at 0, 1, 2, 4, 8 and all.
  The supervised methods require at least one paired patient.

## Next steps

Chrome confirmed [release access](https://huggingface.co/datasets/theislab/CAMEO-Lung/tree/5cfbe431d628efa1086b680627bea5b9913530c8).
The earlier Python probe returned HTTP 401.
The release state lists 52 Arrow shards. The schema lists 71,309 rows in one train split.
It gives no patient field or ordered gene list.
[Table 3](https://arxiv.org/pdf/2611.30601v2) maps 23 samples to 19 patients.
Its patch totals match. Its train, validation and test groups contain 15, 2 and 2 patients.
Check each release sample name and patch count against the local candidate in
`local/phase2/metadata-review-s01/paper-lung-candidate.json` before use.
Obtain the [343-gene column order](https://huggingface.co/datasets/theislab/CAMEO-Lung/discussions/8).
Verify the encoder, GSE136831 overlap, diagnoses and donor independence.
See the [data checklist](data/README.md).
Next command with authorized Python access is `.\run.ps1 python -m phase2.data.probe`.

For the January 20 decision, [compare atlas assistance](EXPERIMENT.md) on matched four-patient draws.
Count paired validation labels. Keep final patients separate.
Compare tuned paired and retrieval baselines. Report patient uncertainty.
Test label savings across budgets. Defer transport and flow matching.
Reserve protocol locks for confirmation.

[MICCAI 2027](https://miccai.org/2026/12/01/call-for-papers-for-miccai-2027/) abstract and reviewer registration deadline is February 11.
The paper deadline is February 25.
