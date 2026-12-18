# Phase 2 worker contract v1

Can an independent single-cell RNA atlas reduce the number of patients with paired H&E and Xenium measurements needed to predict spatial RNA? Start with **niches**. The first milestone tests software with synthetic data. It cannot establish biological performance.

## Communication

Read AGENTS.md, this file and only phase2/briefs/<role>.md. The coordinator assigns a unique run ID such as data-s01. Own phase2/<role>/ including tests, phase2/runs/<run>/ for compact reports, and ignored local/phase2/<run>/ for scratch. Use an __init__.py to expose your functions. No other writes. Use the existing Python environment. No nested agents. Report an interface conflict once to the coordinator with the failing example. Continue on fixtures. Share paths and keys instead of logs, chat transcripts or patient rows.

## Python interface

Use NumPy arrays. All functions use positional arguments in the specified order. All dimensions follow row order. Reject invalid shapes and nonfinite numbers. Each role makes tiny deterministic fixtures independently.

- data.make_batch(rows, donors, genes) returns a dict. rows is a list of dicts with name, row_id, img_embed, spot_gexp. donors maps sample name to patient ID. genes is an ordered sequence of unique gene names. Output keys row_id, sample, patient and genes are 1D string arrays. X is float32 [N,D] image features. Y is float32 [N,G] untransformed niche counts. Each row_id uniquely identifies a patch. Never derive X or IDs from RNA, cell masks, counts, centroids or annotations.
- design.draw(patients, strata, heldout, k, seed) returns a tuple of sorted patient IDs. patients and heldout contain unique IDs. strata maps ID to disease group. k is an int or "all". Exclude validation and test patients via heldout.
- design.score(patient, sample, truth, pred) takes aligned 1D IDs and two [N,G] arrays on the same scale. Return a dict keyed by patient. Each value has pcc, mse and n_degenerate. Use None for undefined PCC.
- models.fit_predict(method, X_train, Y_train, X_query, seed) returns finite predictions [N_query,G]. Accept "mean", "ridge" and "mlp". Y_train uses the evaluation scale. Pass image features alone at prediction. No patient identifiers as features.

## Close one assignment

Run focused tests with `.\run.ps1 python -m unittest discover -s phase2/<role> -p "test_*.py"` from the root. Keep tests directly under the role directory or in importable packages. Write summary.md in the assigned run folder. Use at most 150 words. Give inputs, checks, test counts, limitations and next action. Include exact commands and versions in a small JSON file if needed. Exclude credentials, private paths, patient IDs, gated content and raw logs. Publish once after your last edit.

```powershell
.\run.ps1 python -m tools.handoff publish data-s01 complete --command "actual test command" --finding "result and evidence type" --limit "remaining uncertainty" --next "specific action"
.\run.ps1 python -m tools.handoff check data-s01 --current
```

Replace the example values. Use partial for missing deliverables and blocked for an unmet prerequisite that prevents all work. A failed run keeps its ID. Use a new ID for retries. Never edit sealed evidence. Return at most 80 words with run ID, status, result, test count, blocker and next action. A receipt checks files. The coordinator evaluates scientific claims.
