# Brief: leakage (`leakage-s02`)

Read `AGENTS.md`, `phase2/validity/CONTRACT_S02.md`, `phase2/CONTRACT.md`, `phase2/EXPERIMENT.md`, `phase2/data/`, `phase2/design/`, `phase2/models/`, `phase2/integration/`, `phase2/b1/splits.py`, and this brief. Own `phase2/validity/leakage/leakage-s02/` and ignored `local/phase2/leakage-s02/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train real image-to-RNA models or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Inspect actual Phase 2 production interfaces** (`phase2.data.make_batch`, `phase2.design.draw`, `phase2.design.score`, `phase2.models.fit_predict`, `phase2.integration.*`, `phase2.b1.splits.assemble`). Explicitly identify which pipeline components exist in production code vs which integration interfaces are still missing (do NOT claim end-to-end verification for non-existent components).
2. **Build deterministic synthetic perturbation tests** using actual production interfaces wherever available (plus minimal synthetic integration harness for missing components like PCA/normalization/early-stopping/tuning, clearly labeled as harness vs production). Independently perturb:
   - Evaluation RNA
   - Sealed donor RNA
   - Unselected training donor RNA
   - Evaluation sample ordering
   - Duplicate samples belonging to the same donor
   - Atlas donor identities
   - Gene ordering and panel membership
3. **Verify invariance** across each applicable perturbation: evaluation or sealed RNA must NOT change training rows, training targets, fitted preprocessing parameters, learned normalization parameters, PCA components, feature selection, loss weights, hyperparameter selection, early stopping, training donor exposure, or predictions before scoring.
4. **Budget & exposure accounting:**
   - Verify that 4-donor runs cannot use a 5th paired donor through fitting, preprocessing, selection, tuning, or early stopping.
   - Separate within-run donor exposure from development-wide selection exposure.
5. **Identity & provenance isolation:**
   - Test identifier normalization, duplicate donors, overlapping source identifiers, and unknown atlas independence.
   - Keep unknown atlas independence explicit: never claim computational isolation proves biological donor independence.
6. Produce a **leakage verification matrix** in `REPORT.md` and `findings.json` separating production-verified vs harness-verified vs missing-interface items.

## Deliverables

- `phase2/validity/leakage/leakage-s02/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}` plus leakage verification module.
- Ensure tests pass under `.\run.ps1 python -W error -m tools.suite phase2`.
- Validate with `.\run.ps1 python -m phase2.validity.handoff_s02 check leakage-s02`.
