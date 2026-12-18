# Brief: challenge (`challenge-s02`)

Read `AGENTS.md`, `phase2/validity/CONTRACT_S02.md`, `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, `phase2/b1/REPORT.md`, `phase2/validity/REPORT.md`, `phase2/validity/DECISION.md`, and the s02 corrective reports (`panel-s02`, `alignment-s02`, `leakage-s02`, `design-s02`, `provenance-s02`). Own `phase2/validity/challenge/challenge-s02/` and ignored `local/phase2/challenge-s02/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train real models or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

Act as an **independent adversarial scientific reviewer**. Challenge both the original validity audit (`s01`) and the corrective work (`s02`). Investigate whether the proposed experiment can answer its intended scientific question even if every software test passes.

Examine all 12 scientific concerns:
1. Whether 7 IPF and 6 control donors support the proposed claims.
2. Whether disease, donor, TMA, tissue area, and sample count are confounded.
3. Whether the absence of cross-slide donors limits identification of slide effects.
4. Whether a slide classifier alone establishes harmful confounding.
5. Whether evaluation within slides can distinguish morphology-dependent RNA prediction from disease or composition shortcuts.
6. Whether atlas supervision can exploit donor overlap, gene frequencies, lineage proportions, or disease composition.
7. Whether the 336-gene shared panel introduces normalization or target-selection bias.
8. Whether 54.4 µm image patches provide sufficient morphological context.
9. Whether the proposed manual registration criterion (`>= 10` landmarks within `5 µm`) adequately addresses spatial misalignment.
10. Whether the planned statistical uncertainty procedure supports the intended claims.
11. Whether Option A provides meaningful independent confirmation with only two sealed donors.
12. Whether any additional negative controls are essential before outcome modelling.

For **every** concern:
- Classify it strictly as one of: `Fatal to the current scientific question`, `Blocking before outcome modelling`, `Required sensitivity analysis`, `Limitation on interpretation`, or `Optional improvement`.
- Provide a concrete **falsification test** or **reversal criterion**.
- Do not expand into an unrestricted search for new datasets, encoders, or methods.

## Deliverables

- `phase2/validity/challenge/challenge-s02/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}` (include deterministic schema/consistency tests for the structured challenge register in `findings.json` / module).
- Ensure tests pass under `.\run.ps1 python -W error -m tools.suite phase2`.
- Validate with `.\run.ps1 python -m phase2.validity.handoff_s02 check challenge-s02`.
