# Phase 2 validity corrective audit contract v2.0 (s02)

Parent baseline: commit `5439ba6` (271 passing Phase 2 tests with `-W error`; 6 feasibility receipts + 6 s01 validity receipts verified; clean working tree).
Purpose: Resolve five unresolved corrective issues identified by independent review before the December 23 decisions, plus conduct an independent adversarial scientific challenge (`challenge-s02`).

## Preservation and operating rules

- **Do not modify** any original sealed directories (`phase2/feasibility/`, `phase2/b1/`, `phase2/validity/*/*-s01/`), original `phase2/validity/CONTRACT.md`, `phase2/validity/REPORT.md`, `phase2/validity/DECISION.md`, `phase2/validity/receipts/*-s01.json`, or `phase2/EXPERIMENT.md`.
- Every corrective run uses a fresh `-s02` run ID and owns only `phase2/validity/<role>/<run>/` (committed) and `local/phase2/<run>/` (ignored).
- Keep private identifiers, raw datasets, and large artifacts outside Git.
- Do not inspect Phase 1 outcomes, train real image-to-RNA models, start cloud instances, incur cloud expenditure, download missing raw datasets or encoder weights, accept new licenses, designate actual sealed donors, make outstanding user decisions, or fabricate human landmark judgments.
- Run only one memory-intensive reconstruction job at a time on this 16 GB local machine.
- Use the existing Python environment (`.\run.ps1 python ...`) and apply `-W error` to all tests.
- Workers must not commit, delegate, edit shared files, or manage cloud resources.

## Roles, waves, and write boundaries

| Wave | Role | Run ID | Owns (committed) | Scratch (ignored) |
|---|---|---|---|---|
| 1 | panel | `panel-s02` | `phase2/validity/panel/panel-s02/` | `local/phase2/panel-s02/` |
| 1 | alignment | `alignment-s02` | `phase2/validity/alignment/alignment-s02/` | `local/phase2/alignment-s02/` |
| 1 | leakage | `leakage-s02` | `phase2/validity/leakage/leakage-s02/` | `local/phase2/leakage-s02/` |
| 2 | design | `design-s02` | `phase2/validity/design/design-s02/` | `local/phase2/design-s02/` |
| 2 | provenance | `provenance-s02` | `phase2/validity/provenance/provenance-s02/` | `local/phase2/provenance-s02/` |
| 3 | challenge | `challenge-s02` | `phase2/validity/challenge/challenge-s02/` | `local/phase2/challenge-s02/` |

## Reporting, evidence, and handoff rules

- Do not assume the independent review is correct; reproduce every reported defect with direct evidence before accepting it, and document any disagreement.
- Separate `measured`, `documented`, `inferred`, `assumption`, and `proposed` claims.
- Required files in `phase2/validity/<role>/<run>/`:
  1. `__init__.py`
  2. `SUMMARY.md` (<= 200 words: status, headline, test count, main blocker, next action)
  3. `REPORT.md` (ordered sections: `Question`, `Evidence inventory`, `Assessment`, `Utilities and tests`, `Unresolved dependencies`, `Recommendation`)
  4. `findings.json` (schema v1 validated by `python -m phase2.validity.handoff_s02 check <run>`)
  5. `test_*.py` (stdlib `unittest`, deterministic offline fixtures, passing under both `unittest discover -s ...` and `python -W error -m tools.suite phase2`; use package-relative or fallback imports so root discovery never fails)
- Validate before returning: `.\run.ps1 python -m phase2.validity.handoff_s02 check <run>`.
- Return <= 120 words with run ID, status, headline, test count, blockers, and next action.
