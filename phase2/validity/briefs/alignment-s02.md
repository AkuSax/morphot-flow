# Brief: alignment (`alignment-s02`)

Read `AGENTS.md`, `phase2/validity/CONTRACT_S02.md`, `phase2/b1/overlays.py`, `phase2/validity/alignment/alignment-s01/review_workflow.py`, and this brief. Own `phase2/validity/alignment/alignment-s02/` and ignored `local/phase2/alignment-s02/`. Do not edit shared files or `alignment-s01/`, commit, delegate, or manage cloud resources. Never perform or simulate actual human review. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Independently reproduce the two reported defects** in `phase2/validity/alignment/alignment-s01/review_workflow.py`:
   - 9 passing landmarks, 1 failing landmark, and 2 missing landmarks produce `fail` despite a possible passing result.
   - A sample with 12 expected landmarks and 0 submitted rows produces `fail`.
2. **Develop a corrected scoring implementation** under `phase2/validity/alignment/alignment-s02/`:
   - Derive expected review codes from the authoritative review key (never from submitted rows).
   - Distinguish missing rows from submitted blank rows.
   - Distinguish `pending`, `incomplete`, `invalid`, `pass`, and `fail` states.
   - Prevent premature failure when remaining unreviewed landmarks could still reach the threshold.
   - Preserve the acceptance threshold of at least 10 landmarks within 5 µm per sample.
   - Track review completion separately from threshold attainment.
   - Require explicit accounting for all 288 overlays before declaring the complete review finished.
   - Reject unknown codes, duplicate codes, malformed coordinates, nonfinite coordinates, and invalid review values.
3. **Verify coordinate conventions** against `phase2/b1/overlays.py` and the original `local/phase2/b1-s01/vm/overlays/review.csv` schema (read-only).
4. **Evaluate blinding impact** of prioritizing the 72 TMA1 overlays: assess whether separating/prioritizing TMA1 compromises reviewer blinding (e.g., revealing slide identity or expected offsets), and prepare a usable blinded review workflow without exposing sample identities, slide identities, or expected offsets. Preserve original overlays and original `review.csv`.
5. **Exhaustive deterministic tests** (`test_*.py`):
   - Cover all feasible combinations of `(n_pass, n_fail, n_unusable, n_missing, n_invalid)` across 12 expected reviews.
   - Verify boundary cases at exactly `5.0` µm and exactly `10` passing landmarks.
   - Ensure tests pass under `.\run.ps1 python -W error -m tools.suite phase2`.

## Deliverables

- `phase2/validity/alignment/alignment-s02/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}` plus corrected workflow module.
- Validate with `.\run.ps1 python -m phase2.validity.handoff_s02 check alignment-s02`.
