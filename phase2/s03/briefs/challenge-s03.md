# Worker Brief: `challenge-s03` — Independent End-to-End Adversarial Review

- **Run ID:** `challenge-s03` (Priority: P0, Wave 3 — launched ONLY after coordinator integration completes)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, and **inspect the actual integrated production codebase** under `phase2/production/` (`types.py`, `schedule/`, `draws/`, `transforms/`, `atlas/`, `isolation/`, `controls/`, `registration/`, `integrity/`, `features/`, and `runner/`).
- **Write boundaries (ONLY):**
  - Adversarial attack suite & tests: `phase2/production/challenge/` (`__init__.py`, `adversarial.py`, `test_challenge_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/challenge-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/challenge-s03/`

## Mandate

You are a fresh, independent adversarial reviewer — **not** an implementation owner. Passing unit tests written by the authors do not establish end-to-end validity. Inspect the **actual production execution path** in `phase2/production/runner/` and its underlying production modules, and write **executable adversarial attack attempts** in `phase2/production/challenge/adversarial.py` and `test_challenge_s03.py` attempting to break or subvert all 18 required attack vectors:

1. Premature sealed-donor access (before Stage 3/4, or via side doors in loaders/runner).
2. Repeated sealed evaluation after restarting the controller from disk (including simulated mid-Stage-4 crash/restart).
3. Freezing incomplete development (missing folds, draws, methods, donors, or tampered/unverified artifacts).
4. Training-budget violations through preprocessing (fitting scaler/normalizer on 5+ donors while model sees 4).
5. Evaluation RNA leakage through fitted transforms (passing test/unselected rows into paired/atlas PCA or feature scaling).
6. Hidden fifth-donor exposure across multi-step operations (`preprocessing` + `pca` + `feature_selection` + `early_stopping` + `model_fitting`).
7. Atlas donor identifier collisions (`Donor-01` vs `donor_01`, whitespace, cross-source aliases, prohibited overlap).
8. Duplicate matched draws (especially Option A 8-donor set collisions across the 5 draws).
9. Non-nested four-versus-eight comparisons (`set4` not strictly contained in paired `set8`).
10. Incorrect weighting under duplicated tiles (duplicating all tiles of one sample altering donor weights, weighted PCA basis, or donor-level evaluation weights).
11. Silent gene reordering (permuted gene labels passed without explicit alignment or mismatched across arms).
12. Invalid normalization (negative/non-integer counts, zero-total tiles producing `NaN`/`Inf`, or mismatched denominators).
13. Inconsistent PCA rank (paired arm and atlas arm using different ranks when one matrix is rank-deficient, or leaking atlas mean into paired reconstruction).
14. Leakage through early stopping or hyperparameter tuning (using outer evaluation donors or exceeding the `k`-donor budget).
15. Slide-only shortcut learning (verifying whether the benchmark + controls detect pure slide-confounded signal with zero within-sample morphology-to-RNA transfer).
16. Density-only shortcut learning (verifying whether low-level density baseline exposes signal driven purely by coarse cell/stain density).
17. Unsupported confirmatory conclusions (any path, default flag, or summary claiming statistical confirmation from the `n=2` sealed check or adopting an unapproved noninferiority margin).
18. Misleading uncertainty statements (treating tiles, repeated draws, or overlapping CV folds as independent patients, or omitting caveats on conditional donor bootstrap / `unknown` `GSE136831` independence).

## Classification & Reporting Rules

- Every finding (whether a **confirmed defect** with an executable reproduction or a **rejected attack** where the safeguard held with executable proof) must be classified into one of the exact 6 required tiers:
  1. `Blocking before real modelling`
  2. `Blocking before interpretation`
  3. `Required sensitivity analysis`
  4. `Documented scientific limitation`
  5. `Nonblocking engineering issue`
  6. `Rejected with evidence`
- If you discover **any** genuine defect in `phase2/production/*`, do **not** paper over it — provide a deterministic executable reproduction in `adversarial.py` and report the exact file, line, and exploit mechanism in `REPORT.md` and `findings.json` so the coordinator can route and verify a fix!

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/challenge -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check challenge-s03`
