# Brief: design (`design-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, `phase2/EXPERIMENT.md`, `phase2/design/PLAN.md`, `phase2/b1/SPLITS.md`, `phase2/b1/splits.py`, and this brief. Own `phase2/validity/design/design-s01/` and ignored `local/phase2/design-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Executable donor manifests & counts:**
   - Build executable donor manifests from the documented mapping (check `phase2/b1/splits.py` and `local/phase2/b1-s01/evidence_codes_private.json` / `criteria_private.json` read-only).
   - Exclude other ILD, inferred links, and TMA5 from the primary comparison.
   - Verify 7 IPF and 6 control donors. Recount the reported 21,928 IPF and 6,589 control tiles.
   - Explain how the 8,005-tile sample (`B14`) affects training weights.
2. **Compare split schemes:**
   - Compare original reservations (`EXPERIMENT.md`), existing nested CV proposals (`SPLITS.md`), and these two options:
     - **Option A:** Seal one IPF and one control donor before selection. Use outer donor-pair cross-validation on the remaining 6 IPF and 5 controls. Fix hyperparameters in advance or tune strictly within each selected training set. Do not reserve a second development pair inside each fold. Verify the remaining 5/4 pool, 60 balanced four-donor sets, 5 eight-donor sets, and 180 nested pairs per fold.
     - **Option B:** Use all 13 donors for outer cross-validation. Apply the same tuning restriction. Verify the 6/5 pool, 150 four-donor sets, 75 eight-donor sets, and 2,700 nested pairs per fold.
   - Compare cyclic pairing with all eligible IPF-control test pairs. Count repeated evaluations accurately.
   - Compare five distinct matched draws per fold with exhaustive enumeration. Keep outer folds, draws, and seeds identical across methods.
   - Define final-pair scoring before any unsealing. Do not designate actual final donors until the user selects a design.
   - Explain which proposals require an amendment to `EXPERIMENT.md`.
3. **Leakage & exposure tracking:**
   - Track every paired donor whose RNA informs fitting, preprocessing, selection, early stopping, or tuning. A four-donor run may use at most four such donors.
   - Report development-wide selection exposure separately.
   - Test that evaluation RNA cannot enter model inputs or fitted transforms.
   - Check donor separation across samples and training sources. Flag unverified atlas independence separately.
4. **Weighting & uncertainty:**
   - Compare equal-tile weighting with equal group, donor, sample, and within-sample tile weighting.
   - Compute actual weight shares and test invariance to duplicating all tiles of one sample under hierarchical weighting.
   - Specify weights for PCA, loss, and evaluation separately.
   - Preserve the original patient-level endpoint as a comparator.
   - Define paired donor uncertainty and its limits under overlapping folds.
   - Recommend one primary design and one sensitivity analysis.

## Deliverables

- `phase2/validity/design/design-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check design-s01`.
