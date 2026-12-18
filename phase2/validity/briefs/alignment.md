# Brief: alignment (`alignment-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, `phase2/b1/overlays.py`, `phase2/b1/build.py`, `phase2/b1/REPORT.md`, and this brief. Own `phase2/validity/alignment/alignment-s01/` and ignored `local/phase2/alignment-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Blinded overlays & human review workflow:**
   - Verify all 288 blinded overlays (12 per sample) and `review.csv` in `local/phase2/b1-s01/vm/overlays/`.
   - Check scale, orientation, coordinate conversion, blinding, and the ability to record independent human marks.
   - Provide a local review workflow with scoring and a synthetic calibration example (in `phase2/validity/alignment/alignment-s01/`).
   - Prioritize TMA1 without revealing expected offsets in the blinded review sheet. Preserve the requirement of at least 10 landmarks within 5 µm per sample. Report missing or unscorable marks. Never invent human judgments or waive the review.
2. **Independent registration peak & shift sensitivity:**
   - Recompute registration peaks independently on available/cached data (or verify against `local/phase2/b1-s01/vm/run1/` and `local/phase2/b1-s01/inputs/`). Report per-axis and radial offsets, peak sharpness, padding, and local variation by sample and slide.
   - Keep the 4 µm per-axis rule.
   - Test prespecified `±2` and `±4` µm shifts on each axis. Measure changes in tile assignment and gene counts on a common footprint. Separate edge losses from reassignment.
   - Retain the original registration as primary. Do not optimize offsets on evaluation RNA.
3. **Leave-one-slide-out & slide confounding:**
   - Enumerate leave-one-slide-out (TMA1–4) splits. Remove every sample of each held-out donor from training, including samples on other slides. Report remaining donors and feasible budgets for each slide.
   - Check slide, diagnosis, and donor confounding.
   - Specify a donor-disjoint slide prediction test with a suitable null. If verified frozen features are unavailable, provide a tested diagnostic using fixtures and label the real analysis pending. Keep any real fitted probe pending approval.
   - Distinguish slide predictability from evidence of prediction bias.

## Deliverables

- `phase2/validity/alignment/alignment-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check alignment-s01`.
