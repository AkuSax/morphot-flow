# Worker Brief: `registration-s03` — Registration and Blinded Human Review Readiness

- **Run ID:** `registration-s03` (Priority: P1, Wave 2)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/validity/alignment/alignment-s02/review_workflow.py`, `phase2/validity/alignment/alignment-s02/REPORT.md`, `phase2/b1/overlays.py`.
- **Write boundaries (ONLY):**
  - Production code, docs & tests: `phase2/production/registration/` (`__init__.py`, `blinded_review.py`, `spatial_sensitivity.py`, `cli.py`, `HUMAN_REVIEW_INSTRUCTIONS.md`, `test_registration_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/registration-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch / local review package: `local/phase2/registration-s03/`
- **Preserve untouched:** `local/phase2/b1-s01/vm/overlays/` (all 288 PNGs, original `review.csv`, and `overlay_key.json` are strictly **read-only**!) and `phase2/validity/alignment/`.

## Blinding Defect to Resolve

In `alignment-s02`, an unlabeled priority queue still places all 72 TMA1 overlays in positions `1..72`. A reviewer who knows the protocol can infer slide membership (`positions 1..72 == TMA1`) despite stripped column labels, risking expectation bias on the slide with nonzero automated peaks.

1. Implement a **fully randomized blinded queue** across all `288` overlays (`build_randomized_blinded_queue(codes, *, seed)`): uniform Fisher-Yates / `np.random.default_rng(seed)` permutation across all 288 codes with **zero** slide, donor, sample, batch, or offset metadata in any reviewer-facing output.
2. Implement and quantitatively evaluate an **optional mixed-batch strategy** (`build_mixed_early_queue(...)` + `evaluate_queue_blinding_leakage(...)`): e.g., probabilistic/Windowed mixing that modestly enriches early TMA1 completion probability while keeping per-position posterior `P(TMA1 | position)` bounded near the base rate (`72/288 = 0.25`, e.g. `<= 0.35–0.40`, never `1.0`!) and compare mutual information / max posterior identifiability against the deterministic `1..72` block (`P=1.0`) and full uniform randomization (`P=0.25`). Recommend **full uniform randomization** as the primary unbiased default.

## All 17 Requirements to Satisfy and Verify

1–5. Read-only verification against `local/phase2/b1-s01/vm/overlays/` (when present locally, and via synthetic 288-overlay fixtures in unit tests so clean clones pass 100% offline!): preserve all original overlays & authoritative `overlay_key.json`, verify `288` unique review codes, `12` expected overlays per sample (`24` samples), PNG file integrity (valid PNG signature/dimensions & SHA-256 manifest without leaking private IDs to Git!), and coordinate framing (`[0, 30.0] µm`, `< 0.43 µm` pixel-floor bound).
6. Prevent slide, donor, sample, batch, and offset metadata from appearing anywhere in reviewer-facing CSVs or UI prompts (verified by automated metadata-leak assertions).
7–9. Deliver a **ready-to-operate reviewer package** (`python -m phase2.production.registration.cli` + pre-built `local/phase2/registration-s03/blinded_review_sheet.csv` and `review_manifest_public.json` if `local/phase2/b1-s01/vm/overlays` exists locally) that a human reviewer can operate **directly without writing code**:
   - Supports **resumable review** (`status`, `next`, `record --code <CODE> ...`, `import-csv`, `validate`, `score`).
   - **Prevents accidental overwriting of completed marks** (rejects modifying an already-completed row unless explicit `--allow-amend-reason "..."` is passed, and logs append-only edit history + atomic `.bak` backup!).
10–14. Reuse/extend `alignment-s02` exact scoring semantics: track `missing`, `blank`, `invalid`, `unusable`, `passing` (`<= 5.0 µm`), and `failing` (`> 5.0 µm`) landmarks; require complete accounting of all `288` overlays; require `>= 10` landmarks within `5.0 µm` per sample; keep `threshold_attained` (`status == "pass"`) strictly separate from `review_complete` (`n_unreviewed == 0 and n_invalid == 0`); test exact boundaries (`5.0 µm` vs `5.000001 µm`, `9` vs `10` passing, `9 pass + 1 fail + 2 blank == incomplete`, `0` submitted == `pending`).
15. Provide concise human review instructions in `phase2/production/registration/HUMAN_REVIEW_INSTRUCTIONS.md`.
16–17. Implement executable `±2 µm` and `±4 µm` spatial sensitivity diagnostics (`phase2/production/registration/spatial_sensitivity.py`) computing tile-assignment transcript shift / count perturbation across the 8-direction `(dx, dy) in {-4, -2, 0, +2, +4}^2 \ {(0,0)}` grid and enforcing a **hard guard** preventing selection or optimization of registration offsets using evaluation RNA (`select_offset_from_rna` raises `ValueError` / `PermissionError`!).

**Never score real landmarks or fabricate human annotations (`0/288` real marks must remain unfabricated).**

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/registration -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check registration-s03`
