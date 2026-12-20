# `review-ui-s04` — Graphical Blinded Registration Review UI

## Question

Can we deliver a local, reviewer-facing graphical UI for the `288` blinded landmark overlays that maps mouse clicks accurately across arbitrary window sizes, zoom levels, pan offsets, and High-DPI scaling, strictly prevents metadata or key leakage, preserves existing review sheets and PNGs untouched, and routes every annotation atomically through the existing `s03` persistence and audit pipeline?

## Evidence inventory

- Read-only inspection of `phase2/b1/overlays.py` (`figsize=(8, 4), dpi=110`, dual square axes `[0, 30] um`).
- Read-only inspection of `local/phase2/b1-s01/vm/overlays/` (`288` PNGs, all `880x440` RGB).
- Read-only inspection of `local/phase2/registration-s03/blinded_review_sheet.csv` (`288` blank rows) and `review_manifest_public.json` (uniform randomization, seed `20261219`).
- Existing `phase2/production/registration/blinded_review.py`, `cli.py`, and `test_registration_s03.py` (all backward-compatible).
- New production files:
  - `phase2/production/registration/gui.py`
  - `phase2/production/registration/REVIEW_UI_INSTRUCTIONS.md`
  - `phase2/production/registration/test_review_ui_s04.py`

## Assessment

1. **Exact panel geometry across all 288 PNGs.** Matplotlib draws pure-black rectangular axes spines (`luminance = 0.0`). Detecting the shared top/bottom spines first (`y0=30.0, y1=404.0`) and then the four vertical spine edges within `[y0, y1]` (including solid-dark/all-black H&E crop edge cases where interior columns all meet the dark threshold) yields exact, identical geometry on **all `288 / 288` PNGs** (`n_unique_geometries = 1`, `n_failed = 0`):
   - Left (`he`) panel: `x=[47.0, 422.0]`, `y=[30.0, 404.0]`, `375 x 374 px`, aspect ratio `1.002674`.
   - Right (`tx`) panel: `x=[479.0, 854.0]`, `y=[30.0, 404.0]`, `375 x 374 px`, aspect ratio `1.002674`.
2. **Coordinate accuracy and invariance.** `DisplayTransform` provides an exact algebraic inverse between Tkinter canvas coordinates and native image pixels under window resize, zoom (`1.0x..8.0x`), pan, and High-DPI scaling (`1.25x`, `1.5x`, `2.0x`). At native resolution with integer click rounding, roundtrip error stays below `0.15 um` (1 px = `0.08 um`).
3. **Zero metadata or key leakage.** `refuse_key_path` rejects any `overlay_key.json` or `*key*.json` argument. `ReviewSessionController` loads only the 7-column `blinded_review_sheet.csv` via `read_review_csv` (enforcing `assert_no_metadata_leak`) and displays only blinded code, queue index, and aggregate counts (`X / 288 reviewed`). No sample, slide, donor, TMA, automated offset, expected answer, pass/fail, or accuracy is accepted or displayed.
4. **Atomic persistence and preservation.** Every save and unusable mark routes through `blinded_review.record_review_mark` (atomic swap, `.bak` backup, overwrite protection requiring explicit amendment reason, append-only JSONL history). Zero real rows in `local/phase2/registration-s03/blinded_review_sheet.csv` and zero PNGs in `local/phase2/b1-s01/vm/overlays/` were modified.

## Utilities and tests

- Launch UI: `.\run.ps1 python -m phase2.production.registration.gui`
- Read-only geometry check: `.\run.ps1 python -m phase2.production.registration.gui --verify-geometry-only`
- Coordinator scoring (strictly separate): `.\run.ps1 python -m phase2.production.registration.cli score --csv local/phase2/registration-s03/blinded_review_sheet.csv --key-path local/phase2/b1-s01/vm/overlay_key.json`
- Test command: `.\run.ps1 python -W error -m unittest discover -s phase2/production/registration -p "test_*.py" -v`
- Result: `28 / 28` tests passing under `-W error` (`14` existing `s03` + `14` new `s04` tests covering all 13 required validation cases plus read-only 288-PNG geometry verification).

## Unresolved dependencies

- Actual human landmark annotation of all `288` blinded overlays remains pending (non-fabricable user/reviewer action).
- Coordinator scoring against `overlay_key.json` remains gated on completion of the human review sheet.

## Recommendation

Approve `review-ui-s04` as ready for local human review. Have the reviewer launch `.\run.ps1 python -m phase2.production.registration.gui`, complete the `288` blinded annotations, and then run the separate coordinator scoring command (`phase2.production.registration.cli score`).
