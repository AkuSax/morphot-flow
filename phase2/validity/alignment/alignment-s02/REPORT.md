# Alignment Review Workflow Corrective Audit (`alignment-s02`)

Status: **partial** (both reported `alignment-s01` scoring defects independently reproduced and corrected; actual human review of 288 blinded overlays remains pending).

## Question

Are the two reported `review_workflow.py` scoring defects in `alignment-s01` reproducible, do coordinate conventions and overlay blinding hold against `phase2/b1/overlays.py` and the read-only `review.csv` schema, and does the corrected `alignment-s02` workflow enforce sound completion, threshold, and blinding guarantees?

## Evidence inventory

| Source | Scope | Class | Notes |
|---|---|---|---|
| `phase2/validity/alignment/alignment-s01/review_workflow.py` | Unmodified s01 scorer | `measured` | Read-only reproduction target for both defects. |
| `local/phase2/alignment-s02/reproduce_s01.json` | Synthetic defect reproduction | `measured` | Captures exact s01 outputs for blank, absent, and zero-row cases. |
| `phase2/b1/overlays.py` | Overlay generation & framing | `measured` | Verified `window_px`, `render`, and `review.csv` column contract. |
| `local/phase2/b1-s01/vm/overlays/review.csv` & `overlay_key.json` | Read-only schema check (288 codes, 24 samples) | `measured` | 288 blank rows, 288 unique codes, 288 PNGs, 12 per sample, exact match. |
| `local/phase2/alignment-s02/overlay_check.json` | Framing & completeness summary | `measured` | Zero real donor/sample identifiers exported. |
| `phase2/validity/alignment/alignment-s02/review_workflow.py` | Corrected stdlib workflow | `measured` | Key-derived expectations, state machine, cohort accounting, blinded queue. |
| `phase2/validity/alignment/alignment-s02/test_review_workflow.py` | 10 stdlib `unittest` tests | `measured` | Exhaustive 1,820-combination check plus boundaries and validation. |
| Real human landmark marks (288 overlays) | Manual validation | `assumption` | Pending user review; never performed or simulated here. |

No real donor or sample identifiers appear in committed files.

## Assessment

### 1. Independent reproduction of `alignment-s01` defects (`measured`)

Both reported defects were reproduced directly against unmodified `phase2/validity/alignment/alignment-s01/review_workflow.py` (`local/phase2/alignment-s02/reproduce_s01.json`):

1. **Premature failure (9 pass, 1 fail, 2 unreviewed):**
   - With 2 submitted blank rows: `n_expected=12, n_missing=2, n_usable=10, n_within_tol=9, status="fail"`. Line 139 checked `n_usable < min_landmarks and n_missing > 0`, ignoring that `9 + 2 = 11 >= 10` remains achievable.
   - With 2 absent rows: `n_expected=10, n_missing=0, n_usable=10, n_within_tol=9, status="fail"`. Because `s01` derived `n_expected` from submitted `rows` rather than `key_by_code`, omitted rows vanished from accounting.
2. **Zero submitted rows (12 expected, 0 submitted):**
   - Returned `n_expected=0, n_missing=0, status="fail"`. Line 135 required `n_expected > 0` for `pending`, so an empty submission fell through to `fail`.

### 2. Corrected scoring & state machine (`measured`)

`phase2/validity/alignment/alignment-s02/review_workflow.py` implements:

- **Authoritative key derivation:** `load_overlay_key_entries` reads code entries (`"sample"` present) from `key_by_code` (ignoring per-sample summary dicts) and never derives `n_expected` from `rows`.
- **Missing vs blank separation:** absent codes increment `n_missing`; present rows with blank `usable(y/n)`, coordinates, and `note` increment `n_blank`. `n_unreviewed = n_missing + n_blank`.
- **Strict validation:** unknown, empty, or duplicate codes always raise `ValueError`. Malformed strings, `NaN`/`Inf`, values outside `[0, 30.0]` µm, invalid `usable(y/n)` entries, incomplete `"y"` coordinate tuples, and note-only ambiguous rows increment `n_invalid` (`status="invalid"`) by default, or raise `ValueError` under `strict=True`.
- **Non-premature decision states:** `invalid` if `n_expected == 0` or `n_invalid > 0`; `pending` if `n_unreviewed == n_expected`; `pass` if `n_within_tol >= 10`; `incomplete` if `n_within_tol + n_unreviewed >= 10`; otherwise `fail`.
- **Separate completion & 288-overlay cohort accounting:** `review_complete` requires `n_unreviewed == 0`, `n_invalid == 0`, and (at cohort level) `total_expected == expected_total_overlays` when specified (e.g., `288`).

### 3. Coordinate conventions & framing check (`measured`)

Read-only verification against `phase2/b1/overlays.py` and `local/phase2/b1-s01/vm/overlays/review.csv` confirmed:

- Columns match exactly: `code, he_x_um, he_y_um, tx_x_um, tx_y_um, usable(y/n), note`.
- `288` PNGs match `288` unique `review.csv` codes and `288` `overlay_key.json` entries (`24` samples × `12`). All `288` rows remain blank.
- Both panels use top-left origin with `xlim(0, 30.0)` and `ylim(30.0, 0)`. Integer pixel flooring in `window_px` (`143 × 143` px = `30.3875 µm`) vs continuous `(centre - 15.0)` transcript plotting produces analytical bounds `[0.0875, 0.3000) µm` per axis (`max radial < 0.4243 µm`). Measured across all 288 centres: `dx ∈ [0.0882, 0.3000] µm`, `dy ∈ [0.0881, 0.2999] µm`, radial `mean 0.2804 µm`, `max 0.4062 µm` — well below the `5.0 µm` manual tolerance.

### 4. Blinding impact of prioritizing 72 TMA1 overlays (`inferred` / `proposed`)

- Exposing `batch="priority"` (as in `alignment-s01.build_priority_queue`) discloses that the first 72 overlays belong to a special subset (TMA1, which holds the 3 nonzero automated peaks), introducing potential **expectation bias** during manual marking.
- `build_blinded_queue` in `alignment-s02` separates ordering from labeling: by default (`include_priority_batch=False`), output entries contain **only** `{"code": c}` with no `batch`, sample, slide, or offset metadata. Priority ordering remains an optional coordinator-side flag while keeping reviewer-facing `review.csv` strictly 7-column and unlabeled. Original overlays and `review.csv` were not modified.

## Utilities and tests

- `phase2/validity/alignment/alignment-s02/review_workflow.py`: `verify_overlay_framing`, `build_blinded_queue`, `write_blinded_review_csv`, `load_overlay_key_entries`, `score_review_marks`.
- `phase2/validity/alignment/alignment-s02/test_review_workflow.py`: `10` stdlib `unittest` tests covering defect reproduction, all `1,820` feasible `(n_pass, n_fail, n_unusable, n_missing, n_invalid)` combinations for `12` landmarks, exact `5.0 µm` and `10`-landmark boundaries, `288`-overlay cohort accounting, invalid/malformed/nonfinite/duplicate/unknown rejection, blinded queue metadata isolation, CSV schema, and analytical framing bounds.

Commands:

```powershell
.\run.ps1 python -W error -m unittest phase2/validity/alignment/alignment-s02/test_review_workflow.py -v
.\run.ps1 python -W error -m tools.suite phase2
.\run.ps1 python -m phase2.validity.handoff_s02 check alignment-s02
```

## Unresolved dependencies

1. **Human landmark review (`user`, blocking):** All `288` blinded overlays remain blank (`pending`). Review must be completed by a human without automated fabrication.

## Recommendation

Adopt `alignment-s02/review_workflow.py` as the authoritative scorer for human landmark review (`expected_total_overlays=288`). Preserve the untouched original `overlays/` and `review.csv`; if prioritizing the 72 TMA1 overlays for turnaround, keep the priority subset coordinator-side and provide the reviewer only unlabeled `code` entries (no `batch` label, slide ID, sample ID, or expected offset).
