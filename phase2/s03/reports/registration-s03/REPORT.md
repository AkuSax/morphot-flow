# Registration and Blinded Human Review Readiness (`registration-s03`)

Status: **partial** (reusable production blinding, CLI review persistence, exact scoring, and spatial sensitivity diagnostics are implemented and verified; actual human landmark review remains pending with `0/288` marks completed).

## Question

Does `phase2/production/registration/` eliminate the `alignment-s02` deterministic `1..72 == TMA1` positional inference leak, verify the read-only 288-overlay package without leaking private identifiers, provide a resumable non-overwriting reviewer CLI and instructions, enforce exact `>= 10/12` within `5.0 µm` scoring separated from completion, and deliver `±2/±4 µm` spatial sensitivity diagnostics that hard-block evaluation-RNA offset optimization?

## Evidence inventory

| Source | Scope | Class | Notes |
|---|---|---|---|
| `phase2/production/registration/blinded_review.py` | Queue blinding, leakage metrics, verification, persistence, scoring | `measured` | Reusable stdlib+NumPy production module. |
| `phase2/production/registration/spatial_sensitivity.py` | `±2/±4 µm` 24-offset diagnostic & RNA-selection hard guard | `measured` | Blocks `select_offset_from_rna` and RNA/eval sources. |
| `phase2/production/registration/cli.py` | Resumable non-overwriting reviewer CLI | `measured` | `prepare`, `status`, `next`, `record`, `import-csv`, `validate`, `score`, `leakage-report`. |
| `phase2/production/registration/HUMAN_REVIEW_INSTRUCTIONS.md` | Reviewer operating guide | `documented` | Zero-code workflow for blinded 288-overlay review. |
| `phase2/production/registration/test_registration_s03.py` | 14 offline `unittest` tests (`-W error`) | `measured` | Synthetic 288-overlay fixture; passes in clean clones. |
| `local/phase2/registration-s03/blinded_review_sheet.csv` | Pre-built blinded review sheet (`seed=20261219`, uniform) | `measured` | Ignored local scratch; 288 blank rows, zero private metadata. |
| `local/phase2/registration-s03/review_manifest_public.json` | Public verification manifest | `measured` | `png_manifest_sha256` `55d24d90...`, `0/288` marked. |
| `local/phase2/registration-s03/leakage_eval.json` | 2,000-trial posterior & MI comparison | `measured` | Deterministic vs uniform vs `mixed_early` (`early_weight=1.6`). |
| Human landmark review (288 real overlays) | Manual validation | `assumption` | Pending human execution; never fabricated. |

## Assessment

### 1. Resolving the `alignment-s02` positional blinding leak (`measured`)

Over 2,000 Monte Carlo trials with `N=288` overlays and `72` priority (`TMA1`) codes (base rate `0.25`, `H(TMA1) = 0.811278` bits):

| Strategy | `max P(TMA1 \| pos)` | First-quarter mean | `I(TMA1; pos)` (bits) | Normalized MI | Fraction done at 50% | Deterministic leak |
|---|---:|---:|---:|---:|---:|---|
| `deterministic_block` (legacy `1..72`) | `1.0000` | `1.0000` | `0.811278` | `1.000000` | `1.0000` | `true` |
| `mixed_early` (`early_weight=1.6`) | `0.3670` | `0.3332` | `0.027623` | `0.034049` | `0.6271` | `false` |
| `uniform` (recommended default) | `0.2825` | `0.2483` | `0.000407` | `0.000502` | `0.4988` | `false` |

`uniform` (`build_randomized_blinded_queue`) eliminates positional inference completely (analytical `P = 0.25`, empirical noise-only NMI `0.000502`) and is recommended as the primary unbiased default. `mixed_early` (`build_mixed_early_queue`) remains available as a bounded-leakage alternative (`max P <= 0.367`, NMI reduced `96.6%` vs legacy).

### 2. Read-only verification of local 288-overlay package (`measured`)

Read-only verification against `local/phase2/b1-s01/vm/overlays/` and `overlay_key.json` confirmed:

- `288` unique codes across `24` samples (`12` per sample), matching `288` PNGs and `288` rows in original `review.csv`.
- `0` invalid PNG signatures; all `288` PNGs are `880x440` (`png_manifest_sha256`: `55d24d902d8620cb65865bb2efee9e701be5b3717807556a36309c42f1b0d481`).
- Original `review.csv` remains strictly untouched (`0` non-blank rows).
- Framing check (`pixel_um = 0.2125`, `window_um = 30.0`, `143x143` px crop): `dx in [0.0882, 0.3000] µm`, `dy in [0.0881, 0.2999] µm`, radial `mean 0.2804 µm`, `max 0.4062 µm` (below `< 0.43 µm` bound).
- Automated metadata-leak assertions verified zero slide, donor, sample, batch, or offset keys/tokens in reviewer-facing queue outputs, CSVs, and `review_manifest_public.json`.

### 3. Resumable CLI, non-overwrite protection, and exact scoring (`measured`)

- `record` and `import-csv` reject modifying already-completed rows unless explicit non-empty `--allow-amend-reason` is passed, creating atomic `.bak` backups and appending JSONL audit records.
- `score_review_marks` preserves exact `alignment-s02` semantics across all `288` overlays with `>= 10/12` within `5.0 µm` per sample, keeping `threshold_attained` (`status == "pass"`) strictly separate from `review_complete` (`n_unreviewed == 0 and n_invalid == 0`). Exact boundaries (`5.0` vs `5.000001 µm`, `9` vs `10` passing, `9 pass + 1 fail + 2 blank == incomplete`, `0` submitted == `pending`, cohort count mismatch == `invalid`) are unit-tested.

### 4. Spatial sensitivity diagnostics and RNA-selection guard (`measured`)

- `compute_spatial_sensitivity` evaluates tile-assignment transcript shift, relative L1 count change, cosine similarity, and mean gene Pearson `r` across all `24` nonzero offsets in `{-4, -2, 0, +2, +4}^2 \ {(0, 0)}` (`8` in `ring_2um`, `16` in `ring_4um`).
- `select_offset_from_rna` and `guard_offset_selection_source` unconditionally raise `PermissionError` if evaluation RNA or outcome metrics are referenced for offset selection.

## Utilities and tests

- `phase2/production/registration/{__init__,blinded_review,spatial_sensitivity,cli,test_registration_s03}.py`
- `phase2/production/registration/HUMAN_REVIEW_INSTRUCTIONS.md`

Commands verified:

```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/production/registration -p "test_*.py" -v
.\run.ps1 python -m phase2.s03.handoff_s03 check registration-s03
```

## Unresolved dependencies

1. **Human landmark review (`user`, blocking):** All `288` real overlays remain unreviewed (`0/288`). Review must be completed manually using `local/phase2/registration-s03/blinded_review_sheet.csv` without fabricating marks.

## Recommendation

Adopt `uniform` randomization (`build_randomized_blinded_queue`) as the primary unbiased default for the 288-overlay manual review, operate review strictly through `phase2.production.registration.cli` (preserving `local/phase2/b1-s01/vm/overlays/` read-only), and keep `±2/±4 µm` spatial sensitivity strictly diagnostic with RNA-driven offset optimization disabled.
