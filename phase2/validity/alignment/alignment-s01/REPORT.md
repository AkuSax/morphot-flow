# Alignment and Slide-Effect Validity Audit (`alignment-s01`)

Status: **partial** (automated peak/overlay/LOSO checks complete; human landmark review, real-data transcript shift sweep, and real-feature slide probe pending).

## Question

Do automated registration peaks, blinded landmark overlays, and slide/donor structure in GSE250346 B1 (24 TMA1–4 samples, 19 donors) validly support provisional use for the December 23 dataset decision and January 20 paired-vs-atlas experiment, and what remains unresolved before trusting alignment?

## Evidence inventory

| Source | Scope | Class | Notes |
|---|---|---|---|
| `local/phase2/b1-s01/vm/overlays/` (`288` PNGs, `review.csv`, `overlay_key.json`) | 24 samples × 12 overlays | `measured` | Inspected offline; zero real/pseudonymous IDs in `review.csv`. |
| `local/phase2/b1-s01/vm/run1/*/corr.npy`, `landmarks.npy`, `result.json` | 24 samples | `measured` | Re-summarized independently with `summarize_corr_grid`. |
| `phase2/runs/b1-s01/evidence.json` + private pseudonym/code maps | 24 samples, 19 donors, TMA1–4 | `measured` | Used for LOSO enumeration and contingency tables. |
| `phase2/b1/overlays.py`, `phase2/feasibility/reconstruction/single_sample.py` | Protocol & rendering code | `measured` | Audited framing conversion between `window_px` and `render`. |
| Synthetic fixtures in `test_alignment_audit.py` | 13 stdlib unit tests | `measured` | Tests scoring, shift decomposition, LOSO exclusion, and slide probe. |
| Real-data manual landmark marks | 288 overlays | `unknown` | All 24 samples are `pending`; no human judgments invented. |
| Real-data transcript-level `±2`/`±4 µm` shift sensitivity | 24 samples | `unknown` | Function implemented and tested; real-sample sweep pending. |
| Real-feature donor-disjoint slide probe | Frozen encoder features | `unknown` | Pending user encoder selection and feature extraction. |

No real donor or sample identifiers appear in committed files; samples use coded IDs (`B01`–`B24`) and donors use pseudonyms.

## Assessment

### 1. Blinded overlays & human review workflow (`measured`, human review `unknown`)

- **Completeness & blinding:** `288` PNGs (`880 × 440` px, `18,581`–`133,195` bytes) match `review.csv` (`288` unique random codes) and `overlay_key.json` (`288` entries across `24` samples, exactly `12` per sample). Columns are `code, he_x_um, he_y_um, tx_x_um, tx_y_um, usable(y/n), note`. `0` real or pseudonymous identifiers appear in `review.csv`.
- **Framing offset check:** `window_px` floors the H&E crop origin to integer pixels (`143 × 143` px = `30.3875 µm`), whereas `render` plots transcripts relative to `(centre - 15.0 µm)`. Across the `288` overlay centres this introduces a deterministic offset of `dx ∈ [0.0882, 0.3000] µm`, `dy ∈ [0.0881, 0.2999] µm` (radial mean `0.2804 µm`, max `0.4062 µm`). This is well below the `5 µm` manual tolerance (`measured`), though future re-renders should align both origins.
- **Review status & priority queue:** All `24` samples score as `pending` (`0` marks entered). `build_priority_queue` orders the `72` TMA1 codes first (shuffled) and the remaining `216` codes second (shuffled), exposing only `code` and `batch` so expected offsets are hidden. The `>= 10` usable landmarks within `5 µm` requirement is unchanged and not waived.

### 2. Independent registration peak & sharpness audit (`measured`)

Re-summarizing all `24` `corr.npy` grids (`41 × 41`, `±40 µm` in `2 µm` steps) reproduced `result.json` with **`0` mismatches** on `dx_um`, `dy_um`, `r_peak`, `r_zero`, and `passed_per_axis`. All `24` samples pass `|dx|, |dy| <= 4 µm` with no edge peaks.

| TMA | Samples | Nonzero peaks | Max radial (µm) | Mean `r_peak` | Mean `peak_z` | Mean 1-step drop | Mean margin (outside 3×3) | Max padding (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TMA1 | 6 | 3 | 4.472 | 0.4433 | 16.95 | 0.0275 | 0.0635 | 0.00 |
| TMA2 | 6 | 0 | 0.000 | 0.4671 | 16.70 | 0.0334 | 0.0808 | 7.53 |
| TMA3 | 4 | 0 | 0.000 | 0.4213 | 15.98 | 0.0163 | 0.0403 | 0.00 |
| TMA4 | 8 | 0 | 0.000 | 0.5563 | 27.45 | 0.0536 | 0.1425 | 0.00 |

- **TMA1 boundary & low-margin samples:** `B01` `(2, 2) µm` (radial `2.828 µm`, `peak_z 8.67`, margin `0.0209`), `B05` `(2, 2) µm` (radial `2.828 µm`, `peak_z 9.68`, margin `0.0047` — lowest in cohort), and `B06` `(2, 4) µm` (radial `4.472 µm`, `peak_z 14.30`, margin `0.0172` — at the `4 µm` per-axis limit).
- **Padding:** Only TMA2 shows transcripts on padding (`B08` `2.79%`, `B10` `2.38%`, `B12` `7.53%`).
- **Automated landmark surrogate (not manual):** `54`–`60` isolated nuclei per sample; median error `1.285`–`3.980 µm`; `35`–`59` within `5 µm` (`B06` worst: median `3.980 µm`, `35/58`). This surrogate suggests sub-5 µm agreement for most candidates (`inferred`) but does not substitute for human review.
- **Shift sensitivity:** Original registration is retained as primary; no offsets were optimized on evaluation RNA. `shift_sensitivity_counts` separates edge loss from common-footprint reassignment for prespecified `±2` and `±4 µm` axis shifts and is verified on synthetic fixtures.

### 3. Leave-one-slide-out & slide confounding (`measured`, probe `unknown`)

All `5` multi-sample donors have both samples on the same slide (`2` on TMA1, `3` on TMA4), so holding out any single slide removes `0` cross-slide samples. Strict donor-level exclusion is still enforced by `enumerate_loso_splits` and unit-tested.

| Held-out slide | Test samples | Test donors (IPF/Ctrl/Other) | Cross-slide removed | Train donors (IPF/Ctrl/Other) | Train IPF+Ctrl tiles | 4-vs-8 feasible? |
|---|---:|---|---:|---|---:|---|
| TMA1 | 6 | 2 / 1 / 1 | 0 | 5 / 5 / 5 | 21,514 | Yes (max 5/arm) |
| TMA2 | 6 | 2 / 3 / 1 | 0 | 5 / 3 / 5 | 23,669 | **No** (max 3/arm) |
| TMA3 | 4 | 1 / 1 / 2 | 0 | 6 / 5 / 4 | 17,739 | Yes (max 5/arm) |
| TMA4 | 8 | 2 / 1 / 2 | 0 | 5 / 5 / 4 | 22,629 | Yes (max 5/arm) |

- **Slide × diagnosis confounding:** Moderate imbalance across slides, not complete confounding (`measured`):
  - All 3 groups: sample-level (`n=24`) `χ²=3.06`, Cramér's `V=0.253`; donor-level (`n=19`) `χ²=2.36`, `V=0.249`.
  - IPF vs Control: sample-level (`n=15`) `χ²=1.14`, `V=0.275`; donor-level (`n=13`) `χ²=0.79`, `V=0.247`.
- **Slide prediction probe specification:** `donor_disjoint_slide_probe` runs a leave-one-donor-out nearest-centroid classifier with in-fold standardization and a donor-level label-permutation null (`balanced accuracy`). Running it on real frozen embeddings is **pending** encoder selection. Even if slide identity is predictable from features, that establishes **slide predictability only** — not downstream RNA prediction bias without evaluating error residuals across slides.

## Utilities and tests

- `review_workflow.py`: `verify_overlay_framing`, `build_priority_queue`, `score_review_marks`, `synthetic_calibration_example`.
- `shift_analysis.py`: `summarize_corr_grid`, `shift_sensitivity_counts`.
- `slide_audit.py`: `enumerate_loso_splits`, `cramers_v_from_table`, `donor_disjoint_slide_probe`.
- `test_alignment_audit.py`: `13` stdlib `unittest` tests using deterministic synthetic fixtures.

Reproducible commands (from repository root):

```powershell
.\run.ps1 python -W error -m unittest phase2/validity/alignment/alignment-s01/test_alignment_audit.py -v
.\run.ps1 python local/phase2/alignment-s01/run_audit.py
.\run.ps1 python -m phase2.validity.handoff check alignment-s01
```

## Unresolved dependencies

1. **Human landmark review (`user`, blocking):** All `288` blinded overlays are unreviewed (`pending`); prioritize TMA1 (`72` overlays).
2. **Encoder selection & frozen features (`user`, non-blocking for alignment):** Required before executing `donor_disjoint_slide_probe` on real embeddings.
3. **Real-data transcript-level `±2`/`±4 µm` shift sensitivity (`worker`, non-blocking):** `shift_sensitivity_counts` is tested on synthetic fixtures; full 24-sample transcript streaming sweep remains pending.

## Recommendation

**Provisional hold pending manual landmarks.** Automated registration and overlay preparation pass verification with no disqualifying artifact found, and moderate slide/diagnosis imbalance (`V ≈ 0.25`) does not by itself invalidate donor-disjoint evaluation. Retain the original registration as primary and prioritize human review of the `72` TMA1 overlays first.

**Evidence that could reverse this recommendation:**
- Human landmark review yields `< 10` usable landmarks within `5 µm` on any sample (especially TMA1 `B01`, `B05`, `B06`) and cannot be recovered by a documented rigid correction.
- Real-data transcript shift sensitivity shows large count/assignment instability under `±2 µm` shifts relative to signal.
- Donor-disjoint slide probe on verified frozen embeddings plus downstream error analysis reveals systematic cross-slide RNA prediction bias.

**Limitations:**
- Local density correlation cannot detect local warp errors smaller than the `4 µm` bin width.
- Real-data transcript-level shift sensitivity and frozen-feature slide probe have not yet been executed.
- `B06` sits at the `4 µm` per-axis boundary and `B05` has a narrow correlation margin (`0.0047`).
- Holding out TMA2 is infeasible for balanced 4-vs-8 matched draws (`3` Control donors remaining).
