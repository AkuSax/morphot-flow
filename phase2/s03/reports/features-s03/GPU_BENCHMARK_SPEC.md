# Cross-TMA GPU Benchmark Specification (`features-s03`)

Status: **NOT EXECUTED — authorization required.** No weights were downloaded, no licenses were accepted, no GPU instances were provisioned, and no real RNA outcomes will be accessed during this image-only benchmark.

## 1. Objective and Scope

Verify real-weight frozen pathology feature extraction across all four B1 slides (`TMA1`–`TMA4`) on a bounded **512-tile pilot** (`128` deterministic tiles per TMA) before committing to full extraction (`56,707` total tiles; `28,517` IPF + Control primary tiles).

## 2. Geometry and Preprocessing Contract

- **Input:** `256 x 256 x 3` RGB tiles at native `0.2125 um/px` (`54.4 um x 54.4 um` physical FOV).
- **Primary strategy:** `fov_preserving_resize_224` (`effective_um_per_px = 0.24285714285714285`, `fov_um = 54.4`, `100%` area retained).
- **Prohibited without RNA re-cropping:** `center_crop_224` (`fov_um = 47.6`, discards `23.44%` boundary tissue).
- **Normalization:** model-card mean/std `(0.5, 0.5, 0.5)` for `Midnight-12k`.

## 3. Candidate Encoders, Weights, and License Dependencies

| Encoder | Repo (revision prefix) | Access | Weight License | Documented Scale | Embed Dim | Full Size | Local Status |
|---|---|---|---|---|---:|---:|---|
| **Midnight-12k** (provisional primary) | `kaiko-ai/midnight` (`adc6b156`) | Ungated | **MIT** | `2, 1, 0.5, 0.25 um/px` | `3,072` (`[CLS, mean]`) | `4.55 GB` (`4,546,005,432 B`) | Partial (`259,911,680 B`, **`5.72%`**) |
| Phikon-v2 | `owkin/phikon-v2` (`2ae989a9`) | Ungated | Owkin non-commercial | `0.5 um/px` (20x) | `1,024` (`CLS`) | `1.21 GB` | Not downloaded |
| UNI2-h | `MahmoodLab/UNI2-h` (`d517a8dd`) | Gated (academic) | CC-BY-NC-ND 4.0 | `0.5 um/px` (20x) | `1,536` | `2.73 GB` | Not downloaded |

## 4. Hardware, Compute Envelope, and Storage

- **Target hardware:** `1x A100` (`40 GB` or `80 GB`, or equivalent CUDA GPU) with `>= 16 GB` host RAM.
- **CPU baseline (`measured` in `encoder-s01`, 128 tiles, single sample, fp32):** `61.97 s` at 80 threads (`2.066 tiles/s`).
  - Extrapolated CPU time (80 threads, unmeasured across all 4 TMAs): `~7.62 CPU-hours` for `56,707` tiles (`~3.83 CPU-hours` for `28,517` IPF + Control tiles).
- **GPU budget caps (`assumption`, unmeasured locally):**
  - Pilot (`512` tiles across `TMA1`–`TMA4`): cap at **`10 A100-minutes`**.
  - Full extraction (`56,707` tiles): cap at **`30 A100-minutes`** after pilot gate passes.
- **Exact embedding storage (`Midnight-12k`, `3,072-d`):**
  - All `56,707` tiles: `332.27 MiB` (`348.4 MB`) in `fp16`, `664.54 MiB` (`696.8 MB`) in `fp32`.
  - Primary `28,517` IPF + Control tiles: `167.09 MiB` (`175.2 MB`) in `fp16`.

## 5. Required Pre-Full-Extraction Verification Gates

1. Full checkpoint download SHA-256 verification against pinned revision digest.
2. Two-pass reproducibility check (`compare_extraction_reproducibility`: exact `row_id` match, `max_abs_diff`, `min_cosine_sim`).
3. Batch-size invariance check (`batch_size=4` vs `batch_size=32`) on deterministic `512`-tile cross-TMA pilot.
4. Integrity & collapse check (`verify_extracted_features`: zero non-finite values, variance floor, effective rank, mean pairwise cosine).
5. Image-only multi-scale sensitivity (`54.4 um` vs `108.8 um` context; zero RNA).
6. Image-only spatial-offset sensitivity (`+/-2 um`, `+/-4 um`; zero RNA).
7. Donor-disjoint slide probe readiness (`run_donor_disjoint_slide_probe`, `run_disease_stratified_slide_probe`, and `assess_harmful_slide_dependence` protocol locked before opening RNA).

## 6. Explicit Non-Actions in `s03`

- No checkpoint downloads executed.
- No license acceptance executed.
- No GPU or cloud spend incurred.
- No real RNA outcomes opened or used for encoder selection.
