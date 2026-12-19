# Frozen Encoder and Slide-Confounding Readiness (`features-s03`)

Status: **partial**. Production offline feature-extraction, integrity verification, scale/offset sensitivity, and donor-disjoint slide-confounding diagnostics are implemented and verified on synthetic arrays. No model weights were downloaded, no licenses were accepted, no GPU inference ran, and no real RNA outcomes were opened.

## Question

How do we prepare deterministic, crash-resumable, provenance-bound frozen feature extraction, explicit FOV geometry, and scientifically valid donor-disjoint slide-confounding diagnostics for GSE250346 B1 (`256 x 256 px` tiles at `0.2125 um/px`) prior to user approval of a real-weight GPU run?

## Evidence inventory

| Artifact | Class | Notes |
|---|---|---|
| `phase2/production/features/extractor.py` | measured | Geometry (`resize` vs `crop`), `DeterministicMockEncoder`, resumable extraction, integrity & reproducibility checks |
| `phase2/production/features/slide_probe.py` | measured | Donor-disjoint slide probe, disease stratification, B1 LOSO feasibility, C04 harmful-dependence test |
| `phase2/production/features/benchmark_spec.py` | measured | Multi-scale/offset dry-run interfaces and `build_gpu_benchmark_spec()` |
| `phase2/production/features/test_features_s03.py` | measured | 11 stdlib `unittest` tests passing under `-W error` |
| `phase2/s03/reports/features-s03/GPU_BENCHMARK_SPEC.md` | documented | Cost-bounded cross-TMA GPU pilot specification pending user authorization |
| `phase2/runs/b1-s01/evidence.json` | measured | Coded `B01`-`B24` metadata (`56,707` total tiles, `28,517` IPF+Control) |
| `phase2/validity/encoder/encoder-s01/REPORT.md` | documented | Local `Midnight-12k` partial checkpoint (`259,911,680 / 4,546,005,432` bytes, `5.72%`) |
| `phase2/validity/alignment/alignment-s01/REPORT.md` | measured | Verified donor-level slide counts and `TMA2` LOSO infeasibility |
| `phase2/validity/challenge/challenge-s02/REPORT.md` | documented | `C03`, `C04`, `C08` scientific constraints on slide confounding and context FOV |

No real donor/sample identifiers or Phase 1 replication outcomes were accessed or recorded.

## Assessment

### 1. Explicit tile geometry and resumable extraction

- `validate_rgb_tiles` enforces `256 x 256 x 3` (`uint8` or finite `[0, 1]` float) tiles at native `0.2125 um/px` (`54.4 um` physical FOV).
- `fov_preserving_resize_224` performs deterministic center-aligned bilinear resize `256 -> 224`, retaining `100%` of the `54.4 um` RNA footprint at `effective_um_per_px = 0.24285714285714285`.
- `center_crop_224` crops the central `224 x 224` box at native `0.2125 um/px`, explicitly recording reduced `fov_um = 47.6 um` (`23.44%` area discarded) so resize and crop can never be conflated.
- `extract_features_resumable` writes atomic per-chunk `.npy` and `.json` files with SHA-256 verification and exact `row_id` order. Interrupting and resuming produces bit-identical output and matching manifest digests to an uninterrupted run, and `DeterministicMockEncoder` is strictly batch-size invariant (`batch_size=4` vs `batch_size=16`).
- `verify_extracted_features` detects missing, duplicated, extra, and reordered `row_id`s, truncated arrays, checksum mismatches, non-finite values, and feature collapse (variance floor, effective rank, mean pairwise cosine).

### 2. Donor-disjoint slide probe, LOSO infeasibility, and C04 distinction

- `run_donor_disjoint_slide_probe` enforces strict leave-one-donor-out grouping with in-fold standardization and a donor-level label-permutation null. `run_disease_stratified_slide_probe` evaluates `IPF`-only and `Control`-only strata separately and explicitly flags empty/underpowered cells.
- On coded B1 metadata (`phase2/runs/b1-s01/evidence.json` + verified donor-level slide counts from `alignment-s01`), `load_b1_coded_slide_summary` quantifies sample/tile imbalance and explicitly flags `TMA2` LOSO as **infeasible** for balanced `k=8` draws (`3` Control donors remaining, `4` required per arm).
- `assess_harmful_slide_dependence` implements the `challenge-s02` `C04` distinction by combining: (a) donor-disjoint slide probe accuracy, (b) cross-slide within-sample PCC residual disparity against a donor-permutation null, and (c) training-fitted linear slide-subspace projection ablation. Synthetic verification confirms benign orthogonal slide shifts classify as `benign_slide_predictability_only` (`harmful_slide_dependence=False`), while RNA-coupled cross-slide failures classify as `harmful_slide_dependence_detected`.

### 3. Dry-run sensitivity and GPU benchmark readiness

- `dry_run_multiscale_sensitivity` (`54.4 um` vs `108.8 um` context) and `dry_run_spatial_offset_sensitivity` (`+/-2 um`, `+/-4 um` shifts) operate purely on synthetic image arrays with `uses_rna=False`.
- `build_gpu_benchmark_spec()` and `GPU_BENCHMARK_SPEC.md` document exact storage (`348.4 MB` fp16 for all `56,707` tiles at `3,072-d`), CPU extrapolation (`7.62 CPU-hours` at 80 threads), local partial weight status (`5.72%`), and license/access gates.

## Utilities and tests

- `phase2/production/features/extractor.py`
- `phase2/production/features/slide_probe.py`
- `phase2/production/features/benchmark_spec.py`
- `phase2/production/features/test_features_s03.py` (`11` tests passing under `-W error`)

Reproducible commands:
```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/production/features -p "test_*.py" -v
.\run.ps1 python -m phase2.s03.handoff_s03 check features-s03
```

## Unresolved dependencies

- Complete `Midnight-12k` checkpoint unavailable locally (`259,911,680 / 4,546,005,432` bytes, `5.72%`) — owner: `coordinator`, blocking: `true`.
- User selection of encoder and weight license (`Midnight-12k` MIT vs `Phikon-v2` / gated `UNI2-h`) — owner: `user`, blocking: `true`.
- Real-weight cross-TMA GPU pilot (reproducibility, batch invariance, collapse, scale/offset stability) — owner: `worker`, blocking: `true`.
- Donor-disjoint slide probe and `assess_harmful_slide_dependence` on real frozen embeddings — owner: `worker`, blocking: `false`.

## Recommendation

Retain **`fov_preserving_resize_224`** (`54.4 um` FOV, `0.2429 um/px`) as the primary preprocessing recipe and keep **`center_crop_224`** prohibited unless RNA counts are re-aggregated to the `47.6 um` box. Hold real feature extraction until the user selects the encoder and authorizes the bounded `512`-tile cross-TMA GPU pilot documented in `GPU_BENCHMARK_SPEC.md`.
