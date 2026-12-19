# Worker Brief: `features-s03` — Frozen Encoder and Slide-Confounding Readiness

- **Run ID:** `features-s03` (Priority: P1, Wave 2)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/validity/encoder/encoder-s01/REPORT.md`, `phase2/validity/alignment/alignment-s01/REPORT.md`, `phase2/validity/challenge/challenge-s02/REPORT.md` (`C03`, `C04`, `C08`), `phase2/runs/b1-s01/evidence.json`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/features/` (`__init__.py`, `extractor.py`, `slide_probe.py`, `benchmark_spec.py`, `test_features_s03.py`)
  - `s03` report, findings & GPU benchmark spec: `phase2/s03/reports/features-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`, `GPU_BENCHMARK_SPEC.md`)
  - Scratch: `local/phase2/features-s03/`

## Objective

Prepare production frozen-feature extraction, integrity verification, scale/offset sensitivity interfaces, and donor-disjoint slide-confounding diagnostics **without** downloading weights, accepting licenses, or running GPU inference. Use deterministic synthetic `256 × 256 × 3` RGB tiles, synthetic embeddings, and a deterministic mock encoder (`DeterministicMockEncoder`).

## All 17 Requirements (`phase2/production/features/__init__.py`)

1–5. **Tile Geometry, FOV, and Explicit Resize vs Crop (`extractor.py`):**
   - Validate `256 × 256 × 3` (`uint8` or finite `[0, 1]` float) input tiles at native `0.2125 µm/px` (`256 * 0.2125 = 54.4 µm` physical field of view).
   - Implement explicit, distinct strategies (`strategy in ("fov_preserving_resize_224", "center_crop_224")`):
     - `fov_preserving_resize_224`: deterministic area/bilinear resize `256 → 224`, preserving the full `54.4 µm` physical FOV and recording `effective_um_per_px = 54.4 / 224 = 0.24285714285714285 µm/px` (`fov_um = 54.4`).
     - `center_crop_224`: center `224 × 224` crop at native `0.2125 µm/px`, explicitly recording reduced `fov_um = 47.6 µm` (`effective_um_per_px = 0.2125`) so resize and crop can never be conflated!
6–11. **Row-Identity Tracking, Resumable Deterministic Batching, Provenance, and Health Diagnostics (`extractor.py`):**
   - Validate `row_id` uniqueness and exact input-to-output `row_id` alignment across every batch.
   - Deterministic batching (`batch_size`) and atomic chunked/resumable output directory (`extract_features_resumable(...)`): interrupting midway and resuming produces **bit-identical** embeddings and order to an uninterrupted run, and batch-size invariance (`batch_size=4` vs `batch_size=16`) holds within tolerance / bit-identically on deterministic encoders.
   - Integrity verifier (`verify_extracted_features(...)`) detecting: missing `row_id`s, duplicated `row_id`s, reordered `row_id`s, corrupted/truncated arrays, non-finite values (`NaN`/`Inf`), and **feature collapse** (per-dimension variance floor / effective rank / mean pairwise cosine similarity > threshold).
   - Record complete provenance manifest (`encoder_id`, `checkpoint_sha256`, `preprocessing_strategy`, `input_px=256`, `model_px=224`, `native_um_per_px=0.2125`, `effective_um_per_px`, `fov_um`, `precision`, `config_sha256`).
   - Reproducibility diagnostic comparing two extraction passes (`max_abs_diff`, `min_cosine_sim`, `row_id_exact`, `bitwise_identical`).
12–15. **Donor-Disjoint Slide Classification Probe & Confounding Diagnostics (`slide_probe.py`):**
   - Implement a **donor-disjoint** cross-validated slide (`TMA1..TMA4`) classification probe (grouped strictly by `donor` so no donor ever spans train and test of the probe!).
   - Implement **disease-stratified** slide diagnostics (`IPF`-only and `Control`-only donor-disjoint slide probes) where donor/slide counts permit, explicitly reporting when a stratum/slide cell is underpowered or empty.
   - Quantify slide × disease donor/sample/tile imbalance (including on coded `phase2/runs/b1-s01/evidence.json` metadata!) and **explicitly identify infeasible leave-one-slide-out (LOSO) comparisons** (e.g., in primary B1, holding out `TMA2` leaves `< 4` Control donors for `k=8` balanced `4 IPF + 4 Control` draws!).
   - **Critical scientific distinction (`challenge-s02` `C04`):** Do **not** treat high slide classification accuracy alone as proof that within-sample RNA prediction is invalid! Implement `assess_harmful_slide_dependence(...)` combining: (a) donor-disjoint slide probe accuracy, (b) cross-slide residual / within-sample PCC disparity test against donor-permutation null, and (c) linear slide-subspace projection ablation (comparing within-sample PCC before vs after projecting out top slide-discriminative directions fitted on training donors only!).
16–17. **Scale/Spatial-Offset Sensitivity Interfaces & Future GPU Benchmark Spec (`benchmark_spec.py` + `GPU_BENCHMARK_SPEC.md`):**
   - Provide dry-run interfaces for multi-scale FOV (`54.4 µm` vs `108.8 µm` context) and spatial-offset (`±2 µm`, `±4 µm`) feature stability checks.
   - Write a concrete, cost-bounded cross-TMA GPU benchmark specification (`GPU_BENCHMARK_SPEC.md` + `build_gpu_benchmark_spec()`) for later user authorization, documenting all remaining real-weight (`Midnight-12k` partial `259.9 MB / 4.55 GB` locally vs gated encoders `UNI`/`CONCH`), license, hardware, and compute dependencies.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/features -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check features-s03`
