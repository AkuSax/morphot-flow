# Stream 2A Cross-Builder Equivalence Verification (`hest_visium_389`)

**Verdict:** **PASS on all frozen covariate, schema, finiteness, and TF32 tolerances.** Byte equality is **not** claimed.

## 1. Builder Split (`done_meta/`)

| Builder Script | Sections Built | `features.npz` Storage |
|---|---:|---|
| `build_hest389_vm.py` (`orig`) | 244 | `np.savez_compressed` (FP16) |
| `build_hest389_fast_vm.py` (`fast_reverse_shard`) | 145 | `np.savez` uncompressed (FP16) |
| **Total** | **389** | Identical keys & FP16 dtypes |

## 2. Covariate Equivalence on Identical Patches (`NCBI521`, 464 aligned `224×224×3` uint8 patches)

Both `build_hest389_vm.py`'s `compute_patch_covariates` and `build_hest389_fast_vm.py`'s `compute_patch_covariates_fast` were executed locally on the exact same aligned patches from `gs://agrosbio-morphot-data/features/hest_visium_389/sections/NCBI521/NCBI521.h5`.

| Covariate | `max_abs_diff` | `mean_abs_diff` | `p99_abs_diff` | `pearson_r` | Frozen Tolerance | Status |
|---|---:|---:|---:|---:|---|---|
| `tissue_fraction` | `0.000e+00` | `0.000e+00` | `0.000e+00` | `1.000000000` | `max_abs <= 1e-4` | **PASS** |
| `macenko_h_od` | `4.065e-05` | `3.228e-06` | `2.474e-05` | `0.999999998` | `max_abs <= 1e-3, r >= 0.9999` | **PASS** |
| `rgb_mean` | `0.000e+00` | `0.000e+00` | `0.000e+00` | `1.000000000` | `max_abs <= 1e-2, r >= 0.99999` | **PASS** |
| `laplacian_var` | `6.359e-03` | `1.021e-03` | `5.381e-03` | `0.999999991` | `max_abs <= 0.05, r >= 0.99999` | **PASS** |
| `bright_bg_frac` | `1.993e-05` | `1.289e-07` | `0.000e+00` | `0.999999999` | `max_abs <= 1e-4, r >= 0.99999` | **PASS** |

- **`laplacian_var` and `bright_bg_frac`:** Minor differences arise strictly from `cv2.cvtColor(..., cv2.COLOR_RGB2GRAY)` fixed-point rounding vs `np.rint(0.299*R + 0.587*G + 0.114*B)` in the fast builder. Correlation is `>= 0.999999991` on both.
- **Stored `NCBI521/units.npz` check:** Matches `compute_patch_covariates_fast` to `0.0` exact on `tissue_fraction`, `rgb_mean`, `laplacian_var`, and `bright_bg_frac`, and `1.490e-08` (FP32 rounding) on `macenko_h_od`.

## 3. Sampled Section Schema, Dimensions & Finiteness (3 `orig` vs 3 `fast`)

| Builder | Section | `N_aligned` | `is_integer_counts` | All Finite (`features` & `units`) | Exact FP16 & Dims (`1536/1536/768/768`) | `features.npz` Bytes |
|---|---|---:|---|---|---|---:|
| `orig` | `MISC52` | 215 | `True` | `True` | `True` | 1,832,232 |
| `orig` | `NCBI697` | 303 | `True` | `True` | `True` | 2,582,657 |
| `orig` | `ZEN45` | 328 | `True` | `True` | `True` | 2,795,363 |
| `fast` | `NCBI564` | 198 | `True` | `True` | `True` | 1,825,768 |
| `fast` | `NCBI486` | 303 | `True` | `True` | `True` | 2,793,448 |
| `fast` | `NCBI521` | 464 | `True` | `True` | `True` | 4,277,224 |

- **Schema parity across all 6 sections:** `True` (identical `features.npz` and `units.npz` key sets).
- **Integer counts flag across full cache:** 389/389 `True` (from `run_summary.json`).

## 4. Identical-Patch 4-Encoder GPU Equivalence (`NCBI521`, 464 aligned patches, `NVIDIA A100-SXM4-40GB`)

Both builder paths (`orig`: `TF32=False`, `bs=256/512`; `fast`: `TF32=True`, `bs=512`, FP16 output) were executed on the **exact same 464 aligned patches** of `NCBI521` and compared against each other and against stored GCS `NCBI521/features.npz` (`hest_2a_gpu_equiv.json`, PyTorch `2.9.1+cu129`).

Frozen tolerances for all 4 encoders: **`min_cos >= 0.999`** and **`max_rel_norm_err <= 1e-2`**.

| Encoder | `orig` vs `fast` `min_cos` | `orig` vs `fast` `max_rel_norm_err` | `orig` vs stored `min_cos` | `orig` vs stored `max_rel_norm_err` | `fast` vs stored `min_cos` | `fast` vs stored `max_rel_norm_err` | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| `uni2h` (1536) | `0.9999723` | `9.29e-04` | `0.9999723` | `9.29e-04` | `1.0000000` | `0.00e+00` | **PASS** |
| `gigapath` (1536) | `0.9999656` | `5.35e-04` | `0.9999656` | `5.30e-04` | `0.9999999` | `6.73e-05` | **PASS** |
| `dinov2` (768) | `0.9999715` | `1.11e-03` | `0.9999715` | `1.11e-03` | `1.0000000` | `0.00e+00` | **PASS** |
| `phikon` (768) | `0.9999915` | `3.11e-04` | `0.9999918` | `3.23e-04` | `0.9999999` | `1.27e-04` | **PASS** |

- **`all_4_encoders_pass`: `True`** (every encoder clears `min_cos >= 0.999` by >30× and `max_rel_norm_err <= 1e-2` by ~9×–32×; `fast` matches stored GCS `NCBI521/features.npz` bit-for-bit on `uni2h` and `dinov2`).

## 5. Additional Existing TF32 Encoder Checks (`min_cos > 0.999`)

- **HEST build (`orig` sections from `done_meta/`):** `MISC140`, `MISC141`, `MISC142` — all 4 encoders (`uni2h`, `gigapath`, `dinov2`, `phikon`) have `tf32_cos` between `0.99999928` and `0.99999988`.
- **Stream 2B audit (`stpath_audit/smoke_test.json`, `NB01`):** `gigapath = 0.99999934`, `dinov2 = 0.99999899`, `phikon = 0.99999893` (all `> 0.999`).
- **Caveat:** Byte-level equality across builders is not claimed because `features.npz` compression differs (`savez_compressed` vs `savez`) and TF32/batching differ slightly across builders. Full numerical record is stored in [equivalence_check.json](equivalence_check.json).
