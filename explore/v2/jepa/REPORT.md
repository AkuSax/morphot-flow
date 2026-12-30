# Multimodal Spatial JEPA (`JEPA-Cal`) — Phase 1 Visium Dev Report

- **Date:** 2026-12-29
- **Dataset (strictly unsealed development data):** HEST-1k human Visium dev folds `0, 1, 2` (`294` deduplicated sections after dropping the 8 V2 duplicate H5AD IDs; `1,321` shared panel genes; frozen `UNI2-h` features). Reserved folds `3–4`, Partition F, and sealed `GSE250346` were **never touched**.
- **Evaluation protocol:** Spatial half-split per test slide with a **200 µm guard band** separating the acquisition half (from which 4 physical windows of radius `300 µm` are sampled) and the held-out test half. All metrics use read-only scoring utilities from `explore/v2/phase3_shootout/metrics.py` and `explore/method.py`.
- **Evidence buckets (GCS):**
  - v1 (`jepa_phase1`): `gs://agrosbio-morphot-data/experiments/jepa_phase1/`
  - v2 (`jepa_cal_v2`): `gs://agrosbio-morphot-data/experiments/jepa_cal_v2/`
  - v3 (`jepa_cal_v3`): `gs://agrosbio-morphot-data/experiments/jepa_cal_v3/`
  - **v4 (`jepa_cal_v4`, primary 18-run 3-seed result):** `gs://agrosbio-morphot-data/experiments/jepa_cal_v4/`

---

## 1. Architecture Summary (`JEPA-Cal v4`, 5.82M params)

1. **H&E Spatial Encoder + Projector:** 4-layer local k-NN Spatial Transformer (`d=256`, 8 heads, `k=32`, radius `≤700 µm`, LayerScale `0.2`, local residual skip) → LayerNorm residual projector (`H_img → Z_img`).
2. **Training-Only Target RNA Branch (no EMA teacher):** 2-layer k-NN Spatial Transformer on spot-local CP10K RNA (`H_rna → Z_rna`), regularized by **SIGReg** (Epps–Pulley isotropic Gaussian regularizer, weight `0.05`) + **SADL** (*Supply And Demand Loss*, float64 Cholesky-solve CCA transmission, weight `0.20`), plus `L_JEPA = SmoothL1(Z_hat_0, sg(Z_rna))` (weight `1.0`) on masked spots. Removed completely at inference.
3. **Single Differentiable 4-Window Calibration Layer (`DifferentiableSlideCal`, 6 learnable scalars):**
   - Bottleneck-free normalized `[Z_img, β·X_img]` dual kernel basis (`1792-d`).
   - Empirical-Bayes zero-safe log-odds residuals + top-16 SVD gene-program shrinkage + exact closed-form Leave-One-Out CV (`λ` selection, `<2 ms/slide`) at test time.
   - 85% of readout loss trains end-to-end through `DifferentiableSlideCal` (15% on the base prior `q_0`), with spot RNA mass (`mass_head`) strictly decoupled from gene composition (`comp_head`).
4. **Own 4-Window Picker (`jepa_4win_own`):** Runs greedy V-optimal window design on JEPA's H&E-only basis `Φ = extract_cal_basis(X_img, coords)` (zero RNA).

---

## 2. Primary Result: `jepa_cal_v4` (3 Folds × 3 Seeds = 18 Runs, `rc=0`)

### 2.1 Overall 9-Run Means (294 HEST Visium Dev Slides)

| Arm (4 windows unless noted) | Total `G_s` | `G_const` | `ΔG_spatial` ↑ | `comp_Δ_id` ↑ | `panel_r` | `shuf_r` ↓ |
|---|---:|---:|---:|---:|---:|---:|
| `public_ridge` (0w CV) | +0.0056 | −0.0626 | +0.0682 | +0.0260 | +0.0423 | +0.0305 |
| `smooth_ridge` (0w kNN+CV) | +0.0066 | −0.0626 | +0.0692 | +0.0278 | +0.0431 | +0.0291 |
| `slidecal_4win` (linear V-opt) | +0.9256 | +0.6317 | +0.2938 | +0.0218 | −0.0106* | −0.0698 |
| `same_slide_oracle` (linear half-slide) | +0.9380 | +0.6360 | +0.3020 | +0.0247 | −0.0108* | −0.0718 |
| `supervised_only` (`jepa_4win`) | +0.8941 | +0.5809 | +0.3132 | **+0.0406** | +0.0319 | +0.0929 |
| `supervised_only` (`jepa_4win_own`) | +0.8859 | +0.5774 | +0.3085 | +0.0385 | +0.0339 | +0.0995 |
| **`jepa_sadl` (`jepa_4win`)** | **+0.8988** | +0.5813 | **+0.3175** | +0.0405 | +0.0280 | **+0.0875** |
| **`jepa_sadl` (`jepa_4win_own`)** | +0.8913 | +0.5776 | **+0.3137** | +0.0388 | +0.0303 | +0.0932 |

*\*Note: Linear `slidecal_4win` and `same_slide_oracle` obtain negative `panel_r` due to the log-rate conversion used for scoring; `ΔG_spatial` and `G_s` are the exact apples-to-apples comparisons.*

### 2.2 Per-Fold 3-Seed Breakdown (`ΔG_spatial`, mean ± std across seeds `0, 1, 2`)

| Fold | `slidecal_4win` | `same_slide_oracle` | `supervised_only` (`4win`) | **`jepa_sadl` (`4win`)** | **`jepa_sadl` (`4win_own`)** |
|---|---:|---:|---:|---:|---:|
| Fold 0 | +0.2787 | +0.2850 | +0.2994 ± 0.0030 | **+0.3030 ± 0.0011** | +0.2897 ± 0.0027 |
| Fold 1 | +0.3136 | +0.3244 | +0.3201 ± 0.0013 | **+0.3217 ± 0.0001** | **+0.3217 ± 0.0002** |
| Fold 2 | +0.2892 | +0.2968 | +0.3202 ± 0.0005 | +0.3279 ± 0.0021 | **+0.3297 ± 0.0027** |
| **Mean** | **+0.2938** | **+0.3020** | **+0.3132** | **+0.3175** | **+0.3137** |

### 2.3 Paired A/B Test: `jepa_sadl` minus `supervised_only` (9 `(fold, seed)` pairs)

| Metric | `jepa_4win` (paired diff ± std) | Wins | `jepa_4win_own` (paired diff ± std) | Wins |
|---|---:|---:|---:|---:|
| **`ΔG_spatial` ↑** | **`+0.00431 ± 0.00317`** | **`9 / 9`** *(exact sign p = 0.0039)* | **`+0.00521 ± 0.00445`** | **`7 / 9`** |
| **Total `G_s` ↑** | **`+0.00470 ± 0.00321`** | **`8 / 9`** | **`+0.00546 ± 0.00594`** | **`7 / 9`** |
| **`shuf_r` ↓** *(less density shortcut)* | **`−0.00545 ± 0.00469`** | **`9 / 9`** | **`−0.00623 ± 0.00552`** | **`8 / 9`** |
| `comp_Δ_id` ↑ | `−0.00007 ± 0.00087` | `4 / 9` *(tied)* | `+0.00023 ± 0.00098` | `6 / 9` |
| `panel_r` ↑ | `−0.00388 ± 0.00243` | `0 / 9` *(higher `shuf_r` in sup)* | `−0.00360 ± 0.00269` | `1 / 9` |

### 2.4 Collapse Telemetry (Zero Collapse Across All 9 JEPA Runs)
- `jepa_sadl`: `H_img_eff_rank = 30.29`, `H_rna_eff_rank = 215.77`, `loss_sadl = 0.0104`, `loss_sigreg = 1.0317`.
- `supervised_only`: `H_img_eff_rank = 27.32`.

---

## 3. Iteration Progression (v2 → v4)

| Version | Key Change | 4w `ΔG_spatial` (`jepa_sadl`) | 4w Total `G_s` | 4w `comp_Δ_id` |
|---|---|---:|---:|---:|
| v2 (1 seed) | First `DifferentiableSlideCal` (no EB/LOOCV/SVD) | +0.2875 | +0.869 | +0.0377 |
| v3 (1 seed) | EB residual + LOOCV + top-16 SVD + `[Z_img, X_img]` | +0.3254 | +0.8899 | +0.0436 |
| **v4 (3 seeds)** | Removed redundant cross-attn, 4w-only training, pooled intercept, `jepa_4win_own` | **+0.3175** *(3/3 folds > SlideCal; 9/9 > sup)* | **+0.8988** | **+0.0405** |

---

## 4. Honest Caveats & Choices Made

1. **Remaining `G_const` gap (`+0.5813` vs `SlideCal`'s `+0.6317`):** Adding the slide intercept *before* `softmax` suffers Jensen's inequality when spatially varying logits `logits_0 + spatial_shift` shift the mean predicted probabilities away from the pooled anchor proportions `p_slide`. Consequently, v4 still trails `slidecal_4win` on total `G_s` (`+0.8988` vs `+0.9256`) despite beating it on `ΔG_spatial` (+8.1%) and beating `same_slide_oracle` (+5.1%).
2. **`jepa_4win_own` Fold 0 dip (`+0.2897` vs `+0.3030`):** In v4, `select_physical_windows` used a fixed `ridge_reg=1e-2` on unit-normalized `Phi` (whereas raw `UNI2-h` has squared norm `~1500`) and lacked an intercept column.
3. **Training-protocol choices:** Dev folds `0–2` only, 20 epochs per run, `d_model=256`, `p_zeroshot=0.0`, `cal_loss_weight=0.85`, 3 random seeds (`0, 1, 2`).

---

## 5. Next Experiment Ready: `jepa_cal_v5`

Two targeted, unit-tested fixes implemented for `gs://agrosbio-morphot-data/experiments/jepa_cal_v5`:
1. **Exact post-softmax multinomial MLE slide intercept (`_exact_mle_intercept` in `model.py`):** Solves $\sum_{i \in A} w_i \operatorname{softmax}(u_i + b^*) = p_{\text{slide}}$ in float64 via 6 Sinkhorn/IPF steps after adding the spatial ridge term, eliminating Jensen's inequality bias on `G_const` while remaining fully differentiable.
2. **Scale-invariant, intercept-aware V-optimal picker (`masking.py`, `eval_bridge.py`):** Normalizes `Phi` RMS scale and appends a constant intercept column so `jepa_4win_own` jointly minimizes `G_const` and `ΔG_spatial` variance.
