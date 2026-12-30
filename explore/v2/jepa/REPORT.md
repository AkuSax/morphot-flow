# Multimodal Spatial JEPA (`JEPA-Cal`) — Phase 1 Visium Dev Report

- **Date:** 2026-12-30
- **Dataset (strictly unsealed development data):** HEST-1k human Visium dev folds `0, 1, 2` (`294` deduplicated sections after dropping the 8 V2 duplicate H5AD IDs; `1,321` shared panel genes; frozen `UNI2-h` features). Reserved folds `3–4`, Partition F, and sealed cohorts were **never touched**.
- **Evaluation protocol:** Spatial half-split per test slide with a **200 µm guard band** separating the acquisition half (from which 4 physical windows of radius `300 µm` are sampled) and the held-out test half. All metrics use read-only scoring utilities from `explore/v2/phase3_shootout/metrics.py` and `explore/method.py`.
- **Evidence buckets (GCS):**
  - v1 (`jepa_phase1`): `gs://agrosbio-morphot-data/experiments/jepa_phase1/`
  - v2 (`jepa_cal_v2`): `gs://agrosbio-morphot-data/experiments/jepa_cal_v2/`
  - v3 (`jepa_cal_v3`): `gs://agrosbio-morphot-data/experiments/jepa_cal_v3/`
  - v4 (`jepa_cal_v4`, 18 runs): `gs://agrosbio-morphot-data/experiments/jepa_cal_v4/`
  - **v5 (`jepa_cal_v5`, primary 18-run 3-seed result):** `gs://agrosbio-morphot-data/experiments/jepa_cal_v5/`

---

## 1. Architecture Summary (`JEPA-Cal v5`, 5.82M params)

1. **H&E Spatial Encoder + Projector:** 4-layer local k-NN Spatial Transformer (`d=256`, 8 heads, `k=32`, radius `≤700 µm`, LayerScale `0.2`, local residual skip) → LayerNorm residual projector (`H_img → Z_img`).
2. **Training-Only Target RNA Branch (no EMA teacher):** 2-layer k-NN Spatial Transformer on spot-local CP10K RNA (`H_rna → Z_rna`), regularized by **SIGReg** (Epps–Pulley isotropic Gaussian regularizer, weight `0.05`) + **SADL** (*Supply And Demand Loss*, float64 Cholesky-solve CCA transmission, weight `0.20`), plus `L_JEPA = SmoothL1(Z_hat_0, sg(Z_rna))` (weight `1.0`) on masked spots. Removed completely at inference.
3. **Single Differentiable 4-Window Calibration Layer (`DifferentiableSlideCal`, 6 learnable scalars):**
   - Bottleneck-free normalized `[Z_img, β·X_img]` dual kernel basis (`1792-d`).
   - Empirical-Bayes zero-safe per-spot log-odds residuals + top-16 SVD gene-program shrinkage + exact closed-form Leave-One-Out CV (`λ` selection, `<2 ms/slide`) at test time.
   - **v5 Exact Post-Softmax Multinomial MLE Slide Intercept (`_exact_mle_intercept`):** Solves $\sum_{i \in A} w_i \operatorname{softmax}(u_i + b^*) = p_{\text{slide}}$ in float64 via 6 differentiable Sinkhorn/IPF steps *after* adding the spatial ridge correction `u_i = logits_0_i + slope_scale * spatial_shift_i`, eliminating pre-softmax Jensen bias on `G_const` while automatically adjusting for non-representative anchor tissue composition.
   - 85% of readout loss trains end-to-end through `DifferentiableSlideCal` (15% on base prior `q_0`), with spot RNA mass (`mass_head`) strictly decoupled from gene composition (`comp_head`).
4. **Own 4-Window Picker (`jepa_4win_own`):** Scale-invariant, intercept-aware greedy V-optimal window design run on JEPA's H&E-only basis `Φ = extract_cal_basis(X_img, coords)` (zero RNA), jointly minimizing `G_const` and `ΔG_spatial` variance.

---

## 2. Primary Result: `jepa_cal_v5` (3 Folds × 3 Seeds = 18 Runs, `rc=0`)

### 2.1 Overall 9-Run Means (294 HEST Visium Dev Slides)

| Arm (4 windows unless noted) | Total `G_s` ↑ | `G_const` ↑ | `ΔG_spatial` ↑ | `comp_Δ_id` ↑ | `panel_r` | `shuf_r` ↓ |
|---|---:|---:|---:|---:|---:|---:|
| `public_ridge` (0w CV) | +0.0056 | −0.0626 | +0.0682 | +0.0260 | +0.0423 | +0.0305 |
| `smooth_ridge` (0w kNN+CV) | +0.0066 | −0.0626 | +0.0692 | +0.0278 | +0.0431 | +0.0291 |
| `slidecal_4win` (linear V-opt) | +0.9256 | +0.6317 | +0.2938 | +0.0218 | −0.0106* | −0.0698 |
| `same_slide_oracle` (linear half-slide) | +0.9380 | +0.6360 | +0.3020 | +0.0247 | −0.0108* | −0.0718 |
| `supervised_only` (`jepa_4win`) | +0.9486 | +0.6177 | +0.3309 | +0.0424 | +0.0353 | +0.0931 |
| `supervised_only` (`jepa_4win_own`) | +0.9427 | +0.6172 | +0.3255 | +0.0405 | +0.0362 | +0.0978 |
| **`jepa_sadl` (`jepa_4win`)** | **+0.9528** | +0.6178 | **+0.3350** | **+0.0434** | +0.0317 | **+0.0844** |
| **`jepa_sadl` (`jepa_4win_own`)** | **+0.9490** | +0.6188 | **+0.3302** | +0.0418 | +0.0326 | +0.0889 |

*\*Note: Linear `slidecal_4win` and `same_slide_oracle` obtain negative `panel_r` due to the `_scores_to_rates` conversion used for scoring; `G_s` and `ΔG_spatial` are the exact apples-to-apples comparisons.*

### 2.2 Per-Fold 3-Seed Breakdown (mean ± std across seeds `0, 1, 2`)

| Fold | Arm | Total `G_s` ↑ | `G_const` ↑ | `ΔG_spatial` ↑ | `comp_Δ_id` ↑ | `shuf_r` ↓ |
|---|---|---:|---:|---:|---:|---:|
| **Fold 0** | `slidecal_4win` | +0.9980 | +0.7193 | +0.2787 | +0.0183 | −0.1540 |
| | `same_slide_oracle` | +1.0167 | +0.7318 | +0.2850 | +0.0191 | −0.1417 |
| | `supervised_only` (`4win` / `own`) | +1.0413 / +1.0219 | +0.6799 / +0.6766 | +0.3614 / +0.3452 | +0.0453 / +0.0425 | +0.1325 / +0.1422 |
| | **`jepa_sadl` (`4win` / `own`)** | **+1.0456 / +1.0315** | +0.6794 / +0.6785 | **+0.3662 / +0.3530** | **+0.0472 / +0.0449** | **+0.1185 / +0.1279** |
| **Fold 1** | `slidecal_4win` | +0.9936 | +0.6800 | +0.3136 | +0.0197 | −0.0234 |
| | `same_slide_oracle` | +1.0058 | +0.6814 | +0.3244 | +0.0233 | −0.0375 |
| | `supervised_only` (`4win` / `own`) | +0.9909 / +0.9918 *(lost to SlideCal)* | +0.6786 / +0.6796 | +0.3123 / +0.3122 | +0.0283 / +0.0266 | +0.0456 / +0.0474 |
| | **`jepa_sadl` (`4win` / `own`)** | **+0.9946 / +0.9957** | +0.6795 / **+0.6815** | **+0.3151 / +0.3142** | **+0.0286 / +0.0269** | **+0.0419 / +0.0439** |
| **Fold 2** | `slidecal_4win` | +0.7851 | +0.4959 | +0.2892 | +0.0275 | −0.0320 |
| | `same_slide_oracle` | +0.7915 | +0.4947 | +0.2968 | +0.0315 | −0.0363 |
| | `supervised_only` (`4win` / `own`) | +0.8134 / +0.8144 | +0.4945 / +0.4954 | +0.3189 / +0.3190 | +0.0536 / +0.0524 | +0.1013 / +0.1038 |
| | **`jepa_sadl` (`4win` / `own`)** | **+0.8182 / +0.8197** | +0.4946 / **+0.4964** | **+0.3236 / +0.3234** | **+0.0544 / +0.0534** | **+0.0930 / +0.0948** |

- **Only model beating `slidecal_4win` on 3/3 folds:** `supervised_only` lost to `slidecal_4win` on Fold 1 (`G_s +0.9909` vs `+0.9936`, `ΔG +0.3123` vs `+0.3136`), whereas `jepa_sadl` beat `slidecal_4win` on all 3 folds on both `G_s` and `ΔG_spatial` — and `jepa_4win_own` actually beat `jepa_4win` (SlideCal's windows) on total `G_s` on both Fold 1 (`+0.9957`) and Fold 2 (`+0.8197`).

### 2.3 Paired A/B Test: `jepa_sadl` minus `supervised_only` (9 `(fold, seed)` pairs)

| Metric | `jepa_4win` (paired diff ± std) | Wins | `jepa_4win_own` (paired diff ± std) | Wins |
|---|---:|---:|---:|---:|
| **Total `G_s` ↑** | **`+0.00423 ± 0.00209`** | **`9 / 9`** *(exact sign p = 0.0039)* | **`+0.00629 ± 0.00472`** | **`9 / 9`** *(p = 0.0039)* |
| **`ΔG_spatial` ↑** | **`+0.00412 ± 0.00229`** | **`9 / 9`** *(p = 0.0039)* | **`+0.00472 ± 0.00543`** | **`9 / 9`** *(p = 0.0039)* |
| **`shuf_r` ↓** *(less density shortcut)* | **`−0.00866 ± 0.00491`** | **`9 / 9`** *(p = 0.0039)* | **`−0.00888 ± 0.00544`** | **`9 / 9`** *(p = 0.0039)* |
| **`comp_Δ_id` ↑** | **`+0.00099 ± 0.00092`** | `6 / 9` *(3/3 fold means)* | **`+0.00127 ± 0.00119`** | **`7 / 9`** *(3/3 fold means)* |
| `G_const` ↑ | `+0.00012 ± 0.00151` | `5 / 9` | `+0.00156 ± 0.00270` | `7 / 9` |
| `panel_r` ↑ | `−0.00361 ± 0.00290` | `1 / 9` *(higher `shuf_r` in sup)* | `−0.00360 ± 0.00376` | `2 / 9` |

### 2.4 Collapse Telemetry (Zero Collapse Across All 9 JEPA Runs)
- `jepa_sadl`: `H_img_eff_rank = 32.46`, `H_rna_eff_rank = 215.57`, `loss_sadl = 0.0102`, `loss_sigreg = 1.0010`.
- `supervised_only`: `H_img_eff_rank = 29.15`.
- Bonus `jepa_0win` prior: `jepa_sadl` beat `supervised_only` on `ΔG_spatial` (`+0.1823` vs `+0.1747`), `panel_r` (`+0.0651` vs `+0.0643`), `comp_Δ_id` (`+0.0243` vs `+0.0223`), and lower `shuf_r` (`+0.1262` vs `+0.1326`).

---

## 3. Full Iteration Progression (v2 → v5)

| Version | Key Upgrade | 4w Total `G_s` ↑ | 4w `G_const` ↑ | 4w `ΔG_spatial` ↑ | 4w `comp_Δ_id` ↑ |
|---|---|---:|---:|---:|---:|
| `slidecal_4win` | Linear V-optimal baseline | +0.9256 | +0.6317 | +0.2938 | +0.0218 |
| `same_slide_oracle` | Linear ridge on full half-slide | +0.9380 | +0.6360 | +0.3020 | +0.0247 |
| v2 (1 seed) | First `DifferentiableSlideCal` (no EB/LOOCV/SVD) | +0.869 | — | +0.2875 | +0.0377 |
| v3 (1 seed) | EB residual + LOOCV + top-16 SVD + `[Z_img, X_img]` | +0.8899 | +0.5645 | +0.3254 | +0.0436 |
| v4 (3 seeds) | Removed cross-attn, 4w-only training, pooled intercept | +0.8988 | +0.5813 | +0.3175 | +0.0405 |
| **v5 (3 seeds)** | **Exact post-softmax MLE intercept + scale-invariant own picker** | **+0.9528** *(own +0.9490)* | **+0.6178** *(own +0.6188)* | **+0.3350** *(own +0.3302)* | **+0.0434** *(2.0× SlideCal)* |

---

## 4. Honest Caveats & Next Gate

1. **Development folds only so far:** All results above are on unsealed HEST-1k Visium dev folds `0–2` (`294` slides). Untouched **reserved folds `3–4`** (`87` slides) and external held-out Visium cohorts remain to be scored under a locked protocol before claiming prospective generalization.
2. **Raw `panel_r` vs `comp_Δ_id`:** `supervised_only` retains a `+0.0036` edge on raw `panel_r` (`+0.0353` vs `+0.0317`) driven by its `+0.0087` higher wrong-gene density correlation (`shuf_r = +0.0931` vs `+0.0844`); after regressing out H&E density, `jepa_sadl` leads on `comp_Δ_id` across all 3 fold means.
3. **Fold 0 `G_const` (`+0.6794` vs `SlideCal`'s `+0.7193`):** On Fold 1 (`+0.6815` vs `+0.6800`) and Fold 2 (`+0.4964` vs `+0.4959`), v5 matches/beats `SlideCal` on `G_const`; on Fold 0, strong spatial sharpness (`ΔG_spatial = +0.3662` vs `+0.2787`) yields higher total `G_s` (`+1.0456` vs `+0.9980`) even with lower `G_const`.
