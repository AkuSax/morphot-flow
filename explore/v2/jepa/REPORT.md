# Multimodal Spatial JEPA (`JEPA-Cal`) — Phase 1 Visium Dev Report

- **Date:** 2026-12-31
- **Dataset (strictly unsealed development data):** HEST-1k human Visium dev folds `0, 1, 2` (`294` deduplicated sections across `18` independent study clusters after dropping the 8 V2 duplicate H5AD IDs; `1,321` shared panel genes; frozen `UNI2-h` features). Reserved folds `3–4` (`87` slides), Partition F, and sealed cohorts were **never touched**.
- **Evaluation protocol:** Spatial half-split per test slide with a **200 µm guard band** separating the acquisition half (from which 4 physical windows of radius `300 µm` are sampled) and the held-out test half. All metrics use read-only scoring utilities from `explore/v2/phase3_shootout/metrics.py` and `explore/method.py` under **`SCORER_VERSION = "v2_no_qconst_floor"`** (fixing `F20261230-4d0159`: no `1e-3` floor on `q_const`; constant predictions score `ΔG_spatial == 0.0` within `1e-12`).
- **Evidence buckets (GCS):**
  - **v5 clean (`jepa_cal_v5_clean`, primary 18-run 3-seed result with saved float16 weights, cached baselines, and per-slide records for independent replay):** `gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean/`
  - Legacy v1–v5 (pre-`F20261230-4d0159` `G_const` floor fix; total `G_s`, `comp_Δ_id`, `panel_r`, `shuf_r` unchanged): `gs://agrosbio-morphot-data/experiments/jepa_cal_v5/` (superseded).

---

## 1. Architecture Summary (`JEPA-Cal v5`, 5.82M params)

1. **H&E Spatial Encoder + Projector:** 4-layer local k-NN Spatial Transformer (`d=256`, 8 heads, `k=32`, radius `≤700 µm`, LayerScale `0.2`, local residual skip) → LayerNorm residual projector (`H_img → Z_img`).
2. **Training-Only Target RNA Branch (no EMA teacher):** 2-layer k-NN Spatial Transformer on spot-local CP10K RNA (`H_rna → Z_rna`), regularized by **SIGReg** (Epps–Pulley isotropic Gaussian regularizer, weight `0.05`) + **SADL** (*Supply And Demand Loss*, float64 Cholesky-solve CCA transmission, weight `0.20`), plus `L_JEPA = SmoothL1(Z_hat_0, sg(Z_rna))` (weight `1.0`) on masked spots. Removed completely at inference.
3. **Single Differentiable 4-Window Calibration Layer (`DifferentiableSlideCal`, 6 learnable scalars):**
   - Bottleneck-free normalized `[Z_img, β·X_img]` dual kernel basis (`1792-d`).
   - Empirical-Bayes zero-safe per-spot log-odds residuals + top-16 SVD gene-program shrinkage + exact closed-form Leave-One-Out CV (`λ` selection, `<2 ms/slide`) at test time.
   - **Exact Post-Softmax Multinomial MLE Slide Intercept (`_exact_mle_intercept`):** Solves $\sum_{i \in A} w_i \operatorname{softmax}(u_i + b^*) = p_{\text{slide}}$ in float64 via 6 differentiable Sinkhorn/IPF steps *after* adding the spatial ridge correction `u_i = logits_0_i + slope_scale * spatial_shift_i`, eliminating pre-softmax Jensen bias on `G_const` while automatically adjusting for non-representative anchor tissue composition.
   - 85% of readout loss trains end-to-end through `DifferentiableSlideCal` (15% on base prior `q_0`), with spot RNA mass (`mass_head`) strictly decoupled from gene composition (`comp_head`).
4. **Own 4-Window Picker (`jepa_4win_own`):** Scale-invariant, intercept-aware greedy V-optimal window design run on JEPA's H&E-only basis `Φ = extract_cal_basis(X_img, coords)` (zero RNA), jointly minimizing `G_const` and `ΔG_spatial` variance.

---

## 2. Primary Result: `jepa_cal_v5_clean` (3 Folds × 3 Seeds = 18 Runs, `rc=0`, `v2_no_qconst_floor`)

Removing the legacy `1e-3` floor on `q_const` (caught by AkuSax's audit `F20261230-4d0159`) eliminated `~+0.28` of spurious `ΔG_spatial` across all arms and revealed the true within-slide spatial signal: linear `slidecal_4win` obtains only **`+0.0125`** true `ΔG_spatial` (full-half-slide linear `same_slide_oracle`: **`+0.0122`**), whereas **`jepa_sadl` (`jepa_4win`) achieves `+0.0442` (`3.54×` linear SlideCal, `3.62×` linear half-slide oracle)** and **`jepa_4win_own` achieves `+0.0398` (`3.18×`)** — while even 0-window **`jepa_0win`** achieves **`+0.0457`** (`3.66×` linear SlideCal).

### 2.1 Overall 9-Run Fold-Equal Means (294 HEST Visium Dev Slides, 18 Study Clusters)

| Arm (4 windows unless noted) | Total `G_s` ↑ | `G_const` ↑ | `ΔG_spatial` ↑ | `comp_Δ_id` ↑ | `panel_r` | `shuf_r` ↓ |
|---|---:|---:|---:|---:|---:|---:|
| `public_ridge` (0w CV) | +0.0056 | +0.0001 | +0.0055 | +0.0260 | +0.0423 | +0.0305 |
| `smooth_ridge` (0w kNN+CV) | +0.0066 | +0.0002 | +0.0065 | +0.0278 | +0.0431 | +0.0291 |
| `slidecal_4win` (linear V-opt) | +0.9256 | +0.9131 | +0.0125 | +0.0218 | −0.0106* | −0.0698 |
| `same_slide_oracle` (linear half-slide) | +0.9380 | +0.9258 | +0.0122 | +0.0247 | −0.0108* | −0.0718 |
| `supervised_only` (`jepa_0win`, 0w) | +0.2155 | +0.1780 | +0.0375 | +0.0223 | +0.0643 | +0.1326 |
| **`jepa_sadl` (`jepa_0win`, 0w)** | **+0.2214** | +0.1758 | **+0.0457** | +0.0243 | **+0.0650** | **+0.1258** |
| `supervised_only` (`jepa_4win`) | +0.9486 | +0.9077 | +0.0409 | +0.0424 | +0.0353 | +0.0931 |
| `supervised_only` (`jepa_4win_own`) | +0.9427 | +0.9063 | +0.0364 | +0.0405 | +0.0362 | +0.0978 |
| **`jepa_sadl` (`jepa_4win`)** | **+0.9532** | +0.9090 | **+0.0442** | **+0.0432** | +0.0311 | **+0.0837** |
| **`jepa_sadl` (`jepa_4win_own`)** | **+0.9487** | +0.9089 | **+0.0398** | **+0.0415** | +0.0319 | **+0.0882** |

*\*Note: Linear `slidecal_4win` and `same_slide_oracle` obtain negative `panel_r` due to the `_scores_to_rates` conversion used for scoring; `G_s`, `G_const`, `ΔG_spatial`, and `comp_Δ_id` are the exact apples-to-apples comparisons.*

### 2.2 Per-Fold 3-Seed Breakdown (mean ± std across seeds `0, 1, 2`)

| Fold | Arm | Total `G_s` ↑ | `G_const` ↑ | `ΔG_spatial` ↑ | `comp_Δ_id` ↑ | `shuf_r` ↓ |
|---|---|---:|---:|---:|---:|---:|
| **Fold 0** *(131 slides, 7 studies)* | `slidecal_4win` | +0.9980 | +0.9885 | +0.0095 | +0.0183 | −0.1540 |
| | `same_slide_oracle` | +1.0167 | +1.0095 | +0.0072 | +0.0191 | −0.1417 |
| | `supervised_only` (`4win` / `own`) | +1.0413 / +1.0219 | +0.9642 / +0.9591 | +0.0771 / +0.0628 | +0.0453 / +0.0425 | +0.1325 / +0.1422 |
| | **`jepa_sadl` (`4win` / `own`)** | **+1.0468 / +1.0307** | +0.9655 / +0.9630 | **+0.0813 / +0.0678** | **+0.0467 / +0.0443** | **+0.1162 / +0.1259** |
| **Fold 1** *(79 slides, 6 studies)* | `slidecal_4win` | +0.9936 | +0.9839 | **+0.0097** | +0.0197 | −0.0234 |
| | `same_slide_oracle` | +1.0058 | +0.9951 | +0.0107 | +0.0233 | −0.0375 |
| | `supervised_only` (`4win` / `own`) | +0.9909 / +0.9918 *(lost to SlideCal)* | +0.9851 / +0.9863 | +0.0059 / +0.0055 | +0.0283 / +0.0266 | +0.0456 / +0.0474 |
| | **`jepa_sadl` (`4win` / `own`)** | **+0.9946 / +0.9957** | **+0.9864 / +0.9881** | +0.0082 / +0.0076 | **+0.0286 / +0.0269** | **+0.0419 / +0.0439** |
| **Fold 2** *(84 slides, 5 studies)* | `slidecal_4win` | +0.7851 | +0.7669 | +0.0182 | +0.0275 | −0.0320 |
| | `same_slide_oracle` | +0.7915 | +0.7727 | +0.0188 | +0.0315 | −0.0363 |
| | `supervised_only` (`4win` / `own`) | +0.8134 / +0.8144 | +0.7738 / +0.7737 | +0.0396 / +0.0407 | +0.0536 / +0.0524 | +0.1013 / +0.1038 |
| | **`jepa_sadl` (`4win` / `own`)** | **+0.8182 / +0.8197** | **+0.7751 / +0.7757** | **+0.0431 / +0.0441** | **+0.0544 / +0.0534** | **+0.0930 / +0.0948** |

- **Only model beating `slidecal_4win` on Total `G_s` across 3/3 folds:** `supervised_only` lost to `slidecal_4win` on Fold 1 (`+0.9909` vs `+0.9936`), whereas `jepa_sadl` beat `slidecal_4win` on all 3 folds (`+1.0468`, `+0.9946`, `+0.8182`; own `+1.0307`, `+0.9957`, `+0.8197`). On Fold 1, `jepa_sadl` won on `G_const` (`+0.9864`/`+0.9881` vs `+0.9839`) and `comp_Δ_id` (`+0.0286` vs `+0.0197`), while trailing `slidecal_4win` slightly on Fold 1 `ΔG_spatial` (`+0.0082` vs `+0.0097`).

### 2.3 Paired A/B Test: `jepa_sadl` minus `supervised_only` (9 `(fold, seed)` pairs)

| Metric | `jepa_4win` (paired diff ± std) | Wins | `jepa_4win_own` (paired diff ± std) | Wins |
|---|---:|---:|---:|---:|
| **Total `G_s` ↑** | **`+0.00465 ± 0.00153`** | **`9 / 9`** *(exact sign p = 0.0039)* | **`+0.00603 ± 0.00492`** | **`9 / 9`** *(p = 0.0039)* |
| **`ΔG_spatial` ↑** | **`+0.00333 ± 0.00136`** | **`9 / 9`** *(p = 0.0039)* | **`+0.00346 ± 0.00378`** | **`8 / 9`** *(p = 0.0391)* |
| **`shuf_r` ↓** *(less density shortcut)* | **`−0.00941 ± 0.00632`** | **`9 / 9`** *(p = 0.0039)* | **`−0.00957 ± 0.00630`** | **`9 / 9`** *(p = 0.0039)* |
| **`G_const` ↑** | `+0.00131 ± 0.00157` | `7 / 9` *(p = 0.1797)* | `+0.00257 ± 0.00279` | `7 / 9` *(p = 0.1797)* |
| **`comp_Δ_id` ↑** | `+0.00083 ± 0.00078` | `6 / 9` *(3/3 fold means)* | `+0.00106 ± 0.00109` | `7 / 9` *(3/3 fold means)* |
| `panel_r` ↑ | `−0.00417 ± 0.00366` | `1 / 9` *(higher `shuf_r` in sup)* | `−0.00434 ± 0.00461` | `2 / 9` |

*(At 0 windows, `jepa_0win` beats `supervised_only` on `ΔG_spatial` in **9/9** pairs (`+0.00816 ± 0.00649`, `p=0.0039`), `comp_Δ_id` in **8/9** (`+0.00196`, `p=0.0391`), and lower `shuf_r` in **8/9** (`−0.00684`, `p=0.0391`).)*

### 2.4 Per-Slide (`n=294`) and Cluster-Level Per-Study (`n=18`) Significance Tests

Using the saved `per_slide` records (averaged across seeds `0, 1, 2` per slide, then evaluated both across all `294` slides and clustered into unweighted study means across all `18` independent studies; 10,000-rep bootstrap 95% CIs, two-sided Wilcoxon signed-rank `p`):

| Comparison | Metric | Per-Slide (`n=294`) mean `[95% CI]` | Slide Wins / Wilc `p` | Per-Study (`n=18`) mean `[95% CI]` | Study Wins / Wilc `p` |
|---|---|---:|---:|---:|---:|
| **`jepa_4win` vs `slidecal_4win`** | `G_s` ↑ | `+0.0315 [+0.0225, +0.0417]` | `168/294` (`1.54e-08`) | `+0.0332 [+0.0084, +0.0687]` | **`12/18` (`0.0139`)** |
| | `ΔG_spatial` ↑ | `+0.0387 [+0.0300, +0.0479]` | `160/294` (`1.49e-09`) | `+0.0265 [+0.0040, +0.0545]` | `11/18` (`0.108`) |
| | `comp_Δ_id` ↑ | `+0.0228 [+0.0195, +0.0261]` | `237/294` (`7.05e-34`) | `+0.0206 [+0.0118, +0.0318]` | **`17/18` (`3.81e-05`)** |
| **`jepa_4win_own` vs `slidecal_4win`** | `G_s` ↑ | `+0.0250 [+0.0153, +0.0358]` | `166/294` (`1.89e-06`) | `+0.0311 [+0.0097, +0.0614]` | **`13/18` (`0.0104`)** |
| | `ΔG_spatial` ↑ | `+0.0328 [+0.0254, +0.0405]` | `157/294` (`7.12e-09`) | `+0.0241 [+0.0041, +0.0496]` | `11/18` (`0.0987`) |
| | `comp_Δ_id` ↑ | `+0.0209 [+0.0178, +0.0242]` | `225/294` (`2.13e-30`) | `+0.0195 [+0.0110, +0.0305]` | **`16/18` (`5.34e-05`)** |
| **`jepa_4win` vs `supervised_only`** | `G_s` ↑ | `+0.0048 [+0.0035, +0.0061]` | `230/294` (`9.95e-21`) | `+0.0034 [+0.0005, +0.0061]` | **`14/18` (`0.0159`)** |
| | `ΔG_spatial` ↑ | `+0.0035 [+0.0024, +0.0046]` | `231/294` (`4.66e-18`) | `+0.0021 [−0.0012, +0.0044]` | **`15/18` (`0.0056`)** |
| | `comp_Δ_id` ↑ | `+0.0009 [+0.0006, +0.0012]` | `199/294` (`6.21e-11`) | `+0.0009 [+0.0004, +0.0013]` | **`15/18` (`0.0019`)** |
| | `shuf_r` ↓ | `−0.0106 [−0.0135, −0.0079]` | `186/294` (`5.95e-10`) | `−0.0047 [−0.0091, −0.0010]` | **`13/18` (`0.0432`)** |
| **`jepa_4win_own` vs `supervised_only`** | `G_s` ↑ | `+0.0065 [+0.0039, +0.0092]` | `210/294` (`4.00e-13`) | `+0.0045 [+0.0016, +0.0071]` | **`16/18` (`0.0034`)** |
| | `ΔG_spatial` ↑ | `+0.0037 [+0.0020, +0.0056]` | `216/294` (`2.22e-10`) | `+0.0020 [−0.0021, +0.0050]` | **`15/18` (`0.0268`)** |
| | `comp_Δ_id` ↑ | `+0.0012 [+0.0007, +0.0016]` | `196/294` (`1.78e-08`) | `+0.0009 [+0.0002, +0.0015]` | **`16/18` (`0.0120`)** |
| **`jepa_4win` vs `same_slide_oracle`** | `G_s` ↑ | `+0.0180 [+0.0053, +0.0321]` | `131/294` (`0.571`; t `0.0083`) | `+0.0308 [−0.0051, +0.0843]` | `12/18` (`0.325`) |
| | `ΔG_spatial` ↑ | `+0.0393 [+0.0305, +0.0487]` | `160/294` (`7.55e-10`) | `+0.0292 [+0.0048, +0.0613]` | `11/18` (`0.0987`) |
| | `comp_Δ_id` ↑ | `+0.0203 [+0.0171, +0.0235]` | `218/294` (`1.55e-28`) | `+0.0198 [+0.0104, +0.0332]` | **`16/18` (`5.34e-05`)** |
| **`jepa_0win` vs `public_ridge`** | `G_s` ↑ | `+0.2200 [+0.2023, +0.2373]` | `282/294` (`1.51e-46`) | `+0.2117 [+0.1618, +0.2625]` | **`18/18` (`7.63e-06`)** |
| | `ΔG_spatial` ↑ | `+0.0441 [+0.0347, +0.0538]` | `182/294` (`2.78e-15`) | `+0.0366 [+0.0112, +0.0655]` | **`13/18` (`0.0182`)** |

### 2.5 Collapse Telemetry (Zero Collapse Across All 9 JEPA Runs)
- `jepa_sadl`: `H_img_eff_rank = 32.51` (vs `29.15` sup), `H_rna_eff_rank = 215.57`, `loss_sadl = 0.0101`, `loss_sigreg = 1.0062`.

---

## 3. Honest Caveats & Next Gate

1. **Development folds only so far:** All results above are on unsealed HEST-1k Visium dev folds `0–2` (`294` slides, `18` studies). Untouched **reserved folds `3–4`** (`87` slides) and external held-out Visium cohorts (`stp-ncche-visium-14`, `stp-snu-gbm`, `stp-wustl`) remain to be scored under a locked protocol before claiming prospective generalization.
2. **Heterogeneity across studies on clean `ΔG_spatial` (`11/18` studies vs `slidecal_4win`, study Wilcoxon `p=0.108`):** While `jepa_4win` yields large spatial gains on heterogeneous studies (`s41467-022-35319-w` n=59: `+0.1387` vs `+0.0032`; `COLON MAP` n=41: `+0.0401` vs `+0.0203`; `s41588-022-01243-4` n=20: `+0.0605` vs `+0.0133`; `34845373` n=4: `+0.2771` vs `+0.0803`), on 6–7 low-spatial-signal studies where linear `slidecal_4win` already has `ΔG_spatial ≈ 0.000–0.005` (e.g., Fold 1 `s41586-023-06311-1` n=41: `−0.0057` vs `+0.0038`; Fold 0 `s41593-020-00787-0` n=12: `−0.0088` vs `+0.0004`), the neural spatial shift slightly overshoots. Adding a per-slide shrinkage gate / calibration check on low-variance slides is a natural future improvement, while locked v5 already beats `slidecal_4win` significantly at the study level on Total `G_s` (`12/18`, `p=0.0139`; own `13/18`, `p=0.0104`) and `comp_Δ_id` (`17/18`, `p=3.81e-05`).
3. **`same_slide_oracle` comparison:** Full-half-slide linear `same_slide_oracle` has higher `G_const` (`+0.9258` vs `+0.9090`, using 50% of the slide vs 4 windows), so `jepa_4win`'s lead over `same_slide_oracle` on Total `G_s` is positive in mean (`+0.0180` per-slide, t `p=0.0083`) but not significant in median (`131/294`, Wilcoxon `p=0.571`; `12/18` studies, `p=0.325`), whereas `jepa_4win` decisively beats `same_slide_oracle` on `ΔG_spatial` (`+0.0442` vs `+0.0122`, slide `p=7.55e-10`) and `comp_Δ_id` (`16/18` studies, `p=5.34e-05`).
4. **Raw `panel_r` vs `comp_Δ_id`:** `supervised_only` retains a `+0.0042` edge on raw `panel_r` (`+0.0353` vs `+0.0311`) driven by its `+0.0094` higher wrong-gene density correlation (`shuf_r = +0.0931` vs `+0.0837`); after regressing out H&E density, `jepa_sadl` beats `supervised_only` across `15/18` studies (`p=0.0019`; own `16/18`, `p=0.0120`).
5. **Reproducibility artifacts saved:** All 18 `float16` model checkpoints (`out/weights/*.pt`), 3 cached fold baselines (`out/baselines/fold*.pt`), and 18 per-slide JSON records (`out/done/*.json`) are stored in `gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean/` for zero-retrain independent replay and audit.
