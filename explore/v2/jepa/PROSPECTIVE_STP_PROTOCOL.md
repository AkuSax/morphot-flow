# Locked Prospective Multi-Organ STP-Bench Protocol (`MorphoJEPA` v1.0)

**Status:** `FROZEN — AWAITING OWNER SIGN-OFF BEFORE TOUCHING HELD-OUT COHORTS`  
**Owner:** Bowman Novey (`Bnovey`)  
**Dev Evidence:** `F20270101-00bb82` (`stp-ncche-xenium` 55-fold 3-seed + component ablation suite)

---

## 1. Frozen Architecture & Exact Hyperparameters (Zero Post-Lock Edits Permitted)

Single-head **`MorphoJEPAModel`** (`use_linear_skip=False`, `readout_type="log1p"`, `has_tiles=True`):

| Parameter | Locked Value |
|---|---|
| Frozen Vision Backbone | `UNI2-h` (`1536`-d precomputed `global`, `3×3 target`, `5×5 neighbor` + `mask_tb`) |
| Multi-Scale Context | Center (`x_g`, `x_g - μ_slide`, 8 pre-LN cues) + `3×3 target` 2D cross-attn + `5×5 neighbor` 2D cross-attn + self-excluded `knn8 (180 µm)` & `knn32 (450 µm)` + slide `μ, σ` |
| Backbone Width & Depth | `d_model = 512`, `d_proj = 512`, `n_heads = 8`, 2× Pre-Norm GELU Residual MLP blocks |
| Readout Head | **Single `log1p` head**: `y_mean_ref + mean_{k=1..8}(ens_head_k)` (`n_ensemble = 8`, `ens_hidden = 512`, `dropout = 0.30`, **`use_linear_skip = False`**) |
| Training Objective | `MSE(pred, y_log1p) + 0.50 * MSE(head_preds, y_log1p) + 0.15 * BatchPearsonLoss` + Zero-Leakage True Masked Spatial JEPA (`lambda_jepa = 0.12`, `lambda_S = 0.04`, `lambda_D = 0.015`, `nbr_mask_prob = 0.40`) |
| Optimizer & Schedule | `AdamW(lr=3e-4, weight_decay=0.03)`, cosine decay (`warmup=6%`), `batch_size = 256` shuffled cross-slide spots, `epochs = 30`, Polyak EMA (`decay = 0.995`), `grad_clip = 1.0`, `feat_jitter_std = 0.02` |
| Model Selection | Strict validation-slide (`val_ids`) epoch + raw/EMA selection by `0.5 * val_all_genes + 0.5 * val_median_genes` (zero test leakage) |
| Seeds | 3 fixed seeds (`0, 1, 2`) reported as `mean ± SD` alongside official single-seed `LinearProb`, `Path2Space`, `DeepSpot`, `TRIPLEX` |

### Locked Code SHA-256 Digests
- `explore/v2/jepa/unified_model.py`: `c1696ac8a15aa0ef33593f82e29c9b6927139d51835a9a105965dd9cc5312bce`
- `explore/v2/jepa/run_unified_stp.py`: `20c5eaa70bbdf3ba2b169a352fa94e47dd646cdf1e711e65709322d04567d917`
- `explore/v2/jepa/stp_bench_jepa.py`: `80abf896927ca979da2d80645ed802706ff460a0be4a031aaca001674883e796`
- `explore/v2/jepa/stp_bench_jepa_v4.py`: `ae16334828bd3d3ef40c9bdb08cd8b37dd6ff9ea7a6debf38ce7bcb404344669`

*(Any edit to model architecture, loss weights, LR, batch size, or epochs after sign-off invalidates the prospective status of this protocol.)*

---

## 2. Untouched Multi-Organ Prospective STP-Bench Cohorts

All cohorts below are already mirrored under `gs://agrosbio-morphot-data/external/stpbench_3f552ae/` and have **never been opened or tuned on** by `MorphoJEPA`:

| Priority | Cohort | Organ / Platform | Role | Slides / Cases | Official Splits |
|---|---|---|---|---:|---|
| 1 | `stp-ncche-visium-14` | Lung / Visium | **Held-out** | 14 unseen cases | Pinned `input/ncche/visium/ids.csv` |
| 2 | `stp-snu-gbm` | Brain GBM / Visium | **Held-out** | 30 slides / 17 cases | Pinned `input/snu/GBM/ids.csv` |
| 3 | `stp-wustl` (`BRCA`) | Breast / Visium | **Held-out** | 47 slides | Pinned `input/wustl/BRCA/ids.csv` |
| 4 | `stp-wustl` (`PDAC`) | Pancreas / Visium | **Held-out** | 19 slides | Pinned `input/wustl/PDAC/ids.csv` |
| *(Optional)* | `stp-lausanne-breast` | Breast / Xenium | Supporting | 15 slides (`GSE311609`) | Pinned `input/lausanne/breast_xenium/ids.csv` |

- **Strictly excluded / sealed:** `GSE250346` (never touched, never downloaded, never summarized).

---

## 3. Equal-Playing-Field Evaluation & Prospective SOTA Pass Rule

On **every cohort**, all models use the exact same official STP-Bench commit `a8b4097` splits, `genes.json` gene panels, `UNI2-h` precomputed features (`global + target(9) + neighbor(25)` extracted via official `STP-Bench` code), and exact `score.py` evaluator + identical `shuf_r` / `id_lift` / `panel_r` audit:

- **Primary Prospective SOTA Bar (per cohort):**
  1. **Beats official `DeepSpot` (frozen `UNI2-h` SOTA)** on `genewise_median`, `hmhvg_200`, `all_genes`, `panel_r`, and `id_lift` across **≥ 3 of 4 held-out cohorts**.
  2. **Beats or matches official `TRIPLEX` (raw-patch + `UNI2-h` SOTA)** on `hmhvg_200`, `all_genes`, `genes ≥ 0.7`, and `id_lift` across **≥ 3 of 4 held-out cohorts**, with zero post-lock hyperparameter changes.
- **Honest Failure Rule:** Every held-out cohort result (pass or fail) is posted verbatim to `~/morphot-board` with no cherry-picking or re-tuning.

---

## 4. Estimated Cloud Budget (`hande-519404`, Spot-Only)

Per cohort on `a2-highgpu-1g` Spot A100 (`~$1.10/hr`):
- Official `UNI2-h` feature extraction (`global + target + neighbor`): ~15–45 min/cohort (~$0.50–$0.90)
- Official `LinearProb` + `Path2Space` + `DeepSpot` + `TRIPLEX` reproductions: ~1–2h/cohort (~$1.50–$2.50)
- Locked `MorphoJEPA (no_skip)` 3-seed evaluation + `supervised_only (no_skip)` ablation: ~30–45 min/cohort (~$0.75)
- **Estimated total for 1 first held-out cohort (e.g., `snu/GBM` or `ncche/visium-14`):** ~$3–$4 Spot.
- **Estimated total for all 4 held-out cohorts:** ~$15–$20 Spot (well within `hande-519404` budget).

**Sign-off required before execution:** Reply with which held-out cohort(s) you authorize opening under this locked protocol (e.g., *"Approve locked protocol on `snu/GBM` first"* or *"Approve all 4 held-out cohorts"*).
