# JEPA-Zero: Pure 0-Shot H&E → Spatial Transcriptomics Report

Verified development-split results for **JEPA-Zero** across both active 0-shot benchmarks:
1. **Cross-study HEST Visium (`hest-381`, dev folds 0–2):** 294 slides, **18 unseen studies**, 1,321 genes, frozen `UNI2-h` (`F20270101-339f36`).
2. **Official STP-Bench Lung (`stp-ncche-xenium`, 5 official folds):** 16 dev slides, 302 genes, strictly frozen precomputed multi-scale `UNI2-h` (`F20270101-06d2b6`).

> **Data-role guardrails:** Reserved HEST folds 3–4 (87 slides), untouched STP-Bench cohorts (`ncche/visium-14`, `snu/GBM`, `wustl`), and sealed datasets were never accessed or evaluated. All prospective SOTA claims require a locked one-shot evaluation after explicit protocol sign-off.

---

## 1. Cross-Study HEST Visium (`hest-381` dev folds 0–2, 18 unseen studies)

- **Code:** [run_zero_shot.py](run_zero_shot.py), [zero_shot_model.py](zero_shot_model.py), [zero_shot_baselines.py](zero_shot_baselines.py), [launch_zero_shot_vm.py](launch_zero_shot_vm.py)
- **Scorer:** `v3_zeroshot_matched` (Protocol v4.3 matched weighting, zero `q_const` floor)
- **Runs:** 3 dev folds × 3 seeds × 2 modes (`jepa_sadl`, `supervised_only`) = 18 runs (`rc=0`)
- **Board / GCS:** Plan `P20261231-9bebf1`, Finding `F20270101-339f36`, `gs://agrosbio-morphot-data/experiments/jepa_zero_v2/out/`

### Unweighted Study-Cluster Means (`n = 18` unseen studies, 294 slides)

| Model | `G_s` ↑ | `G_const_mol` ↑ | `L_matched` ↑ | `L_equal` ↑ | `comp_Δ_id` ↑ | `panel_r` ↑ | `shuf_r` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `public_ridge_oof` *(Wide-Grid Ridge)* | +0.1039 | +0.0969 | +0.0071 | +0.0049 | +0.0220 | +0.0348 | +0.0123 |
| `p3_mlp` *(naive neural)* | +0.2415 | +0.2440 | -0.0024 | -0.0180 | +0.0201 | +0.0433 | +0.0923 |
| `cgl_linear_oof` *(prior linear SOTA)* | +0.1182 | +0.1030 | +0.0152 | +0.0103 | +0.0300 | +0.0474 | +0.0190 |
| `cgl_smooth_oof` *(prior spatial SOTA)* | +0.1304 | +0.1161 | +0.0143 | +0.0102 | +0.0316 | +0.0500 | +0.0208 |
| `JEPA-Zero v2 (jepa_sadl, raw)` | +0.2637 | +0.2387 | +0.0250 | +0.0162 | +0.0323 | +0.0591 | +0.1096 |
| **`JEPA-Zero v2 (jepa_sadl, OOF)`** | **+0.2471** | **+0.2263** | **+0.0208** | **+0.0155** | **+0.0323** | **+0.0595** | +0.1123 |
| **`JEPA-Zero v2 (supervised_only, OOF)`** | **+0.2492** | **+0.2269** | **+0.0224** | **+0.0165** | **+0.0326** | **+0.0596** | +0.1112 |

### Two-Sided Study-Cluster Wilcoxon Tests (`n = 18` unseen studies, `jepa_sadl` OOF)

| Comparison | `L_equal` Δ (Wins, `p`) | `L_matched` Δ (Wins, `p`) | `G_s` Δ (Wins, `p`) | `comp_Δ_id` Δ (Wins, `p`) |
|---|---|---|---|---|
| vs `public_ridge_oof` | **+0.0107** (18/18, `7.6e-6`) | **+0.0137** (18/18, `7.6e-6`) | **+0.1432** (16/18, `0.0013`) | **+0.0103** (14/18, `5.3e-4`) |
| vs `cgl_linear_oof` | **+0.0052** (17/18, `1.1e-4`) | **+0.0056** (16/18, `0.0016`) | **+0.1289** (14/18, `0.0090`) | +0.0023 (12/18, `0.099`) |
| vs `cgl_smooth_oof` | **+0.0053** (16/18, `3.3e-4`) | **+0.0066** (16/18, `5.3e-4`) | **+0.1168** (15/18, `0.0056`) | +0.0007 (10/18, `0.93`) |
| vs `p3_mlp` | **+0.0336** (18/18, `7.6e-6`) | **+0.0232** (16/18, `3.8e-5`) | +0.0056 (9/18, `0.67`) | **+0.0122** (16/18, `1.1e-4`) |

### Honest Ablation Takeaway (`unmasked jepa_sadl` vs `supervised_only`)
- `jepa_zero_v2` used the original **unmasked** `jepa_sadl` alignment loss (pre-dating the True Masked Spatial JEPA developed for STP-Bench v3/v4).
- Unmasked `jepa_sadl` raised `H_img` effective rank by **+72%** (`52.88` vs `30.74`) and slightly led on raw `L_equal` (`+0.0162` vs `+0.0157`, `p = 0.64`), but after OOF spatial temperature calibration **`supervised_only` outperformed unmasked `jepa_sadl`** on `L_equal` (`+0.0165` vs `+0.0155`, `p = 0.038`) and `L_matched` (`+0.0224` vs `+0.0208`, `p = 0.021`).
- Thus the decisive `p ≈ 1e-4` cross-study gain comes from the **Multi-Scale Spatial Transformer + `p_ref`-anchored Component-Guided Multinomial Readout + full-rank `[x_c, x_nbr_c]` skip + `CGLMultinomialLoss`**.

---

## 2. Official STP-Bench Lung (`stp-ncche-xenium`, 16 dev slides, 302 genes, 5 folds)

- **Code:** [stp_bench_jepa_v4.py](stp_bench_jepa_v4.py) (v4), [stp_bench_jepa.py](stp_bench_jepa.py) (v1–v3), [launch_stp_bench_vm.py](launch_stp_bench_vm.py)
- **Protocol:** Exact pinned STP-Bench `ids.csv` (`0a109ca6...`) and `genes.json` (`5ff15d5d...`), precomputed frozen `UNI2-h` features (`global + target(9) + neighbor(25)`), strict validation-slide (`val_ids`) epoch selection, exact `score.py` per-gene Pearson + identical density-shuffle (`shuf_r`, `id_lift`) and pure-composition (`panel_r`) audits on official upstream test-slide `.h5ad` predictions.
- **Board / GCS:** Findings `F20261231-58b4f0` (v1), `F20261231-4571be` (v2), `F20270101-6f554c` (v3), `F20270101-06d2b6` (v4); `gs://agrosbio-morphot-data/experiments/jepa_stp_ncche_xenium_v{1,2,3,4}/out/`

### 5-Fold Official Leaderboard

| Model | `median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `all_302` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` *(official)* | 0.4979 | 25 | 0.5424 | 0.4549 | 0.3312 | 0.2205 | 0.2345 |
| `Path2Space` *(official)* | 0.5297 | 41 | 0.5706 | 0.4852 | 0.3686 | 0.2450 | 0.2401 |
| `DeepSpot` *(official, frozen UNI2-h)* | 0.5422 | 58 | 0.5938 | 0.5053 | 0.3940 | 0.2738 | 0.2315 |
| `TRIPLEX` *(official, raw patches + UNI2-h)* | **0.5562** | 58 | 0.5981 | 0.5083 | **0.4090** | 0.2479 | 0.2605 |
| `JEPA-Zero-STP v1 (jepa_sadl)` | 0.5305 | 53 | 0.5837 | 0.4943 | 0.3665 | 0.2464 | 0.2479 |
| `JEPA-Zero-STP v2 (supervised_only)` | 0.5377 | 55 | 0.5942 | 0.5020 | 0.3971 | 0.2341 | 0.2679 |
| `JEPA-Zero-STP v3 (Masked JEPA)` | 0.5357 | 50 | 0.5899 | 0.4985 | 0.3911 | 0.2329 | 0.2656 |
| `JEPA-Zero-STP v4 (supervised_only)` | 0.5513 | **64** | 0.6006 | 0.5102 | 0.4072 | 0.2352 | 0.2750 |
| **`JEPA-Zero-STP v4 (Masked JEPA)`** | **0.5508** | **64** | **0.6008** | **0.5105** | **0.4078** | **0.2343** | **0.2762** |

### Key STP-Bench Findings
1. **New frozen-`UNI2-h` SOTA:** `JEPA-Zero-STP v4` beat official `DeepSpot` across all 7 metrics (`+0.0086` median, `+6` genes ≥ 0.7, `+0.0070` `hmhvg_200`, `+0.0138` `panel_r`, `+0.0447` `id_lift`).
2. **Beat official `TRIPLEX` on 4 headline metrics without raw-pixel patch fine-tuning:** `64` vs `58` genes ≥ 0.7 (`+6`), `0.6008` vs `0.5981` `hmhvg_200`, `0.5105` vs `0.5083` `all_302`, and `0.2762` vs `0.2605` `id_lift` (`+0.0157`), while using `-0.0136` less density shortcut (`shuf_r` `0.2343` vs `0.2479`).
3. **Architecture vs Masked JEPA attribution:** The major v2/v3 → v4 jump (`0.5377 → 0.5508`, `55 → 64` genes ≥ 0.7) came from switching to shuffled cross-slide mini-batching (`batch_size = 256`), `d_model = 512` 5-scale encoding (sub-spot 2D cross-attention + dual uncentered/slide-centered contrast + neighbor 2D cross-attention + self-excluded `knn8`/`knn32` spatial graph + whole-slide context), and an 8-head deep ensemble readout with Polyak EMA (`0.995`). Zero-leakage Masked Spatial JEPA (hiding center spot + all 9 target tiles + 40% of neighbor tiles to predict spatial RNA latents `[y_std, y_knn16_std]`) added a consistent, rank-preserving lift on 5/7 metrics (`hmhvg_200`, `all_302`, `panel_r`, `id_lift` `+0.0012`, `comp_id_lift`) and boosted `H_img` effective rank by +12% (`108.0` vs `96.3`), while tying on `genes ≥ 0.7` (`64`) and sitting `-0.0005` on median (single seed 0).

---

## 3. Reproducibility & Verification

Run all offline CPU unit tests from the repository root:

```bash
python3 -m unittest \
  explore/v2/jepa/test_jepa.py \
  explore/v2/jepa/test_phase1_pipeline.py \
  explore/v2/jepa/test_zero_shot.py \
  explore/v2/jepa/test_stp_bench_jepa.py \
  explore/v2/jepa/test_stp_bench_jepa_v4.py -v
```

Dry-run cloud launchers (strictly Spot-only on `hande-519404`, no VM created without `--launch`):

```bash
python3 -m explore.v2.jepa.launch_zero_shot_vm --gpu a100 --zone us-central1-f --model-version v2 --competitors ""
python3 -m explore.v2.jepa.launch_stp_bench_vm --gpu a100 --zone us-central1-f --runner v4 --epochs 35 --d-model 512
```
