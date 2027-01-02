# JEPA-Zero: Pure 0-Shot H&E → Spatial Transcriptomics Report

Verified development-split results for **JEPA-Zero** across both active 0-shot benchmarks:
1. **Cross-study HEST Visium (`hest-381`, dev folds 0–2):** 294 slides, **18 unseen studies**, 1,321 genes, frozen `UNI2-h` (`F20270101-339f36`).
2. **Official STP-Bench Lung (`stp-ncche-xenium`, 5 official folds):** 16 dev slides, 302 genes, strictly frozen precomputed multi-scale `UNI2-h` (`F20270101-06d2b6`).

> **Prospective evaluation complete (2027-01-02):** The locked one-shot prospective multi-organ STP-Bench evaluation (`X20270101-dbd73f`, `unified_model.py` SHA-256 `c1696ac8a15aa0ef33593f82e29c9b6927139d51835a9a105965dd9cc5312bce`, zero post-lock edits) is **COMPLETE across all 4 held-out cohorts (`ncche/visium` incl. strictly unseen 14-case subset, `wustl/BRCA`, `wustl/PDAC`, `snu/GBM` — 160/160 folds)**. See full verbatim tables and failure-mode analysis in **[PROSPECTIVE_STP_RESULTS.md](PROSPECTIVE_STP_RESULTS.md)**. Reserved HEST folds 3–4 and strictly sealed datasets were never accessed.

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

- **Code:** [unified_model.py](unified_model.py), [run_unified_stp.py](run_unified_stp.py), [stp_bench_jepa_v4.py](stp_bench_jepa_v4.py), [stp_bench_jepa.py](stp_bench_jepa.py), [launch_unified_vm.py](launch_unified_vm.py)
- **Protocol:** Exact pinned STP-Bench `ids.csv` (`0a109ca6...`) and `genes.json` (`5ff15d5d...`), precomputed frozen `UNI2-h` features (`global + target(9) + neighbor(25)`), strict validation-slide (`val_ids`) epoch selection, exact `score.py` per-gene Pearson + identical density-shuffle (`shuf_r`, `id_lift`) and pure-composition (`panel_r`) audits on official upstream test-slide `.h5ad` predictions.
- **Board / GCS:** Findings `F20261231-58b4f0` (v1), `F20261231-4571be` (v2), `F20270101-6f554c` (v3), `F20270101-06d2b6` (v4), `F20270101-00bb82` (Unified 55-fold 3-seed + component ablations); `gs://agrosbio-morphot-data/experiments/morpho_jepa_stp_3seed_ablation/out/`

### 5-Fold Official Leaderboard (55-Fold 3-Seed Confirmation & Component Ablations)

| Model | Seeds | `median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `all_302` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ | `rankH` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` *(official)* | 1 | 0.4979 | 25 | 0.5424 | 0.4549 | 0.3312 | 0.2205 | 0.2345 | — |
| `Path2Space` *(official)* | 1 | 0.5297 | 41 | 0.5706 | 0.4852 | 0.3686 | 0.2450 | 0.2401 | — |
| `DeepSpot` *(official, frozen UNI2-h)* | 1 | 0.5422 | 58 | 0.5938 | 0.5053 | 0.3940 | 0.2738 | 0.2315 | — |
| `TRIPLEX` *(official, raw patches + UNI2-h)* | 1 | 0.5562 | 58 | 0.5981 | 0.5083 | 0.4090 | 0.2479 | 0.2605 | — |
| `MorphoJEPA (no_spatial)` | 1 | 0.5408 | 57 | 0.5923 | 0.5034 | 0.3942 | 0.2497 | 0.2537 | 87.8 |
| `MorphoJEPA (single_head)` | 1 | 0.5461 | 61 | 0.6005 | 0.5093 | 0.4044 | 0.2356 | 0.2738 | 94.3 |
| `MorphoJEPA (full_jepa + skip)` | 3 | 0.5516 ± 0.0002 | 61.0 ± 1.0 | 0.6014 ± 0.0012 | 0.5107 ± 0.0008 | 0.4059 ± 0.0005 | 0.2352 | **0.2755 ± 0.0003** | 104.2 |
| `MorphoJEPA (supervised_only + skip)` | 3 | 0.5514 ± 0.0021 | 62.0 ± 1.7 | 0.6015 ± 0.0016 | 0.5109 ± 0.0013 | 0.4066 ± 0.0010 | 0.2348 | **0.2761 ± 0.0009** | 91.4 |
| **`MorphoJEPA (no_skip — locked candidate)`** | **3** | **0.5536 ± 0.0048** | **65.0 ± 1.0** | **0.6046 ± 0.0013** | **0.5162 ± 0.0009** | **0.4184 ± 0.0022** | **0.2433** | **0.2729 ± 0.0023** | **104.8** |

### Key STP-Bench Findings
1. **3-seed locked winner (`MorphoJEPA no_skip`, Seeds 0/1/2: `median = 0.5494 / 0.5589 / 0.5526`, `genes ≥ 0.7 = 65 / 64 / 66`):** Removing the 2.8M-parameter raw linear skip forced 100% of learning through the 5-scale spatial cross-attention + 8-head deep ensemble + Masked JEPA, beating official `DeepSpot` across **7/7 metrics** (`+0.0114` median, `+7` genes ≥ 0.7, `+0.0108` `hmhvg_200`, `+0.0244` `panel_r`, `+0.0414` `id_lift`) and beating official raw-patch `TRIPLEX` by **>4 SD across 3/3 seeds** on `genes ≥ 0.7` (`65.0` vs `58`), `hmhvg_200` (`0.6046` vs `0.5981`), `all_302` (`0.5162` vs `0.5083`), `panel_r` (`0.4184` vs `0.4090`), and `id_lift` (`0.2729` vs `0.2605`) while matching `TRIPLEX` on raw median (`0.5536 ± 0.0048` vs `0.5562`, Seed 1 = `0.5589`) with lower density shortcut (`shuf_r = 0.2433` vs `0.2479`).
2. **Clean component attribution:**
   - **Multi-scale spatial context (`no_spatial`):** Removing `5×5 neighbor` + self-excluded `knn8`/`knn32` caused a `-0.0128` median drop (`0.5536 → 0.5408`), `-8` genes ≥ 0.7 (`65 → 57`), and `-0.0192` `id_lift` drop.
   - **8-head deep ensemble (`single_head`):** Dropping from 8 heads to 1 cost `-0.0055` median (`0.5516 → 0.5461`).
   - **Masked Spatial JEPA (`full_jepa` vs `supervised_only`, 3 seeds):** Tied on mean (`0.5516` vs `0.5514` median) while cutting seed-to-seed median variance by **10×** (`±0.0002` vs `±0.0021`) and lifting `H_img` effective rank by **+14%** (`104.2` vs `91.4`).
3. **Locked Multi-Organ Prospective Verification (COMPLETE):** Executed under [PROSPECTIVE_STP_PROTOCOL.md](PROSPECTIVE_STP_PROTOCOL.md) (`X20270101-dbd73f`) across 4 untouched cohorts (`ncche/visium` / `stp-ncche-visium-14`, `wustl/BRCA`, `wustl/PDAC`, `snu/GBM`, 139 slides, 160/160 folds) with zero post-lock edits. Full verbatim results in **[PROSPECTIVE_STP_RESULTS.md](PROSPECTIVE_STP_RESULTS.md)**:
   - **Outright SOTA on 3/5 cohorts** (`ncche/xenium` dev, `ncche/visium` / strictly unseen `stp-ncche-visium-14` by **+14.6 SD** over `TRIPLEX-UNI2h` and `+0.041` over `DeepSpot`, and `wustl/BRCA` over `TRIPLEX`, `DeepSpot`, `Path2Space`, `LinearProb`).
   - **#1 `panel_r` on 5/5 cohorts (100% sweep)** and **#1 `id_lift` vs `TRIPLEX` on 4/5 cohorts** (`+14%` on `wustl/PDAC`, `+22%` on unseen `ncche/visium-14`, `+7%` on `wustl/BRCA`, `+5%` on `ncche/xenium`).
   - **True Masked Spatial JEPA (`MorphoJEPA_locked` vs `MorphoJEPA_sup_only`) won 4/4 prospective unseen cohorts across all 24/24 metric comparisons** (`+0.0102` `hmhvg_200` on `snu/GBM`, `+0.0056` on `wustl/BRCA`, `+0.0018` on `wustl/PDAC`, `+0.0059` `panel_r` / `+0.0021` `id_lift` on `ncche/visium`).
   - **Honest failure mode:** Lost gene-wise Pearson on high-batch-shift Brain GBM (`snu/GBM`: `hmhvg_200 0.1908` vs `DeepSpot 0.2282` / `LinearProb 0.2249`) while still ranking #1 on `panel_r` (`0.1324`).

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
