# External Foundation-Model Audit: MoLF (ICML 2026) Zero-Shot on Partition E (8 Unseen External Xenium Studies)

**Date:** 24 December 2026  
**Model Audited:** **MoLF** — Mixture-of-Latent-Flow ([`susuhu/MoLF`](https://github.com/susuhu/MoLF), [`HuSusu/MoLF`](https://huggingface.co/HuSusu/MoLF), ICML 2026, CC BY-NC 4.0)  
**Cohort:** Partition E — 8 completely unseen external Xenium studies, 39 gate-passing sections, 78 held-out evaluation halves (**verified 0/8 overlap with HEST v1.1.0**; sealed `GSE250346` strictly excluded).  
**Primary Result File:** [`results.json`](results.json) · Per-section details: [`per_section_details.json`](per_section_details.json) · Tests: [`test_molf_audit.py`](test_molf_audit.py)

---

## Executive Verdict

**MoLF (ICML 2026) exhibits a large, systematic cross-study transfer gap across all 8 unseen external Xenium studies.**

1. **Single-cell normalized Xenium (primary Partition E protocol, exact shared `(section, half, gene)` intersection):**
   - **MoLF Ensemble `(Split 0 + Split 1)/2`** achieves noise-corrected Pearson **`r_corr = 0.1010`** (95% CI `[0.0574, 0.1405]`; Split 0 = `0.0810`, Split 1 = `0.1045`, Split 0 single-seed README default = `0.0757`) under connected-component donor/glass-slide block grouping (`26` blocks, equal study weight).
   - MoLF is genuinely above zero (`7/8` studies positive, two-sided exact sign-flip `p = 0.0156`), **yet trails every baseline in 8/8 studies (`p = 0.0078`):**
     - **2.28× below our frozen UNI2-h public ridge** (`0.2298`, diff `+0.1289`, 95% CI `[+0.1002, +0.1544]`)
     - **2.48× below our frozen UNI2-h MLP public model** (`0.2506`, diff `+0.1496`)
     - **2.69× below our LoRA UNI2-h public model** (`0.2720`, diff `+0.1711`)
     - **3.08× below same-section frozen ridge** (`0.3108`, diff `+0.2098`, 95% CI `[+0.1748, +0.2499]`)
     - **3.41× below same-section LoRA ridge** (`0.3445`, diff `+0.2435`)
   - Historical patient grouping yields virtually identical numbers (`molf_ens = 0.1022` vs `frozen_public = 0.2322`, `lora_public = 0.2741`, `frozen_within = 0.3129`, `lora_within = 0.3466`; all 8/8 wins, `p = 0.0078`).
2. **Diagnostic fairness check (100 µm pseudo-Visium spot aggregation on raw `log1p` spot sums):**
   - MoLF was pretrained on HEST-1k pseudo-Visium spots (`112 µm` FOV, unnormalized `sc.pp.log1p(counts)`). When we spatially aggregate held-out cells into **100 µm × 100 µm pseudo-Visium spots** (median `382` spots/half, `7.0` cells/spot) and score on MoLF's **native unnormalized `log1p(spot_counts)`**, MoLF surges to **`r = 0.2286`** (comparable to our CP100-trained frozen public ridge `0.2126`), proving our feature extraction and inference pipeline are faithfully calibrated.
   - **Crucially, even on its own native 100 µm `log1p` spot scale, MoLF still lags same-section ridge (`0.3217`, 1.41× MoLF, gap `+0.0931`),** and on normalized 100 µm pseudo-spots it still lags both `frozen_public` (`0.2096` vs `0.1337`) and `frozen_within` (`0.2864`, 2.14× MoLF).
3. **Robustness & Conditioning Sensitivity:**
   - The gap is **not** an artifact of tissue/cancer conditioning (`Unknown` oncotree = `0.1037` vs closest-matched oncotree = `0.1010`), CFG scale (`g=3.0`: `0.1038` vs `g=2.0`: `0.1010`), cell sequence ordering (spatially sorted: `0.1040`), ODE noise variance (5-seed average vs 1-seed: `+0.0040`), or HEST gene-panel filtering (all-overlap `rel >= 0.10`: `0.1005` vs H2H `0.1010`).

---

## 1. Exact MoLF Inference Specification & Verification

All details were verified directly from `susuhu/MoLF` source code (`sampling.py`, `models/flow_matching.py`, `utils/custom_dataset.py`, `utils/hest_utils.py`, `utils/pfm_preprocesing.py`) and by inspecting the downloaded `HuSusu/MoLF` checkpoint state dictionaries:

| Spec Item | Verified Exact Implementation |
|---|---|
| **Checkpoints** | `HuSusu/MoLF`: `latent_flow_split_0.pt` (epoch 157), `latent_flow_split_1.pt` (epoch 221); embedded `gene_autoencoder` weights verified **bit-identical** (`max_abs_diff = 0.0`) to `latent_vae_split_{0,1}.pth` (epochs 727 / 743). Loaded with `strict=True` (0 missing/unexpected keys). |
| **Architecture** | `LatentFlow_CFG`: `gene_dim=1386`, Transformer-VAE (`model_dim=512`, `latent_dim=128`, 1 layer, 4 heads — *note: matches `autoencoder_config.yml`, not the placeholder `128/32` in `training_config_latent_moe.yml`*), 1-layer `spatial_transformer` (12 heads, 1D sinusoidal PE `max_len=21000`), `onco_onehot_dim=29` via 4-head cross-attention, 6-expert top-2 `MoEVelocityPredictor` (`expert_dim=256`). |
| **Backbone & Features** | `MahmoodLab/UNI2-h` (`vit_giant_patch14_224`, `embed_dim=1536`, `reg_tokens=8`, `SwiGLUPacked`, `SiLU`, `num_classes=0`), `224×224` crops, ImageNet normalization `(0.485, 0.456, 0.406)` / `(0.229, 0.224, 0.225)`, **no PCA or extra scaling**. Verified `min_cos(fp32, bf16) = 0.999938`. Extracted for all 39 external sections (`374,507` crops) and archived to `gs://agrosbio-morphot-data/features/uni2h_1536_ext/`. |
| **Spatial Input** | `models/flow_matching.py` does **not** consume 2D `(x, y)` coordinates; it applies 1D sinusoidal PE (`max_len=21000`) + 1-layer self-attention across all patches `(1, P, 1536)` of a slide (`P <= 8,000` spread cells, using zero RNA). Tested original array order, `(x, y)` lexicographic spatial sort, and evaluation-half-only (`te`) input. |
| **ODE Sampling** | Exact `sampling.py` defaults: `ODESolver` (`method="euler"`, `num_steps=2`, `guidance_scale=2.0`, `seed=2025`). Also evaluated 5-seed averaging (`seeds=2025..2029`, primary generous setting), `guidance_scale=3.0` (from README trajectory command), and `num_steps=10` (smoke test confirmed 2-step Euler outperforms 10-step Euler). |
| **Output Genes & Scale** | Fixed 1,386 genes (`Hallmark_n_HVG50_genes.yaml`), trained on `sc.pp.log1p(raw_counts)` without library-size normalization (`utils/hest_utils.py:normalize_adata`). |
| **Oncotree Conditioning (29-dim)** | Exact 29-class order from `hest_pathway_clean_split_{0,1}/oncotree_code_list.txt`. Each section mapped honestly to its closest MoLF training label: `NB01–06 → IDC`; `NC05–08 → LUNG`; `ND01 → IDC`, `ND02–03 → GBM`, `ND04 → CCRCC`, `ND05 → LUNG`, `ND06 → SKCM`, `ND07 → Healthy`, `ND08 → Cancer_Unspecified`; `NE01–08 → Diseased_Unspecified`; `NF01–03 → Healthy`; `NG01/03/08 → Cancer_Unspecified`; `NH01/03/04 → Diseased_Unspecified`; `NI01–04 → Diseased_Unspecified`. Also ran full `Unknown` ablation on all 39 sections. |

---

## 2. Head-to-Head Results on Identical Held-Out Cells & Shared Genes

All arms below are evaluated on the **exact same held-out evaluation halves** (`far0`, `far1`, 200 µm guard band) and **exact same `(section, half, gene)` intersection** (`panel ∩ MoLF_1386 ∩ HEST`, `rel >= 0.10`; median `70–426` genes/half across the 8 studies). Direct ridge recomputation matched archived H21 (`o_new`) correlations to **`max_abs_diff = 4.77e-15`**.

### Table 1: Equal-Study-Weight Summary Across 8 Unseen External Studies (`CC-Block` Grouping, 26 Blocks)

| Model / Arm | `r_corr` (Noise-Corr.) | 95% Boot CI (`r_corr`) | `r_raw` (Split-Half) | `r_full_norm` (CP100) | `r_full_log1p` (Raw `log1p`) | `R²_pos_aff` (Rescaled) | `MSE_z` (Z-Scored) | Ratio vs `frozen_within` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **MoLF Split 0 (1-seed, `g=2.0`)** | 0.0757 | `[0.0419, 0.1055]` | 0.0391 | 0.0461 | 0.0601 | 0.0093 | 1.9078 | 4.11× gap |
| **MoLF Split 0 (5-seed, `g=2.0`)** | 0.0810 | `[0.0447, 0.1130]` | 0.0418 | 0.0493 | 0.0643 | 0.0105 | 1.9014 | 3.84× gap |
| **MoLF Split 1 (5-seed, `g=2.0`)** | 0.1045 | `[0.0599, 0.1448]` | 0.0533 | 0.0632 | 0.0833 | 0.0145 | 1.8736 | 2.97× gap |
| **MoLF Ensemble (5-seed, matched)** | **0.1010** | **`[0.0574, 0.1405]`** | **0.0517** | **0.0611** | **0.0807** | **0.0140** | **1.8778** | **3.08× gap** |
| MoLF Ensemble (`g=3.0`) | 0.1038 | `[0.0587, 0.1445]` | 0.0531 | 0.0628 | 0.0830 | 0.0146 | 1.8744 | 2.99× gap |
| MoLF Ensemble (spatial sort) | 0.1040 | `[0.0604, 0.1436]` | 0.0529 | 0.0625 | 0.0831 | 0.0144 | 1.8749 | 2.99× gap |
| MoLF Ensemble (`Unknown` oncotree) | 0.1037 | `[0.0592, 0.1436]` | 0.0530 | 0.0627 | 0.0836 | 0.0145 | 1.8746 | 3.00× gap |
| **Our Frozen UNI2-h Public Ridge** | **0.2298** | **`[0.1680, 0.2899]`** | **0.1157** | **0.1398** | **0.1591** | **0.0422** | **1.7204** | **1.35× gap** |
| **Our Frozen UNI2-h MLP Public** | **0.2506** | `[0.1811, 0.3170]` | 0.1261 | — | — | — | — | 1.24× gap |
| **Our LoRA UNI2-h Public** | **0.2720** | **`[0.2030, 0.3374]`** | **0.1365** | — | — | — | — | **1.14× / 1.27×*** |
| Our Frozen Ridge + 300 local cells | 0.2828 | `[0.2116, 0.3554]` | 0.1424 | — | — | — | — | — |
| Our LoRA + 300 local cells | 0.3082 | `[0.2330, 0.3827]` | 0.1563 | — | — | — | — | — |
| **Same-Section Frozen Ridge (`within`)** | **0.3108** | **`[0.2374, 0.3849]`** | **0.1559** | **0.1886** | **0.2129** *(0.2371†)* | **0.0615** | **1.6205** | **1.00× (ref)** |
| **Same-Section LoRA Ridge (`within`)** | **0.3445** | **`[0.2663, 0.4239]`** | **0.1730** | — | — | — | — | — |

*\*`lora_within / lora_public = 1.27×` (`0.3445 / 0.2720`). †`0.2371` when `frozen_within` is fit directly on native `log1p(Y)` instead of CP100-normalized counts.*  
*Native uncalibrated `log1p(counts)` MSE / R² for MoLF Ensemble: `MSE_native = 0.9833`, `R²_native = -30.63` (and `Unknown`: `MSE_native = 0.6632`, `R²_native = -19.64`), reflecting severe raw-amplitude shift between HEST pseudo-Visium spot sums and single-cell Xenium counts.*

### Table 2: Key Contrasts (`r_corr`, Equal Study Weight, Exact Two-Sided Sign-Flip Test)

| Contrast | CC-Block Diff (95% CI) | CC Ratio | Wins | CC `p` (2-sided) | Hist-Patient Diff | Hist Ratio | Hist `p` (2-sided) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `frozen_within` − `molf_ens` | **+0.2098** `[+0.1748, +0.2499]` | **3.08×** | **8/8** | **0.0078** | **+0.2107** | **3.06×** | **0.0078** |
| `lora_within` − `molf_ens` | **+0.2435** `[+0.2055, +0.2862]` | **3.41×** | **8/8** | **0.0078** | **+0.2444** | **3.39×** | **0.0078** |
| `frozen_public` − `molf_ens` | **+0.1289** `[+0.1002, +0.1544]` | **2.28×** | **8/8** | **0.0078** | **+0.1301** | **2.27×** | **0.0078** |
| `lora_public` − `molf_ens` | **+0.1711** `[+0.1357, +0.2038]` | **2.69×** | **8/8** | **0.0078** | **+0.1719** | **2.68×** | **0.0078** |
| `frozen_ridge_300` − `molf_ens` | **+0.1818** `[+0.1525, +0.2163]` | **2.80×** | **8/8** | **0.0078** | +0.1832 | 2.79× | 0.0078 |
| `molf_ens_matched` − `molf_ens_unknown` | −0.0027 `[-0.0046, -0.0011]` | 0.97× | 1/8 | 0.0234 | −0.0026 | 0.98× | 0.0391 |
| `molf_ens` − `0` (above chance) | +0.1010 `[+0.0574, +0.1405]` | — | 7/8 | 0.0156 | +0.1022 | — | 0.0156 |
| `frozen_within` − `frozen_public` | +0.0810 `[+0.0484, +0.1139]` | 1.35× | 8/8 | 0.0078 | +0.0806 | 1.35× | 0.0078 |

---

## 3. Per-Study Breakdown (`r_corr`, CC-Block Grouping)

| Study | Organ | Sec / CC Blocks | Med H2H Genes | MoLF S0 | MoLF S1 | MoLF Ens | MoLF Unk | Frozen Pub | MLP Pub | LoRA Pub | Frozen 300 | Frozen Within | LoRA Within |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `GSE300147` head & neck | Head & neck | 3 / 3 | 108 | 0.0218 | 0.0322 | **0.0311** | 0.0347 | 0.1137 | 0.1122 | 0.1476 | 0.1900 | **0.2584** | 0.2805 |
| `GSE311609` lung & breast | Lung | 4 / 2 | 247 | 0.0783 | 0.0913 | **0.0926** | 0.0915 | 0.2474 | 0.2688 | 0.2999 | 0.2647 | **0.2773** | 0.3195 |
| `GSE312932` sclerosis skin | Skin | 8 / 2 | 426 | 0.1042 | 0.1232 | **0.1193** | 0.1274 | 0.2529 | 0.2858 | 0.3036 | 0.2776 | **0.2796** | 0.3022 |
| `GSE335962` bone marrow | Lymphoid | 3 / 3 | 254 | −0.0127 | −0.0087 | **−0.0118** | −0.0112 | 0.1001 | 0.1155 | 0.1329 | 0.1166 | **0.1370** | 0.1671 |
| `GSE349917` brain tumours | Brain | 8 / 8 | 70 | 0.0972 | 0.1263 | **0.1232** | 0.1264 | 0.2793 | 0.2927 | 0.2922 | 0.3730 | **0.4132** | 0.4433 |
| `GSE351850` breast atlas | Breast | 6 / 6 | 302 | 0.1089 | 0.1609 | **0.1505** | 0.1520 | 0.2943 | 0.3280 | 0.3566 | 0.3277 | **0.3409** | 0.3940 |
| `Zenodo 15789780` kidney | Kidney | 3 / 1 | 120 | 0.0937 | 0.1154 | **0.1118** | 0.1142 | 0.1720 | 0.1836 | 0.2022 | 0.2554 | **0.2864** | 0.3082 |
| `Zenodo 17508360` diabetic skin | Skin | 4 / 1 | 92 | 0.1565 | 0.1954 | **0.1909** | 0.1945 | 0.3789 | 0.4180 | 0.4413 | 0.4574 | **0.4935** | 0.5412 |
| **Mean (equal study weight)** | **8 studies** | **39 / 26** | **—** | **0.0810** | **0.1045** | **0.1010** | **0.1037** | **0.2298** | **0.2506** | **0.2720** | **0.2828** | **0.3108** | **0.3445** |

*(Under historical patient grouping, the only studies whose block weights change are `GSE311609` (`0.0988` vs `0.0926`), `GSE312932` (`0.1189` vs `0.1193`), and `Zenodo 15789780` (`0.1159` vs `0.1118`); overall mean shifts by only `+0.0012`.)*

---

## 4. Sensitivity Analyses & Fairness Caveats

### 4.1 100 µm Pseudo-Visium Spot Aggregation (Eliminating Single-Cell Sparsity)

Because HEST-1k bins Xenium transcripts into pseudo-Visium spots and MoLF trains on `sc.pp.log1p(spot_counts)`, we spatially binned held-out evaluation cells (`te`) into **100 µm × 100 µm pseudo-spots** (`>= 3` cells/spot; all `78/78` halves retained, median `382` spots/half, `7.0` cells/spot) and averaged each model's cell predictions per spot:

| Model | `r_spot_norm` (CP100-Normalized Spots, CC-Block) | `r_spot_log1p` (Raw Summed `log1p` Spots, CC-Block) |
|---|---:|---:|
| MoLF Split 0 (5-seed, matched) | 0.1165 `[0.0809, 0.1517]` | 0.2037 `[0.1205, 0.3011]` |
| **MoLF Ensemble (5-seed, matched)** | **0.1337** `[0.0949, 0.1706]` | **0.2286** `[0.1410, 0.3284]` |
| **Our Frozen UNI2-h Public Ridge** | **0.2096** `[0.1562, 0.2661]` | **0.2126** `[0.1448, 0.2785]` |
| **Same-Section Frozen Ridge (`within`, CP100)** | **0.2864** `[0.2211, 0.3550]` | **0.2853** `[0.2219, 0.3475]` |
| **Same-Section Frozen Ridge (`within`, native `log1p`)** | 0.2691 `[0.2111, 0.3267]` | **0.3217** `[0.2445, 0.3936]` |

**Key Takeaway:** Aggregating to 100 µm pseudo-spots on MoLF's native `log1p` scale raises MoLF from `r = 0.0807` to **`r = 0.2286`** (validating that MoLF captures substantial pan-cancer spatial density + gene signal on its native target scale), **yet a large cross-study transfer gap of `+0.0931` (`1.41×`) remains relative to same-section ridge (`0.3217`), and on library-size-normalized pseudo-spots MoLF (`0.1337`) still trails same-section ridge by `2.14×`.**

### 4.2 All-Overlap Gene Sensitivity (Without HEST Filtering)

Restricting to HEST-measured genes did not bias MoLF:
- **All `panel ∩ MoLF_1386` genes with `rel >= 0.10` (regardless of HEST membership):** MoLF Ensemble `r_corr = 0.1005`, `r_raw = 0.0514`, `r_full_norm = 0.0608`, `r_full_log1p = 0.0804` (vs `0.1010 / 0.0517 / 0.0611 / 0.0807` on the H2H subset).
- **All `panel ∩ MoLF_1386` unfiltered genes (94–1,157 genes/section):** MoLF Ensemble `r_raw = 0.0312`, `r_full_norm = 0.0364`, `r_full_log1p = 0.0589`.

### 4.3 Explicit Fairness Caveats

1. **Physical Patch Scale (56 µm vs 112 µm):** Our archived Partition E crops are **56 µm FOV** (`224×224` px at `0.25 µm/px`, centered on individual nuclei), whereas HEST-1k extracts **112 µm FOV** (`224×224` px at `0.50 µm/px`) patches centered on pseudo-Visium spots. Part of the difference between MoLF and our Xenium-trained public models (`frozen_public`, `lora_public`) therefore reflects **training-domain alignment** (Visium-heavy 112 µm pseudo-spots vs Xenium 56 µm single cells), alongside cross-study shift.
2. **Target Normalization (`log1p` vs `log1p-CP100`):** MoLF predicts unnormalized `log1p(spot_counts)`, which couples total cellularity/transcript count with per-gene composition. Evaluating on both `CP100` and native `log1p` (plus 100 µm pseudo-spots) cleanly separates normalization mismatch from the persistent cross-study transfer gap.
3. **Out-of-Vocabulary Organs:** MoLF's 29-class `oncotree_code` list has no head-and-neck (`HNSC`) code and limited bone-marrow representation (`Healthy` lymphoid/bone); on both studies (`GSE300147`, `GSE335962`), MoLF performed near zero (`0.0311`, `−0.0118`), though replacing all labels with `Unknown` slightly *improved* MoLF overall (`0.1037` vs `0.1010`), showing label mismatch was not the bottleneck.

---

## 5. Compute, Cost, Artifacts, and Cleanup Log

- **GCP VM:** `morphot-molf-gpu`, Spot `a2-highgpu-1g` (1× NVIDIA A100-SXM4 40 GB, 12 vCPU, 85 GB RAM, 375 GB local NVMe SSD, 120 GB `pd-balanced`), zone `us-central1-c`, project `agrosbio`.
- **Runtime:** Created `2026-12-24T12:14:47Z`, deleted `2026-12-24T12:53:20Z` → **38.6 minutes (0.643 hours)** total wall-clock time (~19 min for 374,507 crops of exact 1536-d UNI2-h extraction at ~378 crops/s + ~6.5 min for 10 MoLF prediction variants across all 39 sections + setup/sync).
- **Estimated Cost:** **~$0.75** (Spot `a2-highgpu-1g` ~$1.15/hr × 0.643 hr; **$0.00** GCS egress inside `us-central1`).
- **Reusable GCS Artifacts Uploaded:**
  - `gs://agrosbio-morphot-data/features/uni2h_1536_ext/{NB01..NI04}.npy` (39 files, float32 `(N_cells, 1536)` exact MoLF UNI2-h features)
  - `gs://agrosbio-morphot-data/experiments/molf_audit/molf_preds.tar` (7.66 GiB, all 10 MoLF variant predictions across 39 sections)
  - `gs://agrosbio-morphot-data/experiments/molf_audit/{results.json, per_section_details.json, smoke_test.json, run_meta.json, REPORT.md}`
- **VM & Disk Cleanup Verified:** `gcloud compute instances delete morphot-molf-gpu --zone=us-central1-c --delete-disks=all --quiet` completed; both `gcloud compute instances list --filter="name=morphot-molf-gpu"` and `gcloud compute disks list --filter="name~morphot-molf-gpu"` returned **0 items**.
- **Verification Suite:** `test_molf_audit.py` passed 4/4 suites (`test_math_primitives`, `test_cc_blocks_and_mapping`, `test_results_integrity`, `test_independent_numpy_rescore` to `< 1e-7`), and direct ridge recomputation matched archived H21 (`o_new`) to `4.77e-15`.
