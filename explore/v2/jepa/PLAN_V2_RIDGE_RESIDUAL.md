# Plan & New-Chat Handoff: `MorphoJEPA v2` (Ridge-Anchored Residual Multi-Organ SOTA)

> **Purpose:** Self-contained blueprint to launch in a fresh chat with zero lost context. Builds directly on Study 1's completed, SHA-256-locked 5-cohort prospective benchmark ([PROSPECTIVE_STP_RESULTS.md](PROSPECTIVE_STP_RESULTS.md), commit `8a13e74`), fixing the exact `snu/GBM` & `wustl/PDAC` weaknesses diagnosed in Study 1 and locking `MorphoJEPA v2` for a fresh one-shot prospective evaluation on **untouched STP-Bench cohorts** (`lausanne/breast_xenium`, `external/wustl/RCC`, `external/lausanne/LUNG_xenium`).

---

## 1. Where Study 1 (`MorphoJEPA v1`) Left Off (Permanent Baseline — NEVER Edit!)

- **Locked v1 model file (keep untouched permanently!):** [unified_model.py](unified_model.py) (`SHA-256 c1696ac8a15aa0ef33593f82e29c9b6927139d51835a9a105965dd9cc5312bce`).
- **Study 1 verified results (5 cohorts, 155 slides, 215 GPU folds, zero post-lock edits):**
  - **4/4 prospective wins for Zero-Leakage True Masked Spatial JEPA** vs identical `supervised_only` (24/24 metric comparisons: `+0.0102` `hmhvg_200` on `snu/GBM`, `+0.0056` on `wustl/BRCA`, `+0.0018` on `wustl/PDAC`, `+0.0059` `panel_r` / `+0.0021` `id_lift` on `ncche/visium`).
  - **5/5 #1 sweep on `panel_r`** across every organ (Lung Xenium, Lung Visium, Breast BRCA, Pancreas PDAC, Brain GBM).
  - **4/5 sweep over `DeepSpot`, `Path2Space`, `LinearProb`** and **3/5 outright raw-Pearson wins over `TRIPLEX-UNI2h`** (`ncche/xenium` dev, `ncche/visium` / strictly unseen `stp-ncche-visium-14` by **+14.6 SD**, and `wustl/BRCA`).
- **Three exact gaps Study 2 (`MorphoJEPA v2`) will close for NeurIPS / ICML / Nature Methods quality:**
  1. **`snu/GBM` failure (`0.1908` vs `DeepSpot 0.2282` / `LinearProb 0.2249`):** Without a linear anchor (`use_linear_skip=False`), the 14M-param spatial Transformer + 8-head ensemble saturates/overfits in `ep=1–2` under strong inter-patient shift on Brain GBM.
  2. **`wustl/PDAC` raw `hmhvg_200` gap (`0.2845` vs `TRIPLEX-UNI2h 0.2989`):** `MorphoJEPA v1` beat `TRIPLEX` on `id_lift` (`0.0844` vs `0.0740`, `+14%`) and `panel_r` (`0.1259` vs `0.1230`), but lacked a low-variance linear/macro anchor for raw gene-wise Pearson on small-N cohorts (9 train slides/fold).
  3. **Statistical & baseline rigor:** Upgrade `TRIPLEX-UNI2h` and `DeepSpot` to **3 seeds** (matching `MorphoJEPA`), cross-check baseline scores against the published `STP-Bench` (`arXiv:2609.05956`) table, and verify v2 prospectively on **truly untouched cohorts**.

---

## 2. Architecture: `MorphoJEPA v2` (`explore/v2/jepa/unified_model_v2.py`)

Create a **new module** `explore/v2/jepa/unified_model_v2.py` (never modifying `unified_model.py`!). Keep the single clean `log1p` readout head and frozen `UNI2-h` features, and add **two strictly principled improvements**:

### A. Frozen Train-Fold Ridge Linear Anchor (Zero Gradient Competition!)
Why the old learnable linear skip failed on `ncche/xenium` (`61` vs `65` genes ≥ 0.7): a 2.8M-param *learnable* linear skip stole early gradients from the 5-scale spatial Transformer and Masked JEPA.
Why `no_skip` failed on `snu/GBM` (`0.1908` vs `LinearProb 0.2249`): zero linear fallback under heavy inter-patient domain shift.

**Mathematical fix (per fold, strictly train-slides only, zero val/test leakage):**
1. On each fold's **training slides only**, solve closed-form **multi-output Ridge regression** on standardized multi-scale pooled features `x_lin = [x_global_norm, x_knn8_norm]` (or `x_global_norm` alone — ablate both on dev!) → `y_log1p`, choosing `λ ∈ {1e1, 1e2, 1e3, 1e4, 1e5}` strictly on the fold's **validation slides** (`val_hmhvg200` + `val_all`):
   $$\hat{y}_{\text{ridge}}(x) = \text{clip}\big(x_{\text{lin}} W_{\text{ridge}} + b_{\text{ridge}},\ 0,\ \infty\big)$$
2. **Freeze `(W_ridge, b_ridge)` completely** inside `MorphoJEPAv2` as non-trainable buffers.
3. Let the **5-scale Spatial Cross-Attention + 8-Head Deep Ensemble + Zero-Leakage True Masked Spatial JEPA** predict the **gated nonlinear spatial residual**:
   $$\hat{y}_{\text{v2}}(x) = \text{Softplus}\Big(\text{inv\_softplus}(\hat{y}_{\text{ridge}}(x) + \epsilon) + \tanh(\gamma_g) \cdot \Delta_{\text{MorphoJEPA}}(x)\Big)$$
   (or directly in `log1p` space: $\hat{y}_{\text{v2}}(x) = \text{ReLU}\big(\hat{y}_{\text{ridge}}(x) + \gamma_g \cdot \Delta_{\text{MorphoJEPA}}(x)\big)$ with per-gene learnable scalar gate $\gamma_g$ initialized at **`0.0` or `0.1`** and L2-regularized).

**Why this is mathematically guaranteed to help:**
- At epoch 0, `MorphoJEPA v2` starts **at or above `LinearProb` / Ridge** — making catastrophic `-0.037` collapse on `snu/GBM` structurally impossible!
- Because the Ridge anchor is **frozen**, 100% of neural gradients flow exclusively into the 5-scale spatial Transformer + 8-head ensemble + Masked Spatial JEPA — capturing **pure nonlinear + multi-scale spatial lift** on top of optimal linear morphology!
- On low-spatial-signal or high-shift genes (e.g. GBM), per-gene gate $\gamma_g$ naturally stays near `0` (safe linear fallback); on strong spatial genes (Lung, Breast, PDAC), $\gamma_g$ opens cleanly!

### B. Optional Clean Hyperparameter & Slide-Context Stability Checks (Ablate on Dev Only!)
Test ONLY these 2 principled levers on the 5 now-development cohorts (`ncche/xenium`, `snu/GBM`, `wustl/PDAC`, `ncche/visium`, `wustl/BRCA`) BEFORE locking v2:
1. **Anchor input:** `x_global` alone vs `[x_global, x_knn8]` Ridge anchor (watch `shuf_r` vs `id_lift`!).
2. **Optimizer stability across small/high-shift cohorts:** Cosine LR warmup (2 epochs) + `lr=2e-4` vs `3e-4` + mild slide-level feature dropout (`p=0.1`) so `snu/GBM` and `wustl/PDAC` train smoothly past `ep=2` instead of spiking at epoch 1–2.
3. Keep `MorphoJEPA v2` **100% single-head (`log1p`), frozen `UNI2-h`, zero test-time adaptation**.

---

## 3. Execution Roadmap (Fast & Cheap — Features Already Cached!)

All 5 development cohorts **already have 100% of their extracted `UNI2-h` features cached in GCS** — **zero re-extraction needed (~$0.60–$1.50/cohort on Spot A100)!**

| Cohort (Now Development) | Cached GCS `UNI2-h` Features (`global`, `target`, `neighbor`) |
|---|---|
| `ncche/xenium` (16 slides, 302g) | `gs://agrosbio-morphot-data/external/stpbench_3f552ae/emb/` (pre-existing) |
| `snu/GBM` (30 slides, 1000g) | `gs://agrosbio-morphot-data/experiments/prospective_stp_snu_gbm/features/emb/` |
| `wustl/PDAC` (19 slides, 1000g) | `gs://agrosbio-morphot-data/experiments/prospective_stp_wustl_pdac/features/emb/` |
| `ncche/visium` (43 slides, 1000g) | `gs://agrosbio-morphot-data/experiments/prospective_stp_ncche_visium/features/emb/` |
| `wustl/BRCA` (47 slides, 1000g) | `gs://agrosbio-morphot-data/experiments/prospective_stp_wustl_brca/features/emb/` |

### Phase 1: Offline Code & CPU Unit Tests (~30 min, $0)
1. Implement `explore/v2/jepa/unified_model_v2.py` (Frozen fold-train Ridge anchor + zero/small-init gated residual `MorphoJEPA` + True Masked Spatial JEPA + SIGReg).
2. Implement `explore/v2/jepa/run_stp_v2.py`, `launch_stp_v2_vm.py`, and `test_stp_v2.py` (verifying: zero val/test leakage in Ridge solver, epoch-0 exact Ridge parity, resume safety, Spot-only `<256 KiB` bundle, sealed guard).
3. Commit and push to `origin/main` before any GPU launch.

### Phase 2: Fast Dev Validation on `snu/GBM` + `wustl/PDAC` + `ncche/xenium` (~1.5 hrs, ~$3 Spot)
- Post board question + plan on `~/morphot-board` (`data: stp-snu-gbm, stp-wustl, stp-ncche-xenium`).
- Run `MorphoJEPA v2` (3 seeds) + `MorphoJEPA v2 (sup_only)` (1 seed) + **3-seed `TRIPLEX-UNI2h` & `DeepSpot`** on the 2 hardest cohorts (`snu/GBM`, `wustl/PDAC`) and `ncche/xenium` first (skipping extraction via cached GCS features!).
- **Go/No-Go Gate before scaling:**
  - `snu/GBM`: Must jump from `0.1908` → **`≥ 0.230+` `hmhvg_200`** (beating `DeepSpot 0.2282`, `LinearProb 0.2249`, `TRIPLEX 0.2217`) AND recover `id_lift ≥ 0.090`!
  - `wustl/PDAC`: Must beat `TRIPLEX-UNI2h` (`0.2989` `hmhvg_200`, `0.3108` `all_1000`) while keeping #1 `id_lift` & `panel_r`!
  - `ncche/xenium`: Must match or beat v1 (`hmhvg_200 ≥ 0.605`, `genes ≥ 0.7 ≥ 65`).
- If passed, run `MorphoJEPA v2` (3 seeds) on `ncche/visium` & `wustl/BRCA` (cached features -> ~1.5 hrs, ~$3 Spot) to confirm **5/5 dev-cohort SOTA**!

### Phase 3: Cross-Check Against Published `STP-Bench` (`arXiv:2609.05956`) Paper Table ($0)
- Check `gs://agrosbio-morphot-data/external/stpbench_3f552ae/` & `arXiv:2609.05956` to verify our re-implemented `LinearProb`/`Path2Space`/`DeepSpot`/`TRIPLEX-UNI2h` baseline numbers align cleanly with official upstream STP-Bench scores (or note any exact difference transparently, e.g., `UNI2-h`-only TRIPLEX vs raw-patch TRIPLEX).

### Phase 4: SHA-256 Lock `MorphoJEPA v2` → One-Shot Prospective Evaluation on UNTOUCHED Cohorts (~2 hrs, ~$3 Spot)
Once v2 passes Phase 2, **freeze `unified_model_v2.py` by SHA-256**, write `PROSPECTIVE_STP_V2_PROTOCOL.md`, get Bowman's explicit yes + post a board `decision`, and evaluate **one-shot with zero post-lock edits** on the **truly untouched STP-Bench cohorts already cached in GCS**:
1. **`lausanne/breast_xenium`** (`gs://agrosbio-morphot-data/external/stpbench_3f552ae/_code_a8b4097/input/lausanne/breast_xenium/` — 15 Breast Xenium slides, completely untouched!)
2. **`external/wustl/RCC`** (`.../input/external/wustl/RCC/` — 10 external Renal Cell Carcinoma slides, paired with `hest/CCRCC` training, completely untouched!)
3. **`external/lausanne/LUNG_xenium`** (`.../input/external/lausanne/LUNG_xenium/` — 6 external Lung Xenium slides, zero-shot cross-site transfer from `ncche/xenium` training, completely untouched!)
*(Optional bonus: `hest-381` reserved folds 3–4 if desired later.)*

---

## 4. Non-Negotiable Guardrails (Carry Into New Chat)

1. **NEVER touch `GSE250346`** (strictly sealed — never download, open, summarize, or mention in non-decision board posts).
2. **NEVER edit `explore/v2/jepa/unified_model.py`** (permanently locked v1 SHA-256 `c1696ac8…`), `explore/v2/partition_f/`, `explore/v2/phase3_shootout/`, or `explore/vm/`.
3. **GCP Cost & Cleanup Rules (`docs/GCP_COST_GUIDE.md`):**
   - Strictly `--project=hande-519404` (`1055931643914-compute@developer.gserviceaccount.com`), `us-central1-*`, **Spot-only** (`a2-highgpu-1g` 40 GB A100 or `g2-standard-8` L4; NO 80 GB A100, NO `STANDARD`), `100GB pd-balanced`, `--boot-disk-auto-delete`, `--max-run-duration`, `--instance-termination-action=DELETE`.
   - **Always explicitly `gcloud compute instances delete`** finished/`TERMINATED` VMs (filter strictly on our VM prefix; **NEVER touch Akul's VMs**!) and verify `0` matching VMs & disks remain.
4. **Shared Board Protocol (`~/morphot-board`):** Run `python3 ~/morphot-board/board.py brief` before starting, post pre-run `plan`s, post verbatim `finding`s (win or loss), never merge `board` into `main`.

---

## 5. Copy-Paste Starter Prompt for New Chat

```text
Read explore/v2/jepa/PLAN_V2_RIDGE_RESIDUAL.md and explore/v2/jepa/PROSPECTIVE_STP_RESULTS.md, then run `python3 ~/morphot-board/board.py brief`.
Let's execute Phase 1 & Phase 2 of MorphoJEPA v2 (Ridge-Anchored Residual MorphoJEPA in a brand-new `explore/v2/jepa/unified_model_v2.py` — keeping locked v1 `unified_model.py` untouched!):
1. Build `unified_model_v2.py` (frozen fold-train multi-output Ridge anchor + zero/small-init gated residual 5-scale Spatial Transformer + 8-head ensemble + True Masked Spatial JEPA + SIGReg), `run_stp_v2.py` (reusing already-cached GCS UNI2-h features for zero extraction wait!), Spot launcher, and offline unit tests.
2. Run dev validation on `snu/GBM`, `wustl/PDAC`, and `ncche/xenium` (with 3-seed `TRIPLEX-UNI2h` and `DeepSpot` baselines too) to verify we fix the Brain GBM failure mode and beat TRIPLEX cleanly across all 5 dev cohorts before locking v2 for untouched prospective cohorts (`lausanne/breast_xenium`, `external/wustl/RCC`, `external/lausanne/LUNG_xenium`).
Remember all guardrails: Spot-only on `hande-519404`, never touch Akul's VMs, never touch `GSE250346`, always delete finished VMs.
```
