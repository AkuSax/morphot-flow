# Handoff: Multimodal Spatial JEPA (`JEPA-Cal`) — 2026-12-30

Use this file to resume immediately in a new conversation with zero lost context.

---

## 1. Where We Are Right Now

- **Branch / Commit:** `main` @ `e81a234` (pushed to `origin/main`; all code strictly isolated in `explore/v2/jepa/`).
- **Unit Tests:** **14 / 14 PASS** (`python3 -m unittest -v explore/v2/jepa/test_jepa.py explore/v2/jepa/test_phase1_pipeline.py`), including exact `1e-12` constant-prediction and legacy-checkpoint regression tests.
- **Model (`JEPA-Cal v5`, 5.82M params):**
  - 4-layer k-NN Spatial Transformer (`d=256`, 8h, `k=32`, radius `≤700 µm`, LayerScale `0.2`) on frozen `UNI2-h` features + coordinates.
  - Training-only 2-layer RNA Spatial Transformer + **JEPA** (`SmoothL1` on masked spots, weight `1.0`) + **SIGReg** (`0.05`) + **SADL** (`0.20`, float64 Cholesky-solve CCA, no EMA teacher). Removed completely at test time.
  - Single **`DifferentiableSlideCal`** layer (6 learnable scalars): Empirical-Bayes zero-safe per-spot log-odds residuals, top-16 SVD gene-program shrinkage, `[Z_img, β·X_img]` dual kernel (`1792-d`), exact closed-form LOOCV `λ` at inference, and **exact post-softmax multinomial MLE slide intercept** (`_exact_mle_intercept`, 6 float64 Sinkhorn/IPF steps).
  - **Own 4-window picker (`jepa_4win_own`):** scale-invariant, intercept-aware greedy V-optimal design on JEPA's H&E-only basis `Φ = extract_cal_basis(X_img, coords)`.
- **Active VMs:** Zero `morphot-jepa*` VMs running (`$0/hr`).

---

## 2. Scientific Status & Important Audit Catch (`F20261230-4d0159`)

### Completed 18-Run `jepa_cal_v5` Result (`gs://agrosbio-morphot-data/experiments/jepa_cal_v5/`)
294 deduplicated HEST-1k Visium dev slides (folds `0, 1, 2` only; 1,321 shared genes; 3 folds × 3 seeds = 18 runs, `rc=0`):

- **100% REAL and UNAFFECTED metrics:**
  - **Total `G_s`:** `jepa_sadl` **`+0.9528`** (`jepa_4win`) and **`+0.9490`** (`jepa_4win_own`) beat BOTH `slidecal_4win` (`+0.9256`, **3/3 folds**) AND the full-half-slide linear `same_slide_oracle` (`+0.9380`).
  - **Paired `jepa_sadl` vs `supervised_only` (9 `(fold, seed)` pairs, exact two-sided sign test `p=0.0039`):**
    - Total `G_s`: **`9 / 9` wins** on `jepa_4win` (`+0.00423 ± 0.00209`) AND **`9 / 9` wins** on `jepa_4win_own` (`+0.00629 ± 0.00472`).
    - Fold 1: `supervised_only` lost to `slidecal_4win` (`+0.9909` vs `+0.9936`), whereas `jepa_sadl` beat `slidecal_4win` on all 3/3 folds (`+0.9946`, own `+0.9957`).
    - Lower wrong-gene shuffle `shuf_r` ↓: **`9 / 9` wins** on both fixed (`−0.00866`) and own (`−0.00888`) windows.
    - Pure density-adjusted gene identity `comp_Δ_id`: **`+0.0434`** (**2.0× `slidecal_4win`'s `+0.0218`**; `jepa_sadl` beats `supervised_only` on 3/3 fold means, `6/9` fixed / `7/9` own).
    - Zero collapse across all 9 runs: `H_img_eff_rank = 32.46` (vs `29.15` sup), `H_rna_eff_rank = 215.57`, `loss_sadl = 0.0102`.

### What Akul's Audit Caught (`F20261230-4d0159`) — ALREADY FIXED in `e81a234`
- Legacy `eval_bridge.py` line 130 called `_P3_METRICS.gain(c, np.clip(q_const, 1e-3, None), p_ref)` on normalized probabilities `q_const` (where average gene `1/1321 = 0.00076 < 1e-3`), artificially depressing `G_const` and inflating `ΔG_spatial` (giving `+0.113` to a constant prediction). Total `G_s`, `comp_Δ_id`, `panel_r`, and `shuf_r` were **completely unaffected**.
- **Fixed in commit `e81a234` (`jepa_cal_v5_clean`):**
  1. Removed `np.clip(..., 1e-3, None)` from `q_const` (`SCORER_VERSION = "v2_no_qconst_floor"`); verified constant prediction gives `delta_G_spatial == 0.0` within `1e-12` (`test_jepa.py`).
  2. Added legacy-checkpoint rejection on resume (`run_phase1.py`).
  3. Added compact `float16` model weight saving (`out/weights/*.pt`), per-slide metrics (`per_slide`), and cached `fold_baselines` (`out/baselines/fold*.pt`) synced to `gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean/` for full replay/auditing without retraining.

---

## 3. Shared Board (`~/morphot-board`) & GCP State

- **Board posts (under `Bnovey`):**
  - Question: `Q20261230-0cff45` | Plan: `P20261230-88c654`
  - Findings: `F20261230-fbf179` (v4), `F20261230-e07944` (v5), `F20261230-4d0159` (AkuSax `G_const` audit)
  - Decision: `X20261231-2d6974` — dedicated GCP project **`hande-519404`** (`HandE`, project #`1055931643914`, `$500/mo` gross cap with no credits) set up for Akul (`as22836@nyu.edu`), already wired to `gs://agrosbio-morphot-data`.
- **GCP Quotas in `agrosbio` (`us-central1`):**
  - `PREEMPTIBLE_NVIDIA_A100_GPUS`: `15 / 16` used (**1 Spot A100 free right now**; Akul's `morphot-d016-*` are wrapping up).
  - `PREEMPTIBLE_NVIDIA_L4_GPUS`: `0 / 8` used (`~$0.25/hr`, 24 GB VRAM — plenty for our 5.82M model!).
  - `PREEMPTIBLE_NVIDIA_T4_GPUS`: `0 / 4` used (`~$0.18/hr`).

---

## 4. Immediate Next Steps (In Priority Order)

### Step 1 — Run `jepa_cal_v5_clean` (verify true uninflated `G_const` & `ΔG_spatial`)
Ready to launch right now from repo root:
```bash
# Option A: Spot A100 (~4h / ~$4.50 for all 18 runs, or pass --seeds 0 for ~1.5h / ~$1.60)
python3 explore/v2/jepa/launch_jepa_vm.py --gpu a100 --zone us-central1-c --epochs 20 --seeds 0,1,2 --board-question q20261230-0cff45 --launch

# Option B: Spot L4 (~8h / ~$2.00 for all 18 runs, never collides with A100 quota)
python3 explore/v2/jepa/launch_jepa_vm.py --gpu l4 --zone us-central1-a --epochs 20 --seeds 0,1,2 --max-duration 12h --board-question q20261230-0cff45 --launch
```
After completion (`gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean/out/SUMMARY.md`):
1. Update `explore/v2/jepa/REPORT.md` with the clean `G_const` / `ΔG_spatial` numbers and per-slide / per-study significance tests (using saved `per_slide` records).
2. Post a clean `finding` on `Q20261230-0cff45` with `supersedes: F20261230-e07944` crediting `F20261230-4d0159` and linking the saved `weights/` + `per_slide` outputs for independent replay.

### Step 2 — Locked Prospective Test (Untouched Reserved Folds `3–4`)
- Once `jepa_cal_v5_clean` confirms true `ΔG_spatial` on dev folds `0–2`, ask Bowman for explicit approval to score locked v5 **once** on untouched reserved HEST Visium folds `3–4` (`87` slides), plus optionally external held-out Visium cohorts (`stp-ncche-visium-14`, `stp-snu-gbm`, `stp-wustl`).

### Step 3 — Follow-Up Tracks
- **4-window paper ablations:** add a `frozen-spatial + SlideCal` baseline (isolating end-to-end `DifferentiableSlideCal` training) and fix linear `SlideCal`'s `_scores_to_rates` `panel_r` quirk if reporting `panel_r` head-to-head.
- **0-shot SOTA track (queued in `explore/v2/jepa/PLAN.md §8`):** `CGL-Linear` baseline + whole-slide global context token + unlabeled H&E Spatial JEPA pretraining.

---

## 5. Non-Negotiable Guardrails (`AGENTS.md`)

- **`GSE250346` is STRICTLY SEALED.** Never inspect, list, summarize, or mention it in board posts (outside `data`/`decision`).
- **Keep reserved folds `3–4` and held-out cohorts untouched** until Bowman explicitly approves a locked test.
- **Do NOT edit** `explore/v2/partition_f/`, `explore/v2/phase3_shootout/`, or frozen `explore/vm/` (signed code digests). Keep all work inside `explore/v2/jepa/`.
- **Investigate cloud read-only:** never create/stop/delete VMs, write/delete GCS, or modify IAM without Bowman's explicit yes.
- **Always run `python3 ~/morphot-board/board.py brief`** before launching new experiments.
