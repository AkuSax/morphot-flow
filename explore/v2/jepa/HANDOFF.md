# Handoff: Multimodal Spatial JEPA (`JEPA-Cal`) — 2026-12-31

Use this file to resume immediately in a new conversation with zero lost context.

---

## 1. Where We Are Right Now

- **Branch / Commit:** `main` (all code strictly isolated in `explore/v2/jepa/`).
- **Unit Tests:** **14 / 14 PASS** (`python3 -m unittest -v explore/v2/jepa/test_jepa.py explore/v2/jepa/test_phase1_pipeline.py`), including exact `1e-12` constant-prediction and legacy-checkpoint regression tests.
- **Completed Clean 18-Run Benchmark (`jepa_cal_v5_clean`, `rc=0`, `SCORER_VERSION = "v2_no_qconst_floor"`):**
  - Stored in `gs://agrosbio-morphot-data/experiments/jepa_cal_v5_clean/` with all 18 `out/done/*.json` (including `per_slide`), all 18 `out/weights/*.pt` (`float16`), and all 3 `out/baselines/fold*.pt` for independent replay.
  - Full tables, per-slide (`n=294`), and cluster-level per-study (`n=18`) significance tests are documented in `explore/v2/jepa/REPORT.md`.
- **Active VMs:** Zero `morphot-jepa*` VMs running (`$0/hr`).

---

## 2. Verified Clean Headline (`jepa_cal_v5_clean`, 294 Dev Slides, 18 Study Clusters)

Removing the legacy `1e-3` `q_const` floor (caught by AkuSax in `F20261230-4d0159`) confirmed and **sharpened** the within-slide spatial gain:

- **9-Run Fold-Equal Means:**
  - `slidecal_4win` (linear V-opt): `G_s +0.9256`, `G_const +0.9131`, **`ΔG_spatial +0.0125`**, `comp_Δ_id +0.0218`
  - `same_slide_oracle` (linear half-slide): `G_s +0.9380`, `G_const +0.9258`, **`ΔG_spatial +0.0122`**, `comp_Δ_id +0.0247`
  - `supervised_only` (`jepa_4win` / `own`): `G_s +0.9486 / +0.9427`, `G_const +0.9077 / +0.9063`, `ΔG_spatial +0.0409 / +0.0364`, `comp_Δ_id +0.0424 / +0.0405`, `shuf_r +0.0931 / +0.0978`
  - **`jepa_sadl` (`jepa_4win`):** **`G_s +0.9532`**, `G_const +0.9090`, **`ΔG_spatial +0.0442` (3.54× SlideCal, 3.62× oracle)**, **`comp_Δ_id +0.0432` (1.98× SlideCal)**, `shuf_r +0.0837`
  - **`jepa_sadl` (`jepa_4win_own`):** **`G_s +0.9487`**, `G_const +0.9089`, **`ΔG_spatial +0.0398` (3.18× SlideCal)**, **`comp_Δ_id +0.0415`**, `shuf_r +0.0882`
  - **`jepa_sadl` (`jepa_0win`, 0 windows):** `G_s +0.2214`, `G_const +0.1758`, **`ΔG_spatial +0.0457`** (vs `public_ridge` `+0.0055`, `18/18` studies on `G_s` `p=7.63e-06`, `13/18` on `ΔG_spatial` `p=0.0182`).
- **Paired `jepa_sadl` vs `supervised_only` (9 `(fold, seed)` pairs + 18 independent studies):**
  - `G_s`: **9/9** pairs (`p=0.0039`) on both `jepa_4win` (`+0.00465`) and `jepa_4win_own` (`+0.00603`); **`14/18` studies (`p=0.0159`)** on `jepa_4win` and **`16/18` studies (`p=0.0034`)** on `jepa_4win_own`.
  - `ΔG_spatial`: **9/9** (`p=0.0039`) on `jepa_4win` and **8/9** (`p=0.0391`) on `jepa_4win_own`; **`15/18` studies** on both (`p=0.0056` / `0.0268`).
  - `comp_Δ_id`: **`15/18` studies (`p=0.0019`)** on `jepa_4win`, **`16/18` (`p=0.0120`)** on `jepa_4win_own`.
  - `shuf_r` ↓: **9/9** (`p=0.0039`) cleaner on both; `13/18` studies (`p=0.0432`).
- **vs `slidecal_4win` across 18 independent studies:**
  - `G_s`: **`12/18` studies (`p=0.0139`)** on `jepa_4win`, **`13/18` (`p=0.0104`)** on `jepa_4win_own`; 3/3 fold wins.
  - `comp_Δ_id`: **`17/18` studies (`p=3.81e-05`)** on `jepa_4win`, **`16/18` (`p=5.34e-05`)** on `jepa_4win_own`.
  - `ΔG_spatial`: `160/294` slides (`p=1.49e-09`), `11/18` studies (`+0.0265 [+0.0040, +0.0545]`, study Wilcoxon `p=0.108` due to slight overshoot on 6–7 homogeneous low-signal studies where `slidecal_4win` `ΔG_spatial ≈ 0.000–0.005`).

---

## 3. Immediate Next Steps (In Priority Order)

### Step 1 — Locked Prospective Test (Untouched Reserved Folds `3–4`, 87 slides)
- Ask Bowman for explicit approval + lock the exact evaluation protocol (training `jepa_sadl` & `supervised_only` on dev folds `0–2` with 3 seeds, scoring **once** on untouched reserved `hest-381` folds `3–4`, plus optionally external held-out Visium cohorts `stp-ncche-visium-14`, `stp-snu-gbm`, `stp-wustl` after posting a preregistered `plan` on `~/morphot-board`).
- Note: Do NOT touch reserved folds `3–4` or held-out cohorts until Bowman explicitly approves!

### Step 2 — Follow-Up Engineering / Paper Ablations (Dev Folds `0–2` Only)
- **Shrinkage gate for low-spatial-signal slides:** Check whether adding a slide-level shrinkage / variance gate eliminates the slight negative `ΔG_spatial` (`-0.006` to `-0.014`) on homogeneous studies (e.g., Fold 1 `s41586-023-06311-1`) to push study-level `ΔG_spatial` past `p < 0.01` *before* locking for reserved folds `3–4`.
- **4-window paper ablations:** Add `frozen-spatial + SlideCal` baseline (isolating end-to-end `DifferentiableSlideCal` training) and fix linear `SlideCal`'s `_scores_to_rates` `panel_r` quirk if reporting `panel_r` head-to-head.
- **0-shot SOTA track (`explore/v2/jepa/PLAN.md §8`):** `CGL-Linear` baseline + whole-slide global context token + unlabeled H&E Spatial JEPA pretraining.

---

## 4. Non-Negotiable Guardrails (`AGENTS.md`)

- **`GSE250346` is STRICTLY SEALED.** Never inspect, list, summarize, or mention it in board posts (outside `data`/`decision`).
- **Keep reserved folds `3–4` and held-out cohorts untouched** until Bowman explicitly approves a locked test.
- **Do NOT edit** `explore/v2/partition_f/`, `explore/v2/phase3_shootout/`, or frozen `explore/vm/` (signed code digests). Keep all work inside `explore/v2/jepa/`.
- **Investigate cloud read-only:** never create/stop/delete VMs, write/delete GCS, or modify IAM without Bowman's explicit yes.
- **Always run `python3 ~/morphot-board/board.py brief`** before launching new experiments.
