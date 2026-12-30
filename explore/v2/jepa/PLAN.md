# All-in-One Multimodal Spatial JEPA (SIGReg + SADL) Plan

**Goal:** Build and rigorously test a single, unified **Multimodal H&E + RNA Spatial JEPA** regularized with **SIGReg** (LeJEPA, Nov 2025) and **SADL** (*Supply And Demand Loss*, `arXiv:2611.21596`, Nov 2026) that handles **both**:
1. **Zero-RNA mode (0 windows):** Pure H&E → spatial gene composition prediction (competing directly with Phase 3 `ridge_centered_0.5` and `challenge_False_positive`).
2. **In-context calibration mode (1–4 windows):** Passing 1–4 measured wet-lab RNA windows as unmasked spatial RNA tokens into the *same* model (competing directly with **`SlideCal`**, which closes ~84% of the cross-study transfer gap with 4 windows).

---

## 1. Research Questions & Scoreboard

On a brand-new slide from a new study, current benchmarks define a **0% → 100% transfer-gap ladder**:

| Level | Method | Target-slide wet-lab RNA | Gap closed (reference) |
|---|---|---|---:|
| Baseline | Public ridge on frozen UNI2-h | None | 0% |
| Best pure-AI so far (H24) | End-to-end fine-tuned vision encoder | None | ~11% (89% left) |
| Random ROI | 4 random wet-lab windows + ridge | 4 windows | ~62% |
| **`SlideCal` (H22 / A2)** | **4 image-chosen windows + calibration** | **4 windows** | **~84%** |
| Ceiling | Same-slide oracle (opposite half) | Half the slide | 100% |

**Three questions this plan answers:**
1. **Zero-shot (0 windows):** How far up the transfer-gap ladder—and how much higher on composition `G_s` / `panel_r`—does an All-in-One Multimodal JEPA climb with **zero** target-slide RNA?
2. **In-context neural calibration (1–4 windows):** When given 1, 2, or 4 unmasked RNA windows (chosen via V-optimal design or random), does the same JEPA match or beat linear **`SlideCal`**?
3. **Does SIGReg + SADL actually help?** Does the JEPA + SIGReg + SADL objective beat the **exact same Spatial Transformer trained purely supervised**, and does SADL prevent silent encoder collapse compared to SIGReg alone?

**Non-negotiable scientific audit:** Every result must report **composition metrics** (`G_s`, `panel_r`) alongside **wrong-gene shuffle** and **H&E-density residualized `Δ_id,res`** to verify gains are gene-specific and not cell-density shortcuts.

---

## 2. Guardrails & Isolation Rules

Follow `AGENTS.md` and `DATA_STORAGE.md` strictly:
- **Isolated workspace:** Keep all new code, tests, configs, and reports inside `explore/v2/jepa/` (ideally on a dedicated Git branch).
- **Do not edit hash-locked files:** Never modify `explore/v2/partition_f/`, `explore/v2/phase3_shootout/`, or frozen `explore/vm/` files. Import or read them read-only.
- **Keep sealed cohorts sealed:** Never access counts or barcodes from **Partition F** (`GSE335979`, `GSE268014`), **`GSE250346`**, or un-frozen prospective staging cohorts.
- **Cloud discipline:** Build and verify locally on CPU + synthetic 2D slides first. Get explicit owner approval before launching any GCP VM (`morphot-jepa-*`, `us-central1`, ephemeral scratch SSD, auto-delete on stop) or writing to `gs://agrosbio-morphot-data/experiments/jepa/`.

---

## 3. Architecture: All-in-One Multimodal Spatial JEPA (No EMA Teacher)

### Inputs & Outputs (Per Slide with `N` Spots, `G` Shared Panel Genes)

| Tensor | Shape | Meaning |
|---|---|---|
| `X_img` | `(N, 1536)` | Frozen UNI2-h patch features (`features.npz["uni2h"]`) |
| `P` | `(N, 2)` | Physical 2D spot coordinates in **micrometers (µm)** (`obsm["spatial"] * mpp`) |
| `Y_comp` | `(N, G)` | **Composition-normalized RNA** (e.g., `log1p(1e4 * c / T_b)` centered or CLR — *never* raw unnormalized counts, to prevent density collapse in RNA latents) |
| `rna_mask` | `(N,)` `bool` | `True` = masked RNA spot to predict; `False` = visible RNA anchor spot (100% masked in 0-window mode; 85–95% masked in 1–4 window mode) |

**Outputs (per slide):**
- Predicted RNA composition logits `q_hat`: `(N, G)` (relative gene proportions via softmax)
- Predicted total RNA mass `m_hat`: `(N, 1)` (separate density branch, matching Phase 3 `Head`)
- Predicted counts `c_hat = m_hat * softmax(q_hat)`: `(N, G)`

### Model Components (`explore/v2/jepa/model.py`)

1. **H&E Spatial Encoder + Projector** ($H_{\text{img}} \to Z_{\text{img}}$):
   - Input linear projector `1536 → D` (`D = 512`) + LayerNorm.
   - **Backbone (`4` layers):** Local k-NN Spatial Transformer (`k = 32` neighbors within ~700 µm) with continuous 2D relative physical-distance bias `MLP(Δx, Δy, ‖Δ‖)` → produces encoder representation **`H_img` `(N, 512)`**.
   - **Projector:** 2-layer MLP + Norm → projected embedding **`Z_img` `(N, 512)`**.

2. **RNA Spatial Encoder + Projector** ($H_{\text{rna}} \to Z_{\text{rna}}$):
   - Encodes **composition-normalized RNA** `Y_comp (N, G)` → `D` (`D = 512`).
   - **Backbone (`2–4` layers):** Local k-NN Spatial Transformer over RNA tokens → produces encoder representation **`H_rna` `(N, 512)`**.
   - **Projector:** 2-layer MLP + Norm → projected target embedding **`Z_rna` `(N, 512)`**.
   - *No EMA copy or momentum schedule needed* — collapse is prevented mathematically by **SIGReg + SADL** below.

3. **Multimodal Spatial Predictor $g_\phi$:**
   - **2-layer Cross-Attention Spatial Transformer** (intentionally shallower than the encoders).
   - **Queries (for every masked RNA spot):** Learnable `[MASK_RNA]` token + `Z_img` at that spot + 2D Fourier positional encoding of `P`.
   - **Keys / Values (Local H&E + Global RNA Anchors):** Local k-NN tokens from visible H&E latents `Z_img` **PLUS global cross-attention over ALL unmasked RNA anchor tokens** on the slide—each paired with its own H&E embedding `anchor_a = MLP([Z_img_a, Z_rna_a])` (empty set in 0-window mode; the 1–4 measured windows in calibration mode). Global anchor attention lets a measured window on one half of the slide calibrate distant tissue on the opposite half, matching `SlideCal`.
   - **Output:** Predicted RNA latent **`Z_hat_rna` `(N_m, 512)`**.

4. **Two-Branch RNA Readout Head (Phase 3 Composition Design):**
   - **Composition branch:** `MLP(Z_hat_rna) → logits (N, G)` trained with Phase 3's multinomial composition loss + gene-correlation auxiliary loss (`explore/v2/phase3_shootout/models.py`).
   - **Separate Mass branch:** `MLP(Z_img) → total_mass (N, 1) > 0` predicting total spot RNA mass independently so gene composition stays decoupled from cell density.

---

## 4. Training Objective: JEPA + SIGReg + SADL

### A. Variable Multimodal Masking (Per Training Slide)
Sample one of two regimes per slide each step so one model natively learns both modes:
- **Zero-RNA Regime (50% of steps):** Mask **100%** of RNA spots (`rna_mask = all True`). Model must predict every spot's `Z_rna` purely from H&E spatial context `Z_img`.
- **In-Context `SlideCal` Regime (50% of steps):** Leave **1–4 contiguous spatial windows** (250–500 µm radius blocks, ~5–15% of spots) of RNA unmasked; mask the remaining ~85–95% of RNA spots. Model learns to adapt to a slide's shift using those anchor windows.
- *(Optional auxiliary H&E spatial masking: mask 15–25% of H&E blocks in 2–4 contiguous discs to strengthen visual tissue-architecture features.)*

### B. Anti-Collapse Regularization: SIGReg + SADL
Why both? **SIGReg** (LeJEPA, Balestriero & LeCun, Nov 2025) enforces an isotropic Gaussian $\mathcal{N}(0, I)$ distribution on projected latents $Z$ without an EMA teacher. **SADL** (*Supply And Demand Loss*, Sun et al., `arXiv:2611.21596`, Nov 2026) catches the failure mode where a normalized projector satisfies $D(Z)$ while the **encoder representation $H$ underneath quietly collapses**.

1. **Demand Regularizer $D(Z)$ — SIGReg (Epps–Pulley on Random 1D Slices):**
   - Draw $M$ random unit vectors $u_1, \dots, u_M \in \mathbb{R}^D$ ($M = 1024$).
   - Project batch latents $Z \in \mathbb{R}^{B \times D}$ onto 1D slices $s = Z U \in \mathbb{R}^{B \times M}$.
   - Compute the differentiable **Epps–Pulley** normality test statistic per slice against $\mathcal{N}(0, 1)$ and average across all $M$ slices.

2. **One-Sided Supply Constraint $S(H, \text{sg}(Z))$ — SADL (`arXiv:2611.21596`):**
   - **Demand capacity ($q$)** measured on the projected endpoint $Z$ (stop-gradient):
     $$q = \sqrt{q_{\text{reg}} \cdot q_{\text{exc}}}$$
     where $q_{\text{reg}}$ increases as the Demand Regularizer $D(Z)$ is satisfied, and $q_{\text{exc}}$ measures sample excitation (variation) in $Z$.
   - **Supply capacity ($k$)** measured on the pre-projector encoder representation $H$:
     $$k = \min(k_{\text{exc}},\, k_{\text{tr}})$$
     where $k_{\text{exc}}$ scores sample excitation (energy/spread of differences) in $H$, and $k_{\text{tr}}$ scores ridge-regularized canonical correlation transmission from $H$ to $Z$.
   - **One-sided hinge penalty (zero extra parameters; activates only when supply $k < q$):**
     $$S(H, \text{sg}(Z)) = \bigl[\log(q + \epsilon) - \log(k + \epsilon)\bigr]_+^2$$
   - *(Implementation note: verify exact scalar normalizations of `q_reg`, `q_exc`, `k_exc`, `k_tr` against the reference implementation `github.com/zju3dv/SADL` in Phase 0.)*

3. **Full Training Loss:**
   $$\mathcal{L} = \mathcal{L}_{\text{JEPA}}(\hat{Z}_{\text{rna}}, Z_{\text{rna}}) + \lambda_{\text{read}}\,\mathcal{L}_{\text{comp+mass}} + \lambda_D\bigl(D(Z_{\text{img}}) + D(Z_{\text{rna}})\bigr) + \lambda_S\bigl(S(H_{\text{img}}, \text{sg}(Z_{\text{img}})) + S(H_{\text{rna}}, \text{sg}(Z_{\text{rna}}))\bigr)$$
   - $\mathcal{L}_{\text{JEPA}}$: Smooth-L1 / MSE between predicted $\hat{Z}_{\text{rna}}$ and target $Z_{\text{rna}}$ on masked RNA spots (ablate joint gradients vs. `sg(Z_rna)` inside $\mathcal{L}_{\text{JEPA}}$, and joint training vs. 2-step JEPA-then-readout so the readout head cannot distort latent geometry).
   - $\mathcal{L}_{\text{comp+mass}}$: Multinomial composition loss + positive correlation auxiliary loss + separate mass loss (matching `phase3_shootout/models.py`), optionally annealed or warmed up after the latent space stabilizes.
   - **Always log collapse telemetry** on *both* $H$ and $Z$: per-dim std, effective rank (singular-value entropy), and SADL $(q, k)$ gap.

---

## 5. Starting Hyperparameters

| Group | Hyperparameter | Starting Value | Notes |
|---|---|---|---|
| **Architecture** | `d_model` | `512` | Shared latent dim for $H$ and $Z$ |
| | `img_enc_layers` / `rna_enc_layers` | `4` / `2` | 8 attention heads |
| | `pred_layers` | `2` | Shallow cross-attention predictor |
| | `k_neighbors` / `max_radius` | `32` / `700 µm` | $O(N \cdot k)$ local spatial attention |
| **Masking** | `p_zero_rna` | `0.50` | 50% pure zero-shot, 50% 1–4 window in-context |
| | `num_anchor_windows` | `1–4` (radius `250–500 µm`) | Mirrors physical `SlideCal` windows |
| **SIGReg + SADL** | `sigreg_slices` ($M$) | `1024` | Random unit directions per step |
| | `lambda_D` ($\lambda_D$) | `0.05–0.1` | SIGReg weight on $Z_{\text{img}}, Z_{\text{rna}}$ |
| | `lambda_S` ($\lambda_S$) | `0.1–1.0` | SADL one-sided weight on $H_{\text{img}}, H_{\text{rna}}$ |
| | `lambda_read` | `0.5–1.0` | Composition + mass readout weight |
| **Optimization** | `optimizer` / `wd` / `lr` | `AdamW`, `wd=0.05`, `lr=3e-4` | Cosine schedule, 10% linear warmup |
| | `epochs` / `batch_size` | `50–100` epochs / `4–8` slides | Fast iteration on 1× A100 |

---

## 6. Datasets & Mandatory Baselines (Unsealed Only)

### Why Start on Visium Phase 3 Dev Folds 0–2 First
- **Fixed shared gene panel:** All 381 deduplicated HEST human Visium sections share the exact Phase 3 panel (no cross-panel gene-ID mismatch on day 1).
- **Manageable slide size:** `N ≈ 500–4,000` spots per slide → fast local spatial transformer training on a single A100.
- **Direct apples-to-apples comparison:** Plugs straight into `phase3_shootout/metrics.py` (`G_s`, `panel_r`, `raw_r`) while **reserving folds 3–4** untouched until dev ablations lock.
- **Can test BOTH 0-window AND 4-window `SlideCal` on the exact same Visium slides** (using spatial half-splits + 200 µm guard band + 4 physical windows from the acquisition half).

### Secondary Extension (After Visium Dev Passes): Xenium (`SlideCal` 60 HEST Dev Sections)
- Restrict to shared genes across the 60 HEST Xenium dev sections (or add gene-ID token embeddings for variable panels) to measure directly on the ICML paper's 0% → 84% Xenium ladder.

### Mandatory Baselines & Ablations (All on Identical Splits)
1. **Phase 3 frozen baselines:** `ridge_centered_0.5` and `challenge_False_positive` on raw UNI2-h `X_img`.
2. **Naive k-NN spatial smoothing:** `[X_img, X_smooth]` (3-line spatial baseline—must beat this!).
3. **Purely supervised Spatial Transformer:** Exact same backbone & readout head, **without** JEPA/SIGReg/SADL (proves whether the JEPA objective itself improves cross-study generalization).
4. **SIGReg-only vs. SIGReg + SADL:** Directly tests whether SADL eliminates silent encoder collapse ($H$ effective rank & seed-to-seed variance).
5. **Two-stage H&E-only LeJEPA + `SlideCal`:** Checks whether joint H&E + RNA training beats keeping H&E pretraining separate.
6. **Linear `SlideCal` (1, 2, 4 windows):** Direct head-to-head against the multimodal JEPA's in-context 1, 2, and 4-window mode.
7. **Density & shuffle audit:** Wrong-gene shuffled `r` and H&E-density residualized `Δ_id,res` on every model.

---

## 7. Phased Roadmap

### Phase 0 — Local CPU Prototype & Unit Tests (No Cloud Spend)
Deliverables under `explore/v2/jepa/`:
- `losses.py` — `SIGRegLoss` (Epps–Pulley on $M$ random slices) + `SADLLoss` (reference-matched supply/demand geometry with $(q, k)$ logging) + Phase 3 composition/mass readout loss wrapper
- `masking.py` — physical-radius 2D spatial window sampler (0-window & 1–4 window regimes) + k-NN spatial graph builder
- `model.py` — `MultimodalSpatialJEPA` (H&E encoder, RNA encoder, cross-attention predictor, two-branch composition + mass head)
- `train.py` — deterministic training loop with collapse telemetry on both $H$ and $Z$
- `test_jepa.py` — CPU unit tests on synthetic 2D tissue grids (verifying: zero mask leakage, SADL activates when encoder artificially collapses and returns `0` when $k \ge q$, loss decreases, 0-window and 4-window forward passes both work, and synthetic neighborhood + 4-window calibration beats isolated-spot baselines)

**Gate 0:** All unit tests pass locally on CPU (`python -m unittest explore/v2/jepa/test_jepa.py`), and SADL measurably restores encoder rank in a deliberate collapse stress test.

### Phase 1 — Visium Dev Shootout (Phase 3 Folds 0–2, Zero-Window + 4-Window)
- Requires owner approval for 1× `a2-highgpu-1g` (A100 40 GB, ~1–3 hours total) streaming unsealed HEST dev cache from GCS.
- Train strictly inside each fold's training components (folds 0–2 only; folds 3–4 untouched).
- Run all 7 mandatory baselines/ablations above across 3 random seeds.

**Gate 1:** Beats raw UNI2-h, naive k-NN spatial smoothing, *and* purely supervised Spatial Transformer on `G_s` / `panel_r` (with positive `Δ_id,res`), with zero collapsed seeds.

### Phase 2 — `SlideCal` Head-to-Head (0, 1, 2, 4 Windows)
- Compare in-context Multimodal JEPA (0, 1, 2, 4 unmasked RNA windows) directly against linear `SlideCal` (1, 2, 4 windows) on the exact same spatial half-splits + 200 µm guard band.
- Test whether combining **V-optimal window picking** (using `Z_img`) + **Multimodal JEPA in-context readout** beats linear `SlideCal` or matches 4-window accuracy using only 1–2 windows.

### Phase 3 — Xenium Extension & Decision Gate (`explore/v2/jepa/REPORT.md`)
- Document all dev metrics, seed stability, collapse diagnostics ($(q, k)$, effective rank of $H$ and $Z$), ablations, and negative findings in `explore/v2/jepa/REPORT.md`.
- Only after owner review and protocol freeze would reserved folds (3–4) or any external test cohort ever be touched.

---

## 8. Next Goal (Queued After `jepa_cal_v4`): 0-Shot H&E → Spatial Transcriptomics SOTA

Once `jepa_cal_v4` (4-window calibration + `jepa_4win_own` across 3 seeds) finishes and is evaluated:

1. **Benchmark against the real 0-shot frontier (same dev folds 0–2):**
   - Implement **CGL-Linear** (*Component-Guided Loss*, Sep 2026) on UNI2-h alongside `public_ridge`, `smooth_ridge`, and `STPath` (where cached/available).
   - Score every 0-shot model on `G_s`, `G_const`, `ΔG_spatial`, `panel_r`, `comp_Δ_id`, and `shuf_r`.
2. **Whole-slide global context + multi-scale spatial encoder:**
   - Add a **slide-level global context token / pooled attention** alongside local k-NN attention (`k=32, ≤700 µm`) so the 0-shot model can infer organ/disease baseline (`G_const`) and regional tissue context (`ΔG_spatial`) simultaneously.
3. **Explicit CGL-style loss decomposition for 0-shot:**
   - Separate slide-mean composition loss from within-slide centered gene-contrast loss so capacity isn't wasted on global slide offsets.
4. **Unlabeled H&E Spatial JEPA pretraining (SIGReg + SADL):**
   - Test whether pretraining the multi-scale H&E Spatial Transformer on unlabeled pathology slides (zero RNA required) before fine-tuning on HEST Visium creates a decisive 0-shot margin over pure supervised training.
5. **Feed the stronger 0-shot prior back into `DifferentiableSlideCal`:**
   - Verify whether a SOTA 0-shot prior `q_0` further boosts 4-window `JEPA-Cal` as well.
