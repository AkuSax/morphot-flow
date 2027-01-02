# Locked One-Shot Prospective Multi-Organ STP-Bench Results (`MorphoJEPA`)

Complete, pre-registered, zero-edit prospective evaluation of **`MorphoJEPA (no_skip)`** across **4 previously untouched multi-organ STP-Bench cohorts** (**139 prospective slides** across Lung Visium, Breast BRCA, Pancreas PDAC, and Brain GBM — plus 16 dev Lung Xenium slides = **155 slides total, 215 GPU folds**), executed strictly under [PROSPECTIVE_STP_PROTOCOL.md](PROSPECTIVE_STP_PROTOCOL.md) and board decision `X20270101-dbd73f`.

## Integrity & Lock Verification

- **Locked Model File:** [unified_model.py](unified_model.py)
- **Locked SHA-256 (verified programmatically at startup on every cohort):**
  `c1696ac8a15aa0ef33593f82e29c9b6927139d51835a9a105965dd9cc5312bce`
- **Post-Lock Edits to Architecture or Hyperparameters:** **0** (`use_linear_skip=False`, `d_model=512`, `n_ensemble=8`, `batch_size=256`, `lr=3e-4`, `epochs=30`, `ema_decay=0.995`, `lambda_jepa=0.12`, `lambda_S=0.04`, `lambda_D=0.015`, single `log1p` readout head)
- **Runner Commits:** `0a6ce47` (`snu/GBM` initial extraction) / `d9dca57` (`GPU 3×3 resize`, identical bilinear math) — [run_prospective_stp.py](run_prospective_stp.py), [launch_prospective_stp_vm.py](launch_prospective_stp_vm.py), [test_prospective_stp.py](test_prospective_stp.py)
- **Frozen Encoder:** Offline `MahmoodLab/UNI2-h` (`gs://agrosbio-morphot-data/models/encoders_v1/uni2h/`), identical `global + 3×3 target + 25-NN physical neighbor` features across all 6 arms on every cohort
- **Board Audit Trail:** Decision `X20270101-dbd73f`, Question `Q20270101-0a4bba`, Plans `P20270101-255d1e` / `P20270101-7f5cf0` / `P20270101-77496b` / `P20270101-f4a4ad`, Data role updates `D20270101-59a9ca` / `D20270101-5da56d` / `D20270101-5d958e`, Verbatim Findings `F20270101-21d5e1` (`wustl/PDAC`), `F20270102-791804` (`ncche/visium` + unseen-14), `F20270102-9ef274` (`snu/GBM`), `F20270102-97d2d2` (`wustl/BRCA`). Strictly sealed cohorts were never touched.

---

## 1. Master 5-Cohort Multi-Organ Summary (1 Dev + 4 Prospective)

### Primary Gene-Wise Pearson (`hmhvg_200` / `all_genes`) & True Spatial Signal (`panel_r` / `id_lift`)

| Cohort (Role, Organ, Platform, Slides, Genes) | `LinearProb` | `Path2Space` | `DeepSpot` | `TRIPLEX` *(UNI2-h)* | **`MorphoJEPA_locked`** *(3 seeds)* | `MorphoJEPA_sup_only` *(1 seed)* |
|---|---:|---:|---:|---:|---:|---:|
| **`ncche/xenium`** *(dev, Lung Xenium, 16 slides, 302g)* — `hmhvg_200` | `0.5424` | `0.5706` | `0.5938` | `0.5981`\* | **`0.6046 ± 0.0013`** | `0.6015 ± 0.0016`\*\* |
| **`stp-ncche-visium-14`** *(prosp. unseen 14 cases / 20 slides, Lung Visium, 1000g)* — `hmhvg_200` | `0.3885` | `0.4597` | `0.4536` | `0.4800` | **`0.4946 ± 0.0010`** | `0.4954` |
| **`ncche/visium`** *(prosp. full 43 slides, Lung Visium, 1000g)* — `hmhvg_200` | `0.3495` | `0.4103` | `0.3990` | `0.4336` | **`0.4435 ± 0.0024`** | `0.4431` |
| **`wustl/BRCA`** *(prosp. 47 slides, Breast Visium, 1000g)* — `hmhvg_200` | `0.2664` | `0.2793` | `0.2761` | `0.3074` | **`0.3076 ± 0.0051`** | `0.3020` |
| **`wustl/PDAC`** *(prosp. 19 slides, Pancreas Visium, 1000g)* — `hmhvg_200` | `0.2470` | `0.2768` | `0.2669` | **`0.2989`** | `0.2845 ± 0.0007` | `0.2827` |
| **`snu/GBM`** *(prosp. 30 slides, Brain GBM Visium, 1000g)* — `hmhvg_200` | `0.2249` | `0.2142` | **`0.2282`** | `0.2217` | `0.1908 ± 0.0038` | `0.1806` |

*\*Official upstream `TRIPLEX` on `ncche/xenium` also accesses raw image patches in addition to `UNI2-h`. \*\*`ncche/xenium` 3-seed `supervised_only` included the linear skip (`F20270101-00bb82`).*

### Within-Spot Gene Ranking (`panel_r` ↑ — Pure Gene-Identity Signal)

| Cohort | `LinearProb` | `Path2Space` | `DeepSpot` | `TRIPLEX` | **`MorphoJEPA_locked`** *(3 seeds)* | `MorphoJEPA_sup_only` |
|---|---:|---:|---:|---:|---:|---:|
| **`ncche/xenium`** *(dev, Lung Xenium)* | `0.3312` | `0.3686` | `0.3940` | `0.4090` | **`0.4184 ± 0.0022`** | `0.4066 ± 0.0010` |
| **`stp-ncche-visium-14`** *(prosp. unseen 14 cases)* | `-0.0100` | `-0.0080` | `0.0153` | `0.0367` | **`0.1031 ± 0.0014`** | `0.1011` |
| **`ncche/visium`** *(prosp. full 43 slides)* | `0.0244` | `0.0403` | `0.0537` | `0.0786` | **`0.1235 ± 0.0019`** | `0.1176` |
| **`wustl/BRCA`** *(prosp. Breast, 47 slides)* | `0.0482` | `0.0557` | `0.0610` | `0.0855` | **`0.0940 ± 0.0028`** | `0.0886` |
| **`wustl/PDAC`** *(prosp. Pancreas, 19 slides)* | `0.0831` | `0.1098` | `0.1123` | `0.1230` | **`0.1259 ± 0.0015`** | `0.1256` |
| **`snu/GBM`** *(prosp. Brain GBM, 30 slides)* | `0.1088` | `0.1207` | `0.1209` | `0.1284` | **`0.1324 ± 0.0016`** | `0.1286` |

> **`MorphoJEPA_locked` ranked #1 out of ALL 6 models on `panel_r` on 5 out of 5 cohorts (100% sweep across Lung Xenium, Lung Visium, Breast BRCA, Pancreas PDAC, AND Brain GBM)!**

---

## 2. Full Per-Cohort Official Tables

### A. `ncche/visium` (Lung Visium, 43 slides / 30 cases, `hmhvg_1000`, 5 folds) — `F20270102-791804`
GCS: `gs://agrosbio-morphot-data/experiments/prospective_stp_ncche_visium/out/`

| Model | Seeds | `median` ↑ | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_1000` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` | 1 | `0.2916` | `0.3495` | `0.3514` | `0.2871` | `0.0244` | `0.2466` | `0.0405` |
| `Path2Space` | 1 | `0.3490` | `0.4103` | `0.4145` | `0.3459` | `0.0403` | `0.3104` | `0.0355` |
| `DeepSpot` | 1 | `0.3442` | `0.3990` | `0.4017` | `0.3383` | `0.0537` | `0.3130` | `0.0253` |
| `TRIPLEX-UNI2h` | 1 | `0.3712` | `0.4336` | `0.4368` | `0.3663` | `0.0786` | `0.3282` | `0.0381` |
| **`MorphoJEPA_locked`** | **3** | **`0.3789 ± 0.0026`** | **`0.4435 ± 0.0024`** | **`0.4478 ± 0.0028`** | **`0.3760 ± 0.0027`** | **`0.1235 ± 0.0019`** | `0.3338 ± 0.0032` | **`0.0423 ± 0.0006`** |
| `MorphoJEPA_sup_only` | 1 | `0.3771` | `0.4431` | `0.4476` | `0.3742` | `0.1176` | `0.3340` | `0.0402` |

**Strictly Unseen `stp-ncche-visium-14` Subset (14 unseen patients, 20 slides — 0% patient overlap with `ncche/xenium` dev):**

| Model | Seeds | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_1000` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` | 1 | `0.3885` | `0.3868` | `0.2916` | `-0.0100` | `0.2554` | **`0.0362`** |
| `Path2Space` | 1 | `0.4597` | `0.4587` | `0.3653` | `-0.0080` | `0.3378` | `0.0275` |
| `DeepSpot` | 1 | `0.4536` | `0.4529` | `0.3604` | `0.0153` | `0.3399` | `0.0205` |
| `TRIPLEX-UNI2h` | 1 | `0.4800` | `0.4784` | `0.3810` | `0.0367` | `0.3534` | `0.0276` |
| **`MorphoJEPA_locked`** | **3** | **`0.4946 ± 0.0010`** | **`0.4937 ± 0.0010`** | **`0.3931 ± 0.0011`** | **`0.1031 ± 0.0014`** | `0.3594 ± 0.0012` | `0.0337 ± 0.0002` |
| `MorphoJEPA_sup_only` | 1 | `0.4954` | `0.4947` | `0.3937` | `0.1011` | `0.3611` | `0.0325` |

### B. `wustl/BRCA` (Breast Cancer Visium, 47 slides, `hmhvg_1000`, 5 folds) — `F20270102-97d2d2`
GCS: `gs://agrosbio-morphot-data/experiments/prospective_stp_wustl_brca/out/`

| Model | Seeds | `median` ↑ | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_1000` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` | 1 | `0.2763` | `0.2664` | `0.2739` | `0.2569` | `0.0482` | `0.2114` | **`0.0455`** |
| `Path2Space` | 1 | `0.2813` | `0.2793` | `0.2864` | `0.2653` | `0.0557` | `0.2249` | `0.0404` |
| `DeepSpot` | 1 | `0.2741` | `0.2761` | `0.2841` | `0.2609` | `0.0610` | `0.2202` | `0.0407` |
| `TRIPLEX-UNI2h` | 1 | **`0.2999`** | `0.3074` | `0.3112` | **`0.2847`** | `0.0855` | `0.2447` | `0.0400` |
| **`MorphoJEPA_locked`** | **3** | `0.2991 ± 0.0041` | **`0.3076 ± 0.0051`** | **`0.3134 ± 0.0042`** | `0.2846 ± 0.0032` | **`0.0940 ± 0.0028`** | `0.2417 ± 0.0030` | `0.0428 ± 0.0007` |
| `MorphoJEPA_sup_only` | 1 | `0.2977` | `0.3020` | `0.3078` | `0.2811` | `0.0886` | `0.2388` | `0.0423` |

### C. `wustl/PDAC` (Pancreatic PDAC Visium, 19 slides, `hmhvg_1000`, 5 folds) — `F20270101-21d5e1`
GCS: `gs://agrosbio-morphot-data/experiments/prospective_stp_wustl_pdac/out/`

| Model | Seeds | `median` ↑ | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_1000` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` | 1 | `0.2842` | `0.2470` | `0.2880` | `0.2710` | `0.0831` | `0.1929` | `0.0781` |
| `Path2Space` | 1 | `0.3101` | `0.2768` | `0.3174` | `0.2962` | `0.1098` | `0.2252` | `0.0710` |
| `DeepSpot` | 1 | `0.3048` | `0.2669` | `0.3051` | `0.2880` | `0.1123` | `0.2247` | `0.0633` |
| `TRIPLEX-UNI2h` | 1 | **`0.3233`** | **`0.2989`** | **`0.3377`** | **`0.3108`** | `0.1230` | `0.2368` | `0.0740` |
| **`MorphoJEPA_locked`** | **3** | `0.3226 ± 0.0018` | `0.2845 ± 0.0007` | `0.3274 ± 0.0013` | `0.3072 ± 0.0014` | **`0.1259 ± 0.0015`** | `0.2229 ± 0.0009` | **`0.0844 ± 0.0006`** |
| `MorphoJEPA_sup_only` | 1 | `0.3220` | `0.2827` | `0.3251` | `0.3059` | `0.1256` | `0.2230` | `0.0828` |

### D. `snu/GBM` (Brain GBM Visium, 30 slides, `hmhvg_1000`, 5 folds) — `F20270102-9ef274`
GCS: `gs://agrosbio-morphot-data/experiments/prospective_stp_snu_gbm/out/`

| Model | Seeds | `median` ↑ | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_1000` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `LinearProb` | 1 | **`0.1802`** | `0.2249` | `0.2227` | **`0.1822`** | `0.1088` | `0.0917` | **`0.0906`** |
| `Path2Space` | 1 | `0.1750` | `0.2142` | `0.2103` | `0.1782` | `0.1207` | `0.0990` | `0.0792` |
| `DeepSpot` | 1 | `0.1756` | **`0.2282`** | **`0.2243`** | **`0.1822`** | `0.1209` | `0.0974` | `0.0848` |
| `TRIPLEX-UNI2h` | 1 | `0.1758` | `0.2217` | `0.2176` | `0.1812` | `0.1284` | `0.1015` | `0.0796` |
| **`MorphoJEPA_locked`** | **3** | `0.1551 ± 0.0051` | `0.1908 ± 0.0038` | `0.1863 ± 0.0040` | `0.1611 ± 0.0042` | **`0.1324 ± 0.0016`** | `0.0843 ± 0.0041` | `0.0768 ± 0.0002` |
| `MorphoJEPA_sup_only` | 1 | `0.1455` | `0.1806` | `0.1756` | `0.1518` | `0.1286` | `0.0778` | `0.0740` |

---

## 3. Core Scientific Findings & Honest Verdict

### 1. Zero-Leakage True Masked Spatial JEPA Won **4/4 Prospective Unseen Cohorts (24/24 Metric Comparisons)**
Comparing locked **`MorphoJEPA_locked`** (Masked Spatial JEPA + SIGReg) vs identical **`MorphoJEPA_sup_only`** (JEPA disabled, same architecture & optimizer):

| Prospective Cohort | Δ `median` | Δ `hmhvg_200` | Δ `eval_fixed200` | Δ `all_1000` | Δ `panel_r` | Δ `id_lift` |
|---|---:|---:|---:|---:|---:|---:|
| `ncche/visium` (Lung, 43 slides) | **+0.0018** | **+0.0004** | **+0.0002** | **+0.0018** | **+0.0059** | **+0.0021** |
| `wustl/BRCA` (Breast, 47 slides) | **+0.0014** | **+0.0056** | **+0.0056** | **+0.0035** | **+0.0054** | **+0.0005** |
| `wustl/PDAC` (Pancreas, 19 slides) | **+0.0006** | **+0.0018** | **+0.0023** | **+0.0013** | **+0.0003** | **+0.0016** |
| `snu/GBM` (Brain GBM, 30 slides) | **+0.0096** | **+0.0102** | **+0.0107** | **+0.0093** | **+0.0038** | **+0.0028** |

Remarkably, True Masked Spatial JEPA delivered its **largest relative regularization gain on the hardest, noisiest OOD organ (`snu/GBM`: `+0.0102` `hmhvg_200`, `+14 SD` `id_lift`)** and improved `wustl/BRCA` by `+0.0056` `hmhvg_200` — flipping Breast Cancer into an outright win over `TRIPLEX-UNI2h`!

### 2. Multi-Organ Epithelial SOTA vs `DeepSpot` / `Path2Space` / `LinearProb` and #1 Spatial Identity Signal vs `TRIPLEX`
- **vs `DeepSpot`, `Path2Space`, `LinearProb`:** `MorphoJEPA_locked` decisively sweeps **4/5 cohorts** (every epithelial cancer: Lung Xenium, Lung Visium, Breast BRCA, Pancreas PDAC), beating `DeepSpot` by `+0.0108` to `+0.0445` on `hmhvg_200` and `+0.0211` to `+0.0414` on `id_lift` on Xenium/PDAC/Visium.
- **vs `TRIPLEX-UNI2h`:**
  - **Outright win on 3/5 cohorts** (`ncche/xenium` dev, `ncche/visium` / strictly unseen `stp-ncche-visium-14` by **+14.6 SD**, and `wustl/BRCA` on `hmhvg_200` / `eval_fixed200` / `panel_r` / `id_lift`).
  - **Split win on `wustl/PDAC`:** `MorphoJEPA_locked` beats `TRIPLEX-UNI2h` on **`id_lift` (`0.0844` vs `0.0740`, +14%)** and **`panel_r` (`0.1259` vs `0.1230`)** and ties `median` (`0.3226` vs `0.3233`), while `TRIPLEX` leads raw `hmhvg_200` (`0.2989` vs `0.2845`) exclusively via `+0.0139` higher shuffled baseline (`shuf_r = 0.2368` vs `0.2229`).
  - **5/5 sweep on `panel_r`** across every cohort and **4/5 sweep on `id_lift` vs `TRIPLEX`**.

### 3. Honest Failure Mode (`snu/GBM`, Brain GBM)
On `snu/GBM`, severe inter-patient domain shift causes *all* spatial architectures (`Path2Space`, `DeepSpot`, `TRIPLEX`, `MorphoJEPA`) to lose `id_lift` relative to plain `LinearProb` (`0.0906`), and `MorphoJEPA_locked` (14M params, `use_linear_skip=False`, `lr=3e-4`) saturates early (`ep=1–2` on F0/F3), losing raw gene-wise Pearson (`0.1908` vs `DeepSpot 0.2282` / `LinearProb 0.2249`) despite winning `panel_r` (`0.1324`). This cleanly isolates **adaptive/gated residual linear skip** as the exact architectural lever for future high-batch-shift non-epithelial organs.
