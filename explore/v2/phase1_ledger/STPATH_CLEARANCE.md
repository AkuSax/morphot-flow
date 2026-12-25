# Part A — STPath Provenance Clearance, Inference Contract & Model Audit

**As of:** 2026-12-24  
**Policy:** Metadata only. No weights downloaded, no count matrices opened, no VMs started, no commits, and **zero access to sealed `GSE250346` data** (metadata string match on CSV rows only).  
**Machine-readable twin:** [`stpath_overlap_ledger.json`](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/explore/v2/phase1_ledger/stpath_overlap_ledger.json) (rebuilt by [`build_stpath_ledger.py`](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/explore/v2/phase1_ledger/build_stpath_ledger.py)).

---

## 1. Executive Verdict

1. **STPath (`Graph-and-Geometric-Learning/STPath`, `tlhuang/STPath` `stfm.pth`):**
   - **CLEARED for all 8/8 P1 external Xenium studies (`PROVEN_DISJOINT`)** and **1/3 P2 cohorts (`GSE359140`, `PROVEN_DISJOINT`)**.
   - **2/3 P2 cohorts are `NO_MATCHING_IDENTIFIER_FOUND` (not strictly temporally proven disjoint):**
     - `GSE273378` (Lung FFPE): **Publicly released `2026-01-26`** (nearly 12 months *after* `stfm.pth` training timestamp `2025-02-02` and 7 months after HF upload `2025-06-14`), but GEO `submission_date` was `2024-07-29`. Zero ID/title/author matches in HEST v1.1.0, HEST v1.3.0, or STImage-1K4M (and `Burks` in `stimage/bib.txt` is *Jared K. Burks*, not *Eric Burks*). Practically clean for zero-shot evaluation, labeled strictly `NO_MATCHING_IDENTIFIER_FOUND` under the submission-date rule.
     - `Zenodo:24721402` (Liver Visium HD v10, `2026-12-01`): Concept DOI `14276368` has **v1.0 (`14276369`) published `2024-12-10`**, *before* STPath's `2025-02-02` checkpoint. Zero ID/title/author matches in HEST v1.1.0/v1.3.0 or STImage-1K4M, and STImage-1K4M contains only **2 human Visium HD slides** (`Human_Colon_10X_03252024_VisiumHD`, `Human_Lung_10X_03292024_VisiumHD` — **0 Liver**). Still classified `NO_MATCHING_IDENTIFIER_FOUND` (keep separate/flagged if used in strict clean comparisons).
   - **Backbone access:** `tlhuang/STPath` (`stfm.pth`, 196,728,540 bytes) is **ungated (`gated=False`)**, but **license is unstated** (do not redistribute weights). It **requires `prov-gigapath/prov-gigapath` (1536-d)**, which is **`gated="auto"`** on HuggingFace (accept terms with HF token → instant automated approval; `cardData.license = apache-2.0`).
   - **Patch constraint:** Do **NOT** feed our archived `56 µm` Xenium crops (`x56`) to GigaPath/STPath. HEST patches used to pretrain STPath are **`224×224 px` at `0.50 µm/px` (`112 µm` FOV)**; extracting GigaPath on `56 µm` crops cannot recover `112 µm` context.
2. **DeepSpot-M (`ratschlab/DeepSpotM`):** **DEFER / DROP** for Phase 1–2 (`gated="manual"` on HF; unpublished 15-cohort training manifest prevents provenance clearance).
3. **BLEEP (`bowang-lab/BLEEP`, Apache-2.0):** **APPROVED as controlled reimplementation** on frozen `UNI2-h` (1536-d) embeddings + cosine kNN regression control, strictly trained/banked on approved HEST-1k source donors.
4. **3-Encoder HF Availability:** `facebook/dinov2-base` (**ungated**), `owkin/phikon` (**ungated**), `MahmoodLab/UNI2-h` (**`gated="auto"`**, already cached in GCS), plus `prov-gigapath/prov-gigapath` (**`gated="auto"`**, needed for STPath).

---

## 2. Verified Corpus Cutoffs & Training Composition

| Artifact | Key Date | Details |
|---|---|---|
| `jiawennnn/STimage-1K4M` main upload | `2024-08-23` | 1,149 slides total; **672 human** in `meta_all_gene02122025.csv`: **531 Visium, 139 ST, 2 VisiumHD, 0 Xenium**. Max GSE = `GSE259363`. `bib.txt`: 104 entries, years **2016–2024** (0 entries from 2025–2026). |
| `STimage-1K4M` typo fix | `2025-02-12` | Only 1 row changed vs `meta_all_gene.csv`: `Human_Brain+Kidney_10X_02212023_Visium` (`human` → `mouse`). |
| `STimage-1K4M` later commit | `2026-06-02` | `Upload 12 files` — post-dates `stfm.pth` by >15 months; cannot be inside `stfm.pth`. |
| `STPath` checkpoint run (`stpath_model_model.py`) | **`2025-02-02`** | `hest_stimagev3_gigapath_spatial_transformer::25-02-02-18-54-30` (trained on human `HEST_v1_1_0.csv` minus HEST-Bench + human `STimage-1K4M` `meta_all_gene.csv` minus 282 overlap / anno eval IDs). |
| `tlhuang/STPath` HF upload (`stfm.pth`) | `2025-06-14` | 196,728,540 bytes (`gated=False`, no license file). Latest GH commit: `2025-07-27`. |
| `STPath` exclusion files (`utils_data/*.json`) | — | `stimage_overlap_samples.json`: 282 IDs / 18 publications; `hest_anno_samples.json`: 27 IDs; `stimage_cancer_annos_eval.json`: 59 IDs; `stimage_domain_annos_eval.json`: 12 IDs. |

---

## 3. Dated Overlap Ledger (P1 + P2 + Sealed `GSE250346`)

Classification rules:
- **`PROVEN_DISJOINT`**: Zero identifier/title/author/DOI/PMID/GSM match in HEST v1.1.0, HEST v1.3.0, and STImage-1K4M **AND** both `submission_date` (when present) and `earliest_public_date` are strictly after `2025-02-12` (covering STPath checkpoint `2025-02-02` and STImage typo fix `2025-02-12`).
- **`NO_MATCHING_IDENTIFIER_FOUND`**: Zero match found, **but** submission date or an earlier concept-DOI version predates `2025-02-12`.
- **`UNRESOLVED_OR_EXCLUDED`**: Identifier match present or corpus manifest unverified/sealed.

| Cohort | Study ID (Siblings) | Modality | Submission | Earliest Public | HEST v1.1 / v1.3 Hits | STImage ID Hits | STImage Author Notes | Verdict |
|---|---|---|---:|---:|---:|---:|---|---|
| **P1** | `GSE351850` (`GSE350571`, `GSE351843`, `GSE351849`, `S-BIAD3080`) | Xenium (+ Visium/HD) | `2026-10-22` | `2026-11-03` | `0 / 0` | `0` | `Swarbrick` in `bib.txt` = unrelated 2021 Wu et al. paper | **`PROVEN_DISJOINT`** |
| **P1** | `GSE311609` | Xenium | `2025-11-26` | `2026-03-27` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P1** | `GSE349917` | Xenium | `2026-10-07` | `2026-11-23` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P1** | `GSE312932` | Xenium | `2025-12-08` | `2025-12-12` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P1** | `GSE335962` (`GSE335963`) | Xenium | `2026-06-19` | `2026-08-13` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P1** | `GSE300147` | Xenium | `2025-06-18` | `2025-08-06` | `0 / 0` | `0` | `Hudson` in `bib.txt` = unrelated 2022 `Hudson2022-mz` | **`PROVEN_DISJOINT`** |
| **P1** | `Zenodo:15789780` (concept `15746500`) | Xenium | — | `2025-06-26` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P1** | `Zenodo:17508360` (concept `17508359`) | Xenium | — | `2025-11-02` | `0 / 0` | `0` | `Zhang` = 5 unrelated coauthors in `bib.txt` | **`PROVEN_DISJOINT`** |
| **P2** | `GSE273378` (`GSE273528`, `Zenodo:21842070`) | Visium FFPE | `2024-07-29` | `2026-01-26` | `0 / 0` | `0` | `Burks` in `bib.txt` = *Jared K. Burks* (PDAC), not *Eric Burks* | **`NO_MATCHING_IDENTIFIER_FOUND`** *(public release 2026-01-26 is post-cutoff)* |
| **P2** | `GSE359140` (SIMPlex) | Visium + Visium HD | `2026-12-10` | `2026-12-15` | `0 / 0` | `0` | none | **`PROVEN_DISJOINT`** |
| **P2** | `Zenodo:24721402` (v10; concept `14276368`) | Visium HD | — | `2024-12-10` (v1.0) | `0 / 0` | `0` | none; STImage has 0 Liver VisiumHD (only Colon & Lung 10x demos) | **`NO_MATCHING_IDENTIFIER_FOUND`** *(v10 is `2026-12-01`, v1.0 predates cutoff)* |
| **SEALED** | `GSE250346` (metadata string check only) | Xenium Lung | — | — | **`20 / 20`** | `0` | In HEST v1.1.0 & MoLF train/val (19/20) | **`UNRESOLVED_OR_EXCLUDED` (SEALED)** |

*Additional modality note:* STImage-1K4M contains **0 Xenium slides**, so Xenium studies (`8/8` P1) cannot overlap STImage-1K4M at the assay level either. Title Jaccard checks are recorded per study in `stpath_overlap_ledger.json`. None of the 11 P1/P2 studies are 10x vendor demos.

---

## 4. STPath Exact Inference Contract & Pitfalls

Verified from cached source files in [`ref/stpath/`](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/explore/v2/phase1_ledger/ref/stpath/):

- **Checkpoint:** `tlhuang/STPath` → `stfm.pth` (`196,728,540` bytes, `gated=False`, license unstated).
- **Required visual backbone:** `prov-gigapath/prov-gigapath` tile encoder (`vit_giant_patch14_dinov2`, `img_size=224`, `patch_size=16`, **`embed_dim=1536`**, ImageNet mean/std). HF status: **`gated="auto"`** (`cardData.license=apache-2.0`).
- **Physical patch field:**
  - **HEST preprocessing** (`stpath_app_preprocess_hest.py`): reads pre-cut HEST `patches/{sample_id}.h5` (`224×224 px` at `0.50 µm/px` = **`112 µm` FOV**).
  - **STImage-1K4M preprocessing** (`stpath_app_preprocess_stimage_1k4m.py`): crops `(xaxis-r, yaxis-r, xaxis+r, yaxis+r)` around spot radius `r`, resizes to `224×224`, `CenterCrop(224)`, ImageNet norm.
  - **Implication:** Our archived `56 µm` crops cannot recover `112 µm` context. Extract GigaPath on `112 µm` patches from full-resolution WSIs.
- **Coordinate scaling (`rescale_coords` in `stpath_data_dataset.py`):**
  - `(coords - min) / (max - min) * 100`.
  - **Anisotropic pitfall:** Scales x and y **independently** to `[0, 100]`, stretching rectangular tissue into a square. Keep this exact transform for checkpoint fidelity (matches training `STData.__init__`).
- **Supported tokens (`stpath_utils_constants.py`):**
  - **Platform (`tech_voc`, 5 tokens):** `["<pad>", "Spatial Transcriptomics", "Visium", "Xenium", "Visium HD"]` (note: passing `None` uses `<pad>` token ID 0).
  - **Organ (`organ_voc`, 25 tokens):** `["<pad>", "<mask>", "<unk>", "Spinal cord", "Brain", "Breast", "Bowel", "Skin", "Heart", "Kidney", "Prostate", "Lung", "Liver", "Uterus", "Bone", "Muscle", "Eye", "Pancreas", "Mouth", "Ovary", "Glioma", "Glioblastoma", "Stomach", "Colon", "Others"]`.
  - **Case bug:** `organ_align_mapping` maps capitalized `"Ovary" -> "Others"` while lowercase `"ovary" -> "Ovary"`. Passing `organ_type="Others"` (default when `None`) avoids unknown-key lookup errors.
- **Training normalization & output scale:**
  - `stpath_app_pretrain_train.py` uses `normalize_method="log1pv2"` = `sc.pp.filter_genes(min_counts=3)` then **`sc.pp.log1p(raw counts)`** (NOT CP10K!).
  - Linear head outputs unconstrained real values trained with `MSELoss` against `log1p(raw counts)`.
- **Zero-context vs. In-context RNA modes (`stpath_app_pipeline_inference.py`):**
  - **Zero-context (`context_gene_exps=None`):** All spots receive `mask_token` (index 1). Pure image + coords + metadata prediction.
  - **In-context:** `STPathInference.inference()` calls **`self._log1p(context_gene_exps)` internally**. Always pass **raw integer counts** (never pre-log1p!), otherwise counts are double-log-transformed!
- **Gene vocabulary (`utils_data_symbol2ensembl.json`):**
  - **138,560 symbols → 38,982 unique Ensembl IDs → `n_tokens = 38,984`** (indices `0=<pad>`, `1=<mask>`).
  - **Silent-drop bug:** `symbol2id()` performs **exact-case** lookup and prints a warning without aligning `save_gene_names` length.

| Gene List | Total | Exact Hit | Case-Insensitive Hit | Unique Ensembl | Missing / Notes |
|---|---:|---:|---:|---:|---|
| MoLF (`molf_genes.yaml`) | 1,386 | **1,386 (100%)** | 1,386 | 1,386 | 0 collisions |
| P1 external union (`gene_overlap.json`) | 5,704 | **5,555 (97.39%)** | 5,555 | 5,554 | 149 missed (mostly TCR clonotypes like `*_TRA`/`*_TRB`); 1 collision |
| P1 external 18-gene core | 18 | **18 (100%)** | 18 | 18 | 0 missed |
| P1 external ∩ MoLF | 1,216 | **1,216 (100%)** | 1,216 | 1,216 | 0 collisions |
| HEST 60 union | 6,008 | **5,994 (99.77%)** | 5,994 | 5,991 | 14 missed (viral/variant/clonotype probes); 3 collisions |
| **P2 `L` `g*`** | 1,357 | 1,355 | **1,357 (100%)** | 1,357 | Exact-case misses `C11ORF96`, `C1ORF43` (normalize ORF case!) |
| **P2 `B-V` / `B-HD` / `H` `g*`** | 1,364 | 1,362 | **1,364 (100%)** | 1,364 | Exact-case misses `C11ORF96`, `C1ORF43` (normalize ORF case!) |

---

## 5. DeepSpot-M & BLEEP Audit

### DeepSpot-M (`ratschlab/DeepSpotM`)
- **HF gating:** **`gated="manual"`** (requires eligibility declaration + manual approval); weights license **`CC-BY-NC-SA-4.0`**, code `PolyForm Noncommercial 1.0.0`.
- **Backbone:** `kaiko-ai/midnight` (`gated=False`, MIT, `dinov2-giant` 1536-d, bundled config offline).
- **Training cohorts:** Preprint (`medRxiv 2026.06.19.26356060`) describes **15 10x Visium datasets across 14 cancer types (>1.14M spots)**. Exact 15-cohort accession manifest is **not** published in the GitHub repo or public HF model card. Output is `log1p-CPM` across ~19k genes.
- **Verdict:** **Drop / defer** for Phase 1–2 (manual gating + unverified 15-cohort manifest cannot pass clearance within 48h).

### BLEEP (`bowang-lab/BLEEP`, Apache-2.0, last pushed `2024-10-22`)
- **Upstream architecture:** Bi-modal CLIP-style model with two residual `ProjectionHead(in_dim → 256)` MLPs (`Linear → GELU → Linear → Dropout(0.1) + residual → LayerNorm`). Soft symmetric target: `softmax(((img@img.T + spot@spot.T)/2) / tau)` with symmetric cross-entropy loss. Retrieval: L2-normalized dot similarity, top-`k=50` average (or `exp(-MSE)` weighted average) over training spot expression bank.
- **Upstream bugs to fix in reimplementation:**
  1. `models.py:74` (`CLIPModel_ViT`, etc.) **multiplies** by `temperature` in targets instead of dividing (`models.py:37` divides).
  2. `dataset.py:62` calls `image.permute(2,0,1)` after `TF.to_tensor`, which is already CHW.
- **Clean controlled reimplementation recipe (Phase 2):**
  - Replace image CNN with frozen **`UNI2-h` (1536-d)** embeddings → `ProjectionHead(1536 → 256, dropout=0.1, LayerNorm)`.
  - Spot branch: training-fold standardized `log1p` (and matched `CP10K`) target → `ProjectionHead(G → 256)`.
  - Symmetric soft-target cross-entropy with consistent `/tau` scaling (`tau` tuned on held-out dev studies), AdamW (`lr=1e-3`, `wd=1e-3`).
  - Retrieval bank strictly from **approved HEST-1k source donors only**; report `top-k=50` mean plus `k` sensitivity and include a **simple cosine kNN regression control** directly on frozen `UNI2-h` features (no learned projection).

---

## 6. Encoder HuggingFace API Gating Status

| Encoder / Model | HF Repo ID | `gated` | License (`cardData`) | Notes |
|---|---|---:|---|---|
| DINOv2 ViT-B/14 | `facebook/dinov2-base` | `False` (public) | `apache-2.0` | Ready immediately |
| Phikon ViT-B | `owkin/phikon` | `False` (public) | `other` (check OWKIN terms) | Ready immediately |
| UNI2-h | `MahmoodLab/UNI2-h` | **`auto`** | `cc-by-nc-nd-4.0` | Already cached in GCS |
| Prov-GigaPath | `prov-gigapath/prov-gigapath` | **`auto`** | `apache-2.0` | Instant automated approval; needed for STPath |
| Midnight | `kaiko-ai/midnight` | `False` (public) | `mit` | DeepSpot-M backbone (public) |
| STPath | `tlhuang/STPath` | `False` (public) | unstated (`None`) | `stfm.pth` 196.7 MB; do not redistribute |
| DeepSpot-M | `ratschlab/DeepSpotM` | **`manual`** | `cc-by-nc-sa-4.0` | Requires manual approval; defer |
