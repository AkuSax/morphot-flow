# Zero-Shot H&E-to-Spatial-Transcriptomics: Field Landscape, Labs, and SOTA

*Last updated: December 31, 2026*

## 1. What "Zero-Shot" Means in This Field

In H&E-to-spatial-transcriptomics (ST) prediction, "zero-shot" is used in three distinct ways:

1. **Zero-shot across unseen slides, patients, scanners, or cohorts:** Predicting spatial gene expression on a new slide/study with no target-slide calibration or fine-tuning.
2. **Zero-shot across unseen genes:** Predicting genes absent from the training panel by querying gene-function/phenotype embeddings (e.g., from LLMs, ontologies, or sequence/protein models).
3. **Zero-shot cross-modal retrieval / annotation:** Aligning H&E patches with transcriptomics (or pathology text) in a shared embedding space to retrieve or impute expression and cell states without training a new per-gene regression head.

---

## 2. Most Notable Labs and Organizations

* **Faisal Mahmood Lab (Harvard Medical School / Brigham & Women's Hospital)**
  * **HEST-1k & HEST-Benchmark:** Curated >1,200 paired H&E + ST samples across 26 organs and the standard benchmark for evaluating pathology foundation models on spatial gene expression prediction.
  * **UNI / UNI2-h, CONCH:** Widely used pathology vision and vision-language foundation models.
  * **TANGLE & SEAL:** Transcriptomics-guided slide representation learning (*TANGLE*) and Spatial Expression-Aligned Learning (*SEAL*), infusing molecular/ST signal into pathology encoders.
* **Gunnar Rätsch Lab (ETH Zurich)**
  * **DeepSpot, DeepSpot2Cell, DeepSpot-M:** Progression from spot-level and virtual single-cell ST prediction to **DeepSpot-M**, a multimodal transcriptome-wide virtual ST foundation model built on pathology backbones (e.g., Midnight) with LoRA and cross-attention gene decoders. Supports both Visium and Xenium and predicts unseen genes via gene-query embeddings.
* **Fabian Theis Lab (Helmholtz Munich / TUM)**
  * **Phoenix & CAMEO:** Pan-cancer virtual spatial transcriptomics and spatial foundation models emphasizing strict **cohort-level splits** (unseen donors, institutions, scanners) to test genuine zero-shot transfer.
* **Bo Wang Lab (University of Toronto / Vector Institute)**
  * **BLEEP (Bi-modal Embedding for Expression Prediction):** Landmark contrastive H&E–gene-expression alignment method for retrieval-based expression prediction, alongside broader single-cell and spatial foundation models.
* **Guangyu Wang Lab (Houston Methodist)**
  * **OmiCLIP / Loki** (*Nature Methods*, 2025): Multimodal H&E–transcriptomics foundation model trained on millions of paired patches for zero-shot gene expression prediction, tissue alignment, and cell-type decomposition.
* **James Zou Lab (Stanford)**
  * **ST-Net & PLIP:** Co-developed **ST-Net** (foundational deep learning H&E-to-ST model) and **PLIP** (pathology vision-language model for zero-shot tissue/cell tasks).
* **Mingyao Li Lab (UPenn)**
  * Histology-guided super-resolution ST and cross-modal histology–transcriptomics integration (e.g., **iStar** and follow-on methods).
* **Industry Pathology Foundation Model Labs (Frozen Backbones)**
  * **Bioptimus** (*H-Optimus-0 / H-Optimus-1*), **Paige + Microsoft Research** (*Virchow / Virchow2*), **Providence + Microsoft** (*Prov-GigaPath*), and **Owkin** (*Phikon / Midnight*).

---

## 3. Current SOTA Models and Benchmark Performance

### A. Frozen Pathology Foundation Models (HEST-Benchmark)

**HEST-Benchmark** evaluates frozen patch encoders by fitting a lightweight Ridge regressor to predict the top 50 highly variable genes across 9 cancer cohorts, scored by **mean gene-wise Pearson correlation ($r$)**.

| Model | Organization | HEST-Benchmark Mean Pearson $r$ |
| :--- | :--- | :--- |
| **H-Optimus-1** *(+ TICON)* | Bioptimus | **~0.422–0.423** *(~0.427 w/ TICON slide contextualization)* |
| **UNI2-h** | Mahmood Lab | **~0.413–0.414** |
| **Virchow2** | Paige + Microsoft | **~0.39–0.40** |
| **Prov-GigaPath** | Providence + Microsoft | Slightly below the top three on HEST patch-level prediction |

> **Note:** HEST-Benchmark measures **in-cohort / cross-validated** Ridge regression on top-50 HVGs, not pure zero-shot generalization to an unseen study or scanner.

### B. End-to-End & Zero-Shot Virtual ST Models

| Model | Approach | Reported Performance Highlights (Pearson $r$) |
| :--- | :--- | :--- |
| **DeepSpot-M** | Pathology backbone + multimodal gene embeddings (DNA/RNA/protein/text) + cross-attention gene decoder | **True zero-shot:** ~**0.22** on KPMP kidney Visium (top 1,000 genes); ~**0.19** on held-out Xenium genes.<br>**After adaptation / fine-tuning:** jumps ~2× to **0.43** (kidney Visium) and **0.38** (Xenium, 1 external sample); **0.42** on ovarian cancer top-1,000 genes (vs. ~0.37 for prior baselines). Individual top marker genes (e.g., *FOXJ1, PTPRC, LUM* in lung Xenium) reach **0.60–0.83**. |
| **Phoenix** | Pan-cancer virtual ST evaluated on strict cohort-level splits (unseen donors/institutions/scanners) | Evaluated via gene-wise Pearson & Spearman correlation across organs/panels and scaled to a pan-cancer TCGA atlas (~9.5k patients). |
| **OmiCLIP / Loki** | Contrastive H&E–transcriptomics foundation model | Zero-shot expression prediction, tissue alignment, and cell-type decomposition across millions of paired patches. |
| **SGN** *(MICCAI 2024)* | Semantic Guided Network using LLM gene-function embeddings | Zero-shot prediction of genes unseen during training. |
| **TRIPLEX / BLEEP / mclSTExp** | Multi-scale attention or contrastive H&E–RNA alignment | Independent benchmarks (*STP-Bench*, *HEtoSGEBench*) find specialized architectures often only marginally beat—or trail—Ridge regression on top frozen foundation models (*UNI2-h*, *H-Optimus-1*). |

---

## 4. Metrics and Why Numbers Vary Across Papers

Raw numbers cannot be compared directly across papers without checking four axes:

1. **Metric choice:**
   * **Gene-wise Pearson correlation ($r$):** Primary headline metric (computed across spots/cells per slide, averaged across genes and slides).
   * **Spearman correlation ($\rho$):** Rank/monotonic agreement.
   * **Noise-corrected correlation:** Used in single-cell Xenium evaluations (including `explore/LIMITS.md`) to remove finite-count / Poisson measurement noise ceilings.
   * **Secondary metrics:** MSE / MAE, SSIM (spatial pattern fidelity), AUC / cosine similarity (retrieval and cell-type markers).
2. **Gene set:** Top-50 HVGs (~0.40+) vs. top-1,000 genes vs. full panel / unseen genes (~0.15–0.25).
3. **Assay resolution:** Spot-level Visium (less count noise, higher raw $r$) vs. single-cell Xenium (noisier per cell, lower raw $r$).
4. **Split strictness:** Within-slide and same-cohort splits yield much higher numbers than **unseen-study / unseen-scanner zero-shot** splits. Both DeepSpot-M's zero-shot-vs-adapted gap (0.22 → 0.43) and MorphOT's transfer-gap measurements reflect this ~2× drop.

---

## 5. Research Framing & Publishability

* **Beating pure zero-shot SOTA on strict unseen-cohort splits** is a major, top-venue publishable result (*Nature Methods*, *ICML*, *NeurIPS*), because it directly enables virtual spatial transcriptomics on archival H&E cohorts (e.g., TCGA, hospital biobanks). However, pure zero-shot gains have been heavily driven by proprietary slide scale and compute (*H-Optimus-1*, *Virchow2*, *UNI2-h*, *DeepSpot-M*), making head-on competition difficult without a genuinely new inductive bias or training signal (e.g., closing the gap on low-coverage genes or unseen organs/scanners).
* **Measuring and closing the transfer gap** (as in MorphOT's `explore/LIMITS.md` / `explore/PAPER.md`) is an orthogonal, high-leverage angle: it diagnoses a structural limit of pure zero-shot transfer (even fine-tuned public models leave 89–106% of the transfer gap on unseen studies) and provides lightweight adaptation/region-selection methods that stack on top of whichever foundation model leads next.
