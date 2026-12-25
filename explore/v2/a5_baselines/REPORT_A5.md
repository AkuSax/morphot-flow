# A5: Competitive baselines and feasibility audit | 23 December 2026

Worker A5, Phase A. Scope: prior notes, primary code and model cards, and ecosystem APIs. Nothing was downloaded beyond small text files and API metadata. No existing file outside `explore/v2/a5_baselines/` was changed. Machine-readable table: [matrix.json](matrix.json).

## Status of the evidence

- **Blocked:** bioRxiv returned HTTP 429 on every retry for the RECON preprint, the GHIST+ preprint and the S2-omics preprint. Europe PMC has no full text for any of the three. The Nature Cell Biology page redirects to a login. Anything marked "unconfirmed" below comes from abstracts or search snippets only.
- **Read directly:** the S2-omics ROI scoring code and LICENSE, the GitHub API metadata for seven repos, the STP-BENCH paper (v2) and README, the active-spot benchmark full HTML text, the SEAL paper and model card (text partly summarised), and the STPath README.

## Executive summary

**Recommended Phase B ROI competitors (2):**

1. **S2-omics (mandatory).** Released code is runnable. Its ROI score is a geometric mean of three terms: scale, coverage and balance. It is computed on a histology cluster map, not on RNA, unless the user supplies an annotation map. Run it fixed-area (rectangle and circle), with default weights, on our H&E and superpixel grid. Its licence is non-profit research only, which is fine for a paper but blocks distribution in the SlideCal package.
2. **Random fixed-area ROIs.** The active-spot benchmark (arXiv 2609.27208) found that active strategies do not consistently beat random sampling at 5% and 10% budgets. Random is therefore the baseline to beat, and it must be in the table.
- **RECON:** include only if a released code repository is found and runs. We have not found one. Until then, cite its reported numbers (ROI IoU 0.75 vs S2-omics 0.64) as reported.

**Recommended Phase B modern virtual-ST baselines (1–2):**

1. **STPath.** It is the only candidate with public weights and a documented way to add local expression at inference, which is the direct analogue of our 300-cell condition. Its licence is unstated, and HEST-1K is in its pretraining set. Do not run it until the sample-ID overlap audit is done.
2. **DeepSpot-M.** Code is public (PolyForm Noncommercial) and weights are gated behind a licence acceptance. Its pretraining cohort is unconfirmed. The repo and paper report it beating models trained on the target cohort, so it is a strong comparator.

**Exclude from the main table:**
- **SEAL:** an encoder-level control, not a virtual-ST model. Its weights are CC BY-NC-ND, so they cannot be fine-tuned or redistributed.
- **STP-BENCH:** a benchmark, not a model. Cite it for the linear-probe result and protocol.
- **GHIST+:** not verified. The URL we guessed for GHIST returned 404.

## Pretraining-overlap red flags

1. **HEST-1k is in the pretraining set of STPath and SEAL.** Our development and evaluation sets are HEST TENX Xenium sections (the `explore/` tree names IDs such as TENX94 to TENX202). Before evaluating either model on our sections, match sample and patient IDs. SEAL's pretraining is Visium-only (98.4% of samples), so sample-level overlap with our Xenium sections is likely low. Patient or study overlap is not checked. STPath's pretraining includes HEST-1K and STimage-1K4M. The mapping from its data-prep code to pretraining is inferred, not stated.
2. **DeepSpot-M's group released HEST-1K virtual Xenium profiles.** Using those files as input means training on derived data.
3. **STP-BENCH's external cohort is mainly HEST-1K.** Its splits cannot serve as independent test data for our HEST sections.
4. **The active-spot benchmark uses HEST-1k cohorts** (HER2+ breast and cSCC). Check overlap by patient and slide ID.
5. **SEAL's pretraining counts conflict.** The text gives 723,250 spot-image pairs from 353 samples. Extended Data Table 1 gives 282 WSIs and 663,591 spots for training. Report the discrepancy if we cite either.

## Corrections to our own notes

- **STP-BENCH scope.** A search snippet said 6 cancers and 21 models. The paper text (v2) says 7 cancers and 24 models, which matches `explore/paper/novelty.md`. The README says "22 of 25". Use the paper's figure.
- **S2-omics in our H22 result.** `explore/LIMITS.md` reports S2-omics at 76% in H22. Check whether that number came from the released code or from our re-implementation. If it came from a re-implementation, rerun with the released code before Phase B.
- **S2-omics does not use RNA to choose ROIs** unless the user supplies an annotation map. Describe it accurately in the paper.

## Competitor details

### S2-omics (verified from code)
- **Score.** For each candidate ROI, the score is `(scale^w1 · coverage^w2 · balance^w3)^(1/Σw)`.
  - *scale* = logistic(number of valid units in the ROI ÷ number of valid units on the section), with L=1 and k=2.
  - *coverage* = √(Σ per-cluster proportions in the ROI).
  - *balance* = cosine similarity between the per-cluster proportions and a target. The target is uniform over histology clusters, with `prior_preference` added to emphasised clusters.
  - Default weights are [1,1,1] in `region_selection_few`, and [0.33,0.33,0.33] in the top-level call. These give the same ranking.
  - Source: `p5_roi_selection_rectangle.py` lines 60–66 and 119–122; `p5_roi_selection_circle.py` lines 75–78.
- **Inputs.** H&E plus superpixel grid (`super_pixel_x`, `super_pixel_y`). The cluster map comes from histology clustering, or from `annotation.pickle` if supplied.
- **Platforms.** The repo tutorials show Visium HD and CosMx. Xenium is not shown in the README.
- **Fairness on fixed-area physical ROIs.** Use the rectangle or circle with `roi_size` in mm and `num_roi` set to match our four-region design. Run with and without `prior_preference`. If an RNA-derived annotation is supplied, report that as a separate arm, because it adds molecular information the default method does not have.
- **Licence.** Penn non-profit research. Commercial use needs written approval.
- **Unconfirmed.** The paper's formula (the repo code is the operative spec), runtime and GPU needs, and Xenium support.

### RECON (abstract only)
- Code URL, licence, weights and platforms: not found.
- Reported numbers from the abstract: ROI IoU against pathologist annotations 0.75 for RECON vs 0.64 for S2-omics. Per-gene PCC improves by 22% when modelling single cells instead of superpixels. Proteomics median per-cell PCC is 0.91 vs 0.84 for ROSIE.

### Active spot selection (verified from full text)
- Strategies: Random, MC-dropout, TOD, CoreSet, TypiClust-inspired.
- Data: HEST-1k HER2+ breast (8 patients, 36 slides, 13,620 spots) and cSCC (4 patients, 12 slides, 8,671 spots).
- Model: ST-Net-style DenseNet-121, ImageNet initialisation, 300 gene outputs. Budgets 5/10/30/50%. Patient-level 4-fold CV, one seed.
- HER2 pooled PCC difference from random: −0.0176 (5%), −0.0117 (10%), +0.0056 (30%), +0.0057 (50%).
- The paper gives no explanation beyond "unequal optimization exposure is an alternative explanation". No code.

### STPath (partly verified)
- Code: `Graph-and-Geometric-Learning/STPath`, last push 2025-07-27, **no licence**.
- Weights: `tlhuang/STPath` on Hugging Face, one file `stfm.pth`, about 197 MB. The README loads `stpath.pkl`, which does not match. Check against the code.
- Inputs: Prov-GigaPath 1536-d features (gated, about 4 GB). Spot coordinates and tech/organ tokens.
- Local expression: in-context. The user supplies expression for some spots at inference. No fine-tuning or test-time adaptation interface.
- Platforms: examples are Visium only. Xenium and Visium HD are unconfirmed.
- Resources: VRAM not stated. Tested on Python 3.10, PyTorch 2.3.1, PyG 2.6.1.

### DeepSpot-M (partly verified)
- Code: `ratschlab/DeepSpotM`, PolyForm Noncommercial 1.0.0, last push 2026-12-21, PyPI `deepspotm`.
- Weights: `ratschlab/DeepSpotM` on Hugging Face, gated; research use only per model card.
- Pretraining: Midnight encoder and scGPT gene embeddings (per STP-BENCH summary). The cohort is unconfirmed.

### SEAL (partly verified)
- Pretraining MAPLE-Train: HEST-1k (98.4% Visium, 1.6% Visium HD), public data, and internal MGB data across 14 organs.
- Xenium is used for evaluation only (HEST-Bench tasks LUNG, IDC, PAAD, SKCM, COAD). The paper says the benchmark uses "entirely separate" cohorts. That is unconfirmed, since HEST-Bench is derived from HEST.
- Weights: `MahmoodLab/SEAL` on Hugging Face, gated, CC BY-NC-ND 4.0. Code licence not visible.

### STP-BENCH (verified from paper v2 and README)
- 7 cancers; 24 virtual-ST models plus a linear probe; internal 9 datasets (6 Visium, 3 Xenium); external 14 sets including Visium HD.
- Only 3 of 24 significantly beat the linear probe on PCC (TRIPLEX, DeepSpot, Path2Space). Eight were significantly worse.
- Code: `NEXGEM/STP-Bench`, CC BY-NC-SA 4.0. Dataset about 706 GB, cc-by-nc-sa-4.0 per dataset card.

## Ecosystem integration audit (Phase C)

- **HEST library** (`mahmoodlab/HEST`). Read samples with `from hest import iter_hest` and `iter_hest(dir, id_list=['TENX95'])`. Xenium parquet readers exist. Visium HD support is unconfirmed. GitHub reports licence NOASSERTION; check the LICENSE file. Data are CC BY-NC-SA.
- **TRIDENT** (`mahmoodlab/TRIDENT`, not the fork at `titionex`). Python API `trident.CZIWSI` and `run_slide_feature_extraction_job`; reader types openslide, cucim, image, sdpc, omezarr, czi. CLI `trident batch` and `trident single`. Python 3.10 conda environment. Use TRIDENT for patch coordinates so SlideCal ROIs can be expressed as level-0 coordinates it consumes.
- **SpatialData / spatialdata-io.** Readers `visium()`, `visium_hd()`, `xenium()`. Output includes Shapes as GeoDataFrame and Tables as AnnData. Write to Zarr and reload. ROIs can be stored as a shapes element and linked to a table. spatialdata-io 0.7.2 requires Python 3.12 or newer, which conflicts with STPath's Python 3.10 pin. Keep them in separate environments.
- **QuPath GeoJSON.** FeatureCollection; class name in `properties.classification.name`; full-resolution pixel coordinates. Uncheck "include default excluded objects" when exporting. Menu names vary between versions 0.3 and 0.6.

## Phase B recommendation (short form)

1. Run S2-omics with the released code, fixed-area rectangle and circle. Use default weights; report with and without `prior_preference`; report an RNA-annotation variant separately.
2. Run uniform random fixed-area ROIs, with the active-spot benchmark's protocol.
3. Run a leakage audit first: match HEST TENX sample and patient IDs against STPath and DeepSpot-M pretraining and against STP-BENCH cohorts.
4. If the audit is clean, or the overlapping sets are excluded, run STPath zero-shot and with 300 local spots. Add DeepSpot-M as the second model.
5. If RECON code is released, add it as the second ROI competitor. Until then, cite its numbers as reported.

## Open items

- Retry the bioRxiv full texts for RECON, GHIST+ and the S2-omics preprint in a fresh session, or use the Nature Cell Biology article.
- Find RECON code. Find GHIST+ code, checkpoint, platforms and pretraining.
- Confirm STPath's Xenium support, checkpoint licence and VRAM.
- Confirm DeepSpot-M's pretraining cohort and whether its fine-tuning interface is usable.
- Run the sample-ID overlap audit. It is not done.
