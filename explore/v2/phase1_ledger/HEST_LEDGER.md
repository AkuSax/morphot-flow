# Part B — Clean Human HEST-1k Donor, Study & Chemistry Ledger

**As of:** 2026-12-24  
**Pinned version:** **`HEST_v1_1_0.csv`** (`1,229` rows; SHA-256 `61367f79...10c5`).  
**Cross-check:** `MahmoodLab/hest` on HF API is `gated="auto"` (unauthenticated probe for `HEST_v1_3_0.csv` returns `401 Restricted`). Our verified local `HEST_v1_3_0.csv` (`1,276` rows; SHA-256 `5703d716...5d63`) shows **0 standard Visium slides added** between v1.1.0 and v1.3.0 — all 47 added rows are Visium HD (`18`), Visium HD 3' (`8`), Xenium (`14`), or Xenium 5k (`7`). Pinning `HEST_v1_1_0.csv` loses **0** standard Visium slides and matches both MoLF and STPath's exact training version.  
**Machine-readable twin:** [`hest_clean_ledger.json`](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/explore/v2/phase1_ledger/hest_clean_ledger.json) (rebuilt by [`build_hest_ledger.py`](file:///C:/Users/Saxen/Documents/Codex/2026-12-16/new-chat/morphot_flow/explore/v2/phase1_ledger/build_hest_ledger.py)).

---

## 1. Exclusions & Overlap Verification

| Filter Step | Count | Details |
|---|---:|---|
| Raw `HEST_v1_1_0.csv` | `1,229` | All species |
| Exclude non-human (`species != 'Homo sapiens'`) | `-580` | All `Mus musculus` |
| Exclude sealed `GSE250346` (metadata string match only) | **`-20`** | `NCBI856`–`NCBI884` subset (all Xenium, Lung; never opened) |
| **Clean human HEST v1.1.0** | **`629`** | **`1,335,214` total `spots_under_tissue`** |
| P1 (8 Xenium) + P2 (3 Visium/HD) identifier overlap | **`0 hits`** | Verified across accessions, GSMs, DOIs, PMIDs, BioProjects, siblings |

*(In `HEST_v1_3_0.csv` cross-check: `689` human − `20` sealed `GSE250346` = `669` clean human, incl. **`60` clean human Xenium/5k** and the exact same **`421` clean human Visium**.)*

---

## 2. Clean Human HEST v1.1.0 Breakdown by `st_technology`

10x Genomics vendor demo rule: `id.startswith("TENX")` **or** `"10xgenomics.com"` in `download_page_link1` (all 74 `TENX*` rows match both; 0 non-`TENX` rows link to 10x).

| Technology | All Clean (Sec / Studies / LB-Donors) | Non-Demo Academic (Sec / Studies / LB-Donors) | 10x Demos (Sec) | Missing `patient` (All) | Preservation Breakdown (All Clean) |
|---|---:|---:|---:|---:|---|
| **Visium** | **`421`** / `61` / `130` | **`389`** / `32` (`32` titles; `31` consortium-merged*) / `101` | `32` | `302` (`71.7%`) | Fresh Frozen `271`, FFPE `74`, unspecified `62`, PFA/PFA fixed `14` |
| **Spatial Transcriptomics** (legacy 100 µm) | `163` / `6` / `38` | `163` / `6` / `38` | `0` | `47` (`28.8%`) | unspecified `72`, Fresh Frozen `60`, Snap Frozen `19`, FFPE `12` |
| **Xenium** | `39` / `25` / `29` | `3` / `1` / `2` (`NCBI783–785` breast) | **`36`** | `18` (`46.2%`) | FFPE `39` |
| **Visium HD** | `6` / `3` / `3` | `0` / `0` / `0` | `6` | `2` (`33.3%`) | FFPE `6` |
| **Total clean human** | **`629`** / `95` / `200` | **`555`** / `39` / `141` | **`74`** | `369` (`58.7%`) | — |

*\*`canonical_study_key` merges 2 titles sharing `pubmed.ncbi.nlm.nih.gov/36776149` (15 sections, Kidney+Lung) and splits `COLON MAP: Colon Molecular Atlas Project` into 2 separate Cell papers (`s0092-8674(23)01222-...`: 39 sec; `s0092-8674(21)01381-...`: 2 sec), giving **32 study_link groups** (31 if both COLON MAP papers are merged as one consortium).*

**Conservative donor lower bound (`LB-Donors`):** distinct `(study_key, patient)` pairs among labeled rows **plus 1 donor per study where all `patient` labels are missing**. Always treat unlabeled studies (`patient=""`) as a lower bound of 1 donor unless verified from original GEO metadata.

---

## 3. Astra §4 Controlled Learning Curves — Standard Visium Pool

Exact counts for the single-platform **Visium** pool across the requested organs, both **WITH** and **WITHOUT** 10x vendor demos:

| Organ (`HEST label`) | WITH 10x Demos (Sec / Studies / Labeled / LB-Donors) | WITHOUT 10x Demos (Sec / Studies / Labeled / LB-Donors) | 10x Demo Sec | Non-Demo Missing `patient` | Non-Demo Spots |
|---|---:|---:|---:|---:|---:|
| **Breast** (`Breast`) | `8 / 8 / 0 / 8` | **`1 / 1 / 0 / 1`** | `7` | `1 / 1` (`100%`) | `4,992` |
| **Lung** (`Lung`) | `37 / 5 / 0 / 5` | **`35 / 3 / 0 / 3`** | `2` | `35 / 35` (`100%`) | `59,590` |
| **Colorectal** (`Bowel`) | `73 / 11 / 9 / 17` | **`64 / 5* / 8 / 11`** | `9` | `46 / 64` (`71.9%`) | `162,133` |
| **Prostate** (`Prostate`) | `35 / 6 / 2 / 7` | **`32 / 3 / 2 / 4`** | `3` | `9 / 32` (`28.1%`) | `98,260` |
| **Kidney** (`Kidney`) | **`62 / 6 / 46 / 50`** | **`61 / 5 / 46 / 49`** | `1` | `14 / 61` (`23.0%`) | `115,270` |
| **Skin** (`Skin`) | `63 / 2 / 1 / 2` | **`63 / 2 / 1 / 2`** | `0` | `59 / 63` (`93.7%`) | `63,178` |
| **Brain** (`Brain`) | `42 / 9 / 11 / 19` | **`37 / 4 / 11 / 14`** | `5` | `23 / 37` (`62.2%`) | `113,377` |
| **Pan-Cancer / All Visium** | **`421 / 61 / 81 / 130`** | **`389 / 32 / 80 / 101`** | `32` | `235 / 389` (`60.4%`) | `855,446` |

*\*4 distinct `dataset_title`s in Bowel (`COLON MAP` spans 2 Cell DOIs).*

### Key Finding — Cleanest Single-Platform Visium Pool for Phase 2

1. **No single organ in HEST v1.1.0 supports `N=128–256` donors!** Even **all non-demo human Visium combined** only provides **`80` explicitly labeled donors** (`101` conservative lower bound across `32` studies / `389` sections). For Astra §4's nested curve, feasible donor budgets are:
   - **Single-organ Kidney (cleanest single-organ donor count!):** **`46` labeled donors / `49` LB-donors across `5` studies (`61` sections)** → supports curves up to `4, 8, 16, 32` (and `46` all-available)!
     - *Breakdown:*
       1. `Tertiary lymphoid structures generate and propagate anti-tumor...`: **24 sec / 24 labeled donors** (preservation `unspecified` — verify FFPE vs Fresh Frozen before chemistry-matching!)
       2. `Spatial localization with Spatial Transcriptomics for an atlas of...`: **23 sec / 22 labeled donors** (Fresh Frozen)
       3. `A Spatial Transcriptomic atlas of the human kidney papilla...`: 7 sec / 0 labeled (Fresh Frozen)
       4. `Genome-wide Spatial Expression Profiling in Formalin-fixed Tissues` (PMID 36776149): 6 sec / 0 labeled (PFA / PFA fixed)
       5. `Integration of spatial and single cell transcriptomics...`: 1 sec / 0 labeled (unspecified)
   - **Pan-organ non-demo Visium (`389` sections / `32` studies / `80` labeled / `101` LB-donors):** **Best pool for Phase 2's 7-rung ablation ladder AND controlled learning curves** (supports `4, 8, 16, 32, 64` + all-available `80–101` donors, and enough studies for **studies-at-fixed-donors**!). Stratify/control for `preservation_method` (`257` Fresh Frozen vs `56` FFPE vs `14` PFA vs `62` unspecified).
   - **Warning on Breast:** Only **`1` non-demo Visium section** exists in HEST v1.1.0! (Breast bulk resides in **legacy `Spatial Transcriptomics`**, `108` sections, 100 µm spots — do NOT mix with 55 µm Visium.)
   - **Warning on Lung:** All `35` non-demo Visium sections lack `patient` labels (`0` labeled donors), so donor clustering must be recovered from GEO/source papers before splitting!

---

## 4. Compute & Storage Estimates (1–2 Spot A100s)

Using two measured anchors:
- **Section-scaled benchmark (`51 sections / 14 min` = `16.47 s/section`)**
- **Spot-scaled `UNI2-h` anchor (`molf_audit`: `374,507` crops in `19 min` = `328.5 crops/s`)**

| Subset | Sections | Total Spots | Est. Spot Patches (+h5ad overhead) | Bench Rate (1× / 2× A100) | UNI2-h Spot Rate (1× / 2× A100) |
|---|---:|---:|---:|---:|---:|
| **Kidney non-demo Visium** | `61` | `115,270` | `16.9–28.1 GB` | **`16.7 / 8.4 min`** | `5.8 / 2.9 min` |
| **Bowel non-demo Visium** | `64` | `162,133` | `23.8–39.6 GB` | `17.6 / 8.8 min` | `8.2 / 4.1 min` |
| **Brain non-demo Visium** | `37` | `113,377` | `16.7–27.7 GB` | `10.2 / 5.1 min` | `5.8 / 2.9 min` |
| **Lung non-demo Visium** | `35` | `59,590` | `8.8–14.5 GB` | `9.6 / 4.8 min` | `3.0 / 1.5 min` |
| **All non-demo Visium** | **`389`** | **`855,446`** | **`125.7–208.8 GB`** | **`106.8 / 53.4 min`** | `43.4 / 21.7 min` |
| **All clean Visium (incl. 10x)** | `421` | `1,001,989` | `147.3–244.6 GB` | `115.6 / 57.8 min` | `50.8 / 25.4 min` |
| **All clean human HEST v1.1.0** | `629` | `1,335,214` | `196.2–326.0 GB` | `172.7 / 86.3 min` | `67.7 / 33.9 min` |

*Note:* Patch size assumes uncompressed `224×224×3 uint8` (~150.5 KB/spot); pre-cut HEST `patches/*.h5` downloads avoid pulling full multi-GB raw WSIs. Using 2× Spot A100s, the entire **389-section non-demo Visium pool** extracts in **~53 min** at the section-scaled benchmark (~22 min pure GPU inference at the measured UNI2-h crop rate, excluding download/preemption overhead).
