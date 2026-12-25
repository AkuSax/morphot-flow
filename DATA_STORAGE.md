# MorphOT / Cross-Study H&E-to-ST Data & Storage Catalog

**Canonical Cloud Bucket:** `gs://agrosbio-morphot-data` (`us-central1`, Standard, Uniform Bucket-Level Access, GCP project `agrosbio`)  
**Last Updated:** 2026-12-24  
**Monthly Storage Cost:** ~$0.02/GB-month (`$0` egress to/from `us-central1` VMs!).

---

## Mandatory Rules for All Future Agents
1. **Use `us-central1` VMs with ephemeral scratch SSDs**, stream inputs from `gs://agrosbio-morphot-data/`, push compact outputs back to GCS, and **delete the VM and its disks immediately when done**. Never leave multi-TB persistent disks sitting around.
2. **Name every temporary VM/disk `morphot-*`** and never touch the user's 17 other non-`morphot` VMs in `agrosbio`.
3. **NEVER use sealed `GSE250346` (lung Xenium) in cross-study H&E-to-ST experiments.** Its archived Phase 2 files live strictly under `archive/phase2_lung_sealed/`.
4. **NEVER upload credentials, HuggingFace tokens (`.t`), or private keys to GCS.**

---

## Bucket Layout (`gs://agrosbio-morphot-data/`)

| GCS Prefix | Size | What's Inside | When to Use It |
|---|---:|---|---|
| `morphot_data_snap/x56/` | **~136 GiB** | Pre-cut **56 µm H&E crops** (`*.56.npy`) across HEST (Partition D) & external Xenium sections (Partition E) | **Fastest path** to extract features for a new pathology backbone (e.g., Prov-GigaPath for **STPath**, Virchow2, Midnight) without re-downloading raw WSIs! |
| `morphot_data_snap/tiles/` | **~28 GiB** | Regular tissue-grid tiles (`tiles/`) | Image-only tile-grid evaluation & physical ROI selection |
| `morphot_data_snap/hf/` & `hf.tar` | **~5.2 GiB** | Cached HuggingFace encoder checkpoints | Fast local loading on GPU VMs inside `us-central1` |
| `morphot_data_snap/{v2,gpu,w,tilef,data,x,repo,...}` | **~6 GiB** | Historical derived embeddings, tile features, H18–H24 run artifacts, repo snapshot | Reproducing or extending H18–H24 & external-model audits (`MoLF` UNI2-h features!) |
| `b_data/raw/` | **~230 GiB** | Raw downloaded public external Xenium + H&E source deposits (Partition E full-density rebuild) | Full-density cell recovery, custom segmentation, or re-cropping at non-56 µm scales (e.g., native 112 µm patches) |
| `b_data/b/` & `b_data/stored/` | **~4.0 GiB** | Rebuilt cell/count `.npz` files (`NB*`–`NI*`) and compact stored caches | Full-density Partition E analyses |
| `features/uni2h_1536_ext/` | **~2.2 GiB** | Raw 1536-d `UNI2-h` features (`NB01`–`NI04`, 56 µm crops, exact MoLF `timm` transform) | Zero-shot external-model inference without re-extracting `UNI2-h` |
| `experiments/molf_audit/` | **~1.5 GiB** | MoLF (ICML 2026) Split 0 & Split 1 predictions, evaluation scripts, `results.json`, `REPORT.md` | Auditing/reproducing MoLF external evaluation |
| `staging/visium_ffpe_lung_gse273378/` | **~14.0 GiB** | **FRESH/SEALED** `GSE273378` + `Zenodo 21842070` (14 lung patients, Visium FFPE, `0.4262 µm/px` H&E, CC-BY-4.0) + `manifest.json` | Prospective Visium validation (do NOT score before protocol freeze!) |
| `staging/visium_hd_breast_prostate_gse359140/` | **~25.2 GiB** | **FRESH/SEALED** `GSE359140` (12 breast/prostate patients, Visium CytAssist + Visium HD, `0.347–0.443 µm/px` H&E) + `manifest.json` | Prospective Visium/HD validation (do NOT score before protocol freeze!) |
| `staging/visium_hd_liver_zenodo24721402/` | **~12.0 GiB** | **FRESH/SEALED** `Zenodo 24721402` `VisiumHD.zip` (3 live-donor healthy liver, Visium HD + full-res H&E, CC-BY-4.0) + `manifest.json` | Prospective Visium HD validation (do NOT score before protocol freeze!) |
| `archive/phase1_bowel/` | **~72 GiB** | Archived Phase 1 local caches (`stage2a`, `methods`, `vision`, `stage1`, `baseline`, `data`, `morph_hest_scratch`) | Historical reference only (bowel/Orion feasibility lab) |
| `archive/phase2_lung_sealed/` | **~30 GiB** | Archived Phase 2 local caches (`phase2` lung Xenium / CAMEO / s01–s10) | **CONTAINS SEALED `GSE250346` — DO NOT USE** for cross-study Xenium audits |

---

## Local Laptop Layout (Kept Lean)
- **Active local cache (keep):** `morphot_flow/local/explore/` (~11.0 GB) — compact 512-d UNI2-h features, counts, and historical results for fast local CPU prototyping.
- **Archived local folders:** Offloaded to `gs://agrosbio-morphot-data/archive/` and removed locally once verified, freeing ~100 GB on `C:`.

---

## Quick Pull Commands (on a `us-central1` GCP VM)
Make sure the VM is created with `--service-account=784323310453-compute@developer.gserviceaccount.com --scopes=https://www.googleapis.com/auth/devstorage.read_write`:

```bash
# List top-level prefixes and sizes
gcloud storage du -s --readable-sizes gs://agrosbio-morphot-data/*

# Pull 56 um H&E crops onto local NVMe scratch SSD
gcloud storage cp -r gs://agrosbio-morphot-data/morphot_data_snap/x56/ /ssd/x56/

# Pull raw external Xenium + H&E sources
gcloud storage cp -r gs://agrosbio-morphot-data/b_data/raw/ /ssd/raw/

# Sync new outputs back to a clean experiment prefix
gcloud storage rsync -r /ssd/my_exp_out/ gs://agrosbio-morphot-data/experiments/my_exp_out/
```
